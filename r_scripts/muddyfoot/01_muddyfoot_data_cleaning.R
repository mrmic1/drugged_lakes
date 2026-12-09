#==============================================================================
# Lake Muddyfoot - Cleaning and preparing the fish positions
#==============================================================================
# What this script does:
#   1. Reads the raw fish positions from the acoustic positioning system and
#      adds each fish's species, treatment and size. The raw file has already
#      been corrected for fish IDs that the positioning software mixed up;
#      the script checks that the corrected file is used.
#   2. Keeps positions from the release of the pike (24 Sep 2022) onwards,
#      and records how far each position lies outside the lake shoreline.
#      No positions are removed here; this is done in script 02.
#   3. Adds the experiment stage (early/late), day or night, and whether the
#      fish was recovered when the lake was drained.
#   4. Removes fish without usable tracks (listed with reasons in
#      muddyfoot_exclusions.csv).
#==============================================================================

# Load required libraries ---------------------------------------------------
library(data.table)
library(tidyverse)
library(move2)
library(sf)
library(lubridate)  # Explicit loading for date/time functions

# Set timezone globally -----------------------------------------------------
Sys.setenv(TZ = 'Europe/Stockholm')

# Define file paths ---------------------------------------------------------
raw_animal_path         <- "./data/raw_tracking_data/muddyfoot_A/results/animal/"
save_filtered_data_path <- "./data/tracks_filtered/muddyfoot/"
biometrics_data_path    <- "./data/fish_biometrics/"
lake_params_path        <- "./data/lake_params/"

# Constants -----------------------------------------------------------------
reference_tag_fullid <- "H170-1802-65066"  # stationary reference tag (code used for UERE)
pike_release_date    <- as.Date("2022-09-24")  # date pike were released into the lake
utm_crs              <- 32634  # UTM zone 34N (metres); Lake Muddyfoot is at ~20.05 E

cat("\014")  # Clear console

#==============================================================================
# 1. IMPORT AND INITIAL DATA PREPARATION
#==============================================================================

# Check that all.csv contains the tag-ID corrections -----------------------
# When all.csv was corrected, a checksum (MD5) of the corrected file was
# saved in a log. Stop if all.csv does not match it (e.g. the uncorrected
# file from the positioning software).
id_corrections <- fread(paste0(biometrics_data_path, "tag_id_corrections.csv"))
correction_log <- readLines(paste0(raw_animal_path, "all_csv_correction_log.txt"))
corrected_md5  <- sub(".*MD5: ", "", grep("Corrected all.csv written", correction_log, value = TRUE))
stopifnot("all.csv is not the version with the corrected fish IDs" =
            unname(tools::md5sum(paste0(raw_animal_path, "all.csv"))) == corrected_md5)
message("all.csv contains the ", nrow(id_corrections), " roach tag-ID corrections")

# Import raw detection data (needed columns only) ---------------------------
# nRxUsed (number of receivers used for each position) is kept for the
# location-error checks in script 02.
muddyfoot <- fread(
  paste0(raw_animal_path, "all.csv"),
  select = c("FullId", "Id", "Time", "X", "Y", "Z", "Depth", "Longitude",
             "Latitude", "HPE", "RMSE", "nBasic", "nRxUsed")
)
message("Imported ", nrow(muddyfoot), " raw detections")

# Standardize latitude/longitude column names -------------------------------
muddyfoot <- muddyfoot %>%
  rename(Lat = Latitude,
         Long = Longitude)

# Prepare timestamp columns -------------------------------------------------
# Original timestamps are in UTC; convert to local time (Europe/Stockholm)
muddyfoot <- muddyfoot %>%
  rename(timestamp_utc = Time) %>%
  mutate(
    timestamp_cest = with_tz(timestamp_utc, tzone = "Europe/Stockholm"),
    date_cest = as.Date(format(timestamp_cest, tz = "Europe/Stockholm"))
  ) %>%
  dplyr::select(-timestamp_utc)

#==============================================================================
# 2. MERGE WITH BIOMETRIC DATA
#==============================================================================

# Import fish biometric data ------------------------------------------------
biometrics <- fread(paste0(biometrics_data_path, "biometric_data.csv")) %>%
  mutate(individual_ID = as.numeric(sub(".*-.*-(\\d+)", "\\1", `Tag Number`))) %>%
  dplyr::select(individual_ID, Lake, Species, Treatment, Weight, Total_length, Std_length)

muddyfoot_biometrics <- biometrics %>% filter(Lake == "Muddyfoot")

# Check: every tag in all.csv is a fish from this lake or the reference tag,
# and every tagged fish was detected
raw_ids <- unique(muddyfoot$Id)
stopifnot(
  "all.csv contains tags that are not fish from this lake or the reference tag" =
    all(raw_ids %in% c(muddyfoot_biometrics$individual_ID, 65066)),
  "Some tagged fish have no detections" =
    all(muddyfoot_biometrics$individual_ID %in% raw_ids),
  "Duplicate tag numbers in biometric_data.csv" =
    !anyDuplicated(biometrics$individual_ID)
)

# Merge biometric data with detections --------------------------------------
muddyfoot <- muddyfoot %>%
  rename(individual_ID = Id) %>%
  left_join(biometrics, by = "individual_ID")

# Label reference tag and keep Lake Muddyfoot individuals --------------------
# The reference tag (ID 65066) transmits two codes. Only the H170 code is kept;
# it is the one used to fit the location-error model (UERE) in script 02.
n_before_lake_filter <- nrow(muddyfoot)
muddyfoot <- muddyfoot %>%
  mutate(individual_ID = if_else(FullId == reference_tag_fullid,
                                 'Reference',
                                 as.character(individual_ID))) %>%
  filter(Lake == 'Muddyfoot' | individual_ID == 'Reference') %>%
  dplyr::select(-Lake)

message("Rows dropped (second reference-tag code): ", n_before_lake_filter - nrow(muddyfoot))
message("After lake filter: ", nrow(muddyfoot), " detections")

# Check species x treatment allocation against the biometric file ----------
id_table <- muddyfoot %>%
  filter(individual_ID != "Reference") %>%
  distinct(individual_ID, Species, Treatment)
stopifnot("A fish has more than one species or treatment" =
            !anyDuplicated(id_table$individual_ID))
allocation_check <- full_join(
  count(id_table, Species, Treatment, name = "n_in_data"),
  count(muddyfoot_biometrics, Species, Treatment, name = "n_tagged"),
  by = c("Species", "Treatment")
)
print(allocation_check)
stopifnot("Species x treatment counts differ from biometric_data.csv" =
            all(allocation_check$n_in_data == allocation_check$n_tagged))

#==============================================================================
# 3. TEMPORAL FILTERING
#==============================================================================

# Filter for post-introduction period (from pike introduction) --------------
# Pike were released on 24 Sep 2022. The analysis starts at the first pike
# position, i.e. as soon as pike were in the lake.
# Times are Europe/Stockholm (CEST).
pike_intro_time <- muddyfoot %>%
  filter(Species == "Northern Pike") %>%
  summarise(first = min(timestamp_cest)) %>%
  pull(first)

stopifnot("First pike detection is not on the recorded release date" =
            as.Date(format(pike_intro_time, tz = "Europe/Stockholm")) == pike_release_date)
message("Analysis start (first pike detection): ",
        format(pike_intro_time, "%Y-%m-%d %H:%M:%S %Z", tz = "Europe/Stockholm"))

muddyfoot <- muddyfoot %>%
  filter(timestamp_cest >= pike_intro_time)

message("After temporal filter: ", nrow(muddyfoot), " detections")

# Standardize individual IDs ------------------------------------------------
# Add 'F' prefix to distinguish fish individuals from reference
muddyfoot <- muddyfoot %>%
  mutate(individual_ID = paste0("F", individual_ID))

# Check: no duplicated detections or missing coordinates --------------------
stopifnot(
  "Duplicated individual/timestamp records" =
    !anyDuplicated(muddyfoot[, c("individual_ID", "timestamp_cest")]),
  "Missing coordinates" = !anyNA(muddyfoot$Long) && !anyNA(muddyfoot$Lat)
)

#==============================================================================
# 4. CONVERT TO MOVEMENT OBJECT AND DISTANCE OUTSIDE THE LAKE
#==============================================================================

# Convert to move2 object for spatial analysis -----------------------------
muddyfoot_mv <- mt_as_move2(
  muddyfoot,
  coords = c("Long", "Lat"),
  crs = "WGS84",
  time_column = "timestamp_cest",
  track_id_column = "individual_ID"
)

# Sort chronologically by individual and timestamp --------------------------
muddyfoot_mv <- muddyfoot_mv %>%
  arrange(individual_ID, timestamp_cest)

# Load lake boundary polygon ------------------------------------------------
# Hand-digitised shoreline (mapedit), stored in WGS84.
# See 00_muddyfoot_lake_parameters.R for how to update it.
muddyfoot_polygon <- st_read(paste0(lake_params_path, "polygons/muddyfoot_polygon.gpkg"))

# Distance of each detection outside the lake boundary ----------------------
# Positions near the shore can fall slightly outside the lake because of
# positioning error. Removing all of them would remove only the errors that
# happen to point outwards and pull near-shore tracks towards the middle of
# the lake. Instead, we record how far each position lies outside the
# shoreline (in metres); script 02 removes a position only if it is further
# out than its own positioning error allows.

polygon_utm <- st_transform(muddyfoot_polygon, utm_crs)
points_utm  <- st_transform(st_geometry(muddyfoot_mv), utm_crs)

# Inside test first (fast), then distances only for detections outside
inside <- lengths(st_intersects(points_utm, polygon_utm)) > 0
muddyfoot_mv$dist_outside_m <- 0
muddyfoot_mv$dist_outside_m[!inside] <- as.numeric(
  st_distance(points_utm[!inside], polygon_utm)
)

muddyfoot_sub <- muddyfoot_mv
rm(muddyfoot_mv, points_utm, inside)

# Summary: share of detections outside the polygon by species ---------------
message("Detections outside lake polygon: ", sum(muddyfoot_sub$dist_outside_m > 0),
        " of ", nrow(muddyfoot_sub), " (",
        round(100 * mean(muddyfoot_sub$dist_outside_m > 0), 2), "%)") #4.8%
print(
  st_drop_geometry(muddyfoot_sub) %>%
    group_by(Species, Treatment) %>%
    summarise(n = n(),
              pct_outside = round(100 * mean(dist_outside_m > 0), 2),
              median_dist_outside_m = round(median(dist_outside_m[dist_outside_m > 0]), 2),
              .groups = "drop")
)

# Check timezone preservation -----------------------------------------------
stopifnot(tz(muddyfoot_sub$timestamp_cest) == "Europe/Stockholm")

# Extract coordinates back to standard columns ------------------------------
coords <- st_coordinates(muddyfoot_sub$geometry)
muddyfoot_sub$Long <- coords[, 1]
muddyfoot_sub$Lat <- coords[, 2]

#==============================================================================
# 5. CREATE TEMPORAL CLASSIFICATION VARIABLES
#==============================================================================

# Classify experiment stage (Early vs Late) ---------------------------------
# Split dataset into two equal temporal periods
unique_dates <- unique(sort(muddyfoot_sub$date_cest))
n_dates <- length(unique_dates)
early_dates <- unique_dates[1:ceiling(n_dates/2)]

message("\nTotal unique dates: ", n_dates) #37
message("Early period: ", min(early_dates), " to ", max(early_dates)) #Early period: 2022-09-24 to 2022-10-12

muddyfoot_sub <- muddyfoot_sub %>%
  mutate(Stage = if_else(date_cest %in% early_dates, 'Early', 'Late'))

message("\nStage distribution:")
print(table(muddyfoot_sub$Stage))
# Early    Late 
# 6705908 5100975


# Classify time of day (Day vs Night) --------------------------------------
# Sunrise and sunset are calculated (suncalc package) at the lake centre for
# every date in the data, in local time, so the 30 Oct 2022 clock change is
# handled.
lake_centroid <- st_coordinates(st_transform(
  st_centroid(st_geometry(polygon_utm)), 4326))

sun_data <- suncalc::getSunlightTimes(
  date = unique_dates,
  lat  = lake_centroid[1, "Y"],
  lon  = lake_centroid[1, "X"],
  keep = c("sunrise", "sunset"),
  tz   = "Europe/Stockholm"
) %>%
  dplyr::select(date_cest = date, sunrise, sunset)

stopifnot("suncalc returned missing times" = !anyNA(sun_data))

# Merge sun data and classify day/night -------------------------------------
muddyfoot_sub <- muddyfoot_sub %>%
  left_join(sun_data, by = "date_cest") %>%
  mutate(
    time_of_day = if_else(
      timestamp_cest >= sunrise & timestamp_cest <= sunset,
      "Day",
      "Night"
    )
  )
stopifnot("Some dates have no sunrise/sunset times" = !anyNA(muddyfoot_sub$time_of_day))
message("\nTime of day distribution:")
print(table(muddyfoot_sub$time_of_day))
# Day   Night 
# 5148054 6658829


#==============================================================================
# 6. MERGE POST-EXPERIMENT SURVIVAL DATA
#==============================================================================

# Import post-experiment biometric data -------------------------------------
post_biometrics <- fread(paste0(biometrics_data_path, "biometric_post_exp_data.csv"))

post_size_cols <- post_biometrics %>%
  filter(Lake == 'Muddyfoot') %>%
  mutate(individual_ID = paste0("F", sub(".*-", "", Tag_Number))) %>%
  dplyr::select(individual_ID, Found, Known_predated) %>%
  rename(found_alive = Found,
         known_predated = Known_predated)

stopifnot("Duplicate fish in biometric_post_exp_data.csv" =
            !anyDuplicated(post_size_cols$individual_ID))

# Merge survival information ------------------------------------------------
muddyfoot_sub <- muddyfoot_sub %>%
  left_join(post_size_cols, by = "individual_ID")

stopifnot("Fish without post-experiment record" =
            !anyNA(muddyfoot_sub$found_alive[muddyfoot_sub$individual_ID != "FReference"]))

#==============================================================================
# 7. REMOVE INDIVIDUALS WITHOUT USABLE TRACKS
#==============================================================================
# Individuals removed at this stage, and the reasons, are listed in
# muddyfoot_exclusions.csv (removed_in == this script). Currently:
#   F59707 (roach, Control): detected and moving normally until 25 Sep 21:08
#   CEST, then never detected again; not recovered at drain-down. A tag inside
#   a pike would normally keep transmitting and move with the pike, so the
#   abrupt loss of signal points to tag failure or the fish leaving the lake,
#   not a death visible in the telemetry. Fate unknown. Removed because it has
#   only about one day of tracking after pike introduction.

exclusions <- fread(paste0(biometrics_data_path, "muddyfoot_exclusions.csv")) %>%
  filter(removed_in == "01_muddyfoot_data_cleaning.R")

stopifnot("Excluded IDs not found in data" =
            all(exclusions$individual_ID %in% muddyfoot_sub$individual_ID))

muddyfoot_sub <- muddyfoot_sub %>%
  filter(!individual_ID %in% exclusions$individual_ID)

message("Removed: ", paste(exclusions$individual_ID, collapse = ", "))

#==============================================================================
# 8. FINAL CHECKS AND SAVE CLEANED DATASET
#==============================================================================

n_fish_expected <- nrow(muddyfoot_biometrics) - nrow(exclusions)
n_fish_saved <- n_distinct(muddyfoot_sub$individual_ID[muddyfoot_sub$individual_ID != "FReference"])
stopifnot("Unexpected number of fish" = n_fish_saved == n_fish_expected,
          "Reference tag missing" = "FReference" %in% muddyfoot_sub$individual_ID)

# Summary table: detections per species x treatment ------------------------
print(
  st_drop_geometry(muddyfoot_sub) %>%
    filter(individual_ID != "FReference") %>%
    group_by(Species, Treatment) %>%
    summarise(n_fish = n_distinct(individual_ID), n_detections = n(), .groups = "drop")
)

# Save as RDS file ----------------------------------------------------------
output_file <- paste0(save_filtered_data_path, "01_muddyfoot_sub.rds")
saveRDS(muddyfoot_sub, file = output_file)

message("Final dataset: ", nrow(muddyfoot_sub), " detections")
message("Number of fish: ", n_fish_saved, " (plus reference tag)")
message("Time range: ",
        format(min(muddyfoot_sub$timestamp_cest), "%Y-%m-%d %H:%M %Z"), " to ",
        format(max(muddyfoot_sub$timestamp_cest), "%Y-%m-%d %H:%M %Z"))
message("Saved to: ", output_file)
