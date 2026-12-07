#==============================================================================
# Lake Muddyfoot Detection Data - Initial Cleaning and Preparation
#==============================================================================
# Purpose: Clean and prepare acoustic telemetry data from Lake Muddyfoot
#
# 1. Reads the raw Lake A positions (all.csv) and attaches each fish's species,
#    treatment and size. all.csv already contains the six roach tag-ID
#    corrections (VEMCO positioning error; see tag_id_corrections.csv and
#    00_muddyfoot_correct_vps_ids.R); this script checks that it does.
# 2. Keeps data from pike introduction (first pike detection, 24 Sep 2022)
#    onwards and calculates each position's distance outside the lake outline
#    (dist_outside_m; 0 = inside). No positions are removed here: the
#    error-scaled shoreline filter is applied in script 02, after the
#    location-error model (UERE) has been fitted.
# 3. Adds three extra columns (early/late stage, day/night, recaptured at
#    drain-down) and removes the individuals listed for this script in
#    muddyfoot_exclusions.csv (currently roach F59707; see section 7).
#
# Input files:
#   - ./data/raw_tracking_data/muddyfoot_A/results/animal/all.csv
#   - ./data/raw_tracking_data/muddyfoot_A/results/animal/all_csv_correction_log.txt
#   - ./data/fish_biometrics/biometric_data.csv
#   - ./data/fish_biometrics/biometric_post_exp_data.csv
#   - ./data/fish_biometrics/tag_id_corrections.csv
#   - ./data/fish_biometrics/muddyfoot_exclusions.csv
#   - ./data/lake_params/polygons/muddyfoot_polygon.gpkg
#   (sunrise/sunset are calculated with suncalc; sunset_sunrise_data.csv is no
#    longer used - see audit A01-18)
#
# Output:
#   - ./data/tracks_filtered/muddyfoot/01_muddyfoot_sub.rds
#
# Lake outline parameters (area, centroid, boundary coordinates) are now
# produced by 00_muddyfoot_lake_parameters.R.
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
pike_release_date    <- as.Date("2022-09-24")  # pike released into Lake A (field notes)
utm_crs              <- 32634  # UTM zone 34N (metres); Lake Muddyfoot is at ~20.05 E

cat("\014")  # Clear console

#==============================================================================
# 1. IMPORT AND INITIAL DATA PREPARATION
#==============================================================================

# Check that all.csv contains the tag-ID corrections -----------------------
# 00_muddyfoot_correct_vps_ids.R records the MD5 of the corrected all.csv in
# its log. Stop if all.csv differs (e.g. the uncorrected VEMCO export).
id_corrections <- fread(paste0(biometrics_data_path, "tag_id_corrections.csv"))
correction_log <- readLines(paste0(raw_animal_path, "all_csv_correction_log.txt"))
corrected_md5  <- sub(".*MD5: ", "", grep("Corrected all.csv written", correction_log, value = TRUE))
stopifnot("all.csv is not the corrected version (see 00_muddyfoot_correct_vps_ids.R)" =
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

# Check: every tag in all.csv is a Lake A fish or the reference tag, and every
# tagged Lake A fish was detected
raw_ids <- unique(muddyfoot$Id)
stopifnot(
  "all.csv contains tags that are not Lake A fish or the reference tag" =
    all(raw_ids %in% c(muddyfoot_biometrics$individual_ID, 65066)),
  "Some tagged Lake A fish have no detections" =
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
# Pike were released into Lake A on 24 Sep 2022 (field notes). The analysis
# starts at the first pike detection, i.e. as soon as pike were in the lake.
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
# Previously, detections outside the polygon were removed here (st_filter).
# A hard clip removes near-shore positions whose error happens to fall outside
# the shoreline but keeps those whose error falls inside, which biases
# near-shore tracks inward. Instead, we record how far each detection lies
# outside the shoreline (in metres) and remove positions in script 02 only if
# they lie further outside than their own location error allows.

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
# Sunrise/sunset calculated with suncalc at the lake centroid, for every date
# in the data (Europe/Stockholm, so the 30 Oct 2022 clock change is handled).
# Replaces sunset_sunrise_data.csv, which had no 24 Sep row and gave 30 Oct in
# summer time (audit A01-18). Same package as 07_muddyfoot_encounter_rate_analysis.R.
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
