#==============================================================================
# Lake BT - Cleaning and preparing the fish positions
#==============================================================================
# What this script does:
#   1. Reads the raw fish positions from the acoustic positioning system and
#      adds each fish's species, treatment and size. The raw file has already
#      been corrected for fish IDs that the positioning software mixed up;
#      the script checks that the corrected file is used, and that every
#      fish has the right species and treatment.
#   2. Keeps positions from the release of the pike (25 Sep 2022) onwards,
#      and records how far each position lies outside the lake shoreline.
#      No positions are removed here; this is done in script 02.
#   3. Adds the experiment stage (early/late), day or night, and whether the
#      fish was recovered when the lake was drained.
#   4. Removes fish without usable tracks (listed with reasons in
#      BT_exclusions.csv), and removes the positions of one pike after it died.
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
raw_animal_path         <- "./data/raw_tracking_data/BT_B/results/animal/"
save_filtered_data_path <- "./data/tracks_filtered/BT/"
biometrics_data_path    <- "./data/fish_biometrics/"
lake_params_path        <- "./data/lake_params/"

# Constants -----------------------------------------------------------------
reference_tag_fullid <- "H170-1802-65065"  # stationary reference tag (code used for UERE)
reference_tag_id     <- 65065              # also transmits A180-1702-65065
pike_release_date    <- as.Date("2022-09-25")  # date pike were released into the lake
utm_crs              <- 32634  # UTM zone 34N (metres); Lake BT is at ~20.05 E

cat("\014")  # Clear console

#==============================================================================
# 1. IMPORT AND INITIAL DATA PREPARATION
#==============================================================================

# Check that all.csv contains the tag-ID corrections -----------------------
# When all.csv was corrected, a checksum (MD5) of the corrected file was
# saved in a log. Stop if all.csv does not match it (e.g. the uncorrected
# file from the positioning software).
id_corrections <- fread(paste0(biometrics_data_path, "tag_id_corrections.csv")) %>%
  filter(lake == "BT")
correction_log <- readLines(paste0(raw_animal_path, "all_csv_correction_log.txt"))
corrected_md5  <- sub(".*MD5: ", "", grep("Corrected all.csv written", correction_log, value = TRUE))
stopifnot("all.csv is not the version with the corrected fish IDs" =
            unname(tools::md5sum(paste0(raw_animal_path, "all.csv"))) == corrected_md5)
message("all.csv contains the ", nrow(id_corrections), " BT roach tag-ID corrections")

# Import raw detection data (needed columns only) ---------------------------
# nRxUsed (number of receivers used for each position) is kept for the
# positioning-error groups in script 02.
BT <- fread(
  paste0(raw_animal_path, "all.csv"),
  select = c("FullId", "Id", "Time", "X", "Y", "Z", "Depth", "Longitude",
             "Latitude", "HPE", "RMSE", "nBasic", "nRxUsed")
)
message("Imported ", nrow(BT), " raw detections") #22967436

# Fix swapped latitude/longitude columns ------------------------------------
# In the BT all.csv, the column headed "Longitude" holds latitude (~63.77) and
# "Latitude" holds longitude (~20.05).
BT <- BT %>%
  rename(Lat = Longitude,
         Long = Latitude)
stopifnot("Latitude/longitude columns are not swapped as expected" =
            all(BT$Lat > 60) && all(BT$Long < 30))

# Prepare timestamp columns -------------------------------------------------
# Original timestamps are in UTC; convert to local time (Europe/Stockholm)
BT <- BT %>%
  rename(timestamp_utc = Time) %>%
  mutate(
    timestamp_cest = with_tz(timestamp_utc, tzone = "Europe/Stockholm"),
    date_cest = as.Date(format(timestamp_cest, tz = "Europe/Stockholm"))
  ) %>%
  dplyr::select(-timestamp_utc)

#==============================================================================
# 2. MERGE WITH BIOMETRIC DATA AND CHECK IDENTITIES
#==============================================================================

# Import fish biometric data ------------------------------------------------
biometrics <- fread(paste0(biometrics_data_path, "biometric_data.csv")) %>%
  mutate(individual_ID = as.numeric(sub(".*-.*-(\\d+)", "\\1", `Tag Number`))) %>%
  dplyr::select(individual_ID, Lake, Species, Treatment, Weight, Total_length, Std_length)

BT_biometrics <- biometrics %>% filter(Lake == "BT")

# Check: every tag in all.csv is a fish from this lake or the reference tag,
# and every tagged fish was detected
raw_ids <- unique(BT$Id)
stopifnot(
  "all.csv contains tags that are not fish from this lake or the reference tag" =
    all(raw_ids %in% c(BT_biometrics$individual_ID, reference_tag_id)),
  "Some tagged fish have no detections" =
    all(BT_biometrics$individual_ID %in% raw_ids),
  "Duplicate tag numbers in biometric_data.csv" =
    !anyDuplicated(biometrics$individual_ID)
)

# ID, species and treatment check -------------------------------------------
# One row per tag code in all.csv: the species/treatment it receives from
# biometric_data.csv, cross-checked against the post-experiment biometrics,
# and whether the fish ID was corrected (tag_id_corrections.csv).
post_check <- fread(paste0(biometrics_data_path, "biometric_post_exp_data.csv")) %>%
  filter(Lake == "BT") %>%
  mutate(individual_ID = as.numeric(sub(".*-", "", Tag_Number))) %>%
  dplyr::select(individual_ID, Species_post = Species, Treatment_post = Treatment)

corrected_ids <- as.numeric(unique(c(id_corrections$tag_a, id_corrections$tag_b)))

id_check <- as.data.table(BT)[, .(n_detections = .N,
                                  first_detection = min(timestamp_cest),
                                  last_detection  = max(timestamp_cest)),
                              by = .(individual_ID = Id, FullId)] %>%
  left_join(dplyr::select(biometrics, individual_ID, Lake, Species, Treatment),
            by = "individual_ID") %>%
  left_join(post_check, by = "individual_ID") %>%
  mutate(
    in_biometrics    = !is.na(Species),
    species_agrees   = Species == Species_post,
    treatment_agrees = Treatment == Treatment_post,
    id_corrected     = individual_ID %in% corrected_ids
  ) %>%
  arrange(Species, Treatment, individual_ID)

print(id_check, nrows = Inf)

# Tags needing attention: expect only the reference tag (both of its codes)
id_problems <- id_check %>%
  filter(!in_biometrics | Lake != "BT" |
           !species_agrees | !treatment_agrees)
message("Tags needing attention: ", nrow(id_problems))
print(id_problems)
stopifnot("Unexpected tag in the ID check" =
            all(id_problems$individual_ID == reference_tag_id))

# Corrected roach: the species/treatment each label now receives
print(id_check %>%
        filter(id_corrected) %>%
        dplyr::select(individual_ID, Species, Treatment, n_detections))

# Merge biometric data with detections --------------------------------------
BT <- BT %>%
  rename(individual_ID = Id) %>%
  left_join(biometrics, by = "individual_ID")

# Label reference tag and keep Lake BT individuals --------------------------
# The reference tag (ID 65065) transmits two codes. Only the H170 code is kept;
# it is the one used to fit the location-error model (UERE) in script 02.
n_before_lake_filter <- nrow(BT)
BT <- BT %>%
  mutate(individual_ID = if_else(FullId == reference_tag_fullid,
                                 'Reference',
                                 as.character(individual_ID))) %>%
  filter(Lake == 'BT' | individual_ID == 'Reference') %>%
  dplyr::select(-Lake)

message("Rows dropped (second reference-tag code): ", n_before_lake_filter - nrow(BT))
message("After lake filter: ", nrow(BT), " detections")

# Check species x treatment allocation against the biometric file ----------
# (expected for Lake BT: pike 3/3, perch 15/15, roach 15/15)
id_table <- BT %>%
  filter(individual_ID != "Reference") %>%
  distinct(individual_ID, Species, Treatment)
stopifnot("A fish has more than one species or treatment" =
            !anyDuplicated(id_table$individual_ID))
allocation_check <- full_join(
  count(id_table, Species, Treatment, name = "n_in_data"),
  count(BT_biometrics, Species, Treatment, name = "n_tagged"),
  by = c("Species", "Treatment")
)
print(allocation_check)
stopifnot("Species x treatment counts differ from biometric_data.csv" =
            all(allocation_check$n_in_data == allocation_check$n_tagged))

#==============================================================================
# 3. TEMPORAL FILTERING
#==============================================================================

# Filter for post-introduction period (from pike introduction) --------------
# Pike were released on 25 Sep 2022. The analysis starts at the first pike
# position, i.e. as soon as pike were in the lake.
# Times are Europe/Stockholm (CEST).
pike_intro_time <- BT %>%
  filter(Species == "Northern Pike") %>%
  summarise(first = min(timestamp_cest)) %>%
  pull(first)

stopifnot("First pike detection is not on the recorded release date" =
            as.Date(format(pike_intro_time, tz = "Europe/Stockholm")) == pike_release_date)
message("Analysis start (first pike detection): ",
        format(pike_intro_time, "%Y-%m-%d %H:%M:%S %Z", tz = "Europe/Stockholm"))

BT <- BT %>%
  filter(timestamp_cest >= pike_intro_time)

message("After temporal filter: ", nrow(BT), " detections")

# Standardize individual IDs ------------------------------------------------
# Add 'F' prefix to distinguish fish individuals from reference
BT <- BT %>%
  mutate(individual_ID = paste0("F", individual_ID))

# Check: no duplicated detections or missing coordinates --------------------
stopifnot(
  "Duplicated individual/timestamp records" =
    !anyDuplicated(BT[, c("individual_ID", "timestamp_cest")]),
  "Missing coordinates" = !anyNA(BT$Long) && !anyNA(BT$Lat)
)

#==============================================================================
# 4. CONVERT TO MOVEMENT OBJECT AND DISTANCE OUTSIDE THE LAKE
#==============================================================================

# Convert to move2 object for spatial analysis -----------------------------
BT_mv <- mt_as_move2(
  BT,
  coords = c("Long", "Lat"),
  crs = "WGS84",
  time_column = "timestamp_cest",
  track_id_column = "individual_ID"
)
rm(BT); gc()

# Sort chronologically by individual and timestamp --------------------------
BT_mv <- BT_mv %>%
  arrange(individual_ID, timestamp_cest)

# Load lake boundary polygon ------------------------------------------------
# Hand-digitised shoreline (mapedit), stored in WGS84.
# See 00_BT_lake_parameters.R for how to update it.
BT_polygon <- st_read(paste0(lake_params_path, "polygons/BT_polygon.gpkg"))

# Distance of each detection outside the lake boundary ----------------------
# Positions near the shore can fall slightly outside the lake because of
# positioning error. Removing all of them would remove only the errors that
# happen to point outwards and pull near-shore tracks towards the middle of
# the lake. Instead, we record how far each position lies outside the
# shoreline (in metres); script 02 removes a position only if it is further
# out than its own positioning error allows.

polygon_utm <- st_transform(BT_polygon, utm_crs)
points_utm  <- st_transform(st_geometry(BT_mv), utm_crs)

# Inside test first (fast), then distances only for detections outside
inside <- lengths(st_intersects(points_utm, polygon_utm)) > 0
BT_mv$dist_outside_m <- 0
BT_mv$dist_outside_m[!inside] <- as.numeric(
  st_distance(points_utm[!inside], polygon_utm)
)

BT_sub <- BT_mv
rm(BT_mv, points_utm, inside); gc()

# Summary: share of detections outside the polygon by species ---------------
message("Detections outside lake polygon: ", sum(BT_sub$dist_outside_m > 0),
        " of ", nrow(BT_sub), " (",
        round(100 * mean(BT_sub$dist_outside_m > 0), 2), "%)")
print(
  st_drop_geometry(BT_sub) %>%
    group_by(Species, Treatment) %>%
    summarise(n = n(),
              pct_outside = round(100 * mean(dist_outside_m > 0), 2),
              median_dist_outside_m = round(median(dist_outside_m[dist_outside_m > 0]), 2),
              .groups = "drop")
)

# Check timezone preservation -----------------------------------------------
stopifnot(tz(BT_sub$timestamp_cest) == "Europe/Stockholm")

# Extract coordinates back to standard columns ------------------------------
coords <- st_coordinates(BT_sub$geometry)
BT_sub$Long <- coords[, 1]
BT_sub$Lat <- coords[, 2]

#==============================================================================
# 5. CREATE TEMPORAL CLASSIFICATION VARIABLES
#==============================================================================

# Classify experiment stage (Early vs Late) ---------------------------------
# Split dataset into two equal temporal periods (by number of dates)
unique_dates <- unique(sort(BT_sub$date_cest))
n_dates <- length(unique_dates)
early_dates <- unique_dates[1:ceiling(n_dates/2)]

message("\nTotal unique dates: ", n_dates)
message("Early period: ", min(early_dates), " to ", max(early_dates))

BT_sub <- BT_sub %>%
  mutate(Stage = if_else(date_cest %in% early_dates, 'Early', 'Late'))

message("\nStage distribution:")
print(table(BT_sub$Stage))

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
BT_sub <- BT_sub %>%
  left_join(sun_data, by = "date_cest") %>%
  mutate(
    time_of_day = if_else(
      timestamp_cest >= sunrise & timestamp_cest <= sunset,
      "Day",
      "Night"
    )
  )
stopifnot("Some dates have no sunrise/sunset times" = !anyNA(BT_sub$time_of_day))
message("\nTime of day distribution:")
print(table(BT_sub$time_of_day))

#==============================================================================
# 6. MERGE POST-EXPERIMENT SURVIVAL DATA
#==============================================================================

# Import post-experiment biometric data -------------------------------------
post_biometrics <- fread(paste0(biometrics_data_path, "biometric_post_exp_data.csv"))

post_size_cols <- post_biometrics %>%
  filter(Lake == 'BT') %>%
  mutate(individual_ID = paste0("F", sub(".*-", "", Tag_Number))) %>%
  dplyr::select(individual_ID, Found, Known_predated) %>%
  rename(found_alive = Found,
         known_predated = Known_predated)

stopifnot("Duplicate fish in biometric_post_exp_data.csv" =
            !anyDuplicated(post_size_cols$individual_ID))

# Merge survival information ------------------------------------------------
BT_sub <- BT_sub %>%
  left_join(post_size_cols, by = "individual_ID")

stopifnot("Fish without post-experiment record" =
            !anyNA(BT_sub$found_alive[BT_sub$individual_ID != "FReference"]))

#==============================================================================
# 7. REMOVE OR TRIM INDIVIDUALS WITHOUT USABLE TRACKS
#==============================================================================
# Individuals removed at this stage, and the reasons, are listed in
# BT_exclusions.csv (removed_in == this script). Currently:
#   F59889 (pike, Mix): moved on 25-26 Sep, then stationary at one spot from
#   27 Sep to 15 Oct; tag found outside the lake at drain-down. Removed
#   because it has only about one day of tracking after pike introduction.

exclusions <- fread(paste0(biometrics_data_path, "BT_exclusions.csv")) %>%
  filter(removed_in == "01_BT_data_cleaning.R")

stopifnot("Excluded IDs not found in data" =
            all(exclusions$individual_ID %in% BT_sub$individual_ID))

BT_sub <- BT_sub %>%
  filter(!individual_ID %in% exclusions$individual_ID)

message("Removed: ", paste(exclusions$individual_ID, collapse = ", "))

# Trim pike that died during the experiment ----------------------------------
# F59892 moved normally until its last position on 29 Sep 2022 15:25 CEST.
# It was then silent until 14 Oct, after which its few positions sit at one
# spot by the west shore (tag found outside the lake at drain-down). Its four
# days of tracking (to 29 Sep) are kept; everything after is removed.
F59892_last_date <- as.Date("2022-09-29")
n_before_trim <- nrow(BT_sub)
BT_sub <- BT_sub %>%
  filter(!(individual_ID == "F59892" & date_cest > F59892_last_date))
message("F59892: removed ", n_before_trim - nrow(BT_sub),
        " positions after ", F59892_last_date)

#==============================================================================
# 8. FINAL CHECKS AND SAVE CLEANED DATASET
#==============================================================================

n_fish_expected <- nrow(BT_biometrics) - nrow(exclusions)
n_fish_saved <- n_distinct(BT_sub$individual_ID[BT_sub$individual_ID != "FReference"])
stopifnot("Unexpected number of fish" = n_fish_saved == n_fish_expected,
          "Reference tag missing" = "FReference" %in% BT_sub$individual_ID)

# Summary table: detections per species x treatment ------------------------
print(
  st_drop_geometry(BT_sub) %>%
    filter(individual_ID != "FReference") %>%
    group_by(Species, Treatment) %>%
    summarise(n_fish = n_distinct(individual_ID), n_detections = n(), .groups = "drop")
)

# Save as RDS file ----------------------------------------------------------
output_file <- paste0(save_filtered_data_path, "01_BT_sub.rds")
saveRDS(BT_sub, file = output_file)

message("Final dataset: ", nrow(BT_sub), " detections")
message("Number of fish: ", n_fish_saved, " (plus reference tag)")
message("Time range: ",
        format(min(BT_sub$timestamp_cest), "%Y-%m-%d %H:%M %Z"), " to ",
        format(max(BT_sub$timestamp_cest), "%Y-%m-%d %H:%M %Z"))
message("Saved to: ", output_file)

# Session information ---------------------------------------------------------
dir.create("./outputs/BT/logs", showWarnings = FALSE, recursive = TRUE)
writeLines(capture.output(sessionInfo()), "./outputs/BT/logs/01_BT_sessionInfo.txt")
