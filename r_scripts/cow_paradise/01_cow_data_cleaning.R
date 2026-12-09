#==============================================================================
# Lake Cow Paradise - Cleaning and preparing the fish positions
#==============================================================================
# What this script does:
#   1. Reads the raw fish positions from the acoustic positioning system and
#      adds each fish's species, treatment and size. It checks that the raw
#      file is the expected version, and that every fish has the right
#      species and treatment.
#   2. Keeps positions from the release of the pike (26 Sep 2022) until
#      receiver St05 stopped working (20 Oct 2022; see section 3),
#      and records how far each position lies outside the lake shoreline.
#      Positions outside the shoreline are not removed here; this is done in
#      script 02.
#   3. Adds the experiment stage (early/late), day or night, and whether the
#      fish was recovered when the lake was drained.
#   4. Removes fish without usable tracks (listed with reasons in
#      cow_exclusions.csv).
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
raw_animal_path         <- "./data/raw_tracking_data/cow_paradise_C/results/animal/"
save_filtered_data_path <- "./data/tracks_filtered/cow_paradise/"
biometrics_data_path    <- "./data/fish_biometrics/"
lake_params_path        <- "./data/lake_params/"

# Constants -----------------------------------------------------------------
reference_tag_fullid <- "H170-1802-65064"  # stationary reference tag (code used for UERE)
reference_tag_id     <- 65064              # also transmits A180-1702-65064
pike_release_date    <- as.Date("2022-09-26")  # date pike were released into the lake
st05_failure_date    <- as.Date("2022-10-20")  # date receiver St05 stopped working
utm_crs              <- 32634  # UTM zone 34N (metres); Cow Paradise is at ~20.06 E

cat("\014")  # Clear console

#==============================================================================
# 1. IMPORT AND INITIAL DATA PREPARATION
#==============================================================================

# Check that all.csv is the expected version ---------------------------------
# No fish IDs needed correcting in this lake. The checksum (MD5) below is
# that of the all.csv file from the positioning software used for these
# analyses; the script stops if the file has been changed or replaced.
expected_md5 <- "53583c8640dd0ea775cc9c6edf74aac4"
stopifnot("all.csv is not the expected version" =
            unname(tools::md5sum(paste0(raw_animal_path, "all.csv"))) == expected_md5)

# Import raw detection data (needed columns only) ---------------------------
# nRxUsed (number of receivers used for each position) is kept for the
# positioning-error groups in script 02.
cow <- fread(
  paste0(raw_animal_path, "all.csv"),
  select = c("FullId", "Id", "Time", "X", "Y", "Z", "Depth", "Longitude",
             "Latitude", "HPE", "RMSE", "nBasic", "nRxUsed", "RxUsed")
)
message("Imported ", nrow(cow), " raw detections")

# Fix swapped latitude/longitude columns ------------------------------------
# In the Cow Paradise all.csv, the column headed "Longitude" holds latitude (~63.77) and
# "Latitude" holds longitude (~20.06).
cow <- cow %>%
  rename(Lat = Longitude,
         Long = Latitude)
stopifnot("Latitude/longitude columns are not swapped as expected" =
            all(cow$Lat > 60) && all(cow$Long < 30))

# Prepare timestamp columns -------------------------------------------------
# Original timestamps are in UTC; convert to local time (Europe/Stockholm)
cow <- cow %>%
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

cow_biometrics <- biometrics %>% filter(Lake == "Cow Paradise")

# Check: every tag in all.csv is a fish from this lake or the reference tag,
# and every tagged fish was detected
raw_ids <- unique(cow$Id)
stopifnot(
  "all.csv contains tags that are not fish from this lake or the reference tag" =
    all(raw_ids %in% c(cow_biometrics$individual_ID, reference_tag_id)),
  "Some tagged fish have no detections" =
    all(cow_biometrics$individual_ID %in% raw_ids),
  "Duplicate tag numbers in biometric_data.csv" =
    !anyDuplicated(biometrics$individual_ID)
)

# ID, species and treatment check -------------------------------------------
# One row per tag code in all.csv: the species/treatment it receives from
# biometric_data.csv, cross-checked against the post-experiment biometrics.
post_check <- fread(paste0(biometrics_data_path, "biometric_post_exp_data.csv")) %>%
  filter(Lake == "Cow Paradise") %>%
  mutate(individual_ID = as.numeric(sub(".*-", "", Tag_Number))) %>%
  dplyr::select(individual_ID, Species_post = Species, Treatment_post = Treatment)

id_check <- as.data.table(cow)[, .(n_detections = .N,
                                  first_detection = min(timestamp_cest),
                                  last_detection  = max(timestamp_cest)),
                              by = .(individual_ID = Id, FullId)] %>%
  left_join(dplyr::select(biometrics, individual_ID, Lake, Species, Treatment),
            by = "individual_ID") %>%
  left_join(post_check, by = "individual_ID") %>%
  mutate(
    in_biometrics    = !is.na(Species),
    species_agrees   = Species == Species_post,
    treatment_agrees = Treatment == Treatment_post
  ) %>%
  arrange(Species, Treatment, individual_ID)

print(id_check, nrows = Inf)

# Tags needing attention: expect only the reference tag (both of its codes)
id_problems <- id_check %>%
  filter(!in_biometrics | Lake != "Cow Paradise" |
           !species_agrees | !treatment_agrees)
message("Tags needing attention: ", nrow(id_problems))
print(id_problems)
stopifnot("Unexpected tag in the ID check" =
            all(id_problems$individual_ID == reference_tag_id))

# Merge biometric data with detections --------------------------------------
cow <- cow %>%
  rename(individual_ID = Id) %>%
  left_join(biometrics, by = "individual_ID")

# Label reference tag and keep Cow Paradise individuals----------------------
# The reference tag (ID 65064) transmits two codes. Only the H170 code is kept;
# it is the one used to fit the location-error model (UERE) in script 02.
n_before_lake_filter <- nrow(cow)
cow <- cow %>%
  mutate(individual_ID = if_else(FullId == reference_tag_fullid,
                                 'Reference',
                                 as.character(individual_ID))) %>%
  filter(Lake == 'Cow Paradise' | individual_ID == 'Reference') %>%
  dplyr::select(-Lake)

message("Rows dropped (second reference-tag code): ", n_before_lake_filter - nrow(cow))
message("After lake filter: ", nrow(cow), " detections")

# Check species x treatment allocation against the biometric file ----------
# (expected for Cow Paradise: pike 3/3, perch 20/20, roach 10/10)
id_table <- cow %>%
  filter(individual_ID != "Reference") %>%
  distinct(individual_ID, Species, Treatment)
stopifnot("A fish has more than one species or treatment" =
            !anyDuplicated(id_table$individual_ID))
allocation_check <- full_join(
  count(id_table, Species, Treatment, name = "n_in_data"),
  count(cow_biometrics, Species, Treatment, name = "n_tagged"),
  by = c("Species", "Treatment")
)
print(allocation_check)
stopifnot("Species x treatment counts differ from biometric_data.csv" =
            all(allocation_check$n_in_data == allocation_check$n_tagged))

#==============================================================================
# 3. TEMPORAL FILTERING
#==============================================================================

# Filter for post-introduction period (from pike introduction) --------------
# Pike were released on 26 Sep 2022. The analysis starts at the first pike
# position, i.e. as soon as pike were in the lake.
# Times are Europe/Stockholm (CEST).
pike_intro_time <- cow %>%
  filter(Species == "Northern Pike") %>%
  summarise(first = min(timestamp_cest)) %>%
  pull(first)

stopifnot("First pike detection is not on the recorded release date" =
            as.Date(format(pike_intro_time, tz = "Europe/Stockholm")) == pike_release_date)
message("Analysis start (first pike detection): ",
        format(pike_intro_time, "%Y-%m-%d %H:%M:%S %Z", tz = "Europe/Stockholm"))

# End of the analysis: when receiver St05 stopped working -------------------
# Two of the five receivers stopped during the study: St01 on 3 Oct and St05
# on 20 Oct. After St05 stopped, every position was calculated from the same
# three receivers, and positions of the stationary reference tag were about
# 10 m from its true location (compared with under about 1 m before), which is
# too imprecise for this small lake (about 40 x 40 m). The analysis therefore
# ends at the last position that used receiver St05.
analysis_end <- max(cow$timestamp_cest[grepl("St05", cow$RxUsed)])

stopifnot("Last St05 position is not on the recorded failure date" =
            as.Date(format(analysis_end, tz = "Europe/Stockholm")) == st05_failure_date)
message("Analysis end (last position using receiver St05): ",
        format(analysis_end, "%Y-%m-%d %H:%M:%S %Z", tz = "Europe/Stockholm"))

cow <- cow %>%
  filter(timestamp_cest >= pike_intro_time,
         timestamp_cest <= analysis_end) %>%
  dplyr::select(-RxUsed)

message("After temporal filter: ", nrow(cow), " detections")

# Standardize individual IDs ------------------------------------------------
# Add 'F' prefix to distinguish fish individuals from reference
cow <- cow %>%
  mutate(individual_ID = paste0("F", individual_ID))

# Check: no duplicated detections or missing coordinates --------------------
stopifnot(
  "Duplicated individual/timestamp records" =
    !anyDuplicated(cow[, c("individual_ID", "timestamp_cest")]),
  "Missing coordinates" = !anyNA(cow$Long) && !anyNA(cow$Lat)
)

#==============================================================================
# 4. CONVERT TO MOVEMENT OBJECT AND DISTANCE OUTSIDE THE LAKE
#==============================================================================

# Convert to move2 object for spatial analysis -----------------------------
cow_mv <- mt_as_move2(
  cow,
  coords = c("Long", "Lat"),
  crs = "WGS84",
  time_column = "timestamp_cest",
  track_id_column = "individual_ID"
)
rm(cow); gc()

# Sort chronologically by individual and timestamp --------------------------
cow_mv <- cow_mv %>%
  arrange(individual_ID, timestamp_cest)

# Load lake boundary polygon ------------------------------------------------
# Hand-digitised shoreline (mapedit), stored in WGS84.
# See 00_cow_lake_parameters.R for how to update it.
cow_polygon <- st_read(paste0(lake_params_path, "polygons/cow_polygon.gpkg"))

# Distance of each detection outside the lake boundary ----------------------
# Positions near the shore can fall slightly outside the lake because of
# positioning error. Removing all of them would remove only the errors that
# happen to point outwards and pull near-shore tracks towards the middle of
# the lake. Instead, we record how far each position lies outside the
# shoreline (in metres); script 02 removes a position only if it is further
# out than its own positioning error allows.

polygon_utm <- st_transform(cow_polygon, utm_crs)
points_utm  <- st_transform(st_geometry(cow_mv), utm_crs)

# Inside test first (fast), then distances only for detections outside
inside <- lengths(st_intersects(points_utm, polygon_utm)) > 0
cow_mv$dist_outside_m <- 0
cow_mv$dist_outside_m[!inside] <- as.numeric(
  st_distance(points_utm[!inside], polygon_utm)
)

cow_sub <- cow_mv
rm(cow_mv, points_utm, inside); gc()

# Summary: share of detections outside the polygon by species ---------------
message("Detections outside lake polygon: ", sum(cow_sub$dist_outside_m > 0),
        " of ", nrow(cow_sub), " (",
        round(100 * mean(cow_sub$dist_outside_m > 0), 2), "%)")
print(
  st_drop_geometry(cow_sub) %>%
    group_by(Species, Treatment) %>%
    summarise(n = n(),
              pct_outside = round(100 * mean(dist_outside_m > 0), 2),
              median_dist_outside_m = round(median(dist_outside_m[dist_outside_m > 0]), 2),
              .groups = "drop")
)

# Check timezone preservation -----------------------------------------------
stopifnot(tz(cow_sub$timestamp_cest) == "Europe/Stockholm")

# Extract coordinates back to standard columns ------------------------------
coords <- st_coordinates(cow_sub$geometry)
cow_sub$Long <- coords[, 1]
cow_sub$Lat <- coords[, 2]

#==============================================================================
# 5. CREATE TEMPORAL CLASSIFICATION VARIABLES
#==============================================================================

# Classify experiment stage (Early vs Late) ---------------------------------
# Split dataset into two equal temporal periods (by number of dates)
unique_dates <- unique(sort(cow_sub$date_cest))
n_dates <- length(unique_dates)
early_dates <- unique_dates[1:ceiling(n_dates/2)]

message("\nTotal unique dates: ", n_dates)
message("Early period: ", min(early_dates), " to ", max(early_dates))

cow_sub <- cow_sub %>%
  mutate(Stage = if_else(date_cest %in% early_dates, 'Early', 'Late'))

message("\nStage distribution:")
print(table(cow_sub$Stage))

# Classify time of day (Day vs Night) --------------------------------------
# Sunrise and sunset are calculated (suncalc package) at the lake centre for
# every date in the data, in local time.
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
cow_sub <- cow_sub %>%
  left_join(sun_data, by = "date_cest") %>%
  mutate(
    time_of_day = if_else(
      timestamp_cest >= sunrise & timestamp_cest <= sunset,
      "Day",
      "Night"
    )
  )
stopifnot("Some dates have no sunrise/sunset times" = !anyNA(cow_sub$time_of_day))
message("\nTime of day distribution:")
print(table(cow_sub$time_of_day))

#==============================================================================
# 6. MERGE POST-EXPERIMENT SURVIVAL DATA
#==============================================================================

# Import post-experiment biometric data -------------------------------------
# Found = 1: fish recovered alive when the lake was drained.
# Found = 0: fish not found, or found dead.
post_biometrics <- fread(paste0(biometrics_data_path, "biometric_post_exp_data.csv"))

post_size_cols <- post_biometrics %>%
  filter(Lake == 'Cow Paradise') %>%
  mutate(individual_ID = paste0("F", sub(".*-", "", Tag_Number))) %>%
  dplyr::select(individual_ID, Found, Known_predated) %>%
  rename(found_alive = Found,
         known_predated = Known_predated)

stopifnot("Duplicate fish in biometric_post_exp_data.csv" =
            !anyDuplicated(post_size_cols$individual_ID))

# Merge survival information ------------------------------------------------
cow_sub <- cow_sub %>%
  left_join(post_size_cols, by = "individual_ID")

stopifnot("Fish without post-experiment record" =
            !anyNA(cow_sub$found_alive[cow_sub$individual_ID != "FReference"]))

#==============================================================================
# 7. REMOVE INDIVIDUALS WITHOUT USABLE TRACKS
#==============================================================================
# Individuals removed at this stage, and the reasons, are listed in
# cow_exclusions.csv (removed_in == this script). Currently:
#   F59893 (pike, Control): moved only on its release day, then stopped;
#   found dead, recorded as having died at the start of the study.
#   F59819 (roach, Control): stationary from 25 Sep, before the pike were
#   released (dead, or the tag was expelled).
# Fish whose track ends later (e.g. perch F59873, last detected 30 Sep) are
# kept; later scripts decide whether the track ending reflects predation.

exclusions <- fread(paste0(biometrics_data_path, "cow_exclusions.csv")) %>%
  filter(removed_in == "01_cow_data_cleaning.R")

stopifnot("Excluded IDs not found in data" =
            all(exclusions$individual_ID %in% cow_sub$individual_ID))

cow_sub <- cow_sub %>%
  filter(!individual_ID %in% exclusions$individual_ID)

message("Removed: ", paste(exclusions$individual_ID, collapse = ", "))

#==============================================================================
# 8. FINAL CHECKS AND SAVE CLEANED DATASET
#==============================================================================

n_fish_expected <- nrow(cow_biometrics) - nrow(exclusions)
n_fish_saved <- n_distinct(cow_sub$individual_ID[cow_sub$individual_ID != "FReference"])
stopifnot("Unexpected number of fish" = n_fish_saved == n_fish_expected,
          "Reference tag missing" = "FReference" %in% cow_sub$individual_ID)

# Summary table: detections per species x treatment ------------------------
print(
  st_drop_geometry(cow_sub) %>%
    filter(individual_ID != "FReference") %>%
    group_by(Species, Treatment) %>%
    summarise(n_fish = n_distinct(individual_ID), n_detections = n(), .groups = "drop")
)

# Save as RDS file ----------------------------------------------------------
output_file <- paste0(save_filtered_data_path, "01_cow_sub.rds")
saveRDS(cow_sub, file = output_file)

message("Final dataset: ", nrow(cow_sub), " detections")
message("Number of fish: ", n_fish_saved, " (plus reference tag)")
message("Time range: ",
        format(min(cow_sub$timestamp_cest), "%Y-%m-%d %H:%M %Z"), " to ",
        format(max(cow_sub$timestamp_cest), "%Y-%m-%d %H:%M %Z"))
message("Saved to: ", output_file)

# Session information ---------------------------------------------------------
dir.create("./outputs/cow_paradise/logs", showWarnings = FALSE, recursive = TRUE)
writeLines(capture.output(sessionInfo()), "./outputs/cow_paradise/logs/01_cow_sessionInfo.txt")
