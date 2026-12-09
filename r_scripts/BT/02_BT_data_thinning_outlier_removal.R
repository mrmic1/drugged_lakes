#==============================================================================
# Lake BT - Positioning error, removal of implausible positions, thinning
#==============================================================================
# What this script does:
#   1. Loads the cleaned positions from script 01 and checks fish IDs,
#      species and treatment.
#   2. Estimates positioning error from the reference tag (a tag fixed at one
#      spot in the lake), separately for each error group (number of
#      receivers used x week).
#   3. Removes positions that are further outside the shoreline than their
#      positioning error allows, and positions that would need an impossible
#      swimming speed (more than 10 body lengths per second).
#   4. Keeps the most precise position in every 30-second block, to speed up
#      the movement models.
#   5. Writes per-fish summary tables, and optionally daily track maps.
#
# The cleaning steps and settings are shared by all lakes and are in
# R/vps_filter_functions.R. Fish deaths are handled in script 06.
#
# Coordinates in the saved tables:
#   longitude/latitude (02) and Long/Lat (03): degrees (WGS84).
#   x/y: metres, in a flat projection centred on the middle of all fish
#        positions (this is not UTM).
#   t: seconds since 1 Jan 1970 (UTC).
#   VAR.xy: positioning error variance (m^2) along each axis.
#   err95_m: radius (m) of the circle containing the true position with 95%
#            probability.
#   error_class: error group (receivers used x week).
#==============================================================================

library(data.table)
library(ctmm)
library(sf)
library(ggplot2)

Sys.setenv(TZ = "Europe/Stockholm")

source("R/vps_filter_functions.R")

#==============================================================================
# 0. PATHS AND SETTINGS
#==============================================================================

filtered_data_path <- "./data/tracks_filtered/BT/"
telem_path         <- "./data/telem_obj/BT/"
biometrics_path    <- "./data/fish_biometrics/"
polygon_path       <- "./data/lake_params/polygons/"
plot_output_path   <- "./figures/BT/daily_trajectories/"
log_path           <- "./outputs/BT/logs/"

reference_id <- "FReference"

# Daily track maps: for visual checks only (set to TRUE to make them)
make_daily_plots <- FALSE

message("Filter settings (R/vps_filter_functions.R):")
str(vps_filter_settings)

#==============================================================================
# 1. LOAD DATA AND CHECK IDS
#==============================================================================

BT_sub <- readRDS(paste0(filtered_data_path, "01_BT_sub.rds"))
if (inherits(BT_sub, "sf")) BT_sub <- st_drop_geometry(BT_sub)
setDT(BT_sub)
setorder(BT_sub, individual_ID, timestamp_cest)

message("Imported ", nrow(BT_sub), " detections for ",
        uniqueN(BT_sub$individual_ID), " IDs (fish + reference)")

# Fish expected: all tagged fish in this lake, minus those removed in script 01
biometrics <- fread(paste0(biometrics_path, "biometric_data.csv"))[Lake == "BT"]
biometrics[, individual_ID := paste0("F", sub(".*-", "", `Tag Number`))]
exclusions <- fread(paste0(biometrics_path, "BT_exclusions.csv"))[lake == "BT"]

ids <- check_fish_ids(BT_sub, biometrics, exclusions, reference_id)
observed <- ids$observed
expected <- ids$expected

message("\n=== Fish by species x treatment (checked against biometrics) ===")
print(dcast(observed[, .N, by = .(Species, Treatment)], Species ~ Treatment, value.var = "N"))

#==============================================================================
# 2. TRACKING OBJECTS AND POSITIONING-ERROR MODEL
#==============================================================================

# Error groups ----------------------------------------------------------------
# The reference tag shows that positioning error is not constant: in Lake BT
# it is about 2.5 times larger in the last week (23-29 Oct) than in the first
# four. Each position is therefore put in an error group (3 vs 4+ receivers x
# week), and the error is estimated for each group. The groups are the same
# as for Lake Muddyfoot, so all lakes are treated alike.
analysis_start <- assign_error_class(BT_sub, reference_id, pike_release_date = as.Date("2022-09-25"))

message("\n=== Location-error classes (", vps_filter_settings$error_period_days,
        "-day periods from ", format(analysis_start, "%Y-%m-%d %H:%M %Z"), ") ===")
print(table(BT_sub$error_class,
            ifelse(BT_sub$individual_ID == reference_id, "reference", "fish")))

# rx3 = calculated from 3 receivers; p1 = week 1 (25 Sep - 2 Oct).

# Convert to ctmm tracking objects --------------------------------------------
# Large tables are deleted as soon as they are no longer needed, to save memory.
fish_class_counts <- table(BT_sub[individual_ID != reference_id, error_class])
BT_movebank <- make_movebank(BT_sub)
rm(BT_sub); gc()

ref_movebank <- BT_movebank[
  BT_movebank$individual.local.identifier == reference_id, ]
BT_tels <- make_telemetry(BT_movebank)
rm(BT_movebank); gc()

# Centre the map projection on the middle of all positions
projection(BT_tels) <- ctmm::median(BT_tels)

# Estimate positioning error from the reference tag ---------------------------
# One error estimate (UERE) per error group
BT_UERE <- uere.fit(BT_tels[[reference_id]])
print(summary(BT_UERE))

# A single error estimate for all positions, for comparison and for later
# scripts that do not use the error groups
BT_UERE_pooled <- fit_pooled_uere(ref_movebank,
                                         projection(BT_tels[[reference_id]]))
rm(ref_movebank)

# Compare the two error models (lower AICc = better)
message("\n=== Error model comparison (reference tag) ===")
print(summary(list(classes = BT_UERE, pooled = BT_UERE_pooled)))

# Every error group in the fish data needs an estimate from the reference tag
check_uere_classes(BT_UERE, names(fish_class_counts))

# Apply the error model to the fish, then remove the reference tag ----------
uere(BT_tels) <- BT_UERE
BT_tels <- BT_tels[names(BT_tels) != reference_id]
check_class_variance(BT_tels, BT_UERE)

# Save the error models -------------------------------------------------------
# BT_UERE_classes.rds only works with tracking data that has the
# error_class column. Applied to data without it, ctmm gives a wrong error
# without warning.
saveRDS(BT_UERE, paste0(telem_path, "BT_UERE_classes.rds"))
saveRDS(BT_UERE_pooled, paste0(telem_path, "BT_UERE.rds"))

uere_table <- uere_class_table(BT_UERE, fish_class_counts)
print(uere_table)
fwrite(uere_table, paste0(telem_path, "BT_UERE_classes.csv"))

n_fish_01 <- sapply(BT_tels, nrow)

#==============================================================================
# 3. REMOVE IMPLAUSIBLE POSITIONS
#==============================================================================

# 3a. Positions too far outside the shoreline (fish only) --------------------
BT_tels <- lapply(BT_tels, shoreline_filter)
n_after_shore  <- sapply(BT_tels, nrow)

message("\n=== Shoreline filter (z = ", vps_filter_settings$shore_z, ", max ",
        vps_filter_settings$shore_max_m, " m) ===")
message("Positions removed: ", sum(n_fish_01 - n_after_shore), " of ", sum(n_fish_01),
        " (", round(100 * sum(n_fish_01 - n_after_shore) / sum(n_fish_01), 2), "%)")

# 3b. Positions needing an impossible speed (10 body lengths per second) ----
tel_species   <- vapply(BT_tels, function(tel) unique(tel$species), character(1))
speed_cap_m_s <- speed_caps(BT_tels)

message("\n=== Speed caps (", vps_filter_settings$burst_speed_bl_s,
        " body lengths/s; m/s) ===")
print(tapply(speed_cap_m_s, tel_species, range))

BT_tels <- Map(remove_speed_outliers, BT_tels,
                      speed_cap_m_s[names(BT_tels)])
n_after_speed <- sapply(BT_tels, nrow)
message("Speed filter removed: ", sum(n_after_shore - n_after_speed), " positions")

#==============================================================================
# 4. COMBINE AND SAVE THE CLEANED POSITIONS (02_BT_sub.rds)
#==============================================================================

BT_telem_data <- combine_telemetry(BT_tels, tel_species)
rm(BT_tels); gc()

stopifnot(
  "Reference tag in output" = !reference_id %in% BT_telem_data$individual_ID,
  "Fish lost during filtering" =
    uniqueN(BT_telem_data$individual_ID) == nrow(expected),
  "Missing error class" = !anyNA(BT_telem_data$error_class)
)

message("\n=== Data after outlier removal ===")
message("Positions: ", nrow(BT_telem_data),
        " (shoreline removed ", sum(n_fish_01 - n_after_shore),
        ", speed removed ", sum(n_after_shore - n_after_speed), ")")

setDF(BT_telem_data)
saveRDS(BT_telem_data, paste0(filtered_data_path, "02_BT_sub.rds"))
setDT(BT_telem_data)

#==============================================================================
# 5. THINNING: most precise position in each 30-second block
#==============================================================================

BT_thin_data <- thin_most_precise(BT_telem_data)
rm(BT_telem_data); gc()

message("\n=== Temporal thinning (one position per ",
        vps_filter_settings$thinning_interval_s, " s) ===")
message("Before: ", sum(n_after_speed), "  After: ", nrow(BT_thin_data),
        "  Reduction: ",
        round(100 * (1 - nrow(BT_thin_data) / sum(n_after_speed)), 1), "%")

add_coordinate_columns(BT_thin_data)

#==============================================================================
# 6. SUMMARY TABLES FOR EACH FISH
#==============================================================================

coverage <- coverage_table(BT_thin_data)
message("\n=== Largest temporal gaps (hours) ===")
print(head(coverage[order(-largest_gap_hours),
                    .(individual_ID, species, treatment, largest_gap_start, largest_gap_hours)], 10))
fwrite(coverage, paste0(filtered_data_path, "03_BT_coverage_gaps.csv"),
       dateTimeAs = "write.csv")

filter_summary <- filter_summary_table(n_fish_01, n_after_shore, n_after_speed,
                                       BT_thin_data, tel_species,
                                       speed_cap_m_s, observed)
message("\n=== % positions removed: median by species x treatment ===")
print(filter_summary[, .(n_fish = .N, pct_shoreline = median(pct_shoreline),
                         pct_speed = median(pct_speed)), by = .(species, Treatment)])
fwrite(filter_summary, paste0(filtered_data_path, "02_BT_filter_summary.csv"))

#==============================================================================
# 7. SAVE THE THINNED POSITIONS (03_BT_sub.rds)
#==============================================================================

saveRDS(BT_thin_data, paste0(filtered_data_path, "03_BT_sub.rds"))

message("\n=== 03_BT_sub.rds saved ===")
message("Positions: ", nrow(BT_thin_data),
        "  Fish: ", uniqueN(BT_thin_data$individual_ID),
        "  Dates: ", min(BT_thin_data$date), " to ", max(BT_thin_data$date))

#==============================================================================
# 8. DAILY TRACK MAPS (optional)
#==============================================================================

if (make_daily_plots) {
  BT_polygon <- st_read(paste0(polygon_path, "BT_polygon.gpkg"), quiet = TRUE)
  plot_daily_trajectories(BT_thin_data, BT_polygon, plot_output_path)
}

#==============================================================================
# 9. SESSION INFO
#==============================================================================

dir.create(log_path, recursive = TRUE, showWarnings = FALSE)
writeLines(capture.output(sessionInfo()),
           paste0(log_path, "02_BT_sessionInfo.txt"))
message("\n=== Script 02 complete ===")
