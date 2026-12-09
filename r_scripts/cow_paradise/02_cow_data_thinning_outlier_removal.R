#==============================================================================
# Lake Cow Paradise - Positioning error, removal of implausible positions, thinning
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

filtered_data_path <- "./data/tracks_filtered/cow_paradise/"
telem_path         <- "./data/telem_obj/cow_paradise/"
biometrics_path    <- "./data/fish_biometrics/"
polygon_path       <- "./data/lake_params/polygons/"
plot_output_path   <- "./figures/cow_paradise/daily_trajectories/"
log_path           <- "./outputs/cow_paradise/logs/"

reference_id <- "FReference"

# Daily track maps: for visual checks only (set to TRUE to make them)
make_daily_plots <- FALSE

message("Filter settings (R/vps_filter_functions.R):")
str(vps_filter_settings)

#==============================================================================
# 1. LOAD DATA AND CHECK IDS
#==============================================================================

cow_sub <- readRDS(paste0(filtered_data_path, "01_cow_sub.rds"))
if (inherits(cow_sub, "sf")) cow_sub <- st_drop_geometry(cow_sub)
setDT(cow_sub)
setorder(cow_sub, individual_ID, timestamp_cest)

message("Imported ", nrow(cow_sub), " detections for ",
        uniqueN(cow_sub$individual_ID), " IDs (fish + reference)")

# Fish expected: all tagged fish in this lake, minus those removed in script 01
biometrics <- fread(paste0(biometrics_path, "biometric_data.csv"))[Lake == "Cow Paradise"]
biometrics[, individual_ID := paste0("F", sub(".*-", "", `Tag Number`))]
exclusions <- fread(paste0(biometrics_path, "cow_exclusions.csv"))[lake == "Cow Paradise"]

ids <- check_fish_ids(cow_sub, biometrics, exclusions, reference_id)
observed <- ids$observed
expected <- ids$expected

message("\n=== Fish by species x treatment (checked against biometrics) ===")
print(dcast(observed[, .N, by = .(Species, Treatment)], Species ~ Treatment, value.var = "N"))

#==============================================================================
# 2. TRACKING OBJECTS AND POSITIONING-ERROR MODEL
#==============================================================================

# Error groups ----------------------------------------------------------------
# The reference tag shows that positioning error is not constant: in Cow
# Paradise it is about 0.4 m in the first week, and larger after receiver
# St01 stopped working on 3 Oct. Each position is therefore put in an error
# group (3 vs 4+ receivers x week), and the error is estimated for each group.
# The groups are the same as for the other lakes, so all lakes are treated
# alike. (The analysis ends on 20 Oct, when receiver St05 stopped; see
# script 01.)
analysis_start <- assign_error_class(cow_sub, reference_id, pike_release_date = as.Date("2022-09-26"))

message("\n=== Location-error classes (", vps_filter_settings$error_period_days,
        "-day periods from ", format(analysis_start, "%Y-%m-%d %H:%M %Z"), ") ===")
print(table(cow_sub$error_class,
            ifelse(cow_sub$individual_ID == reference_id, "reference", "fish")))

# rx3 = calculated from 3 receivers; p1 = week 1 (26 Sep - 3 Oct).

# Convert to ctmm tracking objects --------------------------------------------
# Large tables are deleted as soon as they are no longer needed, to save memory.
fish_class_counts <- table(cow_sub[individual_ID != reference_id, error_class])
cow_movebank <- make_movebank(cow_sub)
rm(cow_sub); gc()

ref_movebank <- cow_movebank[
  cow_movebank$individual.local.identifier == reference_id, ]
cow_tels <- make_telemetry(cow_movebank)
rm(cow_movebank); gc()

# Centre the map projection on the middle of all positions
projection(cow_tels) <- ctmm::median(cow_tels)

# Estimate positioning error from the reference tag ---------------------------
# One error estimate (UERE) per error group
cow_UERE <- uere.fit(cow_tels[[reference_id]])
print(summary(cow_UERE))

# A single error estimate for all positions, for comparison and for later
# scripts that do not use the error groups
cow_UERE_pooled <- fit_pooled_uere(ref_movebank,
                                         projection(cow_tels[[reference_id]]))
rm(ref_movebank)

# Compare the two error models (lower AICc = better)
message("\n=== Error model comparison (reference tag) ===")
print(summary(list(classes = cow_UERE, pooled = cow_UERE_pooled)))

# Every error group in the fish data needs an estimate from the reference tag
check_uere_classes(cow_UERE, names(fish_class_counts))

# Apply the error model to the fish, then remove the reference tag ----------
uere(cow_tels) <- cow_UERE
cow_tels <- cow_tels[names(cow_tels) != reference_id]
check_class_variance(cow_tels, cow_UERE)

# Save the error models -------------------------------------------------------
# cow_paradise_UERE_classes.rds only works with tracking data that has the
# error_class column. Applied to data without it, ctmm gives a wrong error
# without warning.
saveRDS(cow_UERE, paste0(telem_path, "cow_paradise_UERE_classes.rds"))
saveRDS(cow_UERE_pooled, paste0(telem_path, "cow_paradise_UERE.rds"))

uere_table <- uere_class_table(cow_UERE, fish_class_counts)
print(uere_table)
fwrite(uere_table, paste0(telem_path, "cow_paradise_UERE_classes.csv"))

n_fish_01 <- sapply(cow_tels, nrow)

#==============================================================================
# 3. REMOVE IMPLAUSIBLE POSITIONS
#==============================================================================

# 3a. Positions too far outside the shoreline (fish only) --------------------
cow_tels <- lapply(cow_tels, shoreline_filter)
n_after_shore  <- sapply(cow_tels, nrow)

message("\n=== Shoreline filter (z = ", vps_filter_settings$shore_z, ", max ",
        vps_filter_settings$shore_max_m, " m) ===")
message("Positions removed: ", sum(n_fish_01 - n_after_shore), " of ", sum(n_fish_01),
        " (", round(100 * sum(n_fish_01 - n_after_shore) / sum(n_fish_01), 2), "%)")

# 3b. Positions needing an impossible speed (10 body lengths per second) ----
tel_species   <- vapply(cow_tels, function(tel) unique(tel$species), character(1))
speed_cap_m_s <- speed_caps(cow_tels)

message("\n=== Speed caps (", vps_filter_settings$burst_speed_bl_s,
        " body lengths/s; m/s) ===")
print(tapply(speed_cap_m_s, tel_species, range))

cow_tels <- Map(remove_speed_outliers, cow_tels,
                      speed_cap_m_s[names(cow_tels)])
n_after_speed <- sapply(cow_tels, nrow)
message("Speed filter removed: ", sum(n_after_shore - n_after_speed), " positions")

#==============================================================================
# 4. COMBINE AND SAVE THE CLEANED POSITIONS (02_cow_sub.rds)
#==============================================================================

cow_telem_data <- combine_telemetry(cow_tels, tel_species)
rm(cow_tels); gc()

stopifnot(
  "Reference tag in output" = !reference_id %in% cow_telem_data$individual_ID,
  "Fish lost during filtering" =
    uniqueN(cow_telem_data$individual_ID) == nrow(expected),
  "Missing error class" = !anyNA(cow_telem_data$error_class)
)

message("\n=== Data after outlier removal ===")
message("Positions: ", nrow(cow_telem_data),
        " (shoreline removed ", sum(n_fish_01 - n_after_shore),
        ", speed removed ", sum(n_after_shore - n_after_speed), ")")

setDF(cow_telem_data)
saveRDS(cow_telem_data, paste0(filtered_data_path, "02_cow_sub.rds"))
setDT(cow_telem_data)

#==============================================================================
# 5. THINNING: most precise position in each 30-second block
#==============================================================================

cow_thin_data <- thin_most_precise(cow_telem_data)
rm(cow_telem_data); gc()

message("\n=== Temporal thinning (one position per ",
        vps_filter_settings$thinning_interval_s, " s) ===")
message("Before: ", sum(n_after_speed), "  After: ", nrow(cow_thin_data),
        "  Reduction: ",
        round(100 * (1 - nrow(cow_thin_data) / sum(n_after_speed)), 1), "%")

add_coordinate_columns(cow_thin_data)

#==============================================================================
# 6. SUMMARY TABLES FOR EACH FISH
#==============================================================================

coverage <- coverage_table(cow_thin_data)
message("\n=== Largest temporal gaps (hours) ===")
print(head(coverage[order(-largest_gap_hours),
                    .(individual_ID, species, treatment, largest_gap_start, largest_gap_hours)], 10))
fwrite(coverage, paste0(filtered_data_path, "03_cow_coverage_gaps.csv"),
       dateTimeAs = "write.csv")

filter_summary <- filter_summary_table(n_fish_01, n_after_shore, n_after_speed,
                                       cow_thin_data, tel_species,
                                       speed_cap_m_s, observed)
message("\n=== % positions removed: median by species x treatment ===")
print(filter_summary[, .(n_fish = .N, pct_shoreline = median(pct_shoreline),
                         pct_speed = median(pct_speed)), by = .(species, Treatment)])
fwrite(filter_summary, paste0(filtered_data_path, "02_cow_filter_summary.csv"))

#==============================================================================
# 7. SAVE THE THINNED POSITIONS (03_cow_sub.rds)
#==============================================================================

saveRDS(cow_thin_data, paste0(filtered_data_path, "03_cow_sub.rds"))

message("\n=== 03_cow_sub.rds saved ===")
message("Positions: ", nrow(cow_thin_data),
        "  Fish: ", uniqueN(cow_thin_data$individual_ID),
        "  Dates: ", min(cow_thin_data$date), " to ", max(cow_thin_data$date))

#==============================================================================
# 8. DAILY TRACK MAPS (optional)
#==============================================================================

if (make_daily_plots) {
  cow_polygon <- st_read(paste0(polygon_path, "cow_polygon.gpkg"), quiet = TRUE)
  plot_daily_trajectories(cow_thin_data, cow_polygon, plot_output_path)
}

#==============================================================================
# 9. SESSION INFO
#==============================================================================

dir.create(log_path, recursive = TRUE, showWarnings = FALSE)
writeLines(capture.output(sessionInfo()),
           paste0(log_path, "02_cow_sessionInfo.txt"))
message("\n=== Script 02 complete ===")
