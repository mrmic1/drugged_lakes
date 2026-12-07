#==============================================================================
# Lake Muddyfoot - Location error, outlier removal and temporal thinning
#==============================================================================
# Author: Marcus Michelangeli
#
# Steps:
#   1. Load 01_muddyfoot_sub.rds and check fish IDs, species and treatment
#   2. Build ctmm telemetry objects and fit the location-error model (UERE)
#      on the reference tag, by location-error class (audit A02-01)
#   3. Remove positions outside the shoreline that their error cannot explain
#      (audit A01-04), then positions implying physically impossible speeds
#      (> 10 body lengths per second; audit A02-03)
#   4. Save the outlier-filtered positions (02_muddyfoot_sub.rds)
#   5. Thin to one position per 30-s clock interval, keeping the most precise
#      position in each interval, to speed up ctmm (03_muddyfoot_sub.rds)
#   6. Write per-fish filter and coverage (gap) tables
#   7. Optional: daily trajectory plots
#
# Mortality is NOT handled here (see 06_muddyfoot_filter_tracks_post_mortality.R).
# Exploratory checks of reference-tag error and step length vs time lag (the
# former sections 1-2) are in muddyfoot_reference_tag_error_diagnostics.R.
#
# Coordinates in 02/03_sub:
#   longitude/latitude (02) and Long/Lat (03): WGS84 degrees.
#   x/y: metres in ctmm's two-point equidistant projection centred on the
#        geometric median of all fish (NOT UTM; transform before mixing with
#        UTM layers).
#   t: seconds since 1970-01-01 UTC.
#   VAR.xy: per-axis location-error variance (m^2) = (class UERE * HDOP)^2 / 2.
#   err95_m: radius (m) of the 95% location-error circle = sqrt(VAR.xy * chi2_2,0.95).
#   error_class: location-error class (receivers used x period).
#==============================================================================

library(data.table)
library(ctmm)
library(sf)
library(ggplot2)

Sys.setenv(TZ = "Europe/Stockholm")

#==============================================================================
# 0. PATHS AND CONSTANTS
#==============================================================================

filtered_data_path <- "./data/tracks_filtered/muddyfoot/"
telem_path         <- "./data/telem_obj/muddyfoot/"
biometrics_path    <- "./data/fish_biometrics/"
polygon_path       <- "./data/lake_params/polygons/"
plot_output_path   <- "./figures/muddyfoot/daily_trajectories/"
log_path           <- "./outputs/muddyfoot/logs/"

reference_id <- "FReference"

# Location-error classes: receivers used (3 vs 4+) x period length
error_period_days <- 7

# Shoreline filter: keep a position outside the polygon if
# dist_outside_m <= min(shore_z * error SD, shore_max_m)
shore_z     <- 1.96
shore_max_m <- 5

# Speed filter: remove only positions implying physically
# impossible movement. Each fish's cap = burst_speed_bl_s body lengths per
# second x its own total length. About 10 body lengths per second is the
# commonly cited upper limit of fish burst swimming, reached only for
# fractions of a second (Wardle 1975, Nature 255:725-727; Videler 1993, Fish
# Swimming). outlie() speeds are straight-line, error-corrected speeds over
# whole sampling intervals (~2 s), so a fish cannot exceed this cap over an
# interval. (Previously: species Ucrit values for Iberian fish, 0.82-0.98 m/s,
# which also removed real fast movement.)
burst_speed_bl_s <- 10

# Temporal thinning: keep the most precise position in each clock interval
thinning_interval_s <- 30

# Gap length counted in the coverage table (hours)
gap_threshold_h <- 1

make_daily_plots <- TRUE

#==============================================================================
# 1. LOAD DATA AND CHECK IDS
#==============================================================================

muddyfoot_sub <- readRDS(paste0(filtered_data_path, "01_muddyfoot_sub.rds"))
if (inherits(muddyfoot_sub, "sf")) muddyfoot_sub <- st_drop_geometry(muddyfoot_sub)
setDT(muddyfoot_sub)
setorder(muddyfoot_sub, individual_ID, timestamp_cest)

message("Imported ", nrow(muddyfoot_sub), " detections for ",
        uniqueN(muddyfoot_sub$individual_ID), " IDs (fish + reference)")

# Expected fish: Lake A biometrics minus documented exclusions ---------------
biometrics <- fread(paste0(biometrics_path, "biometric_data.csv"))[Lake == "Muddyfoot"]
biometrics[, individual_ID := paste0("F", sub(".*-", "", `Tag Number`))]
exclusions <- fread(paste0(biometrics_path, "muddyfoot_exclusions.csv"))[lake == "Muddyfoot"]
expected <- biometrics[!individual_ID %in% exclusions$individual_ID,
                       .(individual_ID, Species, Treatment)]

observed <- unique(muddyfoot_sub[individual_ID != reference_id,
                                 .(individual_ID, Species, Treatment)])
id_check <- merge(observed, expected, by = "individual_ID", all = TRUE,
                  suffixes = c("_data", "_biometrics"))

stopifnot(
  "Reference tag missing from 01_sub" = reference_id %in% muddyfoot_sub$individual_ID,
  "A fish has more than one species or treatment" = !anyDuplicated(observed$individual_ID),
  "Fish IDs differ from biometrics minus exclusions" =
    !anyNA(id_check$Species_data) && !anyNA(id_check$Species_biometrics),
  "Species differs from biometrics" =
    all(id_check$Species_data == id_check$Species_biometrics),
  "Treatment differs from biometrics" =
    all(id_check$Treatment_data == id_check$Treatment_biometrics),
  "Missing nRxUsed (needed for error classes)" = !anyNA(muddyfoot_sub$nRxUsed),
  "Missing dist_outside_m (needed for shoreline filter)" =
    !anyNA(muddyfoot_sub[individual_ID != reference_id, dist_outside_m])
)

message("\n=== Fish by species x treatment (checked against biometrics) ===")
print(dcast(observed[, .N, by = .(Species, Treatment)], Species ~ Treatment, value.var = "N"))

#==============================================================================
# 2. TELEMETRY OBJECTS AND LOCATION-ERROR MODEL
#==============================================================================

# Location-error classes  --------------------------------------
# The reference tag shows that VPS error, after scaling by HPE, is not
# constant: it is larger for 3-receiver than for 4-5-receiver solutions, and
# it increases over the experiment. Each position is given an error class:
#   receivers used (3 vs 4+) x period (error_period_days long, counted from
#   the analysis start = first fish position in 01_sub).
# ctmm fits one UERE per class on the reference tag and applies it to fish
# positions in the same class. 5-receiver fixes are pooled with 4-receiver
# fixes because they are rare (about 4% of reference fixes).
analysis_start <- min(muddyfoot_sub[individual_ID != reference_id, timestamp_cest])
muddyfoot_sub[, error_class := paste0(
  ifelse(nRxUsed >= 4, "rx4+", "rx3"), "_p",
  floor(as.numeric(difftime(timestamp_cest, analysis_start, units = "days")) /
          error_period_days) + 1
)]
stopifnot(all(muddyfoot_sub$timestamp_cest >= analysis_start))

message("\n=== Location-error classes (", error_period_days, "-day periods from ",
        format(analysis_start, "%Y-%m-%d %H:%M %Z"), ") ===")
print(table(muddyfoot_sub$error_class,
            ifelse(muddyfoot_sub$individual_ID == reference_id, "reference", "fish")))

#rx3 - calculated from 3 recievers
#p1 - weekly period (e.g. 24Sep - 1 Oct); p6 (29Oct - 30Oct), thus why values are much smaller
#Most fish positions only come from 3 recievers
#Fish position counts fall over time


# Movebank-format data frame ---------------------------------------------
# HPE enters as GPS.HDOP, so the UERE converts it to metres.
# GPS.fix.type is the column ctmm reads as the location class.
muddyfoot_movebank <- with(
  muddyfoot_sub,
  data.frame(
    "timestamp" = timestamp_cest,
    "location.long" = Long,
    "location.lat" = Lat,
    "GPS.HDOP" = HPE,
    "individual-local-identifier" = individual_ID,
    "species" = Species,
    "weight" = Weight,
    "total_length" = Total_length,
    "std_length" = Std_length,
    "treatment" = Treatment,
    "date" = date_cest,
    "exp_stage" = Stage,
    "time_of_day" = time_of_day,
    "found_alive" = found_alive,
    "known_predated" = known_predated,
    "dist_outside_m" = dist_outside_m,  # distance outside lake polygon (m), from script 01
    "nRxUsed" = nRxUsed,                 # receivers used in the position solution
    "GPS.fix.type" = error_class
  )
)

muddyfoot_tels <- as.telemetry(
  muddyfoot_movebank,
  timezone = "Europe/Stockholm",
  timeformat = "%Y-%m-%d %H:%M:%S",
  projection = NULL,
  datum = "WGS84",
  keep = c("species", "weight", "total_length", "std_length", "treatment",
           "date", "exp_stage", "time_of_day", "found_alive", "known_predated",
           "dist_outside_m", "nRxUsed")
)

# Centre the projection on the geometric median ----------------------------
projection(muddyfoot_tels) <- ctmm::median(muddyfoot_tels)

# Fit UERE on the reference tag ---------------------------------------------
# Class-specific UERE: one estimate per error class
muddyfoot_UERE <- uere.fit(muddyfoot_tels[[reference_id]])
print(summary(muddyfoot_UERE))
#show how uere changes

# Pooled UERE (single class), fitted to the same reference positions. Printed
# for comparison and saved for scripts that do not yet read error classes.
ref_pooled_mb <- muddyfoot_movebank[
  muddyfoot_movebank$individual.local.identifier == reference_id,
  c("timestamp", "location.long", "location.lat", "GPS.HDOP",
    "individual.local.identifier")]
ref_pooled_tel <- as.telemetry(ref_pooled_mb, timezone = "Europe/Stockholm",
                               projection = projection(muddyfoot_tels[[reference_id]]))
muddyfoot_UERE_pooled <- uere.fit(ref_pooled_tel)

message("\n=== Error model comparison (reference tag) ===")
print(summary(list(classes = muddyfoot_UERE, pooled = muddyfoot_UERE_pooled)))

# Every class that occurs in the fish data must have a reference estimate
fish_classes <- unique(muddyfoot_sub[individual_ID != reference_id, error_class])
missing_classes <- setdiff(fish_classes, rownames(muddyfoot_UERE$UERE))
if (length(missing_classes) > 0) {
  stop("No reference-tag UERE for error class(es): ",
       paste(missing_classes, collapse = ", "))
}

# Apply the error model, then drop the reference tag -----------------------
uere(muddyfoot_tels) <- muddyfoot_UERE
muddyfoot_tels <- muddyfoot_tels[names(muddyfoot_tels) != reference_id]

# Check: each position's error variance uses the UERE of its own class.
# (ctmm does not stop if class names do not match; it silently assigns a
# wrong error, so this check matters.)
uere_by_class <- muddyfoot_UERE$UERE[, "horizontal"]
stopifnot("Error variance does not match the class UERE" =
  all(vapply(muddyfoot_tels, function(tel) {
    expected_var <- (uere_by_class[as.character(tel$class)] * tel$HDOP)^2 / 2
    isTRUE(all.equal(unname(tel$VAR.xy), unname(expected_var)))
  }, logical(1))))

# Save UERE models ------------------------------------------------------------
# muddyfoot_UERE_classes.rds: use only with telemetry that carries the same
#   classes (03_sub column `error_class`, passed to as.telemetry() as
#   "GPS.fix.type"). Assigning it to telemetry without a class column does
#   NOT fail: ctmm silently gives a wrong error.
saveRDS(muddyfoot_UERE, paste0(telem_path, "muddyfoot_UERE_classes.rds"))
saveRDS(muddyfoot_UERE_pooled, paste0(telem_path, "muddyfoot_UERE.rds"))

uere_ci <- summary(muddyfoot_UERE)
uere_class_table <- data.frame(
  error_class = rownames(muddyfoot_UERE$UERE),
  uere_low  = uere_ci[, "low",  "horizontal"],
  uere_est  = uere_ci[, "est",  "horizontal"],
  uere_high = uere_ci[, "high", "horizontal"],
  ref_dof   = muddyfoot_UERE$DOF[, "horizontal"],
  n_fish_positions = as.integer(table(factor(
    muddyfoot_sub[individual_ID != reference_id, error_class],
    levels = rownames(muddyfoot_UERE$UERE))))
)
print(uere_class_table)
fwrite(uere_class_table, paste0(telem_path, "muddyfoot_UERE_classes.csv"))

n_fish_01 <- sapply(muddyfoot_tels, nrow)
rm(muddyfoot_movebank, ref_pooled_mb, ref_pooled_tel)
gc()

#==============================================================================
# 3. OUTLIER REMOVAL
#==============================================================================

# 3a. Error-scaled shoreline filter  --------------------------
# Script 01 records each position's distance outside the lake polygon
# (dist_outside_m; 0 = inside) but removes nothing. A position outside the
# shoreline is kept if that distance is consistent with its own location
# error: dist_outside_m <= min(shore_z * sqrt(VAR.xy), shore_max_m).
# shore_z = 1.96 keeps positions within the 95% error range of the shoreline;
# shore_max_m stops positions with a very large HPE surviving far outside.
# The reference tag is not filtered (the UERE fit above uses all of it).
shoreline_filter <- function(tel, z = shore_z, max_m = shore_max_m) {
  tolerance_m <- pmin(z * sqrt(tel$VAR.xy), max_m)
  tel[tel$dist_outside_m <= tolerance_m, ]
}

muddyfoot_tels <- lapply(muddyfoot_tels, shoreline_filter)
n_after_shore  <- sapply(muddyfoot_tels, nrow)

message("\n=== Shoreline filter (z = ", shore_z, ", max ", shore_max_m, " m) ===")
message("Positions removed: ", sum(n_fish_01 - n_after_shore), " of ", sum(n_fish_01),
        " (", round(100 * sum(n_fish_01 - n_after_shore) / sum(n_fish_01), 2), "%)")

# 3b. Speed filter ------------------------------------------------------------
# outlie() estimates each position's speed allowing for location error
# (ctmm default: each fast interval is assigned to one end only).
# Positions faster than the fish's own cap (burst_speed_bl_s x total length)
# are removed in one pass.
tel_species <- vapply(muddyfoot_tels, function(tel) unique(tel$species), character(1))
speed_cap_m_s <- vapply(muddyfoot_tels, function(tel) {
  tl_cm <- unique(tel$total_length)
  stopifnot("Each fish needs one total length" = length(tl_cm) == 1, !is.na(tl_cm))
  burst_speed_bl_s * tl_cm / 100
}, numeric(1))

message("\n=== Speed caps (", burst_speed_bl_s, " body lengths/s; m/s) ===")
print(tapply(speed_cap_m_s, tel_species, range))

remove_speed_outliers <- function(tel, max_speed) {
  out <- outlie(tel, plot = FALSE)
  tel[out$speed <= max_speed, ]
}

muddyfoot_tels <- Map(remove_speed_outliers, muddyfoot_tels, speed_cap_m_s[names(muddyfoot_tels)])
n_after_speed <- sapply(muddyfoot_tels, nrow)
message("Speed filter removed: ", sum(n_after_shore - n_after_speed), " positions")

#==============================================================================
# 4. COMBINE AND SAVE OUTLIER-FILTERED DATA (02_sub)
#==============================================================================

species_label <- c("Northern Pike" = "Pike", "Perch" = "Perch", "Roach" = "Roach")
species_order <- c("Northern Pike", "Perch", "Roach")
ordered_ids <- unlist(lapply(species_order, function(sp) {
  sort(names(tel_species)[tel_species == sp])
}))

muddyfoot_telem_data <- rbindlist(lapply(ordered_ids, function(id) {
  d <- as.data.frame(muddyfoot_tels[[id]])
  d$individual_ID <- id
  d$Species <- species_label[[tel_species[[id]]]]
  d
}))
rm(muddyfoot_tels)
gc()

# ctmm stores the location class as `class`; give it a descriptive name
setnames(muddyfoot_telem_data, "class", "error_class")
muddyfoot_telem_data[, error_class := as.character(error_class)]
muddyfoot_telem_data[, err95_m := sqrt(VAR.xy * qchisq(0.95, df = 2))]

stopifnot(
  "Reference tag in output" = !reference_id %in% muddyfoot_telem_data$individual_ID,
  "Fish lost during filtering" =
    uniqueN(muddyfoot_telem_data$individual_ID) == nrow(expected),
  "Missing error class" = !anyNA(muddyfoot_telem_data$error_class)
)

message("\n=== Data after outlier removal ===")
message("Positions: ", nrow(muddyfoot_telem_data),
        " (shoreline removed ", sum(n_fish_01 - n_after_shore),
        ", speed removed ", sum(n_after_shore - n_after_speed), ")")

setDF(muddyfoot_telem_data)
saveRDS(muddyfoot_telem_data, paste0(filtered_data_path, "02_muddyfoot_sub.rds"))
setDT(muddyfoot_telem_data)

#==============================================================================
# 5. TEMPORAL THINNING (03_sub)
#==============================================================================
# Thinning is done to reduce ctmm computation time (2-s data are very slow to
# fit). Within each 30-s clock interval, keep the MOST PRECISE position: the
# one with the smallest 95% error radius (err95_m = class UERE x HPE, so it
# accounts for both HPE and the location-error class).
# Ties are broken by keeping the earliest position.
# This is one position per interval, NOT a 30-s minimum spacing: consecutive
# retained positions can be < 30 s apart.

muddyfoot_telem_data[, thin_bin := floor(as.numeric(timestamp) / thinning_interval_s)]
setorder(muddyfoot_telem_data, individual_ID, thin_bin, err95_m, timestamp)
muddyfoot_thin_data <- muddyfoot_telem_data[
  !duplicated(muddyfoot_telem_data, by = c("individual_ID", "thin_bin"))]
muddyfoot_thin_data[, thin_bin := NULL]
setorder(muddyfoot_thin_data, individual_ID, timestamp)
rm(muddyfoot_telem_data)
gc()

message("\n=== Temporal thinning (one position per ", thinning_interval_s, " s) ===")
message("Before: ", sum(n_after_speed), "  After: ", nrow(muddyfoot_thin_data),
        "  Reduction: ",
        round(100 * (1 - nrow(muddyfoot_thin_data) / sum(n_after_speed)), 1), "%")

# Coordinates: WGS84 degrees as Long/Lat plus an sf point column (kept for
# scripts that read coordinates from `geometry`)
setnames(muddyfoot_thin_data, c("longitude", "latitude"), c("Long", "Lat"))
set(muddyfoot_thin_data, j = "geometry",
    value = st_geometry(st_as_sf(muddyfoot_thin_data[, .(Long, Lat)],
                                 coords = c("Long", "Lat"), crs = 4326)))
muddyfoot_thin_data[, Species := NULL]
setcolorder(muddyfoot_thin_data, c(setdiff(names(muddyfoot_thin_data),
                                           c("geometry", "Long", "Lat")),
                                   "geometry", "Long", "Lat"))

#==============================================================================
# 6. PER-FISH FILTER AND COVERAGE TABLES
#==============================================================================

muddyfoot_thin_data[, dt_s := as.numeric(timestamp - shift(timestamp), units = "secs"),
                    by = individual_ID]

coverage <- muddyfoot_thin_data[, {
  gap <- !is.na(dt_s) & dt_s > gap_threshold_h * 3600
  i_max <- which.max(dt_s)
  .(species = species[1], treatment = treatment[1],
    first_position = timestamp[1], last_position = timestamp[.N],
    tracked_days = round(as.numeric(timestamp[.N] - timestamp[1], units = "days"), 2),
    n_thinned = .N,
    positions_per_hour = round(.N / as.numeric(timestamp[.N] - timestamp[1], units = "hours"), 1),
    median_interval_s = round(median(dt_s, na.rm = TRUE), 1),
    n_gaps_over_threshold = sum(gap),
    total_gap_hours = round(sum(dt_s[gap]) / 3600, 1),
    largest_gap_start = timestamp[i_max - 1],
    largest_gap_end = timestamp[i_max],
    largest_gap_hours = round(dt_s[i_max] / 3600, 2))
}, by = individual_ID]
muddyfoot_thin_data[, dt_s := NULL]

message("\n=== Largest temporal gaps (hours) ===")
print(head(coverage[order(-largest_gap_hours),
                    .(individual_ID, species, treatment, largest_gap_start, largest_gap_hours)], 10))
fwrite(coverage, paste0(filtered_data_path, "03_muddyfoot_coverage_gaps.csv"),
       dateTimeAs = "write.csv")

n_thinned <- muddyfoot_thin_data[, .N, by = individual_ID]
filter_summary <- data.table(
  individual_ID = names(n_fish_01),
  species = tel_species[names(n_fish_01)],
  speed_cap_m_s = round(speed_cap_m_s[names(n_fish_01)], 3),
  n_01 = n_fish_01,
  removed_shoreline = n_fish_01 - n_after_shore[names(n_fish_01)],
  removed_speed = n_after_shore[names(n_fish_01)] - n_after_speed[names(n_fish_01)],
  n_02 = n_after_speed[names(n_fish_01)]
)
filter_summary <- merge(filter_summary, n_thinned[, .(individual_ID, n_03 = N)],
                        by = "individual_ID")
filter_summary <- merge(filter_summary, unique(observed[, .(individual_ID, Treatment)]),
                        by = "individual_ID")
filter_summary[, `:=`(pct_shoreline = round(100 * removed_shoreline / n_01, 2),
                      pct_speed = round(100 * removed_speed / n_01, 2))]
message("\n=== % positions removed: median by species x treatment ===")
print(filter_summary[, .(n_fish = .N, pct_shoreline = median(pct_shoreline),
                         pct_speed = median(pct_speed)), by = .(species, Treatment)])
fwrite(filter_summary, paste0(filtered_data_path, "02_muddyfoot_filter_summary.csv"))

#==============================================================================
# 7. SAVE THINNED DATA (03_sub)
#==============================================================================

saveRDS(muddyfoot_thin_data, paste0(filtered_data_path, "03_muddyfoot_sub.rds"))

message("\n=== 03_muddyfoot_sub.rds saved ===")
message("Positions: ", nrow(muddyfoot_thin_data),
        "  Fish: ", uniqueN(muddyfoot_thin_data$individual_ID),
        "  Dates: ", min(muddyfoot_thin_data$date), " to ", max(muddyfoot_thin_data$date))

#==============================================================================
# 8. DAILY TRAJECTORY PLOTS (optional)
#==============================================================================

if (make_daily_plots) {
  muddyfoot_polygon <- st_read(paste0(polygon_path, "muddyfoot_polygon.gpkg"), quiet = TRUE)
  dir.create(plot_output_path, recursive = TRUE, showWarnings = FALSE)

  for (id in unique(muddyfoot_thin_data$individual_ID)) {
    dat <- muddyfoot_thin_data[individual_ID == id, .(Long, Lat, date)]
    p <- ggplot() +
      geom_sf(data = muddyfoot_polygon, fill = "lightblue", color = "black", alpha = 0.3) +
      geom_path(data = dat, aes(x = Long, y = Lat, group = date), linewidth = 0.3) +
      geom_point(data = dat, aes(x = Long, y = Lat), size = 0.4) +
      facet_wrap(~ date) +
      coord_sf() +
      theme_minimal() +
      labs(title = paste("Daily Movement Trajectories -", id),
           x = "Longitude", y = "Latitude")
    ggsave(paste0(plot_output_path, id, "_daily_trajectory_plot.png"),
           plot = p, width = 10, height = 8, dpi = 300)
  }
  message("Daily trajectory plots saved to ", plot_output_path)
}

#==============================================================================
# 9. SESSION INFO
#==============================================================================

dir.create(log_path, recursive = TRUE, showWarnings = FALSE)
writeLines(capture.output(sessionInfo()),
           paste0(log_path, "02_muddyfoot_sessionInfo.txt"))
message("\n=== Script 02 complete ===")
