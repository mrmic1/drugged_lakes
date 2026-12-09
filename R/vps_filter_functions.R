#==============================================================================
# Shared functions for cleaning fish positions (used by each lake's script 02)
#==============================================================================
# Every lake is cleaned in exactly the same way. The settings and the cleaning
# steps are therefore kept here, in one place, and each lake's script 02 only
# supplies its own file locations. If anything here is changed, rerun script
# 02 for every lake.
#
# Needs the packages data.table, ctmm, sf and ggplot2.
#==============================================================================

#------------------------------------------------------------------------------
# Settings (the same for every lake)
#------------------------------------------------------------------------------
vps_filter_settings <- list(
  # Positions are grouped by how many receivers were used to calculate them
  # (3, or 4 or more) and by week of the experiment, because positioning
  # error differs between these groups. Length of each period in days:
  error_period_days = 7,

  # A position just outside the shoreline is kept if the distance can be
  # explained by its own positioning error: it must be no further out than
  # 1.96 x its error (95% range), and never more than 5 m.
  shore_z     = 1.96,
  shore_max_m = 5,

  # Positions that would need an impossible swimming speed are removed. The
  # limit for each fish is 10 body lengths per second, roughly the fastest
  # burst a fish can swim, and only for a fraction of a second (Wardle 1975,
  # Nature 255:725-727; Videler 1993, Fish Swimming).
  burst_speed_bl_s = 10,

  # To speed up the movement models, keep one position per 30 seconds
  thinning_interval_s = 30,

  # Gaps in tracking longer than this (hours) are counted in the summary table
  gap_threshold_h = 1
)

#------------------------------------------------------------------------------
# 1. Check fish IDs against the tagging records
#------------------------------------------------------------------------------
# Every fish in the data must be a tagged fish from this lake (minus any fish
# removed in script 01), with the correct species and treatment. Also checks
# that the columns needed later are present. Returns the fish found in the
# data (`observed`) and the fish expected (`expected`).
check_fish_ids <- function(sub, biometrics, exclusions, reference_id) {
  expected <- biometrics[!individual_ID %in% exclusions$individual_ID,
                         .(individual_ID, Species, Treatment)]
  observed <- unique(sub[individual_ID != reference_id,
                         .(individual_ID, Species, Treatment)])
  id_check <- merge(observed, expected, by = "individual_ID", all = TRUE,
                    suffixes = c("_data", "_biometrics"))

  stopifnot(
    "Reference tag missing from 01_sub" = reference_id %in% sub$individual_ID,
    "A fish has more than one species or treatment" = !anyDuplicated(observed$individual_ID),
    "Fish IDs differ from biometrics minus exclusions" =
      !anyNA(id_check$Species_data) && !anyNA(id_check$Species_biometrics),
    "Species differs from biometrics" =
      all(id_check$Species_data == id_check$Species_biometrics),
    "Treatment differs from biometrics" =
      all(id_check$Treatment_data == id_check$Treatment_biometrics),
    "Missing nRxUsed (needed for error classes)" = !anyNA(sub$nRxUsed),
    "Missing dist_outside_m (needed for shoreline filter)" =
      !anyNA(sub[individual_ID != reference_id, dist_outside_m])
  )
  list(observed = observed, expected = expected)
}

#------------------------------------------------------------------------------
# 2. Positioning-error groups
#------------------------------------------------------------------------------
# Adds the column `error_class` to the data, e.g. "rx3_p1" = calculated from
# 3 receivers, in week 1. Weeks are counted from the start of the analysis,
# which script 01 set to the first pike detection (pike release). That pike
# may later have been removed from the data (e.g. a tag that stopped moving),
# so the check is that the start falls on the pike release date and is no
# later than the first position of the pike that remain. Returns the start.
assign_error_class <- function(sub, reference_id, pike_release_date,
                               period_days = vps_filter_settings$error_period_days) {
  analysis_start <- min(sub[individual_ID != reference_id, timestamp_cest])
  stopifnot(
    "Analysis start is not on the pike release date (see script 01)" =
      as.Date(format(analysis_start, tz = "Europe/Stockholm")) == pike_release_date,
    "Analysis start is later than the first pike position (see script 01)" =
      analysis_start <= min(sub[Species == "Northern Pike", timestamp_cest])
  )
  sub[, error_class := paste0(
    ifelse(nRxUsed >= 4, "rx4+", "rx3"), "_p",
    floor(as.numeric(difftime(timestamp_cest, analysis_start, units = "days")) /
            period_days) + 1
  )]
  stopifnot(all(sub$timestamp_cest >= analysis_start))
  analysis_start
}

#------------------------------------------------------------------------------
# 3. Convert to the format used by the ctmm package
#------------------------------------------------------------------------------
# HPE (the positioning system's own precision estimate) goes in as GPS.HDOP,
# and the error group goes in as GPS.fix.type, which is how ctmm reads them.
make_movebank <- function(sub) {
  with(
    sub,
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
      "dist_outside_m" = dist_outside_m,  # distance outside the shoreline (m)
      "nRxUsed" = nRxUsed,                 # receivers used for the position
      "GPS.fix.type" = error_class
    )
  )
}

# Extra columns to keep on the ctmm tracking objects
telemetry_keep_columns <- c("species", "weight", "total_length", "std_length",
                            "treatment", "date", "exp_stage", "time_of_day",
                            "found_alive", "known_predated",
                            "dist_outside_m", "nRxUsed")

make_telemetry <- function(movebank) {
  as.telemetry(
    movebank,
    timezone = "Europe/Stockholm",
    timeformat = "%Y-%m-%d %H:%M:%S",
    projection = NULL,
    datum = "WGS84",
    keep = telemetry_keep_columns
  )
}

#------------------------------------------------------------------------------
# 4. Positioning-error model (UERE)
#------------------------------------------------------------------------------
# The UERE converts HPE into an error in metres. It is estimated from the
# reference tag, a tag fixed at one spot in the lake: any apparent movement
# of that tag is positioning error.

# A single UERE for all positions (no error groups), for comparison and for
# later scripts that do not use the error groups.
fit_pooled_uere <- function(ref_movebank, projection_ref) {
  ref_pooled_tel <- as.telemetry(
    ref_movebank[, c("timestamp", "location.long", "location.lat", "GPS.HDOP",
                     "individual.local.identifier")],
    timezone = "Europe/Stockholm", projection = projection_ref)
  uere.fit(ref_pooled_tel)
}

# Stop if a fish error group has no estimate from the reference tag
check_uere_classes <- function(uere_fit, fish_classes) {
  missing_classes <- setdiff(fish_classes, rownames(uere_fit$UERE))
  if (length(missing_classes) > 0) {
    stop("No reference-tag UERE for error class(es): ",
         paste(missing_classes, collapse = ", "))
  }
  invisible(TRUE)
}

# Check that every position received the error of its own group. ctmm does
# not warn if the group names do not match, so this is checked here.
check_class_variance <- function(tels, uere_fit) {
  uere_by_class <- uere_fit$UERE[, "horizontal"]
  stopifnot("Error variance does not match the class UERE" =
    all(vapply(tels, function(tel) {
      expected_var <- (uere_by_class[as.character(tel$class)] * tel$HDOP)^2 / 2
      isTRUE(all.equal(unname(tel$VAR.xy), unname(expected_var)))
    }, logical(1))))
  invisible(TRUE)
}

# Table with one row per error group: the UERE and its 95% confidence
# interval, and the number of fish positions in the group.
uere_class_table <- function(uere_fit, fish_class_counts) {
  uere_ci <- summary(uere_fit)
  classes <- rownames(uere_fit$UERE)
  n_fish <- as.integer(fish_class_counts[classes])
  n_fish[is.na(n_fish)] <- 0L  # group with reference-tag positions only
  data.frame(
    error_class = classes,
    uere_low  = uere_ci[, "low",  "horizontal"],
    uere_est  = uere_ci[, "est",  "horizontal"],
    uere_high = uere_ci[, "high", "horizontal"],
    ref_dof   = uere_fit$DOF[, "horizontal"],
    n_fish_positions = n_fish
  )
}

#------------------------------------------------------------------------------
# 5. Remove implausible positions
#------------------------------------------------------------------------------
# Shoreline: keep a position outside the lake outline only if it is no
# further out than its own positioning error allows (see settings above).
shoreline_filter <- function(tel, z = vps_filter_settings$shore_z,
                             max_m = vps_filter_settings$shore_max_m) {
  tolerance_m <- pmin(z * sqrt(tel$VAR.xy), max_m)
  tel[tel$dist_outside_m <= tolerance_m, ]
}

# Speed limit for each fish (m/s) = 10 body lengths per second x its length
speed_caps <- function(tels, burst_speed_bl_s = vps_filter_settings$burst_speed_bl_s) {
  vapply(tels, function(tel) {
    tl_cm <- unique(tel$total_length)
    stopifnot("Each fish needs one total length" = length(tl_cm) == 1, !is.na(tl_cm))
    burst_speed_bl_s * tl_cm / 100
  }, numeric(1))
}

# ctmm's outlie() estimates the speed needed to reach each position, allowing
# for positioning error. Positions above the fish's speed limit are removed.
remove_speed_outliers <- function(tel, max_speed) {
  out <- outlie(tel, plot = FALSE)
  tel[out$speed <= max_speed, ]
}

#------------------------------------------------------------------------------
# 6. Combine all fish into one table
#------------------------------------------------------------------------------
# Fish are ordered pike, perch, roach. Adds the fish ID, a short species
# name, the error group, and err95_m: the radius (m) of the circle that
# contains the true position with 95% probability.
combine_telemetry <- function(tels, tel_species) {
  species_label <- c("Northern Pike" = "Pike", "Perch" = "Perch", "Roach" = "Roach")
  species_order <- c("Northern Pike", "Perch", "Roach")
  ordered_ids <- unlist(lapply(species_order, function(sp) {
    sort(names(tel_species)[tel_species == sp])
  }))

  combined <- rbindlist(lapply(ordered_ids, function(id) {
    d <- as.data.frame(tels[[id]])
    d$individual_ID <- id
    d$Species <- species_label[[tel_species[[id]]]]
    d
  }))
  setnames(combined, "class", "error_class")
  combined[, error_class := as.character(error_class)]
  combined[, err95_m := sqrt(VAR.xy * qchisq(0.95, df = 2))]
  combined
}

#------------------------------------------------------------------------------
# 7. Thinning
#------------------------------------------------------------------------------
# Positions are recorded about every 2 seconds, which makes the movement
# models very slow. Time is split into 30-second blocks and, within each
# block, the most precise position (smallest err95_m) is kept; if two are
# equally precise, the earlier one is kept. Two kept positions can therefore
# be less than 30 seconds apart.
thin_most_precise <- function(telem_data,
                              interval_s = vps_filter_settings$thinning_interval_s) {
  telem_data[, thin_bin := floor(as.numeric(timestamp) / interval_s)]
  setorder(telem_data, individual_ID, thin_bin, err95_m, timestamp)
  thin <- telem_data[!duplicated(telem_data, by = c("individual_ID", "thin_bin"))]
  thin[, thin_bin := NULL]
  setorder(thin, individual_ID, timestamp)
  thin
}

# Add longitude/latitude columns (Long, Lat) and a map-ready point column
# (geometry), and drop the short species name.
add_coordinate_columns <- function(thin) {
  setnames(thin, c("longitude", "latitude"), c("Long", "Lat"))
  set(thin, j = "geometry",
      value = st_geometry(st_as_sf(thin[, .(Long, Lat)],
                                   coords = c("Long", "Lat"), crs = 4326)))
  thin[, Species := NULL]
  setcolorder(thin, c(setdiff(names(thin), c("geometry", "Long", "Lat")),
                      "geometry", "Long", "Lat"))
  invisible(thin)
}

#------------------------------------------------------------------------------
# 8. Summary tables for each fish
#------------------------------------------------------------------------------
# Tracking coverage: first and last position, positions per hour, and gaps
# in tracking.
coverage_table <- function(thin, gap_threshold_h = vps_filter_settings$gap_threshold_h) {
  thin[, dt_s := as.numeric(timestamp - shift(timestamp), units = "secs"),
       by = individual_ID]
  coverage <- thin[, {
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
  thin[, dt_s := NULL]
  coverage
}

# How many positions each cleaning step removed, per fish
filter_summary_table <- function(n_01, n_after_shore, n_after_speed, thin,
                                 tel_species, caps, observed) {
  ids <- names(n_01)
  fs <- data.table(
    individual_ID = ids,
    species = tel_species[ids],
    speed_cap_m_s = round(caps[ids], 3),
    n_01 = n_01,
    removed_shoreline = n_01 - n_after_shore[ids],
    removed_speed = n_after_shore[ids] - n_after_speed[ids],
    n_02 = n_after_speed[ids]
  )
  fs <- merge(fs, thin[, .N, by = individual_ID][, .(individual_ID, n_03 = N)],
              by = "individual_ID")
  fs <- merge(fs, unique(observed[, .(individual_ID, Treatment)]), by = "individual_ID")
  fs[, `:=`(pct_shoreline = round(100 * removed_shoreline / n_01, 2),
            pct_speed = round(100 * removed_speed / n_01, 2))]
  fs
}

#------------------------------------------------------------------------------
# 9. Daily track maps for each fish (optional, for visual checks)
#------------------------------------------------------------------------------
plot_daily_trajectories <- function(thin, lake_polygon, out_path) {
  dir.create(out_path, recursive = TRUE, showWarnings = FALSE)
  for (id in unique(thin$individual_ID)) {
    dat <- thin[individual_ID == id, .(Long, Lat, date)]
    p <- ggplot() +
      geom_sf(data = lake_polygon, fill = "lightblue", color = "black", alpha = 0.3) +
      geom_path(data = dat, aes(x = Long, y = Lat, group = date), linewidth = 0.3) +
      geom_point(data = dat, aes(x = Long, y = Lat), size = 0.4) +
      facet_wrap(~ date) +
      coord_sf() +
      theme_minimal() +
      labs(title = paste("Daily Movement Trajectories -", id),
           x = "Longitude", y = "Latitude")
    ggsave(paste0(out_path, id, "_daily_trajectory_plot.png"),
           plot = p, width = 10, height = 8, dpi = 300)
  }
  message("Daily trajectory plots saved to ", out_path)
}
