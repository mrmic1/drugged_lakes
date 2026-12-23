#==============================================================================
# Shared settings and functions for prey-pike distances, encounters,
# telemetry-inferred predation and mortality (used by each lake's script 04)
#==============================================================================
# Every lake is analysed in exactly the same way. The settings and the steps
# are therefore kept here, in one place, and each lake's scripts 04a and 04b
# only supply their own file locations and fish. If a setting here is
# changed, rerun 04b for every lake (and 04a too if grid_interval_s changes).
#
# Needs the packages data.table, ctmm, sf and suncalc.
#==============================================================================

#------------------------------------------------------------------------------
# Settings (the same for every lake)
#------------------------------------------------------------------------------

## Distances ----
# Time between distance estimates (seconds). 30 s matches the thinning of
# the tracks in script 02.
grid_interval_s <- 30

# Gaps in the tracks. Inside a long gap in either fish's track, the fish's
# position comes from its movement model rather than from data, so the
# distance there is mostly a guess. Only times where the gap around them is
# at most this long in both tracks are kept (the same limit script 02 uses
# for gaps). The pair files keep every time, so this limit can be changed
# without recomputing distances.
max_track_gap_h <- 1

## Encounters ----
# A prey fish is "close" to a pike when their estimated distance is at most
# encounter_distance_m, and "confidently close" when the upper end of the 95%
# confidence interval is also within it. 2 m is about 3 body lengths of these
# pike (50-67 cm), the range over which pike stalk prey and prey react. It is
# also about the smallest distance the tracking can resolve: closer distances,
# such as strike range (under 0.5 m), are reported as a sensitivity check
# only.
encounter_distance_m    <- 2
sensitivity_distances_m <- c(1, 0.5)

# Close time points are merged into one encounter event unless separated by
# more than this many minutes without being close (a fish moving around the
# 2 m line would otherwise count as many short events).
event_break_min <- 5

## Time of day ----
# Location used for sunrise, sunset, dawn and dusk (degrees)
lakes_lat <- 63.77
lakes_lon <- 20.05

## Predation and mortality ----
# Signatures of telemetry-inferred predation and mortality.
#
# (a) Ingestion: the prey tag stays close to one pike for hours on several
#     days (the tag is inside the pike). An hour is "co-located" when the
#     prey was within encounter_distance_m of that pike for at least
#     colocated_share of the hour's tracked time (and at least
#     min_tracked_min of the hour was tracked). A pair is a candidate when it
#     has at least min_colocated_hours such hours on at least
#     min_colocated_days days, with no more than block_gap_h between them.
colocated_share     <- 0.5
min_tracked_min     <- 30
min_colocated_hours <- 6
min_colocated_days  <- 2
block_gap_h         <- 48
#
#     Co-movement (supporting evidence): in co-located hours where the pike's
#     hourly position moved more than comove_pike_move_m, the prey tag moved
#     the same way to within comove_max_diff_m. At least min_comove_hours such
#     hours make the evidence "strong".
comove_pike_move_m <- 10
comove_max_diff_m  <- 3
min_comove_hours   <- 2
#
#     The predator is the pike with the most co-located hours. The case is
#     flagged as ambiguous if the next pike has more than runner_up_ratio of
#     that number.
runner_up_ratio <- 1 / 3
#
# (b) Death or tag loss: the prey tag stops moving for good.
#
#     "Stationary" is judged by day and calibrated on the reference tag, a
#     tag fixed in the lake. For each day, the spread of positions is the
#     distance from the day's median position that contains 95% of the
#     positions. Days with fewer than min_fixes_per_day positions are not
#     assessed. A day is stationary when its spread is below the
#     stationary_quantile of the reference tag's daily spreads (reference
#     thinned at random to min_fixes_per_day positions a day, so it is no more
#     precise than the poorest fish day assessed). A tag is stationary to the
#     end when the last min_stationary_days or more assessed days are all
#     stationary. Fish recovered alive rested for up to five days, so still
#     hours are not enough; a live resting fish still drifts by more than the
#     reference tag over a day.
#
#     The onset time is the first hour from which the tag stayed still
#     (hourly median position moved less than the reference tag's
#     hourly_quantile hourly move, in at least stationary_share of hours) up to
#     the end of the first stationary day. Hours with fewer than
#     min_fixes_per_hour positions are not assessed.
#
#     Encounter then stationary (prey partly eaten, or the tag released during
#     consumption): a 2 m encounter with a pike ending within
#     release_window_h before the onset hour (or during it). Without such an
#     encounter the fish is reported as stationary with no encounter (death
#     from another cause, or a shed tag).
min_fixes_per_day   <- 200
stationary_quantile <- 0.99
min_stationary_days <- 2
min_fixes_per_hour  <- 20
hourly_quantile     <- 0.95
stationary_share    <- 0.9
release_window_h    <- 2
#     For checking by hand, the last pike encounter in the
#     earlier_encounter_h before the onset is also reported.
earlier_encounter_h <- 24
#
#     Tag still at the end of tracking, with few positions a day. Some tags
#     that stop moving are heard only a few times a day, so their days are
#     never assessed by the daily rule above. Here all positions from a
#     start hour to the end of tracking are pooled: the tag counts as still
#     if at least still_end_share of them lie within still_end_radius_m of
#     their median position. The start hour is moved back one hour at a time
#     (hours with positions); the earliest start that passes is kept, and
#     the search stops after still_end_max_fails hours in a row fail (one
#     day of hourly positions). Only runs of still_end_min_days or more are reported.
#     Live fish can rest this still for days, so this only flags a fish for
#     checking by hand; it does not propose a fate or a cut time.
#     The radius covers the spread of the two still tags found by hand in
#     Lake B (95% of positions within 2.0 and 2.1 m).
still_end_radius_m <- 2
still_end_share    <- 0.9
still_end_min_days <- 1
still_end_max_fails <- 24
#
# (c) Tracking ended early: the last position is more than track_end_gap_h
#     before the last position of any fish, and the fish was not recovered.
track_end_gap_h <- 24

## Old distance tiers ----
# Kept only for the combined distance files that later scripts still read.
params <- list(
  high_confidence_threshold = 1.4,
  probable_threshold        = 2.8
)

#------------------------------------------------------------------------------
# Loading fish, tracks, models and fate records
#------------------------------------------------------------------------------

# Every tagged fish in the lake, minus those removed in script 01, with
# species and treatment from the tagging records (pike were also treated).
# lake_name: the Lake value in the biometric files; exclusions_file: the lake's
# exclusions CSV.
load_fish_info <- function(size_path, lake_name, exclusions_file) {
  biometrics <- fread(file.path(size_path, "biometric_data.csv"))[Lake == lake_name]
  biometrics[, individual_ID := paste0("F", sub(".*-", "", `Tag Number`))]
  exclusions <- fread(file.path(size_path, exclusions_file))[lake == lake_name]
  fish_info <- biometrics[!individual_ID %in% exclusions$individual_ID,
                          .(individual_ID, species = Species, treatment = Treatment,
                            weight_g = Weight, total_length_cm = Total_length)]
  stopifnot("Duplicate fish in biometric_data.csv" = !anyDuplicated(fish_info$individual_ID))
  fish_info
}

# Tracks saved by script 03 and, if load_fits, the movement models it fitted.
# Files: <telem_path>/<sp>_<prefix>_tel_thinned.rds and
# <ctmm_path>/<prefix>_<sp>_fits/<fits_subdir>/<prefix>_<sp>_best_models.rds.
# Checks that each fish has one track (and one model) matching the tagging
# records, puts models in the same order as tracks, and that everything
# shares one projection. Returns list(tels, fits, projection).
load_tracks_and_fits <- function(telem_path, ctmm_path, prefix, fits_subdir, fish_info,
                                 species_names, load_fits = TRUE) {
  tels <- list(); fits <- list()
  for (sp in names(species_names)) {
    tel <- readRDS(file.path(telem_path, paste0(sp, "_", prefix, "_tel_thinned.rds")))
    expected_ids <- fish_info[species == species_names[[sp]], individual_ID]
    stopifnot(
      "Track names differ from the fish inside them" =
        identical(names(tel), unname(vapply(tel, function(x) x@info$identity, ""))),
      "Fish differ from the tagging records minus exclusions" = setequal(names(tel), expected_ids)
    )
    tels[[sp]] <- tel
    if (load_fits) {
      fit <- readRDS(file.path(ctmm_path, paste0(prefix, "_", sp, "_fits"), fits_subdir,
                               paste0(prefix, "_", sp, "_best_models.rds")))
      stopifnot(
        "Model names differ from the fish they were fitted to" =
          identical(names(fit), unname(vapply(fit, function(x) x@info$identity, ""))),
        "Tracks and movement models are for different fish" = setequal(names(tel), names(fit))
      )
      # Same order as the tracks, so each track is paired with its own model
      fits[[sp]] <- fit[names(tel)]
    }
  }
  projections <- unique(c(unlist(lapply(tels, function(x) vapply(x, ctmm::projection, ""))),
                          unlist(lapply(fits, function(x) vapply(x, ctmm::projection, "")))))
  stopifnot("Tracks and models do not share one projection" = length(projections) == 1)
  list(tels = tels, fits = fits, projection = projections)
}

# Fate records from drain-down, for prey fish.
# Found = 1: recovered alive; 0: not found, or found dead.
# Known_predated = 1: independent evidence the fish was eaten.
# Found dead: Found = 0 with "found dead" in the notes (body recovered).
load_fate_records <- function(size_path, lake_name, prey_ids) {
  post <- fread(file.path(size_path, "biometric_post_exp_data.csv"))[Lake == lake_name]
  post[, individual_ID := paste0("F", sub(".*-", "", Tag_Number))]
  stopifnot("Duplicate fish in biometric_post_exp_data.csv" = !anyDuplicated(post$individual_ID))
  out <- post[Species %in% c("Roach", "Perch"),
              .(individual_ID, found_alive = Found, found_predated = Known_predated,
                found_dead = as.integer(Found == 0 & grepl("found dead", Notes, ignore.case = TRUE)),
                drain_down_notes = Notes)]
  stopifnot("Prey fish without a fate record" = all(prey_ids %in% out$individual_ID))
  out
}

# Positions of the reference tag (fixed in the lake) from script 01, in the
# tracks' projection. Used to define "stationary".
load_reference_positions <- function(file, reference_id, projection) {
  ref <- readRDS(file)
  ref <- ref[ref$individual_ID == reference_id, ]
  stopifnot("No reference tag positions in the script 01 file" = nrow(ref) > 0)
  xy <- sf::st_coordinates(sf::st_transform(ref, projection))
  data.table(t = as.numeric(ref$timestamp_cest), x = xy[, 1], y = xy[, 2])
}

#------------------------------------------------------------------------------
# Distances
#------------------------------------------------------------------------------

# Regular time grid for one prey-pike pair --------------------------------
# Times every grid_interval_s seconds, on whole multiples of the interval,
# over the period when both fish have positions.
make_time_grid <- function(prey_t, pike_t, interval_s) {
  t_start <- max(min(prey_t), min(pike_t))
  t_end   <- min(max(prey_t), max(pike_t))
  if (t_start >= t_end) return(numeric(0))
  seq(ceiling(t_start / interval_s) * interval_s,
      floor(t_end / interval_s) * interval_s,
      by = interval_s)
}

# Length of the gap in a fish's track around each grid time ----------------
# For each grid time, the time (s) between the fish's positions just before
# and just after it. Small values mean the distance rests on nearby
# positions; large values mean the time falls in a gap in the track, where
# the movement model fills in the fish's location.
bracketing_gap_s <- function(fix_t, grid_t) {
  fix_t <- sort(fix_t)
  i <- findInterval(grid_t, fix_t)
  gap <- rep(NA_real_, length(grid_t))
  inside <- i >= 1 & i < length(fix_t)
  gap[inside] <- fix_t[i[inside] + 1] - fix_t[i[inside]]
  # A grid time exactly on the last position
  gap[i == length(fix_t)] <- 0
  gap
}

# Distances for one prey-pike pair (runs on a worker) ----------------------
# Saves a table with, for each grid time: the estimated distance (est) and
# its 95% confidence interval (low, high), and the gap in each fish's track
# around that time. Returns one row for the run log.
distance_one_pair <- function(task) {
  suppressPackageStartupMessages({ library(ctmm); library(data.table) })
  out_file <- file.path(task$out_dir, paste0(task$prey_id, "_", task$pike_id, ".rds"))
  started <- Sys.time()
  if (task$skip_existing && file.exists(out_file)) {
    return(data.table(prey_id = task$prey_id, pike_id = task$pike_id, success = TRUE,
                      skipped = TRUE, n_times = NA_integer_, error = NA_character_,
                      minutes = 0, finished = format(Sys.time())))
  }
  result <- tryCatch({
    grid <- make_time_grid(task$prey_tel$t, task$pike_tel$t, task$interval_s)
    if (!length(grid)) stop("No overlapping times")
    d <- ctmm::distances(list(task$prey_tel, task$pike_tel),
                         list(task$prey_fit, task$pike_fit),
                         t = grid, level = 0.95)
    out <- data.table(t = d$t, est = d$est, low = d$low, high = d$high)
    out[, prey_gap_s := bracketing_gap_s(task$prey_tel$t, t)]
    out[, pike_gap_s := bracketing_gap_s(task$pike_tel$t, t)]
    saveRDS(out, out_file)
    list(ok = TRUE, n = nrow(out), err = NA_character_)
  }, error = function(e) list(ok = FALSE, n = NA_integer_, err = conditionMessage(e)))
  data.table(prey_id = task$prey_id, pike_id = task$pike_id, success = result$ok,
             skipped = FALSE, n_times = result$n, error = result$err,
             minutes = round(as.numeric(difftime(Sys.time(), started, units = "mins")), 1),
             finished = format(Sys.time()))
}

# Combine the pair files for one prey species. Keeps only times inside the
# gap limit (max_track_gap_h) for both fish, and adds IDs, time stamps, the
# date, and the old 1.4/2.8 m flags (for scripts that still read them).
combine_pair_distances <- function(pair_dir, prey_ids, pike_ids, species_label) {
  rbindlist(lapply(prey_ids, function(prey_id) {
    rbindlist(lapply(pike_ids, function(pike_id) {
      d <- readRDS(file.path(pair_dir, paste0(prey_id, "_", pike_id, ".rds")))
      d <- d[prey_gap_s <= max_track_gap_h * 3600 & pike_gap_s <= max_track_gap_h * 3600]
      d[, `:=`(Prey_ID = prey_id, Pred_ID = pike_id)]
    }))
  }))[, `:=`(
    Species   = species_label,
    timestamp = as.POSIXct(t, origin = "1970-01-01", tz = "Europe/Stockholm")
  )][, `:=`(
    Date                = as.Date(timestamp, tz = "Europe/Stockholm"),
    encounter_high_conf = as.integer(est <= params$high_confidence_threshold),
    encounter_probable  = as.integer(est > params$high_confidence_threshold &
                                       est <= params$probable_threshold),
    encounter_type      = fcase(est <= params$high_confidence_threshold, "high_confidence",
                                est <= params$probable_threshold, "probable",
                                default = "no_encounter")
  )][]
}

#------------------------------------------------------------------------------
# Encounters
#------------------------------------------------------------------------------
# Encounter measures
# All three functions work on the combined distance table: one
# row per prey, pike and 30 s time point that passed the gap rule, with the
# distance estimate (est) and its 95% upper limit (high). Each row stands for
# grid_interval_s seconds of tracking of both fish.

# Label for a distance in column names: 2 -> "2m", 0.5 -> "0p5m"
dist_label <- function(x) paste0(sub(".", "p", as.character(x), fixed = TRUE), "m")

# Group close time points into encounter events.
# 'close' is a logical vector (one value per row of d). Rows are grouped by
# the columns in 'by'; within a group, a new event starts when the time since
# the previous close point, minus one grid step, is more than event_break_min.
# Returns one row per event: start and end time, duration, number of close
# points, closest distance, and whether any point was confidently close.
encounter_events <- function(d, close, confident, by, interval_s, break_min) {
  x <- d[close, c(by, "t", "est"), with = FALSE]
  x[, confident := confident[close]]
  if (!nrow(x)) {
    # No close points: return an empty events table with the usual columns
    return(data.table(x[0, by, with = FALSE], event = integer(0), n_close_points = integer(0),
                      min_distance_m = numeric(0), any_confident = logical(0),
                      start = as.POSIXct(character(0), tz = "Europe/Stockholm"),
                      end = as.POSIXct(character(0), tz = "Europe/Stockholm"),
                      duration_min = numeric(0), close_min = numeric(0), Date = as.Date(character(0))))
  }
  setorderv(x, c(by, "t"))
  x[, new_event := c(TRUE, diff(t) - interval_s > break_min * 60), by = by]
  x[, event := cumsum(new_event), by = by]
  ev <- x[, .(start_t = min(t), end_t = max(t), n_close_points = .N,
              min_distance_m = min(est), any_confident = any(confident)),
          by = c(by, "event")]
  ev[, `:=`(
    start      = as.POSIXct(start_t, origin = "1970-01-01", tz = "Europe/Stockholm"),
    end        = as.POSIXct(end_t,   origin = "1970-01-01", tz = "Europe/Stockholm"),
    duration_min = (end_t - start_t + interval_s) / 60,
    close_min    = n_close_points * interval_s / 60
  )]
  # Each event is counted on the day it starts
  ev[, Date := as.Date(start, tz = "Europe/Stockholm")]
  ev[, c("start_t", "end_t") := NULL][]
}

# Daily table for each prey-pike pair.
# tracked_h: hours both fish were tracked (the observation effort).
# For each distance: close_min_<d> (minutes close), conf_close_min_<d>
# (minutes confidently close) and n_events_<d> (encounter events starting
# that day).
daily_pair_encounters <- function(d, distances_m, interval_s, break_min) {
  step_min <- interval_s / 60
  out <- d[, .(tracked_h = .N * interval_s / 3600, min_distance_m = min(est)),
           by = .(Prey_ID, Pred_ID, Species, Date)]
  for (D in distances_m) {
    lab <- dist_label(D)
    daily <- d[, .(close = sum(est <= D) * step_min, conf = sum(high <= D) * step_min),
               by = .(Prey_ID, Pred_ID, Date)]
    setnames(daily, c("close", "conf"), paste0(c("close_min_", "conf_close_min_"), lab))
    ev <- encounter_events(d, d$est <= D, d$high <= D, c("Prey_ID", "Pred_ID"), interval_s, break_min)
    n_ev <- ev[, .N, by = .(Prey_ID, Pred_ID, Date)]
    setnames(n_ev, "N", paste0("n_events_", lab))
    out <- merge(out, daily, by = c("Prey_ID", "Pred_ID", "Date"), all.x = TRUE)
    out <- merge(out, n_ev,  by = c("Prey_ID", "Pred_ID", "Date"), all.x = TRUE)
    set(out, which(is.na(out[[paste0("n_events_", lab)]])), paste0("n_events_", lab), 0L)
  }
  setorder(out, Prey_ID, Pred_ID, Date)[]
}

# Daily table for each prey fish, near any pike.
# A time point counts once if the prey was close to one or more pike, so two
# pike nearby at the same moment are not double-counted.
# tracked_h: hours the prey was tracked together with at least one pike.
# pike_tracked_h: sum over pike of paired tracking hours (how much pike
# tracking was available that day; useful as a check or offset).
daily_prey_encounters <- function(d, distances_m, interval_s, break_min) {
  step_min <- interval_s / 60
  cols <- unlist(lapply(distances_m, function(D) {
    c(paste0("close_", dist_label(D)), paste0("conf_", dist_label(D)))
  }))
  # One row per prey and time point
  per_time <- d[, c(list(n_pike = .N),
                    setNames(lapply(distances_m, function(D) any(est <= D)), paste0("close_", dist_label(distances_m))),
                    setNames(lapply(distances_m, function(D) any(high <= D)), paste0("conf_", dist_label(distances_m))),
                    list(est = min(est))),
                by = .(Prey_ID, Species, t, Date)]
  out <- per_time[, c(list(tracked_h = .N * interval_s / 3600,
                           pike_tracked_h = sum(n_pike) * interval_s / 3600),
                      setNames(lapply(cols, function(cl) sum(get(cl)) * step_min),
                               sub("^close_", "close_min_", sub("^conf_", "conf_close_min_", cols)))),
                  by = .(Prey_ID, Species, Date)]
  for (D in distances_m) {
    lab <- dist_label(D)
    ev <- encounter_events(per_time, per_time[[paste0("close_", lab)]], per_time[[paste0("conf_", lab)]],
                           "Prey_ID", interval_s, break_min)
    n_ev <- ev[, .N, by = .(Prey_ID, Date)]
    setnames(n_ev, "N", paste0("n_events_", lab))
    out <- merge(out, n_ev, by = c("Prey_ID", "Date"), all.x = TRUE)
    set(out, which(is.na(out[[paste0("n_events_", lab)]])), paste0("n_events_", lab), 0L)
  }
  setorder(out, Prey_ID, Date)[]
}

# Sunrise, sunset and the limits of dawn and dusk for each date, in seconds
# (the same scale as t). Dawn runs from nautical dawn to sunrise and dusk
# from sunset to nautical dusk. All three lakes are close enough together to
# share one location.
sun_limits <- function(dates) {
  sun <- as.data.table(suncalc::getSunlightTimes(
    date = sort(unique(as.Date(dates))), lat = lakes_lat, lon = lakes_lon, tz = "Europe/Stockholm",
    keep = c("nauticalDawn", "sunrise", "sunset", "nauticalDusk")))
  sun[, .(Date = date, dawn_t = as.numeric(nauticalDawn), sunrise_t = as.numeric(sunrise),
          sunset_t = as.numeric(sunset), dusk_t = as.numeric(nauticalDusk))]
}

# Hourly table for each prey fish, near any pike, for the time-of-day models.
# One row per prey, date, clock hour and period of the day (night, dawn, day,
# dusk); an hour in which the period changes has two rows. As in the daily
# table, a time point counts once however many pike are close.
# tracked_min: minutes the prey was tracked together with at least one pike.
# pike_tracked_min: the same, summed over pike.
# close_min_<d>: minutes close to one or more pike.
hourly_prey_encounters <- function(d, distances_m, interval_s) {
  step_min <- interval_s / 60
  per_time <- d[, .(n_pike = .N, est = min(est)), by = .(Prey_ID, Species, t, Date)]
  per_time[, hour := as.POSIXlt(t, origin = "1970-01-01", tz = "Europe/Stockholm")$hour]
  per_time[sun_limits(per_time$Date), on = "Date",
           period := fcase(t >= i.dawn_t    & t < i.sunrise_t, "Dawn",
                           t >= i.sunrise_t & t < i.sunset_t,  "Day",
                           t >= i.sunset_t  & t < i.dusk_t,    "Dusk",
                           default = "Night")]
  stopifnot(!anyNA(per_time$period))
  out <- per_time[, c(list(tracked_min = .N * step_min, pike_tracked_min = sum(n_pike) * step_min),
                      setNames(lapply(distances_m, function(D) sum(est <= D) * step_min),
                               paste0("close_min_", dist_label(distances_m)))),
                  by = .(Prey_ID, Species, Date, hour, period)]
  setorder(out, Prey_ID, Date, hour, period)[]
}

# Predation signatures -----------------------------------------------------

# Hourly median position of one track (hours with at least min_n positions),
# and the move from the previous hour (NA when the previous hour is missing)
hourly_positions <- function(tel, min_n) {
  d <- data.table(t = tel$t, x = tel$x, y = tel$y)
  d[, hour := floor(t / 3600) * 3600]
  h <- d[, .(x = median(x), y = median(y), n = .N), by = hour][n >= min_n]
  setorder(h, hour)
  h[, consecutive := c(FALSE, diff(hour) == 3600)]
  h[, `:=`(dx = c(NA, diff(x)), dy = c(NA, diff(y)))]
  h[consecutive == FALSE, `:=`(dx = NA_real_, dy = NA_real_)]
  h[, move_m := sqrt(dx^2 + dy^2)][]
}

# Thresholds for "stationary" from the reference tag. ref: table with t, x, y
# (metres). Hours are thinned at random to n_hour positions and days to n_day
# positions, so the reference is no more precise than the poorest fish hour
# or day that is assessed.
#   hourly_m: hourly_q quantile of the reference's hour-to-hour moves of the
#             hourly median position
#   daily_m:  daily_q quantile of the reference's daily spreads
reference_stationary_thresholds <- function(ref, n_hour, hourly_q, n_day, daily_q, seed = 1) {
  set.seed(seed)
  r <- copy(ref)[, hour := floor(t / 3600) * 3600]
  rh <- r[, if (.N >= n_hour) .SD[sample(.N, n_hour)], by = hour]
  h <- rh[, .(x = median(x), y = median(y)), by = hour]
  setorder(h, hour)
  mv <- sqrt(diff(h$x)^2 + diff(h$y)^2)[diff(h$hour) == 3600]
  r[, Date := as.Date(as.POSIXct(t, origin = "1970-01-01", tz = "Europe/Stockholm"), tz = "Europe/Stockholm")]
  rd <- r[, if (.N >= n_day) .SD[sample(.N, n_day)], by = Date]
  sp <- daily_spread(rd, n_day)$spread_m
  list(hourly_m = unname(quantile(mv, hourly_q)), n_hours = length(mv),
       daily_m = unname(quantile(sp, daily_q)), n_days = length(sp))
}

# Daily spread of positions: distance from the day's median position that
# contains 95% of the day's positions (days with at least min_n positions)
daily_spread <- function(d, min_n) {
  d <- copy(d)
  if (!"Date" %in% names(d))
    d[, Date := as.Date(as.POSIXct(t, origin = "1970-01-01", tz = "Europe/Stockholm"), tz = "Europe/Stockholm")]
  out <- d[, .(n = .N, spread_m = unname(quantile(sqrt((x - median(x))^2 + (y - median(y))^2), 0.95)),
               day_start = as.numeric(as.POSIXct(paste(Date[1], "00:00"), tz = "Europe/Stockholm"))),
           by = Date][n >= min_n]
  setorder(out, Date)[]
}

# Share of each hour's tracked time each prey spent close to each pike
hourly_colocation <- function(d, D, interval_s) {
  d[, .(tracked_min = .N * interval_s / 60, share_close = mean(est <= D)),
    by = .(Prey_ID, Pred_ID, hour = floor(t / 3600) * 3600)]
}

# (a) Ingestion: sustained co-location with one pike, plus co-movement
ingestion_candidates <- function(hc, prey_hours, pike_hours, events) {
  co <- hc[tracked_min >= min_tracked_min & share_close >= colocated_share]
  if (!nrow(co)) return(data.table())
  setorder(co, Prey_ID, Pred_ID, hour)
  # Blocks of co-located hours, split where hours are more than block_gap_h apart
  co[, block := cumsum(c(TRUE, diff(hour) > block_gap_h * 3600)), by = .(Prey_ID, Pred_ID)]
  co[, Date := as.Date(as.POSIXct(hour, origin = "1970-01-01", tz = "Europe/Stockholm"), tz = "Europe/Stockholm")]
  blocks <- co[, .(start = min(hour), end = max(hour) + 3600, colocated_hours = .N,
                   colocated_days = uniqueN(Date)), by = .(Prey_ID, Pred_ID, block)]
  # First qualifying block for each pair
  blocks <- blocks[colocated_hours >= min_colocated_hours & colocated_days >= min_colocated_days]
  blocks <- blocks[order(start), .SD[1], by = .(Prey_ID, Pred_ID)]
  if (!nrow(blocks)) return(data.table())

  # Co-movement over the whole co-location period: hours in which the pike's
  # hourly position moved more than comove_pike_move_m, and whether the prey
  # tag made the same move. All hours of the period are used, not only the
  # co-located ones, because the distance estimate is noisier while the
  # pike is swimming.
  blocks[, c("pike_moving_hours", "tag_followed_hours") := {
    s <- start; e <- end
    m <- merge(prey_hours[[.BY$Prey_ID]][hour >= s & hour < e, .(hour, pdx = dx, pdy = dy)],
               pike_hours[[.BY$Pred_ID]][hour >= s & hour < e, .(hour, kdx = dx, kdy = dy, kmove = move_m)],
               by = "hour")
    m <- m[!is.na(kmove) & !is.na(pdx) & kmove > comove_pike_move_m]
    list(nrow(m), sum(sqrt((m$pdx - m$kdx)^2 + (m$pdy - m$kdy)^2) <= comove_max_diff_m))
  }, by = .(Prey_ID, Pred_ID)]

  # First encounter with the same pike in the block_gap_h before sustained
  # co-location began (the likely capture is at or after this time)
  blocks[, first_encounter := {
    s <- start
    x <- events[Prey_ID == .BY$Prey_ID & Pred_ID == .BY$Pred_ID &
                  as.numeric(end) >= s - block_gap_h * 3600 & as.numeric(start) < s + 3600]
    if (nrow(x)) min(as.numeric(x$start)) else NA_real_
  }, by = .(Prey_ID, Pred_ID)]

  # Predator: most co-located hours. Runner-up: the next pike's co-located
  # hours over the same period.
  best <- blocks[order(-colocated_hours, start), .SD[1], by = Prey_ID]
  best[, c("runner_up", "runner_up_hours") := {
    predator <- Pred_ID; s <- start; e <- end
    other <- co[Prey_ID == .BY$Prey_ID & Pred_ID != predator & hour >= s & hour < e, .N, by = Pred_ID]
    if (nrow(other)) other[which.max(N), .(Pred_ID, N)] else list(NA_character_, 0L)
  }, by = Prey_ID]
  best[, `:=`(ambiguous = runner_up_hours > runner_up_ratio * colocated_hours,
              evidence = fifelse(tag_followed_hours >= min_comove_hours,
                                 "strong (co-location and co-movement)",
                                 "moderate (co-location only)"))]
  best[, block := NULL][]
}

# Stationary to the end of tracking, for one prey.
# tel: telemetry object; h: hourly positions (from hourly_positions);
# thr: thresholds from reference_stationary_thresholds.
# Returns the first stationary day, the number of stationary days at the end,
# and the onset hour (see the predation and mortality settings above).
stationary_to_end <- function(tel, h, thr) {
  none <- list(first_day = as.Date(NA), n_days = 0L, onset = NA_real_)
  dd <- daily_spread(data.table(t = tel$t, x = tel$x, y = tel$y), min_fixes_per_day)
  if (!nrow(dd)) return(none)
  still_day <- dd$spread_m < thr$daily_m
  if (!tail(still_day, 1)) return(none)
  run <- rle(still_day); n_end <- tail(run$lengths, 1)
  if (n_end < min_stationary_days) return(none)
  first <- dd[nrow(dd) - n_end + 1]
  # Onset hour: the earliest hour, from the day before the first stationary
  # day, from which the tag stayed still in stationary_share of assessed
  # hours to the end of that first stationary day
  day_end <- first$day_start + 86400
  a <- h[!is.na(move_m) & hour >= first$day_start - 86400 & hour < day_end]
  onset <- first$day_start
  if (nrow(a)) {
    a[, still := move_m < thr$hourly_m]
    a[, share_to_end := rev(cumsum(rev(still)) / seq_len(.N))]
    cand <- a[still & share_to_end >= stationary_share]
    if (nrow(cand)) onset <- min(cand$hour, first$day_start)
  }
  list(first_day = first$Date, n_days = n_end, onset = onset)
}

# Tag still at the end of tracking, judged on all positions pooled (see the
# predation and mortality settings above). Returns the time of the first
# still position, the length of the still run in days and its number of
# positions; NA when the run is shorter than still_end_min_days.
still_at_end <- function(tel) {
  none <- list(onset = NA_real_, days = NA_real_, positions = NA_integer_)
  d <- data.table(t = tel$t, x = tel$x, y = tel$y)
  if (!nrow(d)) return(none)
  setorder(d, t)
  is_still <- function(z) mean(sqrt((z$x - median(z$x))^2 + (z$y - median(z$y))^2) <= still_end_radius_m) >= still_end_share
  # Move back one hour (with positions) at a time and keep the earliest start
  # that passes. A few positions can be off, so stop only after
  # still_end_max_fails hours in a row fail
  start <- NA_real_; fails <- 0
  for (h in rev(unique(floor(d$t / 3600) * 3600))) {
    if (is_still(d[t >= h])) { start <- h; fails <- 0 } else fails <- fails + 1
    if (fails >= still_end_max_fails) break
  }
  if (is.na(start)) return(none)
  run <- d[t >= start]
  days <- (max(run$t) - min(run$t)) / 86400
  if (days < still_end_min_days) return(none)
  list(onset = min(run$t), days = days, positions = nrow(run))
}

# Stationary tags and any pike encounter just before. For each prey that is
# stationary to the end, the pike close (2 m) in the release_window_h before
# the onset hour (or during it). If several pike were close in that window,
# the one with the most close time is named.
release_candidates <- function(prey_tels, prey_hours, events, thr) {
  rbindlist(lapply(names(prey_tels), function(id) {
    s <- stationary_to_end(prey_tels[[id]], prey_hours[[id]], thr)
    out <- data.table(Prey_ID = id, stationary_onset = s$onset, stationary_first_day = s$first_day,
                      stationary_days = s$n_days, release_pike = NA_character_,
                      release_encounter_end = NA_real_, release_gap_h = NA_real_,
                      release_min_distance_m = NA_real_, release_close_min = NA_real_,
                      other_pike_in_window = NA_character_, earlier_pike = NA_character_,
                      earlier_encounter_gap_h = NA_real_, earlier_close_min = NA_real_)
    if (is.na(s$onset)) return(out)
    ev <- events[Prey_ID == id]
    ev[, end_t := as.numeric(end)]
    before <- ev[end_t >= s$onset - earlier_encounter_h * 3600 & end_t < s$onset + 3600]
    if (nrow(before)) {
      b <- before[which.max(end_t)]
      out[, `:=`(earlier_pike = b$Pred_ID, earlier_encounter_gap_h = (s$onset - b$end_t) / 3600,
                 earlier_close_min = b$close_min)]
    }
    ev <- ev[end_t >= s$onset - release_window_h * 3600 & end_t < s$onset + 3600]
    if (nrow(ev)) {
      by_pike <- ev[, .(close_min = sum(close_min), end_t = max(end_t),
                        min_distance_m = min(min_distance_m)), by = Pred_ID][order(-close_min)]
      e <- by_pike[1]
      out[, `:=`(release_pike = e$Pred_ID, release_encounter_end = e$end_t,
                 release_gap_h = (s$onset - e$end_t) / 3600,
                 release_min_distance_m = e$min_distance_m, release_close_min = e$close_min,
                 other_pike_in_window = if (nrow(by_pike) > 1) paste(by_pike$Pred_ID[-1], collapse = ";") else NA_character_)]
    }
    out
  }))
}
