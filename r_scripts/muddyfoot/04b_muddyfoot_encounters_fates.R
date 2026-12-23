# =================================================================-
# Lake Muddyfoot - Encounters, telemetry-inferred predation and
# mortality, and fates ####
# =================================================================-
#
# What this script does:
#   1. Reads the prey-pike distances from script 04a and keeps times inside
#      the track gap limit.
#   2. Summarises how often each prey fish was close to a pike: time close,
#      time confidently close and encounter events, per day.
#   3. Looks for signatures of predation (tag inside a pike; tag left after
#      an encounter) and of death or tag loss (tag stationary to the end,
#      tracking ending early), for checking by hand.
#   4. Writes a proposed fate table, with a proposed time after which each
#      fish's data should not be used.
#   5. Writes encounter and fate tables for comparing treatments, with each
#      fish's data removed from that time on.
#
# Runs in minutes, so it can be rerun after changing a setting in
# R/encounter_functions.R or recording decisions in
# muddyfoot_fate_decisions.csv. Script 04c draws a page per fish to check.
# =================================================================-

# =================================================================-
# 1. SETUP ####
# =================================================================-

suppressPackageStartupMessages({
  library(ctmm)         # Telemetry objects
  library(data.table)   # Fast data operations
  library(sf)           # Spatial data (reference tag positions)
  library(suncalc)      # Sunrise and sunset times
})
Sys.setenv(TZ = "Europe/Stockholm")
source("./R/encounter_functions.R")

paths <- list(
  filtered_data  = "./data/tracks_filtered/muddyfoot/",
  telem          = "./data/telem_obj/muddyfoot/",
  encounters     = "./data/encounters/muddyfoot/",
  pair_distances = "./data/encounters/muddyfoot/pair_distances/",
  size           = "./data/fish_biometrics/",
  logs           = "./outputs/muddyfoot/logs/"
)
for (path in paths) if (!dir.exists(path)) dir.create(path, recursive = TRUE)

lake_name       <- "Muddyfoot"            # Lake value in the biometric files
file_prefix     <- "muddyfoot"            # Prefix of the track files
exclusions_file <- "muddyfoot_exclusions.csv"
species_names   <- c(pike = "Northern Pike", perch = "Perch", roach = "Roach")
reference_id    <- "FReference"           # Tag fixed in the lake

tz <- "Europe/Stockholm"
as_time <- function(x) as.POSIXct(x, origin = "1970-01-01", tz = tz)


# =================================================================-
# 2. DATA LOADING AND CHECKS ####
# =================================================================-

## 2.1 Fish, tracks and fate records ----
fish_info <- load_fish_info(paths$size, lake_name, exclusions_file)
loaded <- load_tracks_and_fits(paths$telem, NULL, file_prefix, NULL, fish_info,
                               species_names, load_fits = FALSE)
tels <- loaded$tels; track_projection <- loaded$projection; rm(loaded)
prey_ids <- c(names(tels$perch), names(tels$roach))
post_biometric_cols <- load_fate_records(paths$size, lake_name, prey_ids)
message(sprintf("Loaded tracks: %d pike, %d perch, %d roach",
                length(tels$pike), length(tels$perch), length(tels$roach)))

## 2.2 Reference tag positions ----
# From script 01 (not filtered further): how much a tag that is not moving
# appears to move. Used to define "stationary" in section 4.
reference_positions <- load_reference_positions(
  file.path(paths$filtered_data, "01_muddyfoot_sub.rds"), reference_id, track_projection)
message(nrow(reference_positions), " reference tag positions")

## 2.3 Distances from script 04a ----
# Every prey-pike pair must have a distance file.
expected <- CJ(prey = prey_ids, pike = names(tels$pike))
expected[, file := file.path(paths$pair_distances, paste0(prey, "_", pike, ".rds"))]
missing_pairs <- expected[!file.exists(file)]
if (nrow(missing_pairs)) {
  print(head(missing_pairs[, .(prey, pike)], 20))
  stop(nrow(missing_pairs), " of ", nrow(expected), " prey-pike distance files are missing; run script 04a")
}

perch_pike_distances_df <- as.data.frame(combine_pair_distances(paths$pair_distances, names(tels$perch),
                                                                names(tels$pike), species_names[["perch"]]))
saveRDS(perch_pike_distances_df, file.path(paths$encounters, "muddyfoot_pike_perch_distances_tiered_df.rds"))
roach_pike_distances_df <- as.data.frame(combine_pair_distances(paths$pair_distances, names(tels$roach),
                                                                names(tels$pike), species_names[["roach"]]))
saveRDS(roach_pike_distances_df, file.path(paths$encounters, "muddyfoot_pike_roach_distances_tiered_df.rds"))
message(sprintf("Distances inside the gap limit: %d perch-pike, %d roach-pike time points",
                nrow(perch_pike_distances_df), nrow(roach_pike_distances_df)))


# =================================================================-
# 3. ENCOUNTERS ####
# =================================================================-
# Three tables, at the main distance (encounter_distance_m) and at the
# sensitivity distances:
#   - one row per encounter event (prey, pike, start, end, closest distance);
#   - one row per prey-pike pair per day;
#   - one row per prey fish per day, near any pike.
# These include days after a prey fish was eaten or died, when it stays close
# to its predator or a pike swims past its tag. Section 6 writes versions
# without that time, for comparing treatments.
message("\n=== ENCOUNTERS ===")
all_distances <- rbindlist(list(as.data.table(perch_pike_distances_df),
                                as.data.table(roach_pike_distances_df)))
encounter_distances_m <- c(encounter_distance_m, sensitivity_distances_m)

encounter_events_tbl <- rbindlist(lapply(encounter_distances_m, function(D) {
  ev <- encounter_events(all_distances, all_distances$est <= D, all_distances$high <= D,
                         c("Prey_ID", "Pred_ID"), grid_interval_s, event_break_min)
  ev[, distance_m := D]
}))
daily_pair_tbl <- daily_pair_encounters(all_distances, encounter_distances_m,
                                        grid_interval_s, event_break_min)
daily_prey_tbl <- daily_prey_encounters(all_distances, encounter_distances_m,
                                        grid_interval_s, event_break_min)

# Add treatment of prey and pike
prey_trt <- fish_info[, .(Prey_ID = individual_ID, prey_treatment = treatment)]
pike_trt <- fish_info[species == "Northern Pike", .(Pred_ID = individual_ID, pike_treatment = treatment)]
encounter_events_tbl <- merge(merge(encounter_events_tbl, prey_trt, by = "Prey_ID"), pike_trt, by = "Pred_ID")
daily_pair_tbl       <- merge(merge(daily_pair_tbl, prey_trt, by = "Prey_ID"), pike_trt, by = "Pred_ID")
daily_prey_tbl       <- merge(daily_prey_tbl, prey_trt, by = "Prey_ID")
setorder(encounter_events_tbl, distance_m, Prey_ID, Pred_ID, start)
setorder(daily_pair_tbl, Prey_ID, Pred_ID, Date)
setorder(daily_prey_tbl, Prey_ID, Date)

fwrite(encounter_events_tbl, file.path(paths$encounters, "muddyfoot_encounter_events.csv"))
fwrite(daily_pair_tbl,       file.path(paths$encounters, "muddyfoot_daily_pair_encounters.csv"))
fwrite(daily_prey_tbl,       file.path(paths$encounters, "muddyfoot_daily_prey_encounters.csv"))

main_lab <- dist_label(encounter_distance_m)
message(sprintf("Encounter events within %s m: %d", encounter_distance_m,
                sum(encounter_events_tbl$distance_m == encounter_distance_m)))
print(daily_prey_tbl[, .(prey_days = .N,
                         tracked_h = round(sum(tracked_h)),
                         close_h = round(sum(get(paste0("close_min_", main_lab))) / 60, 1),
                         events = sum(get(paste0("n_events_", main_lab)))),
                     by = .(Species, prey_treatment)])


# =================================================================-
# 4. TELEMETRY-INFERRED PREDATION ####
# =================================================================-
#
# Candidates for checking by hand, not confirmed predation. See the settings
# in R/encounter_functions.R for the signatures.
#
# Fish recovered alive at drain-down are not searched: they were neither
# eaten nor dead, so any signature in their tracks is a false alarm.
#
# Ingestion counts as telemetry-inferred predation only with co-movement
# (the tag moved with the pike when it swam). Co-location with a pike that
# never swam cannot be told apart from a prey fish resting beside a resting
# pike, so it is reported as possible ingestion, for checking by hand. A tag
# that was already stationary before the co-location began is treated as a
# stationary tag (a pike resting near a dead fish or a dropped tag).
# =================================================================-

message("\n=== TELEMETRY-INFERRED PREDATION AND MORTALITY ===")

## 4.1 Stationary thresholds from the reference tag ----
stationary_ref <- reference_stationary_thresholds(reference_positions, min_fixes_per_hour, hourly_quantile,
                                                  min_fixes_per_day, stationary_quantile)
message(sprintf("Stationary day: spread < %.2f m (reference tag, %d days, %d positions a day, %.0f%% quantile)",
                stationary_ref$daily_m, stationary_ref$n_days, min_fixes_per_day, 100 * stationary_quantile))
message(sprintf("Still hour: move < %.2f m (reference tag, %d hours, %d positions an hour, %.0f%% quantile)",
                stationary_ref$hourly_m, stationary_ref$n_hours, min_fixes_per_hour, 100 * hourly_quantile))

## 4.2 Hourly positions of every fish ----
prey_hours <- c(lapply(tels$perch, hourly_positions, min_n = min_fixes_per_hour),
                lapply(tels$roach, hourly_positions, min_n = min_fixes_per_hour))
pike_hours <- lapply(tels$pike, hourly_positions, min_n = min_fixes_per_hour)

## 4.3 (a) Ingestion: sustained co-location with one pike ----
recovered_alive <- post_biometric_cols[found_alive == 1, individual_ID]
search_ids <- setdiff(prey_ids, recovered_alive)
message(length(search_ids), " prey searched (", length(recovered_alive), " recovered alive not searched)")
hourly_coloc <- hourly_colocation(all_distances[Prey_ID %in% search_ids], encounter_distance_m, grid_interval_s)
main_events <- encounter_events_tbl[distance_m == encounter_distance_m]
ingestion <- ingestion_candidates(hourly_coloc, prey_hours, pike_hours, main_events)

## 4.4 (b) Stationary to the end, and any encounter just before ----
prey_tels <- c(tels$perch, tels$roach)
release <- release_candidates(prey_tels[search_ids], prey_hours[search_ids], main_events, stationary_ref)

# Tags still at the end of tracking with few positions a day, which the
# daily rule cannot assess (flagged for checking only)
still_end <- rbindlist(lapply(search_ids, function(id) {
  s <- still_at_end(prey_tels[[id]])
  data.table(Prey_ID = id, still_end_onset = as_time(s$onset), still_end_days = round(s$days, 2),
             still_end_positions = s$positions)
}))

# Daily position spread of every prey fish and the thresholds, for the
# check pages drawn by script 04c
daily_spread_tbl <- rbindlist(lapply(prey_ids, function(id) {
  daily_spread(data.table(t = prey_tels[[id]]$t, x = prey_tels[[id]]$x, y = prey_tels[[id]]$y),
               min_fixes_per_day)[, Prey_ID := id]
}))
daily_spread_tbl[, stationary := spread_m < stationary_ref$daily_m]
fwrite(daily_spread_tbl[, .(Prey_ID, Date, n, spread_m, stationary)],
       file.path(paths$encounters, "muddyfoot_daily_spread.csv"))
fwrite(data.table(daily_spread_m = stationary_ref$daily_m, reference_days = stationary_ref$n_days,
                  hourly_move_m = stationary_ref$hourly_m, reference_hours = stationary_ref$n_hours),
       file.path(paths$encounters, "muddyfoot_stationary_thresholds.csv"))

## 4.5 One row per prey fish ----
candidates <- data.table(Prey_ID = prey_ids)
candidates <- merge(candidates, fish_info[, .(Prey_ID = individual_ID, Species = species,
                                              prey_treatment = treatment)], by = "Prey_ID")
candidates <- merge(candidates, post_biometric_cols[, .(Prey_ID = individual_ID, found_alive, found_predated, found_dead)],
                    by = "Prey_ID", all.x = TRUE)
candidates[, track_end := as_time(vapply(Prey_ID, function(id) max(prey_tels[[id]]$t), numeric(1)))]
last_position_any_fish <- max(unlist(lapply(c(tels$pike, prey_tels), function(z) max(z$t))))
candidates[, track_ended_early := as.numeric(last_position_any_fish - as.numeric(track_end)) / 3600 > track_end_gap_h]
if (nrow(ingestion)) {
  ing <- ingestion[, .(Prey_ID, predator = Pred_ID, first_encounter = as_time(first_encounter),
                       colocation_start = as_time(start),
                       colocation_end = as_time(end), colocated_hours, colocated_days,
                       pike_moving_hours, tag_followed_hours, evidence, runner_up,
                       runner_up_hours, ambiguous)]
  candidates <- merge(candidates, ing, by = "Prey_ID", all.x = TRUE)
} else {
  candidates[, c("predator", "first_encounter", "colocation_start", "colocation_end", "colocated_hours",
                 "colocated_days", "pike_moving_hours", "tag_followed_hours", "evidence",
                 "runner_up", "runner_up_hours", "ambiguous") := NA]
}
rel <- release[, .(Prey_ID, stationary_onset = as_time(stationary_onset), stationary_first_day,
                   stationary_days, release_pike, release_encounter_end = as_time(release_encounter_end),
                   release_gap_h, release_min_distance_m, release_close_min, other_pike_in_window,
                   earlier_pike, earlier_encounter_gap_h, earlier_close_min)]
candidates <- merge(candidates, rel, by = "Prey_ID", all.x = TRUE)
candidates <- merge(candidates, still_end, by = "Prey_ID", all.x = TRUE)

# Signature, in order of strength of evidence. A tag already stationary
# before co-location began is not counted as ingestion.
candidates[, stationary_first := !is.na(stationary_onset) & !is.na(colocation_start) &
             stationary_onset < colocation_start]
candidates[, signature := fcase(
  found_alive == 1,                                   "not searched (recovered alive)",
  !is.na(predator) & tag_followed_hours >= min_comove_hours & !stationary_first, "ingestion",
  !is.na(release_pike),                               "encounter then stationary",
  !is.na(stationary_onset),                           "stationary, no encounter before",
  !is.na(predator),                                   "possible ingestion (pike not seen swimming)",
  !is.na(still_end_onset),                            "tag still at end of tracking",
  track_ended_early & found_dead == 0,                "tracking ended early",
  default = "none")]
candidates[, inferred_pike := fcase(
  signature %in% c("ingestion", "possible ingestion (pike not seen swimming)"), predator,
  signature == "encounter then stationary", release_pike,
  default = NA_character_)]
candidates[, inferred_date := as.Date(fcase(
  signature %in% c("ingestion", "possible ingestion (pike not seen swimming)"),
    fifelse(is.na(first_encounter), colocation_start, first_encounter),
  signature %in% c("encounter then stationary", "stationary, no encounter before"), stationary_onset,
  signature == "tag still at end of tracking", still_end_onset,
  signature == "tracking ended early", track_end),
  tz = tz)]
# Where the tag went after co-location: still with the pike at the end of
# tracking, or stationary afterwards
candidates[signature == "ingestion", after_colocation := fcase(
  as.numeric(difftime(track_end, colocation_end, units = "hours")) <= 24, "with pike to end of tracking",
  !is.na(stationary_onset) & stationary_onset >= colocation_start, "stationary afterwards",
  default = "separated from pike")]
candidates <- merge(candidates, fish_info[species == "Northern Pike", .(inferred_pike = individual_ID,
                                                                        pike_treatment = treatment)],
                    by = "inferred_pike", all.x = TRUE)
setcolorder(candidates, c("Prey_ID", "Species", "prey_treatment", "found_alive", "found_predated", "found_dead",
                          "signature", "inferred_pike", "pike_treatment", "inferred_date"))
setorder(candidates, signature, Species, Prey_ID)

fwrite(candidates, file.path(paths$encounters, "muddyfoot_predation_candidates.csv"))
fwrite(hourly_coloc[tracked_min >= min_tracked_min & share_close >= colocated_share],
       file.path(paths$encounters, "muddyfoot_colocated_hours.csv"))

message("\nSignatures by species and treatment:")
print(dcast(candidates[, .N, by = .(Species, prey_treatment, signature)],
            Species + prey_treatment ~ signature, value.var = "N", fill = 0))
message("\nFish with independent evidence of predation:")
print(candidates[found_predated == 1, .(Prey_ID, Species, signature, inferred_pike, inferred_date,
                                        colocated_hours, runner_up_hours, evidence)])
rm(hourly_coloc); invisible(gc())

# =================================================================-
# 5. FATE TABLE ####
# =================================================================-
#
# One row per prey fish: what was found at drain-down, what the tracking
# suggests, and a proposed time after which its data should not be
# used (cut_time). Script 05 and the encounter-rate analysis remove data
# from cut_time on.
#
# The proposals are for checking by hand. The table is rewritten on every
# run, so record decisions in final_fate, final_cut_time, final_pike and
# check_notes of a copy saved as muddyfoot_fate_decisions.csv (not
# overwritten here). Leave final_pike blank if the predator is not known.
#
# Proposed fate, in order of precedence:
#   recovered alive                - Found = 1; no cut, whatever the tracking shows
#   predated (recovered evidence)  - Known_predated = 1
#   found dead                     - body recovered at drain-down
#   telemetry-inferred predation   - ingestion signature
#   telemetry-inferred predation, tag released - encounter then stationary
#   telemetry-inferred mortality   - stationary with no encounter before
#   fate unknown, possible predation - co-location with a pike that was
#                                    not seen swimming (check by hand)
#   fate unknown, tag still at end (check) - positions stay in one spot to
#                                    the end of tracking, too few a day for
#                                    the daily rule (live fish can also rest
#                                    like this, so check by hand)
#   fate unknown, tracking ended early
#   fate unknown                   - not found, no signature
# Cut time: start of the first encounter with the inferred predator (or of
# co-location) for ingestion; stationary onset for the stationary
# signatures; none otherwise (no data after an early end, and no basis for a
# cut for a fish not found).
# =================================================================-

message("\n=== FATE TABLE ===")

fate <- copy(candidates)
fate <- merge(fate, post_biometric_cols[, .(Prey_ID = individual_ID, drain_down_notes)], by = "Prey_ID", all.x = TRUE)
fate[, proposed_fate := fcase(
  found_alive == 1,                              "recovered alive",
  found_predated == 1,                           "predated (recovered evidence)",
  found_dead == 1,                               "found dead",
  signature == "ingestion",                      "telemetry-inferred predation",
  signature == "encounter then stationary",      "telemetry-inferred predation, tag released",
  signature == "stationary, no encounter before", "telemetry-inferred mortality",
  signature == "possible ingestion (pike not seen swimming)", "fate unknown, possible predation",
  signature == "tag still at end of tracking",   "fate unknown, tag still at end (check)",
  signature == "tracking ended early",           "fate unknown, tracking ended early",
  default =                                      "fate unknown")]
fate[, proposed_cut_time := as_time(fcase(
  found_alive == 1, NA_real_,
  signature == "ingestion", as.numeric(fifelse(is.na(first_encounter), colocation_start, first_encounter)),
  signature %in% c("encounter then stationary", "stationary, no encounter before"), as.numeric(stationary_onset),
  default = NA_real_))]
# Tracking that conflicts with the drain-down record, for checking
fate[, conflict := fcase(
  found_predated == 1 & signature != "ingestion",
    "recovered evidence of predation but no ingestion signature",
  found_dead == 1 & signature %in% c("ingestion", "encounter then stationary"),
    "found dead but tracking suggests predation",
  default = NA_character_)]

fate_cols <- c("Prey_ID", "Species", "prey_treatment", "found_alive", "found_predated", "found_dead",
               "drain_down_notes", "signature", "evidence", "inferred_pike", "pike_treatment",
               "runner_up", "ambiguous", "earlier_pike", "earlier_encounter_gap_h",
               "still_end_onset", "still_end_days", "still_end_positions",
               "track_end", "proposed_fate", "proposed_cut_time", "conflict")
fate <- fate[, ..fate_cols]
fate[, `:=`(final_fate = NA_character_, final_cut_time = as.POSIXct(NA), final_pike = NA_character_,
            check_notes = NA_character_)]
setorder(fate, proposed_fate, Species, Prey_ID)
fwrite(fate, file.path(paths$encounters, "muddyfoot_fate_table_proposed.csv"), dateTimeAs = "write.csv")

message("Proposed fates by species and treatment:")
print(dcast(fate[, .N, by = .(proposed_fate, Species, prey_treatment)],
            proposed_fate ~ Species + prey_treatment, value.var = "N", fill = 0))
if (any(!is.na(fate$conflict))) {
  message("\nConflicts to check:")
  print(fate[!is.na(conflict), .(Prey_ID, Species, signature, conflict)])
}





# =================================================================-
# 6. TABLES FOR THE TREATMENT COMPARISON ####
# =================================================================-
#
# Encounter tables with each prey fish's data removed from its cut time on
# (after it was eaten or died), and a fate table in time-to-event form.
#
# Cut times come from muddyfoot_fate_decisions.csv (the hand-checked copy of
# the fate table) where a decision was made, and from the proposed cut times
# otherwise. cut_source records which.
#
# Outputs (in paths$encounters):
#   muddyfoot_daily_prey_encounters_analysis.csv - one row per prey per day
#   muddyfoot_daily_pair_encounters_analysis.csv - one row per prey-pike pair per day
#   muddyfoot_prey_encounter_rates.csv - one row per prey fish (whole study)
#   muddyfoot_prey_encounter_rates_by_pike_treatment.csv - one row per prey
#       fish and pike treatment
#   muddyfoot_fate_time_to_event.csv - one row per prey fish
# Rates are per hour of paired tracking (tracked_h): the hours the prey was
# tracked together with at least one pike.
# =================================================================-

message("\n=== TABLES FOR THE TREATMENT COMPARISON ===")

## 6.1 Cut times ----
cuts <- fate[, .(Prey_ID, proposed_fate, cut_time = proposed_cut_time, pike = inferred_pike,
                 cut_source = "proposed")]
decisions_file <- file.path(paths$encounters, "muddyfoot_fate_decisions.csv")
if (file.exists(decisions_file)) {
  dec <- fread(decisions_file, colClasses = "character")
  if (!"final_pike" %in% names(dec)) dec[, final_pike := NA_character_]
  dec <- dec[!is.na(final_fate) & final_fate != "",
             .(Prey_ID, final_fate,
               final_cut_time = as.POSIXct(fifelse(final_cut_time == "", NA_character_, final_cut_time), tz = tz),
               final_pike = fifelse(final_pike == "", NA_character_, final_pike))]
  stopifnot("Unknown pike in muddyfoot_fate_decisions.csv" =
              all(na.omit(dec$final_pike) %in% names(tels$pike)))
  stopifnot("Unknown fish in muddyfoot_fate_decisions.csv" = all(dec$Prey_ID %in% cuts$Prey_ID))
  cuts[dec, on = "Prey_ID", `:=`(proposed_fate = i.final_fate, cut_time = i.final_cut_time,
                                 pike = i.final_pike, cut_source = "decision")]
  message(sum(cuts$cut_source == "decision"), " fates from muddyfoot_fate_decisions.csv")
} else {
  message("No muddyfoot_fate_decisions.csv: using proposed cut times, not yet checked by hand")
}
setnames(cuts, "proposed_fate", "fate")

## 6.2 Encounter tables without data after the cut ----
analysis_distances <- merge(all_distances, cuts[, .(Prey_ID, cut_t = as.numeric(cut_time))], by = "Prey_ID")
analysis_distances <- analysis_distances[is.na(cut_t) | t < cut_t][, cut_t := NULL]
message(sprintf("Removed %d of %d prey-pike time points after cut times",
                nrow(all_distances) - nrow(analysis_distances), nrow(all_distances)))

daily_prey_analysis <- daily_prey_encounters(analysis_distances, encounter_distances_m,
                                             grid_interval_s, event_break_min)
daily_pair_analysis <- daily_pair_encounters(analysis_distances, encounter_distances_m,
                                             grid_interval_s, event_break_min)
daily_prey_analysis <- merge(daily_prey_analysis, prey_trt, by = "Prey_ID")
daily_pair_analysis <- merge(merge(daily_pair_analysis, prey_trt, by = "Prey_ID"), pike_trt, by = "Pred_ID")
setorder(daily_prey_analysis, Prey_ID, Date); setorder(daily_pair_analysis, Prey_ID, Pred_ID, Date)
fwrite(daily_prey_analysis, file.path(paths$encounters, "muddyfoot_daily_prey_encounters_analysis.csv"))
fwrite(daily_pair_analysis, file.path(paths$encounters, "muddyfoot_daily_pair_encounters_analysis.csv"))

# The same by hour and period of the day (night, dawn, day, dusk), for the
# time-of-day models
hourly_prey_analysis <- hourly_prey_encounters(analysis_distances, encounter_distances_m, grid_interval_s)
hourly_prey_analysis <- merge(hourly_prey_analysis, prey_trt, by = "Prey_ID")
setorder(hourly_prey_analysis, Prey_ID, Date, hour, period)
fwrite(hourly_prey_analysis, file.path(paths$encounters, "muddyfoot_hourly_prey_encounters_analysis.csv"))

## 6.3 Encounter rate per prey fish ----
# Sums over days of time close, events and paired tracking hours, and the
# rates per paired tracking hour. Body size is added for models in script 07.
rate_cols <- grep("^(close_min|conf_close_min|n_events)_", names(daily_prey_analysis), value = TRUE)
prey_rates <- daily_prey_analysis[, c(list(days_tracked = .N, tracked_h = sum(tracked_h),
                                           pike_tracked_h = sum(pike_tracked_h)),
                                      lapply(.SD, sum)),
                                  by = .(Prey_ID, Species, prey_treatment), .SDcols = rate_cols]
for (cl in rate_cols) set(prey_rates, j = paste0(cl, "_per_h"), value = prey_rates[[cl]] / prey_rates$tracked_h)
prey_rates <- merge(prey_rates, fish_info[, .(Prey_ID = individual_ID, weight_g,
                                              total_length_cm)], by = "Prey_ID", all.x = TRUE)
prey_rates <- merge(prey_rates, cuts[, .(Prey_ID, fate, cut_time, cut_source)], by = "Prey_ID", all.x = TRUE)
fwrite(prey_rates, file.path(paths$encounters, "muddyfoot_prey_encounter_rates.csv"))

# Split by pike treatment: time close to control pike and to exposed pike,
# each per hour tracked together with pike of that treatment
pair_cols <- grep("^(close_min|conf_close_min|n_events)_", names(daily_pair_analysis), value = TRUE)
prey_rates_pike_trt <- daily_pair_analysis[, c(list(n_pike = uniqueN(Pred_ID), pair_tracked_h = sum(tracked_h)),
                                               lapply(.SD, sum)),
                                           by = .(Prey_ID, Species, prey_treatment, pike_treatment),
                                           .SDcols = pair_cols]
for (cl in pair_cols) set(prey_rates_pike_trt, j = paste0(cl, "_per_h"),
                          value = prey_rates_pike_trt[[cl]] / prey_rates_pike_trt$pair_tracked_h)
fwrite(prey_rates_pike_trt, file.path(paths$encounters, "muddyfoot_prey_encounter_rates_by_pike_treatment.csv"))

## 6.4 Fate as time to event ----
# Start: the first time the prey was tracked together with a pike. End: the
# cut time for fish with an event, otherwise the end of tracking (censored).
# event: predation (recovered evidence or telemetry-inferred), mortality
# (found dead or telemetry-inferred), or none.
starts <- all_distances[, .(start_time = as_time(min(t))), by = Prey_ID]
tte <- merge(cuts, starts, by = "Prey_ID")
tte <- merge(tte, fate[, .(Prey_ID, Species, prey_treatment, track_end)], by = "Prey_ID")
setnames(tte, "pike", "inferred_pike")
tte <- merge(tte, pike_trt[, .(inferred_pike = Pred_ID, pike_treatment)], by = "inferred_pike", all.x = TRUE)
tte[, event := fcase(grepl("predat", fate) & !grepl("possible", fate), "predation",
                     grepl("mortality|found dead", fate), "mortality",
                     default = "none")]
tte[, end_time := fifelse(event != "none" & !is.na(cut_time), cut_time, track_end)]
tte[, `:=`(days = as.numeric(difftime(end_time, start_time, units = "days")),
           event_timed = event != "none" & !is.na(cut_time))]
setcolorder(tte, c("Prey_ID", "Species", "prey_treatment", "fate", "event", "event_timed",
                   "start_time", "end_time", "days", "inferred_pike", "pike_treatment"))
fwrite(tte, file.path(paths$encounters, "muddyfoot_fate_time_to_event.csv"), dateTimeAs = "write.csv")

message("\nFates by species and treatment (event = predation or mortality):")
print(dcast(tte[, .N, by = .(Species, prey_treatment, event)],
            Species + prey_treatment ~ event, value.var = "N", fill = 0))
message("\nEncounter rate at the main distance, per fish (median and range):")
main_rate <- paste0("close_min_", main_lab, "_per_h")
print(prey_rates[, .(n_fish = .N, tracked_h_median = round(median(tracked_h)),
                     close_min_per_h_median = round(median(get(main_rate)), 2),
                     close_min_per_h_range = paste(round(range(get(main_rate)), 2), collapse = "-")),
                 by = .(Species, prey_treatment)])

rm(all_distances, analysis_distances); invisible(gc())
writeLines(capture.output(sessionInfo()), file.path(paths$logs, "04b_muddyfoot_sessionInfo.txt"))
