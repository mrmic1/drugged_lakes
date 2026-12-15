#==============================================================================
# Lake Muddyfoot - Separate movement models for day and night
#==============================================================================
# Why: many fish use one area by day and another by night. A single model for
# the whole track cannot describe this daily shift, so here each fish gets one
# model for its daytime positions and one for its night-time positions. These
# allow day and night movement and space use to be compared. The full-track
# models from script 05 are kept as they are and are not changed here.
#
# What this script does:
#   1. Splits each fish's track from script 05 into day and night, using the
#      day/night label from script 01 (day = sunrise to sunset for that date
#      at the lake centre; night = all other times, including twilight).
#   2. Saves the day and night tracking objects for each species.
#   3. Fits a movement model to each fish's day track and night track, with the
#      same settings as scripts 03 and 05 (several at once, in parallel). Each
#      model is saved as soon as it is done, so rerunning the script skips
#      models already fitted for the same data.
#   4. Combines the models by species and phase and writes a summary table.
#   5. Optional: variogram plots of some fish to check the model fits.
#
# A day track has a gap every night (and a night track a gap every day). The
# models allow for uneven gaps, so this needs no special handling.
#
# Run from the project folder:
#   Rscript r_scripts/muddyfoot/06_muddyfoot_ctmm_day_night.R
#==============================================================================

library(data.table)
library(ctmm)
library(parallel)

Sys.setenv(TZ = "Europe/Stockholm")
tz <- "Europe/Stockholm"

#==============================================================================
# 0. PATHS AND SETTINGS
#==============================================================================

filtered_data_path <- "./data/tracks_filtered/muddyfoot/"
telem_path         <- "./data/telem_obj/muddyfoot/"
save_ctmm_path     <- "./data/ctmm_fits/"
output_path        <- "./outputs/muddyfoot/"
log_path           <- "./outputs/muddyfoot/logs/"
figure_path        <- "./figures/muddyfoot/ctmm_fits_06/"

# Day and night models go in this sub-folder of each species' fit folder
day_night_subdir <- "day_night"

# A fish needs at least this many positions in a phase to be modelled
# (1000 positions is about 8 hours of tracking at one position every 30 s)
min_positions_per_phase <- 1000

# Parallel fitting: never more than half of the computer's cores
max_cores     <- 16
reserve_cores <- 2

# Restart behaviour: TRUE = skip a model already fitted to the same positions
skip_existing_fits <- TRUE

# Variogram check plots (day and night, model over data) for these fish
make_variogram_checks <- TRUE
variogram_check_ids   <- c("F59880", "F59885", "F59697", "F59727", "F59729", "F59710", "F59683")

species_file_names <- c("Northern Pike" = "pike", "Perch" = "perch", "Roach" = "roach")
phases <- c("day", "night")

#==============================================================================
# 1. LOAD DATA AND SPLIT INTO DAY AND NIGHT
#==============================================================================

muddyfoot_sub <- readRDS(paste0(filtered_data_path, "05_muddyfoot_sub.rds"))
setDT(muddyfoot_sub)
message("Loaded ", nrow(muddyfoot_sub), " positions for ",
        uniqueN(muddyfoot_sub$individual_ID), " fish (05_muddyfoot_sub.rds)")
stopifnot("Day/night label missing or unexpected" =
            !anyNA(muddyfoot_sub$time_of_day) && all(muddyfoot_sub$time_of_day %in% c("Day", "Night")))

fish <- unique(muddyfoot_sub[, .(individual_ID, species, treatment)])
stopifnot("A fish has more than one species or treatment" = !anyDuplicated(fish$individual_ID),
          "Species without a file name" = all(fish$species %in% names(species_file_names)))
sp_file <- setNames(species_file_names[fish$species], fish$individual_ID)

# Tracking objects from script 05 (same positions as 05_muddyfoot_sub.rds)
tels_05 <- unlist(lapply(unname(species_file_names), function(sp) {
  readRDS(paste0(telem_path, sp, "_muddyfoot_tel_thinned_final.rds"))
}), recursive = FALSE)
n_sub <- muddyfoot_sub[, .N, by = individual_ID]
stopifnot(
  "Tracking objects differ in fish from 05_sub" = setequal(names(tels_05), fish$individual_ID),
  "Tracking objects differ in positions from 05_sub; rerun script 05" =
    all(vapply(n_sub$individual_ID, function(id) nrow(tels_05[[id]]), numeric(1)) == n_sub$N),
  "Fish do not share one projection" = length(unique(vapply(tels_05, projection, character(1)))) == 1
)
tel_projection <- projection(tels_05[[1]])

# Positioning error by error group (from script 02, as in scripts 03 and 05)
uere_by_class <- readRDS(paste0(telem_path, "muddyfoot_UERE_classes.rds"))$UERE[, "horizontal"]

# Day/night label for each position of each tracking object, matched by time
setkey(muddyfoot_sub, individual_ID, timestamp)
stopifnot("Two positions of one fish share a time" =
            !anyDuplicated(muddyfoot_sub[, .(individual_ID, timestamp)]))

split_tel <- function(id) {
  tel <- tels_05[[id]]
  label <- muddyfoot_sub[.(id, tel$timestamp), time_of_day]
  stopifnot("A position has no day/night label" = !anyNA(label))
  out <- lapply(c(day = "Day", night = "Night"), function(lab) {
    part <- tel[label == lab, ]
    if (nrow(part) == 0) return(part)
    part$class <- droplevels(part$class)
    uere(part) <- uere_by_class[levels(part$class)]
    part
  })
  stopifnot("Day and night positions do not add up to the track" =
              nrow(out$day) + nrow(out$night) == nrow(tel))
  out
}
tels_split <- lapply(setNames(fish$individual_ID, fish$individual_ID), split_tel)
rm(tels_05)
invisible(gc())

# Positions and tracked span per fish and phase
phase_table <- rbindlist(lapply(names(tels_split), function(id) {
  rbindlist(lapply(phases, function(ph) {
    tel <- tels_split[[id]][[ph]]
    data.table(individual_ID = id, phase = ph, positions = nrow(tel),
               first_position = if (nrow(tel)) min(tel$timestamp) else as.POSIXct(NA, tz = tz),
               last_position  = if (nrow(tel)) max(tel$timestamp) else as.POSIXct(NA, tz = tz))
  }))
}))
phase_table <- merge(fish, phase_table, by = "individual_ID")
phase_table[, modelled := positions >= min_positions_per_phase]
setorder(phase_table, species, individual_ID, phase)

stopifnot(
  "Error variance does not match the group UERE" =
    all(vapply(unlist(tels_split, recursive = FALSE), function(tel) {
      nrow(tel) == 0 || isTRUE(all.equal(unname(tel$VAR.xy),
                                         unname((uere_by_class[as.character(tel$class)] * tel$HDOP)^2 / 2)))
    }, logical(1))),
  "Projection changed" = all(vapply(unlist(tels_split, recursive = FALSE), function(tel)
    nrow(tel) == 0 || projection(tel) == tel_projection, logical(1)))
)

message("\n=== Positions by species and phase ===")
print(phase_table[, .(fish = .N, min_positions = min(positions), median_positions = median(positions),
                      modelled = sum(modelled)), by = .(species, phase)])
if (any(!phase_table$modelled)) {
  message("Not modelled (fewer than ", min_positions_per_phase, " positions):")
  print(phase_table[modelled == FALSE, .(individual_ID, species, phase, positions)])
}

# Save the day and night tracking objects for each species
for (sp in names(species_file_names)) {
  ids <- sort(fish[species == sp, individual_ID])
  for (ph in phases) {
    saveRDS(lapply(tels_split[ids], `[[`, ph),
            paste0(telem_path, species_file_names[[sp]], "_muddyfoot_tel_", ph, ".rds"))
  }
  message(sp, ": day and night tracking objects saved for ", length(ids), " fish")
}

#==============================================================================
# 2. MOVEMENT MODELS FOR DAY AND NIGHT
#==============================================================================

fit_dir <- function(sp) file.path(save_ctmm_path, paste0("muddyfoot_", sp, "_fits"), day_night_subdir)
for (sp in unique(sp_file)) dir.create(fit_dir(sp), recursive = TRUE, showWarnings = FALSE)
dir.create(log_path, recursive = TRUE, showWarnings = FALSE)
model_file <- function(id, ph, what) file.path(fit_dir(sp_file[[id]]), paste0(id, "_", ph, "_ctmm_", what, ".rds"))

# What a model was fitted to; a rerun refits the model if this has changed
data_info <- function(tel) list(positions = nrow(tel), first = min(tel$t), last = max(tel$t))

# Same settings as scripts 03 and 05: initial guess with location error, then
# model selection by maximum likelihood and AICc
fit_one <- function(task) {
  start <- Sys.time()
  result <- tryCatch({
    guess <- ctmm::ctmm.guess(task$tel, CTMM = ctmm::ctmm(error = TRUE), interactive = FALSE)
    selection <- ctmm::ctmm.select(task$tel, CTMM = guess, method = "ML", IC = "AICc", verbose = TRUE)
    saveRDS(selection, task$selection_file)
    saveRDS(selection[[1]], task$best_file)
    saveRDS(task$info, task$info_file)
    list(success = TRUE, error = NA_character_)
  }, error = function(e) list(success = FALSE, error = conditionMessage(e)))
  data.frame(individual_ID = task$id, phase = task$phase, success = result$success,
             error = result$error, positions = nrow(task$tel),
             minutes = round(as.numeric(difftime(Sys.time(), start, units = "mins")), 2),
             finished = format(Sys.time(), "%Y-%m-%d %H:%M:%S"))
}

to_model <- phase_table[modelled == TRUE]
tasks <- lapply(seq_len(nrow(to_model)), function(i) {
  id <- to_model$individual_ID[i]; ph <- to_model$phase[i]
  tel <- tels_split[[id]][[ph]]
  list(id = id, phase = ph, tel = tel, info = data_info(tel),
       best_file = model_file(id, ph, "best_fit"), selection_file = model_file(id, ph, "selection"),
       info_file = model_file(id, ph, "data_info"))
})
names(tasks) <- paste(to_model$individual_ID, to_model$phase, sep = "_")

already_fitted <- names(tasks)[vapply(tasks, function(task) {
  file.exists(task$best_file) && file.exists(task$info_file) &&
    identical(readRDS(task$info_file), task$info)
}, logical(1))]
if (skip_existing_fits && length(already_fitted) > 0) {
  message("Skipping ", length(already_fitted), " models already fitted to the same positions")
  tasks <- tasks[setdiff(names(tasks), already_fitted)]
}
# Largest first, so the longest fits start early
tasks <- tasks[order(-vapply(tasks, function(task) nrow(task$tel), numeric(1)))]

n_cores <- max(1, min(max_cores, floor(detectCores() / 2), detectCores() - reserve_cores))
if (length(tasks) > 0) {
  message("\n=== Fitting ", length(tasks), " models on ", min(n_cores, length(tasks)), " of ",
          detectCores(), " cores (", format(Sys.time(), "%Y-%m-%d %H:%M"), ") ===")
  cl <- makeCluster(min(n_cores, length(tasks)))
  invisible(clusterEvalQ(cl, library(ctmm)))
  fit_log <- rbindlist(clusterApplyLB(cl, unname(tasks), fit_one))
  stopCluster(cl)
  fit_log_file <- paste0(log_path, "06_muddyfoot_day_night_fit_log.csv")
  fwrite(fit_log, fit_log_file, append = file.exists(fit_log_file))
  message("Fitted: ", sum(fit_log$success), " of ", nrow(fit_log), " models")
  if (any(!fit_log$success)) {
    warning("ctmm fitting failed for: ",
            paste0(fit_log[success == FALSE, paste0(individual_ID, " ", phase, " (", error, ")")],
                   collapse = "; "))
  }
}
rm(tasks)
invisible(gc())

#==============================================================================
# 3. COMBINE MODELS BY SPECIES AND PHASE, AND SUMMARISE
#==============================================================================

ci_value <- function(ci, prefix, col = "est") {
  row <- grep(prefix, rownames(ci), fixed = TRUE)
  if (length(row) == 0) NA_real_ else ci[row[1], col]
}

model_rows <- list()
for (sp in names(species_file_names)) {
  spf <- species_file_names[[sp]]
  for (ph in phases) {
    ids <- sort(phase_table[species == sp & phase == ph & modelled == TRUE, individual_ID])
    fitted_ids <- ids[file.exists(vapply(ids, model_file, character(1), ph = ph, what = "best_fit"))]
    best_models <- setNames(lapply(fitted_ids, function(id) readRDS(model_file(id, ph, "best_fit"))), fitted_ids)
    selections  <- setNames(lapply(fitted_ids, function(id) readRDS(model_file(id, ph, "selection"))), fitted_ids)
    saveRDS(best_models, file.path(fit_dir(spf), paste0("muddyfoot_", spf, "_", ph, "_best_models.rds")))
    saveRDS(selections, file.path(fit_dir(spf), paste0("muddyfoot_", spf, "_", ph, "_all_selections.rds")))
    stopifnot("A model's projection differs from the tracking objects" =
                all(vapply(best_models, function(m) m@info$projection, character(1)) == tel_projection))
    for (id in fitted_ids) {
      m <- best_models[[id]]
      s <- summary(m, units = FALSE)   # SI units: m, m^2, s
      model_rows[[paste(id, ph)]] <- data.table(
        individual_ID = id, species = sp, treatment = fish[individual_ID == id, treatment],
        phase = ph, positions = nrow(tels_split[[id]][[ph]]), model = s$name, AICc = m$AICc,
        area_m2 = ci_value(s$CI, "area"),
        area_m2_low = ci_value(s$CI, "area", "low"), area_m2_high = ci_value(s$CI, "area", "high"),
        tau_position_h = ci_value(s$CI, "τ[position]") / 3600,
        tau_velocity_s = ci_value(s$CI, "τ[velocity]"),
        speed_m_s = ci_value(s$CI, "speed"))
    }
    message(sp, " ", ph, ": ", length(fitted_ids), " of ", length(ids), " fish have a model")
  }
}
model_summary <- rbindlist(model_rows)
fwrite(model_summary, paste0(output_path, "06_muddyfoot_day_night_model_summary.csv"))

missing_models <- setdiff(phase_table[modelled == TRUE, paste(individual_ID, phase)],
                          model_summary[, paste(individual_ID, phase)])
if (length(missing_models) > 0) {
  warning("No model yet for: ", paste(missing_models, collapse = ", "),
          ". Rerun the script to fit them (finished models are skipped).")
}

if (nrow(model_summary) > 0) {
  message("\n=== Selected models (species x phase) ===")
  print(dcast(model_summary[, .N, by = .(species, phase, model)],
              species + model ~ phase, value.var = "N", fill = 0))
}

#==============================================================================
# 4. VARIOGRAM CHECKS (optional)
#==============================================================================
# For each fish listed in the settings: the day and night variograms (black)
# with the fitted model (red), at lags up to 1 day and up to 2 hours.

if (make_variogram_checks) {
  check_ids <- intersect(variogram_check_ids, model_summary$individual_ID)
  if (length(check_ids) > 0) {
    dir.create(figure_path, recursive = TRUE, showWarnings = FALSE)
    for (id in check_ids) {
      png(paste0(figure_path, "06_", id, "_day_night_variograms.png"), width = 16, height = 11,
          units = "cm", res = 300, pointsize = 7)
      par(mfrow = c(2, 2), mar = c(3.5, 3.5, 2, 0.5), mgp = c(2.2, 0.7, 0))
      for (ph in phases) {
        if (!file.exists(model_file(id, ph, "best_fit"))) { plot.new(); next }
        m  <- readRDS(model_file(id, ph, "best_fit"))
        vg <- variogram(tels_split[[id]][[ph]], dt = 30)   # positions are about 30 s apart
        title_text <- paste0(id, " ", ph, " (", summary(m)$name, ")")
        plot(vg, CTMM = m, col.CTMM = "red", xlim = c(0, 86400), main = paste(title_text, "- lags up to 1 day"))
        plot(vg, CTMM = m, col.CTMM = "red", xlim = c(0, 7200), main = "Lags up to 2 hours")
      }
      dev.off()
    }
    message("Variogram checks saved to ", figure_path)
  }
}

#==============================================================================
# 5. SESSION INFO
#==============================================================================

writeLines(capture.output(sessionInfo()), paste0(log_path, "06_muddyfoot_sessionInfo.txt"))
message("\n=== Script 06 complete ===")
