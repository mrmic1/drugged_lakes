#==============================================================================
# Lake Cow Paradise - Separate movement models for day and night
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
#      same method as scripts 03 and 05, including the checks that the fit
#      reached the best values (several at once, in parallel). Each
#      model is saved as soon as it is done, so rerunning the script skips
#      models already fitted for the same data.
#   4. Combines the models by species and phase and writes a summary table.
#   5. Optional: variogram plots of some fish to check the model fits.
#
# A day track has a gap every night (and a night track a gap every day). The
# models allow for uneven gaps, so this needs no special handling.
#
# Run from the project folder:
#   Rscript r_scripts/cow_paradise/06_cow_ctmm_day_night.R
#==============================================================================

library(data.table)
library(ctmm)
library(parallel)
source("R/ctmm_fit_functions.R")

Sys.setenv(TZ = "Europe/Stockholm")
tz <- "Europe/Stockholm"

#==============================================================================
# 0. PATHS AND SETTINGS
#==============================================================================

telem_path         <- "./data/telem_obj/cow_paradise/"
save_ctmm_path     <- "./data/ctmm_fits/"
output_path        <- "./outputs/cow_paradise/"
log_path           <- "./outputs/cow_paradise/logs/"
figure_path        <- "./figures/cow_paradise/ctmm_fits_06/"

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
variogram_check_ids   <- c("F59895", "F59896", "F59870", "F59846", "F59825", "F59836", "F59878", "F59828")

species_file_names <- c("Northern Pike" = "pike", "Perch" = "perch", "Roach" = "roach")
phases <- c("day", "night")

#==============================================================================
# 1. LOAD DATA AND SPLIT INTO DAY AND NIGHT
#==============================================================================

# Tracking objects from script 05. Each position carries the day/night label
# from script 01 (column time_of_day), and the species and treatment.
tels_05 <- unlist(lapply(unname(species_file_names), function(sp) {
  readRDS(paste0(telem_path, sp, "_cow_paradise_tel_thinned_final.rds"))
}), recursive = FALSE)
message("Loaded ", sum(vapply(tels_05, nrow, numeric(1))), " positions for ",
        length(tels_05), " fish (script 05 tracking objects)")

fish <- rbindlist(lapply(names(tels_05), function(id) {
  tel <- tels_05[[id]]
  data.table(individual_ID = id, species = unique(as.character(tel$species)),
             treatment = unique(as.character(tel$treatment)))
}))
stopifnot(
  "A fish has more than one species or treatment" = !anyDuplicated(fish$individual_ID),
  "Species without a file name" = all(fish$species %in% names(species_file_names)),
  "Day/night label missing or unexpected" = all(vapply(tels_05, function(tel)
    !anyNA(tel$time_of_day) && all(tel$time_of_day %in% c("Day", "Night")), logical(1))),
  "Fish do not share one projection" = length(unique(vapply(tels_05, projection, character(1)))) == 1
)
sp_file <- setNames(species_file_names[fish$species], fish$individual_ID)
tel_projection <- projection(tels_05[[1]])

# Positioning error by error group (from script 02, as in scripts 03 and 05)
uere_by_class <- readRDS(paste0(telem_path, "cow_paradise_UERE_classes.rds"))$UERE[, "horizontal"]

split_tel <- function(id) {
  tel <- tels_05[[id]]
  label <- tel$time_of_day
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
            paste0(telem_path, species_file_names[[sp]], "_cow_paradise_tel_", ph, ".rds"))
  }
  message(sp, ": day and night tracking objects saved for ", length(ids), " fish")
}

#==============================================================================
# 2. MOVEMENT MODELS FOR DAY AND NIGHT
#==============================================================================

fit_dir <- function(sp) file.path(save_ctmm_path, paste0("cow_paradise_", sp, "_fits"), day_night_subdir)
for (sp in unique(sp_file)) dir.create(fit_dir(sp), recursive = TRUE, showWarnings = FALSE)
dir.create(log_path, recursive = TRUE, showWarnings = FALSE)
model_file <- function(id, ph, what) file.path(fit_dir(sp_file[[id]]), paste0(id, "_", ph, "_ctmm_", what, ".rds"))

# What a model was fitted to; a rerun refits the model if this has changed
data_info <- function(tel) list(positions = nrow(tel), first = min(tel$t), last = max(tel$t))

# Same method as scripts 03 and 05: fit_ctmm_checked() (R/ctmm_fit_functions.R),
# by maximum likelihood and AICc. The fish's full-track model from script 05
# is used as one extra starting point.
fit_one <- function(task) {
  start <- Sys.time()
  result <- tryCatch({
    starts <- if (file.exists(task$start_file)) list(full_track = readRDS(task$start_file)) else list()
    fit <- fit_ctmm_checked(task$tel, starts)
    saveRDS(fit[c("comparison", "searches", "checks")], task$check_file)
    saveRDS(fit$model, task$best_file)
    unlink(task$old_selection_file)
    saveRDS(task$info, task$info_file)
    list(success = TRUE, error = NA_character_, converged = fit$checks$converged)
  }, error = function(e) list(success = FALSE, error = conditionMessage(e), converged = NA))
  data.frame(individual_ID = task$id, phase = task$phase, success = result$success,
             error = result$error, converged = result$converged, positions = nrow(task$tel),
             minutes = round(as.numeric(difftime(Sys.time(), start, units = "mins")), 2),
             finished = format(Sys.time(), "%Y-%m-%d %H:%M:%S"))
}

to_model <- phase_table[modelled == TRUE]
tasks <- lapply(seq_len(nrow(to_model)), function(i) {
  id <- to_model$individual_ID[i]; ph <- to_model$phase[i]
  tel <- tels_split[[id]][[ph]]
  list(id = id, phase = ph, tel = tel, info = data_info(tel),
       best_file = model_file(id, ph, "best_fit"), check_file = model_file(id, ph, "fit_check"),
       old_selection_file = model_file(id, ph, "selection"),
       start_file = file.path(save_ctmm_path, paste0("cow_paradise_", sp_file[[id]], "_fits"),
                              paste0(id, "_ctmm_best_fit.rds")),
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
  invisible(clusterEvalQ(cl, {library(ctmm); source("R/ctmm_fit_functions.R")}))
  fit_log <- rbindlist(clusterApplyLB(cl, unname(tasks), fit_one))
  stopCluster(cl)
  # New log name: the old log has no column for the checks
  fit_log_file <- paste0(log_path, "06_cow_day_night_fit_log_checked.csv")
  fwrite(fit_log, fit_log_file, append = file.exists(fit_log_file))
  message("Fitted: ", sum(fit_log$success), " of ", nrow(fit_log), " models")
  if (any(!fit_log$success)) {
    warning("ctmm fitting failed for: ",
            paste0(fit_log[success == FALSE, paste0(individual_ID, " ", phase, " (", error, ")")],
                   collapse = "; "))
  }
  if (any(fit_log$converged %in% FALSE)) {
    warning("Fitted, but did not pass every check (see <ID>_<phase>_ctmm_fit_check.rds): ",
            paste(fit_log[converged %in% FALSE, paste(individual_ID, phase)], collapse = ", "))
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
    if (length(ids) == 0) next
    fitted_ids <- ids[file.exists(vapply(ids, model_file, character(1), ph = ph, what = "best_fit"))]
    best_models <- setNames(lapply(fitted_ids, function(id) readRDS(model_file(id, ph, "best_fit"))), fitted_ids)
    # Fits made before the checks were added have no check file (NA in the table)
    fit_checks  <- setNames(lapply(fitted_ids, function(id) {
      f <- model_file(id, ph, "fit_check")
      if (file.exists(f)) readRDS(f) else NULL
    }), fitted_ids)
    saveRDS(best_models, file.path(fit_dir(spf), paste0("cow_paradise_", spf, "_", ph, "_best_models.rds")))
    saveRDS(fit_checks, file.path(fit_dir(spf), paste0("cow_paradise_", spf, "_", ph, "_all_fit_checks.rds")))
    stopifnot("A model's projection differs from the tracking objects" =
                all(vapply(best_models, function(m) m@info$projection, character(1)) == tel_projection))
    for (id in fitted_ids) {
      m <- best_models[[id]]
      s <- summary(m, units = FALSE)   # SI units: m, m^2, s
      model_rows[[paste(id, ph)]] <- data.table(
        individual_ID = id, species = sp, treatment = fish[individual_ID == id, treatment],
        phase = ph, positions = nrow(tels_split[[id]][[ph]]), model = s$name, AICc = m$AICc,
        fit_checks_passed = if (is.null(fit_checks[[id]])) NA else fit_checks[[id]]$checks$converged,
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
fwrite(model_summary, paste0(output_path, "06_cow_day_night_model_summary.csv"))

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

writeLines(capture.output(sessionInfo()), paste0(log_path, "06_cow_sessionInfo.txt"))
message("\n=== Script 06 complete ===")
