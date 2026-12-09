#==============================================================================
# Lake Muddyfoot - ctmm movement models on full tracks
#==============================================================================
# Author: Marcus Michelangeli
#
# Steps:
#   1. Load 03_muddyfoot_sub.rds; check fish IDs, species and treatment;
#      build ctmm telemetry objects; set one projection; assign the
#      class-specific location error (fixed at the reference-tag calibration)
#   2. Save the telemetry objects by species (*_tel_thinned.rds)
#   3. Fit a movement model to each fish: ctmm.guess() then ctmm.select()
#      (AICc, ML), in parallel, one fish per worker. Each fish is saved as
#      soon as it is fitted; fish already fitted are skipped on a rerun
#   4. Combine the per-fish fits by species and write a per-fish model table
#   5. Optional: diagnostic plots (PDF)
#   6. Session info
#
# These fits use the FULL tracks (before mortality / predation filtering) and
# are used by 05 for encounter and predation detection. Script 06 refits the
# models after removing post-mortality and post-predation positions.
#
# Inputs:
#   - ./data/tracks_filtered/muddyfoot/03_muddyfoot_sub.rds   (script 02)
#   - ./data/telem_obj/muddyfoot/muddyfoot_UERE_classes.rds  (script 02)
#   - ./data/fish_biometrics/biometric_data.csv              (ID / treatment check)
#   - ./data/fish_biometrics/muddyfoot_exclusions.csv        (ID / treatment check)
#
# Outputs:
#   - ./data/telem_obj/muddyfoot/{pike,perch,roach}_muddyfoot_tel_thinned.rds
#   - ./data/ctmm_fits/muddyfoot_<species>_fits/03_full_tracks/
#       <ID>_ctmm_selection.rds, <ID>_ctmm_best_fit.rds,
#       muddyfoot_<species>_best_models.rds, muddyfoot_<species>_all_selections.rds
#   - ./outputs/muddyfoot/03_muddyfoot_ctmm_model_summary.csv
#   - ./outputs/muddyfoot/logs/03_muddyfoot_fit_log.csv
#   - ./outputs/muddyfoot/logs/03_muddyfoot_sessionInfo.txt
#   - ./figures/muddyfoot/ctmm_fits_03/<species>_ctmm_fits.pdf  (optional)
#
# Run from the project root:  Rscript r_scripts/muddyfoot/03_muddyfoot_ctmm_models.R
#==============================================================================

library(data.table)
library(ctmm)
library(parallel)

Sys.setenv(TZ = "Europe/Stockholm")

#==============================================================================
# 0. PATHS AND SETTINGS
#==============================================================================

filtered_data_path <- "./data/tracks_filtered/muddyfoot/"
save_ctmm_path     <- "./data/ctmm_fits/"
save_telem_path    <- "./data/telem_obj/"
biometrics_path    <- "./data/fish_biometrics/"
output_path        <- "./outputs/muddyfoot/"
log_path           <- "./outputs/muddyfoot/logs/"
figure_path        <- "./figures/muddyfoot/ctmm_fits_03/"

# Full-track fits from this script are saved in their own sub-folder,
# data/ctmm_fits/muddyfoot_<species>_fits/03_full_tracks/ (audit A03-01).
# They are used by 05 (encounter / predation detection). Script 06 refits the
# models after removing post-mortality and post-predation positions and saves
# those refits in data/ctmm_fits/muddyfoot_<species>_fits/; they are used by
# 08-10. The sub-folder keeps 06 from overwriting these fits, and is excluded
# from git (data/.gitignore).
fits_subdir <- "03_full_tracks"

# Parallel fitting (audit A03-07) ------------------------------------------
# Number of fish fitted at the same time. The script uses the SMALLEST of:
#   max_cores, half the machine's cores, and all cores minus reserve_cores.
# It therefore never uses all cores, leaving the computer responsive.
# Each worker holds one fish's data, so memory use scales with n_cores.
max_cores     <- 16
reserve_cores <- 2

# Restart behaviour: TRUE = skip fish whose <ID>_ctmm_best_fit.rds already
# exists (resume a stopped run). Set FALSE to refit every fish (e.g. after
# 03_sub or the error model change; or delete the 03_full_tracks folders).
skip_existing_fits <- TRUE

# Diagnostic plots: one PDF per species with each fish's track and fitted
# model (replaces the interactive plot-and-pause review)
make_fit_plots <- FALSE

species_file_names <- c("Northern Pike" = "pike", "Perch" = "perch", "Roach" = "roach")

#==============================================================================
# 1. LOAD AND PREPARE DATA
#==============================================================================

# Load filtered tracking data -----------------------------------------------
muddyfoot_sub <- readRDS(paste0(filtered_data_path, "03_muddyfoot_sub.rds"))
message("Loaded ", nrow(muddyfoot_sub), " positions for ",
        uniqueN(muddyfoot_sub$individual_ID), " fish")

# Check fish IDs, species and treatment (audit A03-05) -----------------------
# Expected fish: Lake A biometrics minus documented exclusions (as in 02)
biometrics <- fread(paste0(biometrics_path, "biometric_data.csv"))[Lake == "Muddyfoot"]
biometrics[, individual_ID := paste0("F", sub(".*-", "", `Tag Number`))]
exclusions <- fread(paste0(biometrics_path, "muddyfoot_exclusions.csv"))[lake == "Muddyfoot"]
expected <- biometrics[!individual_ID %in% exclusions$individual_ID,
                       .(individual_ID, species = Species, treatment = Treatment)]

observed <- unique(as.data.table(muddyfoot_sub)[, .(individual_ID, species, treatment)])
id_check <- merge(observed, expected, by = "individual_ID", all = TRUE,
                  suffixes = c("_data", "_biometrics"))

stopifnot(
  "A fish has more than one species or treatment" = !anyDuplicated(observed$individual_ID),
  "Fish IDs differ from biometrics minus exclusions" =
    !anyNA(id_check$species_data) && !anyNA(id_check$species_biometrics),
  "Species differs from biometrics" =
    all(id_check$species_data == id_check$species_biometrics),
  "Treatment differs from biometrics" =
    all(id_check$treatment_data == id_check$treatment_biometrics),
  "Species without a file name" = all(observed$species %in% names(species_file_names))
)
message("\n=== Fish by species x treatment (checked against biometrics) ===")
print(dcast(observed[, .N, by = .(species, treatment)], species ~ treatment, value.var = "N"))

# Convert to Movebank format for ctmm package ------------------------------
muddyfoot_movebank <- with(
  muddyfoot_sub,
  data.frame(
    "timestamp" = timestamp,
    "location.long" = Long,
    "location.lat" = Lat,
    "GPS.HDOP" = HDOP,
    "individual-local-identifier" = individual_ID,
    "species" = species,
    "weight" = weight,
    "total_length" = total_length,
    "std_length" = std_length,
    "treatment" = treatment,
    "date" = date,
    "exp_stage" = exp_stage,
    "time_of_day" = time_of_day,
    "found_alive" = found_alive,
    "known_predated" = known_predated,
    "nRxUsed" = nRxUsed,            # receivers used in the position solution
    # Location-error class from script 02 (receivers used x 7-day period;
    # audit A02-01 / A03-02). ctmm reads GPS.fix.type as the location class.
    "GPS.fix.type" = error_class
  )
)
stopifnot("Missing error_class in 03_sub" = !anyNA(muddyfoot_movebank$GPS.fix.type))

rm(muddyfoot_sub)
gc()

# Convert to telemetry object -----------------------------------------------
message("\nConverting to ctmm telemetry objects...")
muddyfoot_tels <- as.telemetry(
  muddyfoot_movebank,
  timezone = "Europe/Stockholm",
  timeformat = "%Y-%m-%d %H:%M:%S",
  projection = NULL,
  datum = "WGS84",
  keep = c("species", "weight", "total_length", "std_length", "treatment",
           "date", "exp_stage", "time_of_day", "found_alive", "known_predated",
           "nRxUsed")
)
rm(muddyfoot_movebank)
gc()

# Projection (audit A03-05) -------------------------------------------------
# Set one projection for all fish, centred on the geometric median of all
# positions (as in 02). All fish share it, and the fits inherit it, so pike and
# prey positions and models are in the same coordinates for distances() in 05.
projection(muddyfoot_tels) <- ctmm::median(muddyfoot_tels)
stopifnot("Fish do not share one projection" =
            length(unique(vapply(muddyfoot_tels, projection, character(1)))) == 1)
stopifnot("Telemetry IDs differ from 03_sub" =
            setequal(names(muddyfoot_tels), observed$individual_ID))
tel_projection <- projection(muddyfoot_tels[[1]])

message("Telemetry objects created for ", length(muddyfoot_tels), " fish")
message("Projection: ", tel_projection)

# Location error (audits A03-02, A03-03) -------------------------------------
# Class-specific UERE fitted on the reference tag in script 02 (one estimate
# per error class). Each position's error variance is
# (UERE of its class x HDOP)^2 / 2.
# Do NOT assign this file to telemetry without the GPS.fix.type (class)
# column: ctmm does not stop, it silently gives a wrong error. The pooled
# muddyfoot_UERE.rds is no longer used here.
muddyfoot_UERE <- readRDS(paste0(save_telem_path, "muddyfoot/muddyfoot_UERE_classes.rds"))
print(summary(muddyfoot_UERE))

# Every class in the fish data must have a reference-tag estimate
tel_classes <- unique(unlist(lapply(muddyfoot_tels, function(tel) as.character(tel$class))))
missing_classes <- setdiff(tel_classes, rownames(muddyfoot_UERE$UERE))
if (length(missing_classes) > 0) {
  stop("No reference-tag UERE for error class(es): ", paste(missing_classes, collapse = ", "))
}

# The class UEREs are assigned as fixed numbers (audit A03-03), not as the
# uere.fit() object. With the object, ctmm treats the calibration only as prior
# information and re-estimates every class error for each fish (12 extra
# parameters per fish): very slow, and the fitted error can absorb fine-scale
# movement and so differ between fish and treatments. Fixed values give every
# fish the same, independently calibrated error model, consistent with the
# script 02 filters. ctmm(error = TRUE) below still includes this error in
# the models.
# Assigned per fish, using only the classes that fish has (ctmm requires one
# value per class present; fish tracked for less than 6 weeks lack some classes).
uere_by_class <- muddyfoot_UERE$UERE[, "horizontal"]
muddyfoot_tels <- lapply(muddyfoot_tels, function(tel) {
  uere(tel) <- uere_by_class[levels(tel$class)]
  tel
})

# Check: each position's error variance uses the UERE of its own class
stopifnot("Error variance does not match the class UERE" =
  all(vapply(muddyfoot_tels, function(tel) {
    expected_var <- (uere_by_class[as.character(tel$class)] * tel$HDOP)^2 / 2
    isTRUE(all.equal(unname(tel$VAR.xy), unname(expected_var)))
  }, logical(1))))
message("Class UERE assigned and checked for ", length(muddyfoot_tels), " fish")

#==============================================================================
# 2. SAVE TELEMETRY OBJECTS BY SPECIES
#==============================================================================
# Species are taken from each object's own `species` value (not list order).

tel_species <- vapply(muddyfoot_tels, function(tel) unique(tel$species), character(1))

for (sp in names(species_file_names)) {
  ids <- sort(names(tel_species)[tel_species == sp])
  saveRDS(muddyfoot_tels[ids],
          paste0(save_telem_path, "muddyfoot/", species_file_names[[sp]], "_muddyfoot_tel_thinned.rds"))
  message(sp, ": ", length(ids), " fish saved")
}

#==============================================================================
# 3. FIT CTMM MODELS (one fish per worker)
#==============================================================================

species_fit_dir <- function(sp) {
  file.path(save_ctmm_path, paste0("muddyfoot_", species_file_names[[sp]], "_fits"), fits_subdir)
}
for (sp in names(species_file_names)) dir.create(species_fit_dir(sp), recursive = TRUE, showWarnings = FALSE)
dir.create(log_path, recursive = TRUE, showWarnings = FALSE)

# Fit one fish: initial guess (with location error), then model selection.
# The selection list and the best model are saved immediately, so a stopped
# run loses at most the fish being fitted.
# ML rather than ctmm's default pHREML, for speed (audit A03-04). These
# full-track fits are used only for distances() in 05; with thousands of
# positions per fish the two methods give practically the same result.
fit_one_fish <- function(task) {
  start <- Sys.time()
  result <- tryCatch({
    guess <- ctmm::ctmm.guess(task$tel, CTMM = ctmm::ctmm(error = TRUE), interactive = FALSE)
    selection <- ctmm::ctmm.select(task$tel, CTMM = guess, method = "ML", IC = "AICc",
                                   verbose = TRUE)
    saveRDS(selection, file.path(task$out_dir, paste0(task$id, "_ctmm_selection.rds")))
    saveRDS(selection[[1]], file.path(task$out_dir, paste0(task$id, "_ctmm_best_fit.rds")))
    list(success = TRUE, error = NA_character_)
  }, error = function(e) list(success = FALSE, error = conditionMessage(e)))
  data.frame(individual_ID = task$id, success = result$success, error = result$error,
             minutes = round(as.numeric(difftime(Sys.time(), start, units = "mins")), 2),
             finished = format(Sys.time(), "%Y-%m-%d %H:%M:%S"))
}

# Tasks: one per fish still to fit, largest first (better load balancing)
tasks <- lapply(names(muddyfoot_tels), function(id) {
  list(id = id, tel = muddyfoot_tels[[id]], out_dir = species_fit_dir(tel_species[[id]]))
})
names(tasks) <- names(muddyfoot_tels)
already_fitted <- names(tasks)[vapply(tasks, function(task) {
  file.exists(file.path(task$out_dir, paste0(task$id, "_ctmm_best_fit.rds")))
}, logical(1))]
if (skip_existing_fits && length(already_fitted) > 0) {
  message("\nSkipping ", length(already_fitted), " fish already fitted: ",
          paste(already_fitted, collapse = ", "))
  tasks <- tasks[setdiff(names(tasks), already_fitted)]
}
tasks <- tasks[order(-vapply(tasks, function(task) nrow(task$tel), numeric(1)))]

rm(muddyfoot_tels)
gc()

n_cores <- max(1, min(max_cores, floor(detectCores() / 2), detectCores() - reserve_cores))
message("\n=== Fitting ", length(tasks), " fish on ", n_cores, " of ", detectCores(),
        " cores (", format(Sys.time(), "%Y-%m-%d %H:%M"), ") ===")

fit_log <- NULL
if (length(tasks) > 0) {
  cl <- makeCluster(min(n_cores, length(tasks)))
  clusterEvalQ(cl, library(ctmm))
  # clusterApplyLB sends each worker only the fish it is fitting, and hands
  # out the next fish as soon as a worker is free
  fit_log <- rbindlist(clusterApplyLB(cl, tasks, fit_one_fish))
  stopCluster(cl)
  rm(tasks)
  gc()

  fit_log[, species := tel_species[individual_ID]]
  fit_log_file <- paste0(log_path, "03_muddyfoot_fit_log.csv")
  fwrite(fit_log, fit_log_file, append = file.exists(fit_log_file))
  message("Fitted: ", sum(fit_log$success), " of ", nrow(fit_log), " fish; total ",
          round(sum(fit_log$minutes) / 60, 1), " worker-hours")
  if (any(!fit_log$success)) {
    warning("ctmm fitting failed for: ",
            paste0(fit_log[success == FALSE, paste0(individual_ID, " (", error, ")")], collapse = "; "))
  }
}

#==============================================================================
# 4. COMBINE FITS BY SPECIES AND SUMMARISE
#==============================================================================
# Built from the saved per-fish files, so fish fitted in earlier (stopped)
# runs are included.

ci_value <- function(ci, prefix, col = "est") {
  row <- grep(prefix, rownames(ci), fixed = TRUE)
  if (length(row) == 0) NA_real_ else ci[row[1], col]
}

model_rows <- list()
all_fit_projections <- character(0)
for (sp in names(species_file_names)) {
  out_dir <- species_fit_dir(sp)
  ids <- sort(names(tel_species)[tel_species == sp])
  best_files <- file.path(out_dir, paste0(ids, "_ctmm_best_fit.rds"))
  fitted_ids <- ids[file.exists(best_files)]

  best_models <- setNames(lapply(fitted_ids, function(id) {
    readRDS(file.path(out_dir, paste0(id, "_ctmm_best_fit.rds")))
  }), fitted_ids)
  selections <- setNames(lapply(fitted_ids, function(id) {
    readRDS(file.path(out_dir, paste0(id, "_ctmm_selection.rds")))
  }), fitted_ids)

  saveRDS(best_models, file.path(out_dir, paste0("muddyfoot_", species_file_names[[sp]], "_best_models.rds")))
  saveRDS(selections, file.path(out_dir, paste0("muddyfoot_", species_file_names[[sp]], "_all_selections.rds")))
  all_fit_projections <- c(all_fit_projections,
                           vapply(best_models, function(m) m@info$projection, character(1)))

  for (id in fitted_ids) {
    m <- best_models[[id]]
    s <- summary(m, units = FALSE)   # SI units: m, m^2, s
    model_rows[[id]] <- data.table(
      individual_ID = id, species = sp,
      treatment = observed[individual_ID == id, treatment],
      model = s$name, method = m$method, AICc = m$AICc,
      n_candidate_models = length(selections[[id]]),
      area_m2 = ci_value(s$CI, "area"),
      area_low_m2 = ci_value(s$CI, "area", "low"), area_high_m2 = ci_value(s$CI, "area", "high"),
      tau_position_h = ci_value(s$CI, "τ[position]") / 3600,
      tau_velocity_s = ci_value(s$CI, "τ[velocity]"),
      speed_m_s = ci_value(s$CI, "speed"),
      dof_area = s$DOF[["area"]], dof_speed = s$DOF[["speed"]]
    )
  }
  message(sp, ": ", length(fitted_ids), " of ", length(ids), " fish fitted")
}
model_summary <- rbindlist(model_rows)

# Checks (audit A03-05) -------------------------------------------------------
missing_fits <- setdiff(observed$individual_ID, model_summary$individual_ID)
if (length(missing_fits) > 0) {
  warning("No ctmm fit for: ", paste(missing_fits, collapse = ", "),
          ". Rerun the script to retry them (fitted fish are skipped).")
}
stopifnot("A fit's projection differs from the telemetry projection" =
            all(all_fit_projections == tel_projection))

dir.create(output_path, recursive = TRUE, showWarnings = FALSE)
fwrite(model_summary, paste0(output_path, "03_muddyfoot_ctmm_model_summary.csv"))

message("\n=== Selected models (species x treatment) ===")
print(dcast(model_summary[, .N, by = .(species, treatment, model)],
            species + model ~ treatment, value.var = "N", fill = 0))

#==============================================================================
# 5. DIAGNOSTIC PLOTS (optional)
#==============================================================================

if (make_fit_plots) {
  dir.create(figure_path, recursive = TRUE, showWarnings = FALSE)
  for (sp in names(species_file_names)) {
    sp_name <- species_file_names[[sp]]
    tels_sp <- readRDS(paste0(save_telem_path, "muddyfoot/", sp_name, "_muddyfoot_tel_thinned.rds"))
    fits_sp <- readRDS(file.path(species_fit_dir(sp), paste0("muddyfoot_", sp_name, "_best_models.rds")))
    pdf(paste0(figure_path, sp_name, "_ctmm_fits.pdf"), width = 8, height = 8)
    for (id in names(fits_sp)) {
      plot(tels_sp[[id]], fits_sp[[id]], error = FALSE,
           main = paste(id, "-", summary(fits_sp[[id]])$name))
    }
    dev.off()
  }
  message("Diagnostic plots saved to ", figure_path)
}

#==============================================================================
# 6. SESSION INFO
#==============================================================================

writeLines(capture.output(sessionInfo()), paste0(log_path, "03_muddyfoot_sessionInfo.txt"))
message("\n=== Script 03 complete ===")
