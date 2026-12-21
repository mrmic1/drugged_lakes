#==============================================================================
# Lake Muddyfoot - Movement models (ctmm) for each fish, full tracks
#==============================================================================
# What this script does:
#   1. Loads the thinned positions from script 02, checks fish IDs, species
#      and treatment, and converts them to ctmm tracking objects with the
#      positioning error estimated in script 02.
#   2. Saves the tracking objects for each species.
#   3. Fits a movement model to each fish (several fish at once, in
#      parallel), with checks that the fit really reached the best values
#      (see R/ctmm_fit_functions.R). Each fish is saved as soon as it is done,
#      so if the run stops, rerunning the script skips the fish already fitted.
#   4. Combines the fits by species and writes a table of the chosen models.
#   5. Optional: diagnostic plots.
#
# These models use each fish's full track, including any positions after it
# died or was eaten; they are used by scripts 04a and 04b to detect encounters and
# predation. Script 05 refits the models after those positions are removed.
#
# Run from the project folder:  Rscript r_scripts/muddyfoot/03_muddyfoot_ctmm_models.R
#==============================================================================

library(data.table)
library(ctmm)
library(parallel)
source("R/ctmm_fit_functions.R")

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
# data/ctmm_fits/muddyfoot_<species>_fits/03_full_tracks/.
# They are used by 04a and 04b (encounter / predation detection). Script 05 refits the
# models after removing post-mortality and post-predation positions and saves
# those refits in data/ctmm_fits/muddyfoot_<species>_fits/; they are used by
# 08-10. The sub-folder keeps 05 from overwriting these fits, and is excluded
# from git (data/.gitignore).
fits_subdir <- "03_full_tracks"

# Parallel fitting  ------------------------------------------
# The script never uses more than half of the computer's cores, whatever
# max_cores is set to, so the computer stays usable during the run.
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

# Check fish IDs, species and treatment  -----------------------
# Fish expected: all tagged fish in this lake, minus those removed in script 01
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
    # ctmm reads GPS.fix.type as the location class.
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

# Map projection ------------------------------------------------------------
# All fish use one flat map projection, centred on the middle of all
# positions. The models inherit it, so pike and prey are in the same
# coordinates when distances between them are calculated in script 04a.
projection(muddyfoot_tels) <- ctmm::median(muddyfoot_tels)
stopifnot("Fish do not share one projection" =
            length(unique(vapply(muddyfoot_tels, projection, character(1)))) == 1)
stopifnot("Telemetry IDs differ from 03_sub" =
            setequal(names(muddyfoot_tels), observed$individual_ID))
tel_projection <- projection(muddyfoot_tels[[1]])

message("Telemetry objects created for ", length(muddyfoot_tels), " fish")
message("Projection: ", tel_projection)

# Positioning error -----------------------------------------------------------
# The positioning error (UERE) was estimated from the reference tag in script
# 02, separately for each error group (receivers used x week). Each position
# gets the error of its own group, scaled by its HPE.
# This file only works with tracking data that has the error-group column;
# applied to data without it, ctmm gives a wrong error without warning.
muddyfoot_UERE <- readRDS(paste0(save_telem_path, "muddyfoot/muddyfoot_UERE_classes.rds"))
print(summary(muddyfoot_UERE))

# Every class in the fish data must have a reference-tag estimate
tel_classes <- unique(unlist(lapply(muddyfoot_tels, function(tel) as.character(tel$class))))
missing_classes <- setdiff(tel_classes, rownames(muddyfoot_UERE$UERE))
if (length(missing_classes) > 0) {
  stop("No reference-tag UERE for error class(es): ", paste(missing_classes, collapse = ", "))
}

# The errors are given to ctmm as fixed values measured on the reference tag.
# Otherwise ctmm would re-estimate the error separately for every fish, which
# is very slow and could mistake small real movements for error, so that the
# error would differ between fish and treatments. With fixed values every
# fish has the same error model. The models still account for this error
# (ctmm(error = TRUE) below).
# Each fish gets only the groups it has (fish tracked for less than 6 weeks
# do not have every weekly group).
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

# Fit one fish with fit_ctmm_checked() (R/ctmm_fit_functions.R): OU and OUF
# models are searched from several starting points, compared by AICc, and
# checked. The best model and the check results (model comparison and checks)
# are saved immediately, so a stopped run loses at most the fish being fitted.
# Models are fitted by maximum likelihood (ML) rather than ctmm's default
# (pHREML) because it is faster. With thousands of positions per fish the two
# give practically the same result, and these models are only used to
# calculate distances in script 04a.
fit_one_fish <- function(task) {
  start <- Sys.time()
  result <- tryCatch({
    fit <- fit_ctmm_checked(task$tel)
    saveRDS(fit[c("comparison", "searches", "checks")],
            file.path(task$out_dir, paste0(task$id, "_ctmm_fit_check.rds")))
    saveRDS(fit$model, file.path(task$out_dir, paste0(task$id, "_ctmm_best_fit.rds")))
    # Old candidate list from the method used before the checks were added
    unlink(file.path(task$out_dir, paste0(task$id, "_ctmm_selection.rds")))
    list(success = TRUE, error = NA_character_, converged = fit$checks$converged)
  }, error = function(e) list(success = FALSE, error = conditionMessage(e), converged = NA))
  data.frame(individual_ID = task$id, success = result$success, error = result$error,
             converged = result$converged,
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
  invisible(clusterEvalQ(cl, {library(ctmm); source("R/ctmm_fit_functions.R")}))
  # clusterApplyLB sends each worker only the fish it is fitting, and hands
  # out the next fish as soon as a worker is free
  fit_log <- rbindlist(clusterApplyLB(cl, tasks, fit_one_fish))
  stopCluster(cl)
  rm(tasks)
  gc()

  fit_log[, species := tel_species[individual_ID]]
  # New log name: the old log has no column for the checks
  fit_log_file <- paste0(log_path, "03_muddyfoot_fit_log_checked.csv")
  fwrite(fit_log, fit_log_file, append = file.exists(fit_log_file))
  message("Fitted: ", sum(fit_log$success), " of ", nrow(fit_log), " fish; total ",
          round(sum(fit_log$minutes) / 60, 1), " worker-hours")
  if (any(!fit_log$success)) {
    warning("ctmm fitting failed for: ",
            paste0(fit_log[success == FALSE, paste0(individual_ID, " (", error, ")")], collapse = "; "))
  }
  if (any(fit_log$converged %in% FALSE)) {
    warning("Fitted, but did not pass every check (see <ID>_ctmm_fit_check.rds): ",
            paste(fit_log[converged %in% FALSE, individual_ID], collapse = ", "))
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
  # Fits made before the checks were added have no check file (NA in the table)
  fit_checks <- setNames(lapply(fitted_ids, function(id) {
    f <- file.path(out_dir, paste0(id, "_ctmm_fit_check.rds"))
    if (file.exists(f)) readRDS(f) else NULL
  }), fitted_ids)

  saveRDS(best_models, file.path(out_dir, paste0("muddyfoot_", species_file_names[[sp]], "_best_models.rds")))
  saveRDS(fit_checks, file.path(out_dir, paste0("muddyfoot_", species_file_names[[sp]], "_all_fit_checks.rds")))
  all_fit_projections <- c(all_fit_projections,
                           vapply(best_models, function(m) m@info$projection, character(1)))

  for (id in fitted_ids) {
    m <- best_models[[id]]
    s <- summary(m, units = FALSE)   # SI units: m, m^2, s
    model_rows[[id]] <- data.table(
      individual_ID = id, species = sp,
      treatment = observed[individual_ID == id, treatment],
      model = s$name, method = m$method, AICc = m$AICc,
      fit_checks_passed = if (is.null(fit_checks[[id]])) NA else fit_checks[[id]]$checks$converged,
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

# Checks ----------------------------------------------------------------------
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
