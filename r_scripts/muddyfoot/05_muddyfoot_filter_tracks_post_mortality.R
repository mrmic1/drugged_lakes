#==============================================================================
# Lake Muddyfoot - Remove tracking after death or predation, and refit models
#==============================================================================
# What this script does:
#   1. Reads each prey fish's cut time from script 04b: the time after which
#      the fish was dead or eaten (predation, or another death with a known
#      time). Positions from the cut time on are removed. Pike are never cut.
#   2. Fish with less than min_hours_before_cut of tracking before their cut
#      time cannot be modelled; they are left out and listed in the cut table.
#   3. Writes the shortened tracks (05_muddyfoot_sub.rds, used by script 07)
#      and the tracking objects for each species (used by 08-10).
#   4. Movement models: a fish that lost no positions has exactly the same
#      data as in script 03, so its 03 model is copied. Only the shortened
#      fish are refitted (several at once, in parallel), with checks that the
#      fit really reached the best values (see R/ctmm_fit_functions.R). Each is
#      saved as soon as it is done, so rerunning the script skips fish already
#      refitted.
#   5. Combines the models by species and writes a table of the chosen models.
#
# The tracking objects are taken from script 03 and only shortened here, so
# the positioning error and the map projection are the same as in 03-04b.
#
# Run from the project folder:
#   Rscript r_scripts/muddyfoot/05_muddyfoot_filter_tracks_post_mortality.R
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

filtered_data_path <- "./data/tracks_filtered/muddyfoot/"
telem_path         <- "./data/telem_obj/muddyfoot/"
save_ctmm_path     <- "./data/ctmm_fits/"
encounters_path    <- "./data/encounters/muddyfoot/"
biometrics_path    <- "./data/fish_biometrics/"
output_path        <- "./outputs/muddyfoot/"
log_path           <- "./outputs/muddyfoot/logs/"
figure_path        <- "./figures/muddyfoot/ctmm_fits_05/"

# Models from script 03 (full tracks) are in this sub-folder of each species'
# fit folder; this script writes its models to the species folder itself,
# data/ctmm_fits/muddyfoot_<species>_fits/, which scripts 08-10 read.
fits_03_subdir <- "03_full_tracks"

# A fish needs at least this much tracking before its cut time to be kept
min_hours_before_cut <- 24

# Parallel fitting: never more than half of the computer's cores
max_cores     <- 3
reserve_cores <- 2

# Restart behaviour: TRUE = skip a shortened fish already refitted for the
# same cut time (resume a stopped run). A changed cut time is always refitted.
skip_existing_fits <- TRUE

# Diagnostic plots of the refitted fish (track and model), one PDF per species
make_fit_plots <- FALSE

species_file_names <- c("Northern Pike" = "pike", "Perch" = "perch", "Roach" = "roach")

#==============================================================================
# 1. LOAD DATA AND CHECK FISH
#==============================================================================

muddyfoot_sub <- readRDS(paste0(filtered_data_path, "03_muddyfoot_sub.rds"))
setDT(muddyfoot_sub)
message("Loaded ", nrow(muddyfoot_sub), " positions for ",
        uniqueN(muddyfoot_sub$individual_ID), " fish (03_muddyfoot_sub.rds)")

# Fish expected: all tagged fish in this lake, minus those removed in script 01
biometrics <- fread(paste0(biometrics_path, "biometric_data.csv"))[Lake == "Muddyfoot"]
biometrics[, individual_ID := paste0("F", sub(".*-", "", `Tag Number`))]
exclusions <- fread(paste0(biometrics_path, "muddyfoot_exclusions.csv"))[lake == "Muddyfoot"]
expected <- biometrics[!individual_ID %in% exclusions$individual_ID,
                       .(individual_ID, species = Species, treatment = Treatment)]

observed <- unique(muddyfoot_sub[, .(individual_ID, species, treatment)])
id_check <- merge(observed, expected, by = "individual_ID", all = TRUE,
                  suffixes = c("_data", "_biometrics"))
stopifnot(
  "A fish has more than one species or treatment" = !anyDuplicated(observed$individual_ID),
  "Fish IDs differ from biometrics minus exclusions" =
    !anyNA(id_check$species_data) && !anyNA(id_check$species_biometrics),
  "Species differs from biometrics" = all(id_check$species_data == id_check$species_biometrics),
  "Treatment differs from biometrics" = all(id_check$treatment_data == id_check$treatment_biometrics),
  "Species without a file name" = all(observed$species %in% names(species_file_names))
)

# Tracking objects and models from script 03 ----------------------------------
tels_03 <- unlist(lapply(unname(species_file_names), function(sp) {
  readRDS(paste0(telem_path, sp, "_muddyfoot_tel_thinned.rds"))
}), recursive = FALSE)
fit_dir_03 <- function(sp) file.path(save_ctmm_path, paste0("muddyfoot_", sp, "_fits"), fits_03_subdir)
fit_dir_out <- function(sp) file.path(save_ctmm_path, paste0("muddyfoot_", sp, "_fits"))
sp_file <- setNames(species_file_names[observed$species], observed$individual_ID)

# The 03 objects must match 03_muddyfoot_sub.rds position for position
n_sub <- muddyfoot_sub[, .N, by = individual_ID]
stopifnot(
  "Tracking objects from 03 differ in fish from 03_sub" = setequal(names(tels_03), observed$individual_ID),
  "Tracking objects from 03 differ in positions from 03_sub; rerun script 03" =
    all(vapply(n_sub$individual_ID, function(id) nrow(tels_03[[id]]), numeric(1)) == n_sub$N),
  "Fish do not share one projection" =
    length(unique(vapply(tels_03, projection, character(1)))) == 1,
  "A fish has no model from script 03" =
    all(file.exists(file.path(fit_dir_03(sp_file[observed$individual_ID]),
                              paste0(observed$individual_ID, "_ctmm_best_fit.rds"))))
)
tel_projection <- projection(tels_03[[1]])

# Positioning error by error group (from script 02, as in script 03)
uere_by_class <- readRDS(paste0(telem_path, "muddyfoot_UERE_classes.rds"))$UERE[, "horizontal"]

#==============================================================================
# 2. CUT TIMES
#==============================================================================
# From script 04b: muddyfoot_fate_time_to_event.csv has one row per prey fish.
# For fish with a timed event (predation or death), end_time is the cut time.
# Times are written in Stockholm time, so they are read as text.

fates <- fread(paste0(encounters_path, "muddyfoot_fate_time_to_event.csv"), colClasses = "character")
stopifnot("Prey in the fate table differ from the tracked prey" =
            setequal(fates$Prey_ID, observed[species != "Northern Pike", individual_ID]))
fates[, cut_time := fifelse(event_timed == "TRUE", as.POSIXct(end_time, tz = tz), as.POSIXct(NA, tz = tz))]
stopifnot("A timed event has no cut time" = !anyNA(fates[event_timed == "TRUE", cut_time]))

cut_table <- muddyfoot_sub[, .(positions_03 = .N, first_position = min(timestamp),
                               last_position = max(timestamp)),
                           by = .(individual_ID, species, treatment)]
cut_table <- merge(cut_table, fates[, .(individual_ID = Prey_ID, fate, event, cut_time)],
                   by = "individual_ID", all.x = TRUE)
cut_table[species == "Northern Pike", `:=`(fate = "predator (not cut)", event = "none")]
cut_table[, positions_kept := vapply(seq_len(.N), function(i) {
  if (is.na(cut_time[i])) positions_03[i]
  else muddyfoot_sub[individual_ID == cut_table$individual_ID[i] & timestamp < cut_table$cut_time[i], .N]
}, numeric(1))]
cut_table[, hours_before_cut := fifelse(is.na(cut_time), NA_real_,
                                        as.numeric(difftime(cut_time, first_position, units = "hours")))]
cut_table[, status := fcase(
  is.na(cut_time) | positions_kept == positions_03, "unchanged (03 model copied)",
  hours_before_cut < min_hours_before_cut, "left out (too little tracking before cut)",
  default = "shortened (refitted)")]
setorder(cut_table, species, individual_ID)

fwrite(cut_table, paste0(output_path, "05_muddyfoot_cut_table.csv"), dateTimeAs = "write.csv")
message("\n=== Fish by status ===")
print(cut_table[, .N, by = .(species, status)])
message("\nShortened or left out:")
print(cut_table[status != "unchanged (03 model copied)",
                .(individual_ID, species, treatment, fate, cut = format(cut_time, "%d %b %H:%M"),
                  hours_before_cut = round(hours_before_cut, 1), positions_03, positions_kept, status)])

kept_ids    <- cut_table[status != "left out (too little tracking before cut)", individual_ID]
refit_ids   <- cut_table[status == "shortened (refitted)", individual_ID]
copied_ids  <- cut_table[status == "unchanged (03 model copied)", individual_ID]

#==============================================================================
# 3. SHORTENED TRACKS AND TRACKING OBJECTS
#==============================================================================

cut_lookup <- cut_table[, .(individual_ID, cut_time)]
sub_05 <- merge(muddyfoot_sub, cut_lookup, by = "individual_ID")
sub_05 <- sub_05[individual_ID %in% kept_ids & (is.na(cut_time) | timestamp < cut_time)]
sub_05[, cut_time := NULL]
setcolorder(sub_05, names(muddyfoot_sub))
stopifnot("05_sub row count differs from the cut table" =
            nrow(sub_05) == cut_table[individual_ID %in% kept_ids, sum(positions_kept)])
saveRDS(sub_05, paste0(filtered_data_path, "05_muddyfoot_sub.rds"))
message("\n05_muddyfoot_sub.rds: ", nrow(sub_05), " positions (", nrow(muddyfoot_sub) - nrow(sub_05),
        " removed), ", uniqueN(sub_05$individual_ID), " fish")
rm(muddyfoot_sub, sub_05)
invisible(gc())

# Shorten the 03 tracking objects. Error groups no longer present are dropped
# and each position keeps the error of its own group.
tels_cut <- lapply(setNames(kept_ids, kept_ids), function(id) {
  tel <- tels_03[[id]]
  cut <- cut_lookup[individual_ID == id, cut_time]
  if (id %in% refit_ids) {
    tel <- tel[tel$t < as.numeric(cut), ]
    tel$class <- droplevels(tel$class)
    uere(tel) <- uere_by_class[levels(tel$class)]
  }
  tel
})
stopifnot(
  "Positions in tracking objects differ from the cut table" =
    all(vapply(kept_ids, function(id) nrow(tels_cut[[id]]), numeric(1)) ==
          cut_table[match(kept_ids, individual_ID), positions_kept]),
  "Error variance does not match the group UERE" =
    all(vapply(tels_cut[refit_ids], function(tel) {
      isTRUE(all.equal(unname(tel$VAR.xy), unname((uere_by_class[as.character(tel$class)] * tel$HDOP)^2 / 2)))
    }, logical(1))),
  "Projection changed" = all(vapply(tels_cut, projection, character(1)) == tel_projection)
)
rm(tels_03)
invisible(gc())

for (sp in names(species_file_names)) {
  ids <- sort(intersect(kept_ids, observed[species == sp, individual_ID]))
  saveRDS(tels_cut[ids], paste0(telem_path, species_file_names[[sp]], "_muddyfoot_tel_thinned_final.rds"))
  message(sp, ": ", length(ids), " fish saved")
}

#==============================================================================
# 4. MOVEMENT MODELS
#==============================================================================

for (sp in unique(sp_file)) dir.create(fit_dir_out(sp), recursive = TRUE, showWarnings = FALSE)
dir.create(log_path, recursive = TRUE, showWarnings = FALSE)
model_file <- function(id, what) file.path(fit_dir_out(sp_file[[id]]), paste0(id, "_ctmm_", what, ".rds"))

# 4.1 Unchanged fish: copy the 03 model --------------------------------------
# The check file (fit_check) is copied too; fits made before the checks were
# added have a list of candidate models (selection) instead.
model_parts <- c("best_fit", "fit_check", "selection")
for (id in copied_ids) {
  for (what in model_parts) {
    from <- file.path(fit_dir_03(sp_file[[id]]), paste0(id, "_ctmm_", what, ".rds"))
    if (file.exists(from)) {
      stopifnot(file.copy(from, model_file(id, what), overwrite = TRUE, copy.date = TRUE))
    } else {
      stopifnot("No 03 model to copy" = what != "best_fit")
      unlink(model_file(id, what))
    }
  }
  unlink(model_file(id, "cut_info"))
}
message("\nCopied the 03 model for ", length(copied_ids), " fish")

# Fish left out: remove any old model so it is not picked up by mistake
for (id in setdiff(observed$individual_ID, kept_ids)) {
  unlink(c(vapply(model_parts, model_file, character(1), id = id), model_file(id, "cut_info")))
}

# 4.2 Shortened fish: refit ----------------------------------------------------
# Same method as script 03: fit_ctmm_checked() (R/ctmm_fit_functions.R), by
# maximum likelihood and AICc. The fish's 03 model (full track) is used as one
# extra starting point. The cut time is saved with each model, so a rerun
# refits the fish if its cut time has changed.
fit_one_fish <- function(task) {
  start <- Sys.time()
  result <- tryCatch({
    starts <- if (file.exists(task$start_file)) list(full_track = readRDS(task$start_file)) else list()
    fit <- fit_ctmm_checked(task$tel, starts)
    saveRDS(fit[c("comparison", "searches", "checks")], task$check_file)
    saveRDS(fit$model, task$best_file)
    unlink(task$old_selection_file)
    saveRDS(list(cut_time = task$cut_time, positions = nrow(task$tel)), task$cut_info_file)
    list(success = TRUE, error = NA_character_, converged = fit$checks$converged)
  }, error = function(e) list(success = FALSE, error = conditionMessage(e), converged = NA))
  data.frame(individual_ID = task$id, success = result$success, error = result$error,
             converged = result$converged, positions = nrow(task$tel),
             minutes = round(as.numeric(difftime(Sys.time(), start, units = "mins")), 2),
             finished = format(Sys.time(), "%Y-%m-%d %H:%M:%S"))
}

tasks <- lapply(setNames(refit_ids, refit_ids), function(id) {
  list(id = id, tel = tels_cut[[id]], cut_time = cut_lookup[individual_ID == id, cut_time],
       best_file = model_file(id, "best_fit"), check_file = model_file(id, "fit_check"),
       old_selection_file = model_file(id, "selection"),
       start_file = file.path(fit_dir_03(sp_file[[id]]), paste0(id, "_ctmm_best_fit.rds")),
       cut_info_file = model_file(id, "cut_info"))
})
already_refitted <- names(tasks)[vapply(tasks, function(task) {
  file.exists(task$best_file) && file.exists(task$cut_info_file) &&
    identical(readRDS(task$cut_info_file),
              list(cut_time = task$cut_time, positions = nrow(task$tel)))
}, logical(1))]
if (skip_existing_fits && length(already_refitted) > 0) {
  message("Skipping ", length(already_refitted), " fish already refitted for the same cut: ",
          paste(already_refitted, collapse = ", "))
  tasks <- tasks[setdiff(names(tasks), already_refitted)]
}
tasks <- tasks[order(-vapply(tasks, function(task) nrow(task$tel), numeric(1)))]

n_cores <- max(1, min(max_cores, floor(detectCores() / 2), detectCores() - reserve_cores))
if (length(tasks) > 0) {
  message("\n=== Refitting ", length(tasks), " fish on ", min(n_cores, length(tasks)), " of ",
          detectCores(), " cores (", format(Sys.time(), "%Y-%m-%d %H:%M"), ") ===")
  cl <- makeCluster(min(n_cores, length(tasks)))
  invisible(clusterEvalQ(cl, {library(ctmm); source("R/ctmm_fit_functions.R")}))
  fit_log <- rbindlist(clusterApplyLB(cl, tasks, fit_one_fish))
  stopCluster(cl)
  # New log name: the old log has no column for the checks
  fit_log_file <- paste0(log_path, "05_muddyfoot_fit_log_checked.csv")
  fwrite(fit_log, fit_log_file, append = file.exists(fit_log_file))
  message("Refitted: ", sum(fit_log$success), " of ", nrow(fit_log), " fish")
  if (any(!fit_log$success)) {
    warning("ctmm fitting failed for: ",
            paste0(fit_log[success == FALSE, paste0(individual_ID, " (", error, ")")], collapse = "; "))
  }
  if (any(fit_log$converged %in% FALSE)) {
    warning("Refitted, but did not pass every check (see <ID>_ctmm_fit_check.rds): ",
            paste(fit_log[converged %in% FALSE, individual_ID], collapse = ", "))
  }
}
rm(tasks)
invisible(gc())

#==============================================================================
# 5. COMBINE MODELS BY SPECIES AND SUMMARISE
#==============================================================================

ci_value <- function(ci, prefix, col = "est") {
  row <- grep(prefix, rownames(ci), fixed = TRUE)
  if (length(row) == 0) NA_real_ else ci[row[1], col]
}

model_rows <- list()
for (sp in names(species_file_names)) {
  ids <- sort(intersect(kept_ids, observed[species == sp, individual_ID]))
  fitted_ids <- ids[file.exists(vapply(ids, model_file, character(1), what = "best_fit"))]
  best_models <- setNames(lapply(fitted_ids, function(id) readRDS(model_file(id, "best_fit"))), fitted_ids)
  # Fits made before the checks were added have no check file (NA in the table)
  fit_checks  <- setNames(lapply(fitted_ids, function(id) {
    f <- model_file(id, "fit_check")
    if (file.exists(f)) readRDS(f) else NULL
  }), fitted_ids)
  saveRDS(best_models, file.path(fit_dir_out(species_file_names[[sp]]),
                                 paste0("muddyfoot_", species_file_names[[sp]], "_best_models.rds")))
  saveRDS(fit_checks, file.path(fit_dir_out(species_file_names[[sp]]),
                                paste0("muddyfoot_", species_file_names[[sp]], "_all_fit_checks.rds")))
  stopifnot("A model's projection differs from the tracking objects" =
              all(vapply(best_models, function(m) m@info$projection, character(1)) == tel_projection))
  for (id in fitted_ids) {
    m <- best_models[[id]]
    s <- summary(m, units = FALSE)   # SI units: m, m^2, s
    model_rows[[id]] <- data.table(
      individual_ID = id, species = sp, treatment = observed[individual_ID == id, treatment],
      source = fifelse(id %in% refit_ids, "refitted (shortened track)", "copied from 03"),
      positions = nrow(tels_cut[[id]]), model = s$name, AICc = m$AICc,
      fit_checks_passed = if (is.null(fit_checks[[id]])) NA else fit_checks[[id]]$checks$converged,
      area_m2 = ci_value(s$CI, "area"),
      tau_position_h = ci_value(s$CI, "τ[position]") / 3600,
      tau_velocity_s = ci_value(s$CI, "τ[velocity]"),
      speed_m_s = ci_value(s$CI, "speed"))
  }
  message(sp, ": ", length(fitted_ids), " of ", length(ids), " fish have a model")
}
model_summary <- rbindlist(model_rows)
fwrite(model_summary, paste0(output_path, "05_muddyfoot_ctmm_model_summary.csv"))

missing_models <- setdiff(kept_ids, model_summary$individual_ID)
if (length(missing_models) > 0) {
  warning("No model yet for: ", paste(missing_models, collapse = ", "),
          ". Rerun the script to fit them (finished fish are skipped).")
}

message("\n=== Selected models (species x treatment) ===")
print(dcast(model_summary[, .N, by = .(species, treatment, model)],
            species + model ~ treatment, value.var = "N", fill = 0))

#==============================================================================
# 6. DIAGNOSTIC PLOTS (optional)
#==============================================================================

if (make_fit_plots) {
  dir.create(figure_path, recursive = TRUE, showWarnings = FALSE)
  pdf(paste0(figure_path, "05_refitted_fish.pdf"), width = 8, height = 8)
  for (id in intersect(refit_ids, model_summary$individual_ID)) {
    m <- readRDS(model_file(id, "best_fit"))
    plot(tels_cut[[id]], m, error = FALSE,
         main = paste0(id, " - ", summary(m)$name, " (cut ",
                       format(cut_lookup[individual_ID == id, cut_time], "%d %b %H:%M"), ")"))
  }
  dev.off()
  message("Diagnostic plots saved to ", figure_path)
}

#==============================================================================
# 7. SESSION INFO
#==============================================================================

writeLines(capture.output(sessionInfo()), paste0(log_path, "05_muddyfoot_sessionInfo.txt"))
message("\n=== Script 05 complete ===")
