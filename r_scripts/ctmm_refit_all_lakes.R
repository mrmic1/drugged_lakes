#==============================================================================
# Check every saved movement model (ctmm) and refit the ones that failed
#==============================================================================
# Some saved movement models stopped searching before they reached the best
# fit (the highest likelihood), without giving an error. This script:
#   1. tests every saved fit from scripts 03 (full tracks), 05 (final tracks)
#      and 06 (day and night), in all lakes;
#   2. refits the fits that fail, with fit_ctmm_checked() from
#      R/ctmm_fit_functions.R (several starting points and automatic checks);
#   3. writes a table of old against new results.
#
# Saved fits are never changed. Refits are written to a new folder,
# refit_2026-12/, inside each species' fit folder, laid out like the old one:
#   refit_2026-12/03_full_tracks/<ID>_ctmm_best_fit.rds    (script 03)
#   refit_2026-12/<ID>_ctmm_best_fit.rds                   (script 05)
#   refit_2026-12/day_night/<ID>_day_ctmm_best_fit.rds     (script 06)
# Next to each refit, <name>_ctmm_refit.rds holds the model comparison, the
# searches and the checks. Test results go to refit_2026-12/tests/.
#
# A saved fit is refitted if any of these is true:
#   - the OU or OUF model (oval home range) is not at the top: moving one
#     parameter by 2% improves the log-likelihood by 0.1 or more;
#   - its uncertainty is impossible (major and minor axes negatively
#     correlated, or the angle almost perfectly correlated with another value);
#   - OUF is more than 10 AICc worse than a simpler model, although OUF
#     contains OU and so can never fit worse;
#   - OUF was chosen with a velocity timescale near zero (under 0.1 s) but is
#     more than 10 AICc better than OU, although the two are then the same model;
#   - a model is missing, or the log-likelihood cannot be reproduced.
#
# Script 05 fits that are copies of the script 03 fit (same track) are not
# tested again: if the 03 fit is refitted, the refit is copied to the 05 place.
#
# The script can be stopped and started again: finished tests and refits are
# skipped.
#
# Run from the project folder:
#   Rscript r_scripts/ctmm_refit_all_lakes.R 16
# The number is the number of parallel workers (default 16).
# Optional settings (environment variables), mainly for testing:
#   REFIT_LAKES   lakes to include, e.g. "BT,muddyfoot"
#   REFIT_IDS     fish to include, e.g. "F59892,F59797"
#   REFIT_OUT     folder to write to instead of data/ctmm_fits
#   REFIT_TEST_ONLY=TRUE   run the tests and the table, but no refits

suppressMessages({
  library(ctmm)
  library(data.table)
  library(parallel)
})

args <- commandArgs(trailingOnly = TRUE)
n_workers <- if (length(args) >= 1) as.integer(args[1]) else 16L

env_list <- function(name) {
  x <- Sys.getenv(name)
  if (x == "") NULL else trimws(strsplit(x, ",")[[1]])
}
lakes     <- env_list("REFIT_LAKES"); if (is.null(lakes)) lakes <- c("BT", "muddyfoot", "cow_paradise")
only_ids  <- env_list("REFIT_IDS")
out_root  <- if (Sys.getenv("REFIT_OUT") == "") "data/ctmm_fits" else Sys.getenv("REFIT_OUT")
test_only <- toupper(Sys.getenv("REFIT_TEST_ONLY")) == "TRUE"

in_root  <- "data/ctmm_fits"
refit_folder <- "refit_2026-12"
species  <- c("pike", "perch", "roach")

# Which saved fits use which track
sets <- data.table(
  set     = c("03", "05", "06", "06"),
  part    = c("full", "full", "day", "night"),
  sub     = c("03_full_tracks", "", "day_night", "day_night"),
  tel     = c("thinned", "thinned_final", "day", "night"),
  postfix = c("", "", "_day", "_night"))

#------------------------------------------------------------------------------
# 1. List the saved fits
#------------------------------------------------------------------------------
tasks <- rbindlist(lapply(lakes, function(lake) rbindlist(lapply(species, function(sp) {
  rbindlist(lapply(seq_len(nrow(sets)), function(k) {
    s <- sets[k]
    fit_dir <- file.path(in_root, sprintf("%s_%s_fits", lake, sp), s$sub)
    tel_file <- sprintf("data/telem_obj/%s/%s_%s_tel_%s.rds", lake, sp, lake, s$tel)
    pattern <- sprintf("^F[0-9]+%s_ctmm_selection\\.rds$", s$postfix)
    files <- list.files(fit_dir, pattern, full.names = TRUE)
    if (length(files) == 0 || !file.exists(tel_file)) return(NULL)
    name <- sub("_ctmm_selection\\.rds$", "", basename(files))
    data.table(lake, sp, set = s$set, part = s$part, id = sub("_.*", "", name), name,
               sel_file = files, tel_file,
               out_dir = file.path(out_root, sprintf("%s_%s_fits", lake, sp), refit_folder, s$sub))
  }))
}))))
if (!is.null(only_ids)) tasks <- tasks[id %in% only_ids]
tasks[, fit_key := sprintf("%s_%s_%s_%s", lake, sp, set, name)]

# Script 05 fits that are copies of the 03 fit (same log-likelihood)
best_loglik <- function(f) readRDS(sub("_ctmm_selection", "_ctmm_best_fit", f))$loglik
tasks[, saved_loglik := vapply(sel_file, best_loglik, numeric(1))]
full03 <- tasks[set == "03", .(lake, sp, id, loglik03 = saved_loglik)]
tasks <- merge(tasks, full03, by = c("lake", "sp", "id"), all.x = TRUE)
tasks[, copy_of_03 := set == "05" & !is.na(loglik03) & abs(saved_loglik - loglik03) < 1e-6]
cat(sprintf("Saved fits found: %d (%d script 05 copies of script 03)\n", nrow(tasks), sum(tasks$copy_of_03)))
print(tasks[, .N, by = .(lake, set, part)])

#------------------------------------------------------------------------------
# 2. Save each fish's track on its own, so workers read small files
#------------------------------------------------------------------------------
track_dir <- file.path(tempdir(), "tracks")
dir.create(track_dir, showWarnings = FALSE)
tasks[, track_file := file.path(track_dir, paste0(fit_key, ".rds"))]
tasks[, n := NA_integer_]
for (f in unique(tasks$tel_file)) {
  tel <- readRDS(f)
  for (i in which(tasks$tel_file == f)) {
    x <- tel[[tasks$id[i]]]
    if (is.null(x)) next
    saveRDS(x, tasks$track_file[i])
    tasks$n[i] <- nrow(x)
  }
  rm(tel); invisible(gc())
}
if (any(is.na(tasks$n))) {
  cat("No track found for:\n"); print(tasks[is.na(n), .(lake, sp, set, name)])
  tasks <- tasks[!is.na(n)]
}
setorder(tasks, -n)
progress_log <- file.path(out_root, paste0(refit_folder, "_progress.log"))
dir.create(out_root, showWarnings = FALSE, recursive = TRUE)

#------------------------------------------------------------------------------
# 3. Test the saved fits
#------------------------------------------------------------------------------
test_fit <- function(task) {
  out_file <- file.path(task$out_dir, "tests", paste0(task$name, "_test.rds"))
  if (file.exists(out_file)) return(readRDS(out_file))
  t0 <- Sys.time()
  tel <- readRDS(task$track_file)
  sel <- readRDS(task$sel_file)
  ou  <- sel[["OU anisotropic error"]]
  ouf <- sel[["OUF anisotropic error"]]

  # Nudge test at the saved values, and whether the saved log-likelihood is
  # reproduced (a velocity timescale under 0.1 s is tested at 0.1 s)
  nudge <- function(m) {
    if (is.null(m)) return(c(gain = NA_real_, mismatch = NA_real_))
    par <- par_from_ctmm(m)
    here <- log_lik(par, tel, m)
    exact <- length(m$tau) == 1 || m$tau[[2]] >= 0.1
    c(gain = nudge_test(par, tel, m)$gain, mismatch = if (exact) abs(here - m$loglik) else 0)
  }
  n_ou <- nudge(ou)
  n_ouf <- nudge(ouf)

  chosen <- sel[[1]]
  cor_mat <- suppressWarnings(stats::cov2cor(chosen$COV))
  pars <- rownames(cor_mat)
  bad_cov <- any(!is.finite(cor_mat)) ||
    ("minor" %in% pars && cor_mat["major", "minor"] < 0) ||
    ("angle" %in% pars && max(abs(cor_mat["angle", setdiff(pars, "angle")])) > 0.95)
  aicc <- vapply(sel, function(m) m$AICc, numeric(1))
  ouf_worse <- !is.null(ouf) && aicc[["OUF anisotropic error"]] - min(aicc[names(aicc) != "OUF anisotropic error"]) > 10
  ouf_tau0 <- names(sel)[1] == "OUF anisotropic error" && chosen$tau[[2]] < 0.1 &&
    !is.null(ou) && aicc[["OU anisotropic error"]] - aicc[["OUF anisotropic error"]] > 10

  result <- data.table(
    fit_key = task$fit_key, saved_model = names(sel)[1],
    nudge_gain_ou = n_ou[["gain"]], nudge_gain_ouf = n_ouf[["gain"]],
    loglik_mismatch = max(n_ou[["mismatch"]], n_ouf[["mismatch"]], na.rm = TRUE),
    impossible_uncertainty = bad_cov, ouf_worse_than_simpler = ouf_worse, ouf_tau0_beats_ou = ouf_tau0,
    model_missing = is.null(ou) || is.null(ouf))
  result[, refit := model_missing | impossible_uncertainty | ouf_worse_than_simpler | ouf_tau0_beats_ou |
           loglik_mismatch > 1 | pmax(nudge_gain_ou, nudge_gain_ouf, na.rm = TRUE) >= 0.1]
  result[, test_minutes := as.numeric(Sys.time() - t0, units = "mins")]
  dir.create(dirname(out_file), showWarnings = FALSE, recursive = TRUE)
  saveRDS(result, out_file)
  cat(sprintf("%s test %s refit=%s %.1f min\n", format(Sys.time()), task$fit_key, result$refit, result$test_minutes),
      file = progress_log, append = TRUE)
  result
}

#------------------------------------------------------------------------------
# 4. Refit
#------------------------------------------------------------------------------
refit <- function(task) {
  fit_file <- file.path(task$out_dir, paste0(task$name, "_ctmm_best_fit.rds"))
  details_file <- file.path(task$out_dir, paste0(task$name, "_ctmm_refit.rds"))
  if (file.exists(details_file)) return(task$fit_key)
  t0 <- Sys.time()
  tel <- readRDS(task$track_file)
  sel <- readRDS(task$sel_file)
  starts <- Filter(Negate(is.null), list(saved_ou = sel[["OU anisotropic error"]],
                                         saved_ouf = sel[["OUF anisotropic error"]]))
  result <- tryCatch(fit_ctmm_checked(tel, starts), error = function(e) conditionMessage(e))
  minutes <- as.numeric(Sys.time() - t0, units = "mins")
  dir.create(task$out_dir, showWarnings = FALSE, recursive = TRUE)
  if (is.character(result)) {
    cat(sprintf("%s ERROR %s: %s\n", format(Sys.time()), task$fit_key, result), file = progress_log, append = TRUE)
    return(task$fit_key)
  }
  result$minutes <- minutes
  saveRDS(result$model, fit_file)
  saveRDS(result[c("comparison", "searches", "checks", "minutes")], details_file)
  cat(sprintf("%s refit %s %s converged=%s %.1f min\n", format(Sys.time()), task$fit_key,
              result$comparison$model[1], result$checks$converged, minutes),
      file = progress_log, append = TRUE)
  task$fit_key
}

run_parallel <- function(rows, fun) {
  if (nrow(rows) == 0) return(list())
  jobs <- lapply(seq_len(nrow(rows)), function(i) as.list(rows[i]))
  cl <- makeCluster(min(n_workers, length(jobs)))
  on.exit(stopCluster(cl))
  clusterExport(cl, "progress_log", envir = environment())
  clusterEvalQ(cl, {
    suppressMessages({library(ctmm); library(data.table)})
    source("R/ctmm_fit_functions.R")
  })
  clusterApplyLB(cl, jobs, fun)
}

source("R/ctmm_fit_functions.R")
to_test <- tasks[copy_of_03 == FALSE]
cat(sprintf("\nTesting %d saved fits on %d workers\n", nrow(to_test), n_workers))
tests <- rbindlist(run_parallel(to_test, test_fit))
tasks <- merge(tasks, tests, by = "fit_key", all.x = TRUE)
cat(sprintf("Fits to refit: %d of %d tested\n", sum(tasks$refit, na.rm = TRUE), nrow(to_test)))

if (!test_only) {
  to_refit <- tasks[refit == TRUE][order(-n)]
  cat(sprintf("\nRefitting %d fits on %d workers\n", nrow(to_refit), n_workers))
  invisible(run_parallel(to_refit, refit))

  # Script 05 copies: copy the refitted 03 fit
  for (i in which(tasks$copy_of_03)) {
    t <- tasks[i]
    from <- tasks[lake == t$lake & sp == t$sp & set == "03" & id == t$id]
    src <- file.path(from$out_dir, paste0(from$name, c("_ctmm_best_fit.rds", "_ctmm_refit.rds")))
    if (all(file.exists(src))) {
      dir.create(t$out_dir, showWarnings = FALSE, recursive = TRUE)
      file.copy(src, file.path(t$out_dir, paste0(t$name, c("_ctmm_best_fit.rds", "_ctmm_refit.rds"))), overwrite = TRUE)
    }
  }
}

#------------------------------------------------------------------------------
# 5. Table of old against new
#------------------------------------------------------------------------------
area <- function(m) {
  z <- tryCatch(summary(m, units = FALSE), error = function(e) NULL)
  if (is.null(z)) return(c(NA_real_, NA_real_, NA_real_, NA_real_))
  ci <- z$CI[grep("^area", rownames(z$CI)), ]
  c(ci, z$DOF[["area"]])
}
rows <- lapply(seq_len(nrow(tasks)), function(i) {
  t <- tasks[i]
  old <- readRDS(sub("_ctmm_selection", "_ctmm_best_fit", t$sel_file))
  a_old <- area(old)
  details_file <- file.path(t$out_dir, paste0(t$name, "_ctmm_refit.rds"))
  new <- if (file.exists(details_file)) readRDS(file.path(t$out_dir, paste0(t$name, "_ctmm_best_fit.rds")))
  d <- if (file.exists(details_file)) readRDS(details_file)
  a_new <- if (!is.null(new)) area(new) else rep(NA_real_, 4)
  data.table(
    lake = t$lake, species = t$sp, id = t$id, script = t$set, part = t$part, positions = t$n,
    copy_of_03 = t$copy_of_03, refit_needed = t$refit,
    old_model = names(readRDS(t$sel_file))[1], old_loglik = old$loglik,
    old_area_low = a_old[1], old_area = a_old[2], old_area_high = a_old[3], old_area_dof = a_old[4],
    new_model = if (!is.null(new)) d$comparison$model[1] else NA_character_,
    new_loglik = if (!is.null(new)) new$loglik else NA_real_,
    new_area_low = a_new[1], new_area = a_new[2], new_area_high = a_new[3], new_area_dof = a_new[4],
    new_converged = if (!is.null(d)) d$checks$converged else NA,
    nudge_gain_ou = t$nudge_gain_ou, nudge_gain_ouf = t$nudge_gain_ouf,
    impossible_uncertainty = t$impossible_uncertainty, ouf_worse_than_simpler = t$ouf_worse_than_simpler,
    ouf_tau0_beats_ou = t$ouf_tau0_beats_ou, loglik_mismatch = t$loglik_mismatch,
    refit_minutes = if (!is.null(d)) d$minutes else NA_real_)
})
summary_table <- rbindlist(rows)
summary_table[, loglik_gain := new_loglik - old_loglik]
summary_table[, area_change_pct := 100 * (new_area / old_area - 1)]
setorder(summary_table, lake, species, id, script, part)
summary_file <- file.path(out_root, paste0(refit_folder, "_summary.csv"))
fwrite(summary_table, summary_file)

cat("\nSummary written to", summary_file, "\n")
print(summary_table[, .(fits = .N, refit_needed = sum(refit_needed, na.rm = TRUE),
                        refitted = sum(!is.na(new_model)), converged = sum(new_converged, na.rm = TRUE),
                        model_changed = sum(new_model != old_model, na.rm = TRUE)),
                    by = .(lake, script, part)])
cat("\nRefits that did not pass every check:\n")
print(summary_table[new_converged == FALSE, .(lake, species, id, script, part, new_model)])
cat("\nFits not refitted because of an error (see the progress log):\n")
print(summary_table[refit_needed == TRUE & is.na(new_model) & copy_of_03 == FALSE, .(lake, species, id, script, part)])
