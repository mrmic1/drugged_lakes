# --------------------------------------------------------------------------------------
# Muddyfoot: test whether adding a daily (24 h) cycle improves the ctmm movement models
# --------------------------------------------------------------------------------------
# Why: the variograms of the final models (script 05) show that many fish shift between
# a day area and a night area. The current models have no daily cycle, so they treat
# positions as independent after 1-2 hours. That makes home-range confidence intervals
# too narrow.
#
# What this script does, for a few test fish:
#   1. Refits the model with a smooth 24 h cycle in the fish's centre of activity
#      (ctmm "periodic" mean, one harmonic), using the same data and settings as the
#      final models (error model on, maximum likelihood, model choice by AICc).
#   2. Compares the new model with the final model from script 05: AICc, home-range
#      (AKDE) area with its confidence interval and effective sample size, and the
#      variogram fit.
#
# The final models from script 05 are only read, never changed. Results are saved to a
# separate folder (daily_cycle_test) inside each species' fit folder.
#
# Inputs:  data/telem_obj/muddyfoot/<species>_muddyfoot_tel_thinned_final.rds  (script 05)
#          data/ctmm_fits/muddyfoot_<species>_fits/<ID>_ctmm_best_fit.rds       (script 05)
# Outputs: data/ctmm_fits/muddyfoot_<species>_fits/daily_cycle_test/<ID>_daily_cycle_selection.rds
#          outputs/muddyfoot/05b_muddyfoot_daily_cycle_comparison.csv
#          outputs/muddyfoot/logs/05b_muddyfoot_daily_cycle_fit_log.csv
#          figures/muddyfoot/ctmm_fits_05/05b_daily_cycle_variograms.png
# --------------------------------------------------------------------------------------

suppressMessages({
  library(ctmm)
  library(data.table)
  library(parallel)
})

# ---- Settings -------------------------------------------------------------------------
telem_path     <- "./data/telem_obj/muddyfoot/"
save_ctmm_path <- "./data/ctmm_fits/"
output_path    <- "./outputs/muddyfoot/"
log_path       <- "./outputs/muddyfoot/logs/"
figure_path    <- "./figures/muddyfoot/ctmm_fits_05/"

# Test fish and their species file names.
# F59729 (roach) and F59727 (perch): 36-day tracks with a strong daily cycle.
# F59683 (roach): 4.7-day track with no clear daily cycle, for comparison.
test_fish <- c(F59729 = "roach", F59727 = "perch", F59683 = "roach")

day_length <- 1 %#% "day"   # length of the cycle, in seconds
harmonics  <- 1             # 1 = one smooth day/night shift

# Cores: one fish per core. Do not use every core on the computer.
max_cores     <- 3
reserve_cores <- 2

# Skip a fish whose test model is already saved (so the script can be restarted)
skip_existing_fits <- TRUE

# ---- 1. Load the tracking data and final models --------------------------------------
fit_dir  <- function(sp) file.path(save_ctmm_path, paste0("muddyfoot_", sp, "_fits"))
test_dir <- function(sp) file.path(fit_dir(sp), "daily_cycle_test")
test_file <- function(id, sp) file.path(test_dir(sp), paste0(id, "_daily_cycle_selection.rds"))

tels <- lapply(unique(test_fish), function(sp)
  readRDS(paste0(telem_path, sp, "_muddyfoot_tel_thinned_final.rds")))
names(tels) <- unique(test_fish)

tasks <- lapply(names(test_fish), function(id) {
  sp <- test_fish[[id]]
  tel <- tels[[sp]][[id]]
  model_final <- readRDS(file.path(fit_dir(sp), paste0(id, "_ctmm_best_fit.rds")))
  stopifnot("Fish missing from tracking data" = !is.null(tel),
            "Model and tracking data have different projections" =
              projection(tel) == model_final@info$projection)
  list(id = id, species = sp, tel = tel, out_file = test_file(id, sp))
})
names(tasks) <- names(test_fish)
for (sp in unique(test_fish)) dir.create(test_dir(sp), recursive = TRUE, showWarnings = FALSE)

# ---- 2. Fit the daily-cycle models ----------------------------------------------------
fit_daily_cycle <- function(task) {
  start <- Sys.time()
  result <- tryCatch({
    guess <- ctmm::ctmm.guess(task$tel, interactive = FALSE,
                              CTMM = ctmm::ctmm(error = TRUE, mean = "periodic",
                                                period = day_length, harmonic = harmonics))
    selection <- ctmm::ctmm.select(task$tel, CTMM = guess, method = "ML", IC = "AICc",
                                   verbose = TRUE)
    saveRDS(selection, task$out_file)
    list(success = TRUE, error = NA_character_)
  }, error = function(e) list(success = FALSE, error = conditionMessage(e)))
  data.frame(individual_ID = task$id, success = result$success, error = result$error,
             positions = nrow(task$tel),
             minutes = round(as.numeric(difftime(Sys.time(), start, units = "mins")), 1),
             finished = format(Sys.time(), "%Y-%m-%d %H:%M:%S"))
}

to_fit <- if (skip_existing_fits) Filter(function(t) !file.exists(t$out_file), tasks) else tasks
message(length(tasks) - length(to_fit), " fish already fitted; fitting ", length(to_fit))

if (length(to_fit) > 0) {
  n_cores <- max(1, min(length(to_fit), max_cores, detectCores() - reserve_cores))
  message("=== Fitting on ", n_cores, " cores (", format(Sys.time(), "%Y-%m-%d %H:%M"), ") ===")
  cl <- makeCluster(n_cores)
  invisible(clusterEvalQ(cl, suppressMessages(library(ctmm))))
  clusterExport(cl, c("day_length", "harmonics"))
  fit_log <- rbindlist(clusterApplyLB(cl, unname(to_fit), fit_daily_cycle))
  stopCluster(cl)
  print(fit_log)
  dir.create(log_path, recursive = TRUE, showWarnings = FALSE)
  fwrite(fit_log, paste0(log_path, "05b_muddyfoot_daily_cycle_fit_log.csv"),
         append = file.exists(paste0(log_path, "05b_muddyfoot_daily_cycle_fit_log.csv")))
}

# ---- 3. Compare with the final models --------------------------------------------------
area_ci <- function(ud) round(summary(ud, units = FALSE)$CI[1, ], 1)   # low, estimate, high (m2)

comparison <- rbindlist(lapply(tasks, function(task) {
  if (!file.exists(task$out_file)) return(NULL)
  model_final <- readRDS(file.path(fit_dir(task$species), paste0(task$id, "_ctmm_best_fit.rds")))
  selection   <- readRDS(task$out_file)
  model_daily <- selection[[1]]

  ud_final <- tryCatch(akde(task$tel, model_final), error = function(e) conditionMessage(e))
  ud_daily <- tryCatch(akde(task$tel, model_daily), error = function(e) conditionMessage(e))
  a_final <- if (is.character(ud_final)) rep(NA, 3) else area_ci(ud_final)
  a_daily <- if (is.character(ud_daily)) rep(NA, 3) else area_ci(ud_daily)

  data.table(
    individual_ID = task$id, species = task$species, positions = nrow(task$tel),
    days = round(diff(range(task$tel$t)) / 86400, 1),
    final_model = summary(model_final)$name, final_AICc = round(model_final$AICc, 1),
    daily_model = summary(model_daily)$name, daily_AICc = round(model_daily$AICc, 1),
    dAICc_daily_minus_final = round(model_daily$AICc - model_final$AICc, 1),
    final_area_low = a_final[1], final_area = a_final[2], final_area_high = a_final[3],
    final_area_DOF = if (is.character(ud_final)) NA else round(summary(ud_final)$DOF[["area"]], 1),
    daily_area_low = a_daily[1], daily_area = a_daily[2], daily_area_high = a_daily[3],
    daily_area_DOF = if (is.character(ud_daily)) NA else round(summary(ud_daily)$DOF[["area"]], 1),
    akde_error_daily = if (is.character(ud_daily)) ud_daily else NA_character_)
}))

message("\n=== Daily-cycle model vs final model (areas in m2) ===")
print(comparison)
fwrite(comparison, paste0(output_path, "05b_muddyfoot_daily_cycle_comparison.csv"))

# ---- 4. Variogram plots: final model (red) vs daily-cycle model (blue) ---------------
fitted <- Filter(function(t) file.exists(t$out_file), tasks)
if (length(fitted) > 0) {
  dir.create(figure_path, recursive = TRUE, showWarnings = FALSE)
  png(paste0(figure_path, "05b_daily_cycle_variograms.png"), width = 16,
      height = 5 * length(fitted), units = "cm", res = 300, pointsize = 7)
  par(mfrow = c(length(fitted), 2), mar = c(3.5, 3.5, 2, 0.5), mgp = c(2.2, 0.7, 0))
  for (task in fitted) {
    model_final <- readRDS(file.path(fit_dir(task$species), paste0(task$id, "_ctmm_best_fit.rds")))
    model_daily <- readRDS(task$out_file)[[1]]
    vg <- variogram(task$tel, dt = 30)   # positions are about 30 s apart
    plot(vg, CTMM = list(model_final, model_daily), col.CTMM = c("red", "blue"),
         xlim = c(0, 2 * 86400), main = paste(task$id, "- lags up to 2 days"))
    legend("bottomright", c("final model (05)", "with daily cycle"),
           col = c("red", "blue"), lty = 1, bty = "n")
    plot(vg, CTMM = list(model_final, model_daily), col.CTMM = c("red", "blue"),
         xlim = c(0, 7200), main = paste(task$id, "- lags up to 2 hours"))
  }
  dev.off()
}

writeLines(capture.output(sessionInfo()), paste0(log_path, "05b_muddyfoot_sessionInfo.txt"))
message("=== Script 05b complete ===")
