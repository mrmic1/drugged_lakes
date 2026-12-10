# =================================================================-
# Lake Muddyfoot - Distances between every prey fish and every pike ####
# =================================================================-
#
# What this script does:
#   Estimates the distance between every prey fish (perch, roach) and every
#   pike every 30 seconds, using each fish's movement model from script 03.
#   Each estimate comes with a 95% confidence interval and accounts for the
#   positioning error of both fish.
#
# Distances are estimated on a regular 30-second time grid rather than at
# each fish's own position times. Roach were positioned about twice as often
# as perch, so counting at position times would give roach pairs more
# chances to show an encounter for the same time spent together.
#
# This is the slow step (a few minutes per pair, several hundred pairs). It
# saves one file per prey-pike pair in pair_distances/ and skips pairs that
# are already done, so a stopped run can be restarted. Everything after this
# (encounters, predation, mortality, fates) is in script 04b, which reads the
# pair files and runs in minutes.
#
# Settings shared by all lakes are in R/encounter_functions.R.
# =================================================================-

# =================================================================-
# 1. SETUP ####
# =================================================================-

suppressPackageStartupMessages({
  library(ctmm)         # Movement models and distance estimates
  library(data.table)   # Fast data operations
  library(parallel)     # Parallel processing
})
Sys.setenv(TZ = "Europe/Stockholm")
source("./R/encounter_functions.R")

paths <- list(
  ctmm           = "./data/ctmm_fits/",
  telem          = "./data/telem_obj/muddyfoot/",
  pair_distances = "./data/encounters/muddyfoot/pair_distances/",
  size           = "./data/fish_biometrics/",
  logs           = "./outputs/muddyfoot/logs/"
)
for (path in paths) if (!dir.exists(path)) dir.create(path, recursive = TRUE)

lake_name       <- "Muddyfoot"            # Lake value in the biometric files
file_prefix     <- "muddyfoot"            # Prefix of the track and model files
exclusions_file <- "muddyfoot_exclusions.csv"
fits_subdir     <- "03_full_tracks"       # Models fitted by script 03 to full tracks
species_names   <- c(pike = "Northern Pike", perch = "Perch", roach = "Roach")

# Parallel runs. The script never uses more than half of the computer's
# cores, whatever max_cores is set to, so the computer stays usable.
max_cores     <- 12
reserve_cores <- 2

# TRUE = skip pairs whose file already exists (to resume a stopped run).
# Set FALSE to recompute every pair (needed if the tracks or movement models
# change; or delete the pair_distances folder).
skip_existing_pairs <- TRUE


# =================================================================-
# 2. FISH, TRACKS AND MOVEMENT MODELS ####
# =================================================================-

fish_info <- load_fish_info(paths$size, lake_name, exclusions_file)
loaded <- load_tracks_and_fits(paths$telem, paths$ctmm, file_prefix, fits_subdir,
                               fish_info, species_names, load_fits = TRUE)
tels <- loaded$tels; fits <- loaded$fits; rm(loaded)

message(sprintf("Loaded tracks and models: %d pike, %d perch, %d roach",
                length(tels$pike), length(tels$perch), length(tels$roach)))
print(dcast(fish_info[, .N, by = .(species, treatment)], species ~ treatment, value.var = "N"))


# =================================================================-
# 3. DISTANCES ####
# =================================================================-

message("\n=== DISTANCES BETWEEN PREY AND PIKE ===")

## 3.1 One task per prey-pike pair ----
tasks <- list()
for (prey_sp in c("perch", "roach")) {
  for (prey_id in names(tels[[prey_sp]])) {
    for (pike_id in names(tels$pike)) {
      tasks[[length(tasks) + 1]] <- list(
        prey_id = prey_id, pike_id = pike_id,
        prey_tel = tels[[prey_sp]][[prey_id]], pike_tel = tels$pike[[pike_id]],
        prey_fit = fits[[prey_sp]][[prey_id]], pike_fit = fits$pike[[pike_id]],
        out_dir = paths$pair_distances, interval_s = grid_interval_s,
        skip_existing = skip_existing_pairs)
    }
  }
}
# Longest tracks first, so the slowest pairs do not finish last
task_size <- vapply(tasks, function(x) nrow(x$prey_tel) + nrow(x$pike_tel), numeric(1))
tasks <- tasks[order(task_size, decreasing = TRUE)]
message(length(tasks), " prey-pike pairs")

## 3.2 Run the pairs in parallel ----
n_cores <- max(1, min(max_cores, floor(detectCores() / 2), detectCores() - reserve_cores))
message("Using ", n_cores, " of ", detectCores(), " cores")
cl <- makeCluster(min(n_cores, length(tasks)))
clusterExport(cl, c("make_time_grid", "bracketing_gap_s"))
distance_log <- rbindlist(clusterApplyLB(cl, tasks, distance_one_pair))
stopCluster(cl)
rm(tasks); invisible(gc())

distance_log_file <- file.path(paths$logs, "04a_muddyfoot_distance_log.csv")
fwrite(distance_log, distance_log_file, append = file.exists(distance_log_file))
message(sum(distance_log$success & !distance_log$skipped), " pairs computed, ",
        sum(distance_log$skipped), " skipped (already done), ",
        sum(!distance_log$success), " failed")
if (any(!distance_log$success)) {
  print(distance_log[success == FALSE, .(prey_id, pike_id, error)])
  stop("Some pairs failed; see the distance log. Rerun the script to retry them.")
}
message("All pairs done. Copy the pair_distances folder to the computer that runs 04b.")

writeLines(capture.output(sessionInfo()), file.path(paths$logs, "04a_muddyfoot_sessionInfo.txt"))
