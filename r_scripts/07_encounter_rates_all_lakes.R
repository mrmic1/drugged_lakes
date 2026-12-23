# =================================================================-
# Encounter rates between prey fish and pike - all three lakes ####
# =================================================================-
#
# Questions:
#   Q1. Do control and exposed prey fish differ in how much time they spend
#       near pike, or in how often they meet pike?
#   Q2. When during the day are prey fish near pike?
#   Q3. Does that daily pattern differ between control and exposed fish?
#
# What this script does:
#   1. Reads the encounter tables written by script 04b for each lake. In
#      these tables each fish's data already stop at the time it was judged
#      to have died or been eaten.
#   2. Q1: models time near pike and number of encounters per day, for each
#      species, overall and for each lake.
#   3. Repeats Q1 in other ways to see whether the answer depends on the
#      choices made (closer distance, another measure of effort, and a test
#      that shuffles the treatment labels).
#   4. Q2 and Q3: compares night, dawn, day and dusk, using the real sunrise
#      and sunset of each date.
#   5. Fits smooth curves over the 24 hours, for the figure.
#
# "Near" means within 2 m of a pike. Time near pike is a measure of
# exposure to pike, not of the chance of being eaten.
#
# Runs in minutes. Results go to tables/encounter_rates/ and
# figures/encounter_rates/.
# =================================================================-

# =================================================================-
# 1. SETUP ####
# =================================================================-

suppressPackageStartupMessages({
  library(data.table)   # Fast data operations
  library(glmmTMB)      # Mixed models for counts
  library(emmeans)      # Treatment comparisons from the models
  library(DHARMa)       # Model checks
  library(mgcv)         # Smooth curves over the day
  library(ggplot2)      # Figures
})
Sys.setenv(TZ = "Europe/Stockholm")
set.seed(2022)

paths <- list(
  encounters = "./data/encounters/",
  tables     = "./tables/encounter_rates/",
  figures    = "./figures/encounter_rates/"
)
for (p in paths[c("tables", "figures")]) dir.create(p, recursive = TRUE, showWarnings = FALSE)

# Folder and file prefix of each lake
lakes <- data.table(
  lake   = c("Lake A", "Lake B", "Lake C"),
  folder = c("muddyfoot", "BT", "cow_paradise"),
  prefix = c("muddyfoot", "BT", "cow")
)
species_names <- c("Roach", "Perch")
period_names  <- c("Night", "Dawn", "Day", "Dusk")

# Days with less than this much tracking are left out: a rate from a few
# minutes says little
min_day_h    <- 1
# The same for a fish's time in one period of one day, and for one hour
min_period_min <- 10
min_hour_min   <- 10

# Number of times the treatment labels are shuffled in the shuffle tests
n_shuffles <- 4999

# Time near pike is stored in steps of 30 seconds
steps_per_min <- 2


# =================================================================-
# 2. LOAD AND CHECK THE TABLES ####
# =================================================================-

read_lakes <- function(table_name) {
  rbindlist(lapply(seq_len(nrow(lakes)), function(i) {
    file <- file.path(paths$encounters, lakes$folder[i],
                      paste0(lakes$prefix[i], "_", table_name, ".csv"))
    if (!file.exists(file)) stop("Missing ", file, ": run script 04b for this lake first")
    x <- fread(file)
    if ("cut_time" %in% names(x)) x[, cut_time := as.character(cut_time)]
    x[, lake := lakes$lake[i]]
  }), use.names = TRUE)
}
fish   <- read_lakes("prey_encounter_rates")
daily  <- read_lakes("daily_prey_encounters_analysis")
hourly <- read_lakes("hourly_prey_encounters_analysis")
pairs_daily <- read_lakes("daily_pair_encounters_analysis")

# The three tables must describe the same fish and the same tracking time
stopifnot(
  "A fish appears twice"             = !anyDuplicated(fish$Prey_ID),
  "Fish differ between tables"       = setequal(fish$Prey_ID, daily$Prey_ID) &&
                                       setequal(fish$Prey_ID, hourly$Prey_ID),
  "Unknown treatment"                = all(fish$prey_treatment %in% c("Control", "Mix")),
  "Missing weight"                   = !anyNA(fish$weight_g)
)
check <- merge(daily[, .(h = sum(tracked_h), m = sum(close_min_2m)), by = Prey_ID],
               hourly[, .(h2 = sum(tracked_min) / 60, m2 = sum(close_min_2m)), by = Prey_ID], by = "Prey_ID")
stopifnot("Daily and hourly tables disagree" =
            check[, max(abs(h - h2)) < 1e-6 && max(abs(m - m2)) < 1e-6])

# Fish details used in every model. Weight is compared with other fish of the
# same species in the same lake, because fish size differs between lakes.
fish[, `:=`(
  treatment = factor(fifelse(prey_treatment == "Mix", "Exposed", "Control"), levels = c("Control", "Exposed")),
  weight_z  = as.numeric(scale(weight_g))
), by = .(Species, lake)]
fish[, lake := factor(lake, levels = lakes$lake)]
add_fish <- function(x) {
  x <- merge(x[, !c("lake", "Species", "prey_treatment"), with = FALSE],
             fish[, .(Prey_ID, Species, lake, treatment, weight_z)], by = "Prey_ID")
  x[, `:=`(Prey_ID = factor(Prey_ID), lake_day = factor(paste(lake, Date)))][]
}
pairs_daily <- pairs_daily[, .(pair_close_min = sum(close_min_2m)), by = .(Prey_ID, Date)]
daily <- add_fish(merge(daily, pairs_daily, by = c("Prey_ID", "Date")))
hourly <- add_fish(hourly)

message("Fish in each group:")
print(dcast(fish, Species + lake ~ treatment, value.var = "Prey_ID", fun.aggregate = length))


# =================================================================-
# 3. Q1: TIME NEAR PIKE AND NUMBER OF ENCOUNTERS ####
# =================================================================-
# One row per fish and day. The models allow for:
#   - hours tracked: the models compare rates per hour tracked
#   - repeated days of the same fish (1 | Prey_ID)
#   - days when many fish in a lake were near pike more or less than usual,
#     including changes in how many pike were being tracked (1 | lake_day)
#   - fish weight, and lakes differing in level and in how variable they are

daily_use <- daily[tracked_h >= min_day_h]
daily_use[, `:=`(
  close_2m     = as.integer(round(close_min_2m * steps_per_min)),
  close_1m     = as.integer(round(close_min_1m * steps_per_min)),
  pair_close   = as.integer(round(pair_close_min * steps_per_min)),
  events_2m    = as.integer(n_events_2m),
  log_h        = log(tracked_h),
  log_pike_h   = log(pike_tracked_h)
)]
message(sprintf("Fish-days used: %d of %d (at least %g h tracked)",
                nrow(daily_use), nrow(daily), min_day_h))

# Measures. 'per_unit' turns the model's counts into the unit shown.
measures <- list(
  close_2m   = list(label = "Minutes within 2 m per hour tracked", effort = "log_h",
                    family = nbinom2, per_unit = 1 / steps_per_min, role = "Main"),
  events_2m  = list(label = "Encounters (2 m) per hour tracked", effort = "log_h",
                    family = nbinom1, per_unit = 1, role = "Second measure"),
  close_1m   = list(label = "Minutes within 1 m per hour tracked", effort = "log_h",
                    family = nbinom2, per_unit = 1 / steps_per_min, role = "Check: closer distance"),
  pair_close = list(label = "Minutes within 2 m per pike-hour tracked", effort = "log_pike_h",
                    family = nbinom2, per_unit = 1 / steps_per_min, role = "Check: effort as pike-hours")
)

# Did a model finish properly?
fit_ok <- function(m) m$fit$convergence == 0 && isTRUE(m$sdr$pdHess)

# Exposed / control ratios, as a table
ratio_table <- function(emm) {
  x <- as.data.table(summary(pairs(emm, reverse = TRUE), infer = TRUE, type = "response"))
  setnames(x, c("asymp.LCL", "asymp.UCL", "p.value"), c("lower", "upper", "p"))
  x[, c("contrast", "SE", "df", "null", "z.ratio") := NULL][]
}
# How well a model reproduces the data (simulated from the model). The
# simulations are kept for the check figure in section 6.
residuals_to_plot <- list()
check_model <- function(m, title) {
  r <- simulateResiduals(m, n = 500)
  residuals_to_plot[[title]] <<- r
  data.table(
    residual_D   = unname(testUniformity(r, plot = FALSE)$statistic),
    dispersion   = unname(testDispersion(r, plot = FALSE)$statistic),
    dispersion_p = testDispersion(r, plot = FALSE)$p.value,
    zero_ratio   = unname(testZeroInflation(r, plot = FALSE)$statistic)
  )
}

q1_models <- list(); q1_ratios <- list(); q1_rates <- list(); q1_checks <- list()
for (sp in species_names) for (ms in names(measures)) {
  s <- measures[[ms]]; key <- paste(sp, ms, sep = "_"); d <- daily_use[Species == sp]
  m_all  <- glmmTMB(as.formula(sprintf(
    "%s ~ treatment + lake + weight_z + offset(%s) + (1 | Prey_ID) + (1 | lake_day)", ms, s$effort)),
    data = d, family = s$family, dispformula = ~ lake)
  m_lake <- update(m_all, . ~ . + treatment:lake)
  if (!fit_ok(m_all) || !fit_ok(m_lake)) warning("Model did not finish properly: ", key)
  q1_models[[key]] <- list(all = m_all, by_lake = m_lake)

  id <- data.table(Species = sp, measure = s$label, role = s$role)
  q1_ratios[[key]] <- cbind(id, rbind(
    ratio_table(emmeans(m_all, ~ treatment, offset = 0))[, lake := "All lakes"],
    ratio_table(emmeans(m_lake, ~ treatment | lake, offset = 0)), use.names = TRUE))
  rates <- as.data.table(summary(emmeans(m_lake, ~ treatment | lake, offset = 0), type = "response"))
  q1_rates[[key]] <- cbind(id, rates[, .(lake, treatment, rate = response * s$per_unit,
                                         lower = asymp.LCL * s$per_unit, upper = asymp.UCL * s$per_unit)])
  q1_checks[[key]] <- cbind(id, fish = uniqueN(d$Prey_ID), fish_days = nrow(d),
                            finished = fit_ok(m_all) && fit_ok(m_lake),
                            treatment_by_lake_p = anova(m_all, m_lake)$`Pr(>Chisq)`[2], check_model(m_all, paste(sp, "-", s$label)))
}
q1_ratios <- rbindlist(q1_ratios); q1_rates <- rbindlist(q1_rates); q1_checks <- rbindlist(q1_checks)
setcolorder(q1_ratios, c("Species", "measure", "role", "lake"))

## 3.1 Shuffle test ----
# A check that does not depend on the models' assumptions. Each fish gets one
# rate; the treatment labels are then shuffled among fish of the same lake
# many times, to see how often chance alone gives a difference this large.
shuffle_test <- function(x) {
  x <- droplevels(x)
  covariates <- if (nlevels(x$lake) > 1) model.matrix(~ lake + weight_z, x) else model.matrix(~ weight_z, x)
  effect <- function(exposed) unname(qr.coef(qr(cbind(covariates, exposed)), x$log_rate)["exposed"])
  exposed  <- as.numeric(x$treatment == "Exposed")
  observed <- effect(exposed)
  groups   <- split(seq_len(nrow(x)), x$lake)
  shuffled <- replicate(n_shuffles, {
    e <- exposed
    for (g in groups) e[g] <- e[g][sample.int(length(g))]
    effect(e)
  })
  data.table(fish = nrow(x), ratio = exp(observed),
             p_shuffle = (1 + sum(abs(shuffled) >= abs(observed) - 1e-12)) / (n_shuffles + 1))
}
# One 30-second step is added so that fish never near a pike can be included
q1_shuffle <- daily_use[, .(log_rate = log((sum(close_2m) + 1) / sum(tracked_h))),
                        by = .(Prey_ID, Species, lake, treatment, weight_z)][
                          , shuffle_test(.SD), by = Species]

message("\nQ1. Exposed / control ratios (1 = no difference):")
print(q1_ratios[, .(Species, role, lake, ratio = round(ratio, 2), lower = round(lower, 2),
                    upper = round(upper, 2), p = round(p, 3))])
message("\nQ1. Shuffle test, time within 2 m:"); print(q1_shuffle)
message("\nQ1. Model checks:"); print(q1_checks[, !"measure"])


# =================================================================-
# 4. Q2 AND Q3: NIGHT, DAWN, DAY AND DUSK ####
# =================================================================-
# One row per fish, date and period. Q2 asks whether time near pike differs
# between periods; Q3 whether the difference between control and exposed fish
# changes with the period. (1 | fish_period) lets each fish have its own
# daily pattern, so that a few fish do not decide the result. In the same way
# (1 | fish_day) allows for a fish's unusual days, and (1 | lake_day_period)
# for a night, dawn, day or dusk on which a whole lake was unusual.

period_data <- hourly[, .(tracked_min = sum(tracked_min), close = sum(close_min_2m)),
                      by = .(Prey_ID, Species, lake, treatment, weight_z, Date, lake_day, period)]
period_data <- period_data[tracked_min >= min_period_min]
period_data[, `:=`(period = factor(period, levels = period_names),
                   fish_period = factor(paste(Prey_ID, period)),
                   fish_day = factor(paste(Prey_ID, Date)),
                   lake_day_period = factor(paste(lake_day, period)),
                   close = as.integer(round(close * steps_per_min)),
                   log_h = log(tracked_min / 60))]

period_models <- list(); q3_ratios <- list(); q2_rates <- list(); period_checks <- list(); q3_shuffle <- list()
for (sp in species_names) {
  d <- period_data[Species == sp]
  m_same <- glmmTMB(close ~ treatment + lake * period + weight_z + offset(log_h) +
                      (1 | Prey_ID) + (1 | fish_period) + (1 | fish_day) +
                      (1 | lake_day) + (1 | lake_day_period),
                    data = d, family = nbinom2, dispformula = ~ lake)
  m_differ    <- update(m_same, . ~ . + treatment:period)
  m_no_period <- update(m_same, . ~ . - period - lake:period)
  ok <- fit_ok(m_same) && fit_ok(m_differ) && fit_ok(m_no_period)
  if (!ok) warning("Period model did not finish properly: ", sp)
  period_models[[sp]] <- list(same = m_same, differ = m_differ)

  r <- ratio_table(emmeans(m_differ, ~ treatment | period, offset = 0))
  # Four periods are compared, so the p values are also corrected for that
  q3_ratios[[sp]] <- r[, `:=`(Species = sp, p_corrected = p.adjust(p, "holm"))]
  rates <- as.data.table(summary(emmeans(m_same, ~ period | lake, offset = 0), type = "response"))
  q2_rates[[sp]] <- rates[, .(Species = sp, lake, period, min_per_h = response / steps_per_min,
                              lower = asymp.LCL / steps_per_min, upper = asymp.UCL / steps_per_min)]
  period_checks[[sp]] <- cbind(data.table(Species = sp, rows = nrow(d), finished = ok,
                                          period_p = anova(m_no_period, m_same)$`Pr(>Chisq)`[2],
                                          treatment_by_period_p = anova(m_same, m_differ)$`Pr(>Chisq)`[2]),
                               check_model(m_differ, paste(sp, "- by period of the day")))

  # Shuffle test for each period: the rate itself, and the rate compared
  # with the same fish's rate in the rest of the day
  q3_shuffle[[sp]] <- rbindlist(lapply(period_names, function(pd) {
    f <- d[, .(close_in = sum(close[period == pd]), h_in = sum(tracked_min[period == pd]) / 60,
               close_out = sum(close[period != pd]), h_out = sum(tracked_min[period != pd]) / 60),
           by = .(Prey_ID, lake, treatment, weight_z)][h_in >= 5 & h_out >= 5]
    f[, `:=`(own = log((close_in + 1) / h_in), rest = log((close_out + 1) / h_out))]
    rbind(shuffle_test(copy(f)[, log_rate := own])[, compared := "rate in this period"],
          shuffle_test(copy(f)[, log_rate := own - rest])[, compared := "relative to the rest of the day"])[
            , `:=`(Species = sp, period = pd)]
  }))
}
q3_ratios <- rbindlist(q3_ratios); q2_rates <- rbindlist(q2_rates)
period_checks <- rbindlist(period_checks); q3_shuffle <- rbindlist(q3_shuffle)
setcolorder(q3_ratios, c("Species", "period")); setcolorder(q3_shuffle, c("Species", "period", "compared"))

message("\nQ2. Minutes within 2 m per hour, by period:"); print(q2_rates)
message("\nQ3. Exposed / control ratios by period:"); print(q3_ratios)
message("\nQ3. Shuffle tests:"); print(q3_shuffle)
message("\nPeriod model checks:"); print(period_checks)


# =================================================================-
# 5. CURVES OVER 24 HOURS (FOR THE FIGURE) ####
# =================================================================-
# One smooth curve per treatment and lake, joined at midnight. The tests for
# Q2 and Q3 are in section 4; these curves show the pattern.

hour_data <- hourly[, .(tracked_min = sum(tracked_min), close = sum(close_min_2m)),
                    by = .(Prey_ID, Species, lake, treatment, weight_z, Date, lake_day, hour)]
hour_data <- hour_data[tracked_min >= min_hour_min]
hour_data[, `:=`(close = as.integer(round(close * steps_per_min)), log_h = log(tracked_min / 60),
                 mid_hour = hour + 0.5, group = interaction(treatment, lake, sep = " | "),
                 clock = as.numeric(as.Date(Date)) * 24 + hour)]
setorder(hour_data, Prey_ID, clock)
# Neighbouring hours are alike. The model allows for this within runs of
# hours without a break; a new run starts after a missing hour.
hour_data[, new_run := c(TRUE, diff(clock) != 1), by = Prey_ID]

curve_models <- list(); curves <- list(); curve_info <- list()
for (sp in species_names) {
  d <- droplevels(hour_data[Species == sp])
  fit_curve <- function(rho) {
    bam(close ~ group + weight_z + offset(log_h) + s(mid_hour, by = group, bs = "cc", k = 10) +
          s(Prey_ID, bs = "re") + s(mid_hour, Prey_ID, bs = "fs", xt = list(bs = "cc"), k = 5, m = 1) +
          s(lake_day, bs = "re"),
        data = d, family = nb(), method = "fREML", discrete = TRUE,
        knots = list(mid_hour = c(0, 24)), rho = rho, AR.start = d$new_run)
  }
  first <- fit_curve(0)
  d[, res := residuals(first, type = "pearson")]
  d[, previous := shift(res), by = Prey_ID]
  rho <- d[new_run == FALSE, cor(res, previous)]
  m <- fit_curve(max(0, rho))
  curve_models[[sp]] <- m

  # Curve for a fish of average weight, with the uncertainty of the average
  # (differences among individual fish and days are left out)
  nd <- CJ(group = levels(d$group), mid_hour = seq(0, 24, by = 0.25))
  nd[, `:=`(group = factor(group, levels = levels(d$group)), weight_z = 0, log_h = 0,
            Prey_ID = d$Prey_ID[1], lake_day = d$lake_day[1])]
  pr <- predict(m, nd, se.fit = TRUE, discrete = FALSE,
                exclude = c("s(Prey_ID)", "s(mid_hour,Prey_ID)", "s(lake_day)"))
  nd[, c("treatment", "lake") := tstrsplit(as.character(group), " | ", fixed = TRUE)]
  curves[[sp]] <- nd[, .(Species = sp, lake, treatment, hour = mid_hour,
                         min_per_h = exp(pr$fit) / steps_per_min,
                         lower = exp(pr$fit - 1.96 * pr$se.fit) / steps_per_min,
                         upper = exp(pr$fit + 1.96 * pr$se.fit) / steps_per_min)]
  curve_info[[sp]] <- data.table(Species = sp, fish_hours = nrow(d), finished = isTRUE(m$converged),
                                 neighbour_correlation = rho, deviance_explained = summary(m, re.test = FALSE)$dev.expl)
}
curves <- rbindlist(curves); curve_info <- rbindlist(curve_info)
message("\nCurves over 24 hours:"); print(curve_info)


# =================================================================-
# 6. FIGURES ####
# =================================================================-

fig_theme <- theme_classic(base_size = 9) +
  theme(strip.background = element_blank(), strip.text = element_text(face = "bold"),
        legend.position = "top", legend.title = element_blank())
trt_fill   <- c(Control = "white", Exposed = "black")
trt_colour <- c(Control = "#0072B2", Exposed = "black")
save_figure <- function(p, name, height_cm) {
  ggsave(file.path(paths$figures, paste0(name, ".png")), p, width = 16, height = height_cm, units = "cm", dpi = 300)
  ggsave(file.path(paths$figures, paste0(name, ".pdf")), p, width = 16, height = height_cm, units = "cm")
}

## 6.1 Time near pike for each fish, with the model's averages ----
fish_rates <- daily_use[, .(min_per_h = sum(close_min_2m) / sum(tracked_h), tracked_h = sum(tracked_h)),
                        by = .(Prey_ID, Species, lake, treatment)]
p_rates <- ggplot(fish_rates, aes(treatment, min_per_h)) +
  geom_point(aes(fill = treatment), shape = 21, size = 1.6, alpha = 0.6,
             position = position_jitter(width = 0.12, height = 0, seed = 1)) +
  geom_pointrange(data = q1_rates[role == "Main"], aes(y = rate, ymin = lower, ymax = upper),
                  colour = "#D55E00", size = 0.35, linewidth = 0.7, position = position_nudge(x = 0.3)) +
  scale_fill_manual(values = trt_fill, guide = "none") +
  facet_wrap(vars(Species, lake), scales = "free_y", labeller = function(x) label_value(x, multi_line = FALSE)) +
  expand_limits(y = 0) +
  labs(x = NULL, y = "Minutes within 2 m of a pike\nper hour tracked") + fig_theme
save_figure(p_rates, "time_near_pike_by_treatment", 11)

## 6.2 Exposed compared with control, by lake and by period ----
ratio_plot <- function(x, y_var, y_lab) {
  ggplot(x, aes(ratio, .data[[y_var]])) +
    geom_vline(xintercept = 1, linetype = "dashed", colour = "grey50") +
    geom_pointrange(aes(xmin = lower, xmax = upper), size = 0.35) +
    scale_x_log10() + facet_wrap(~ Species) +
    labs(x = "Exposed / control, minutes within 2 m of a pike per hour (95% CI)", y = y_lab) + fig_theme
}
save_figure(ratio_plot(q1_ratios[role == "Main"][, lake := factor(lake, levels = rev(c(lakes$lake, "All lakes")))],
                       "lake", NULL), "treatment_ratio_by_lake", 6)
save_figure(ratio_plot(copy(q3_ratios)[, period := factor(period, levels = rev(period_names))], "period", NULL),
            "treatment_ratio_by_period", 6)

## 6.3 Curves over 24 hours ----
p_curves <- ggplot(curves, aes(hour, min_per_h)) +
  geom_ribbon(aes(ymin = lower, ymax = upper, fill = treatment), alpha = 0.18) +
  geom_line(aes(colour = treatment, linetype = treatment), linewidth = 0.7) +
  scale_colour_manual(values = trt_colour) + scale_fill_manual(values = trt_colour) +
  scale_linetype_manual(values = c(Control = "dashed", Exposed = "solid")) +
  scale_x_continuous(breaks = seq(0, 24, 6), expand = c(0, 0)) + expand_limits(y = 0) +
  facet_wrap(vars(Species, lake), scales = "free_y", labeller = function(x) label_value(x, multi_line = FALSE)) +
  labs(x = "Hour of the day", y = "Minutes within 2 m of a pike\nper hour tracked") + fig_theme +
  theme(panel.spacing = unit(0.5, "cm"))
save_figure(p_curves, "time_near_pike_over_24h", 12)

## 6.4 Model checks ----
png(file.path(paths$figures, "model_checks.png"), width = 30, height = 28, units = "cm", res = 150)
par(mfrow = c(4, 3), mar = c(4, 4, 3, 1))
for (nm in names(residuals_to_plot)) {
  plotQQunif(residuals_to_plot[[nm]], main = nm, testUniformity = FALSE, testOutliers = FALSE, testDispersion = FALSE)
}
invisible(dev.off())


# =================================================================-
# 7. SAVE THE RESULTS ####
# =================================================================-

fwrite(q1_ratios,     file.path(paths$tables, "overall_treatment_ratios.csv"))
fwrite(q1_rates,      file.path(paths$tables, "overall_rates.csv"))
fwrite(q1_shuffle,    file.path(paths$tables, "overall_shuffle_test.csv"))
fwrite(q1_checks,     file.path(paths$tables, "overall_model_checks.csv"))
fwrite(q2_rates,      file.path(paths$tables, "period_rates.csv"))
fwrite(q3_ratios,     file.path(paths$tables, "period_treatment_ratios.csv"))
fwrite(q3_shuffle,    file.path(paths$tables, "period_shuffle_tests.csv"))
fwrite(period_checks, file.path(paths$tables, "period_model_checks.csv"))
fwrite(curves,        file.path(paths$tables, "curves_over_24h.csv"))
fwrite(curve_info,    file.path(paths$tables, "curve_model_info.csv"))
fwrite(fish_rates,    file.path(paths$tables, "rates_per_fish.csv"))
writeLines(capture.output(sessionInfo()), file.path(paths$tables, "sessionInfo.txt"))
message("\nDone. Results are in ", paths$tables, " and ", paths$figures)
