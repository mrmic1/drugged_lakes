# =================================================================-
# Encounter rates - results as a Word document ####
# =================================================================-
# Puts the tables and figures made by 07_encounter_rates_all_lakes.R into
# one Word document. Nothing is calculated here: run that script first.
# =================================================================-

suppressPackageStartupMessages({
  library(data.table)   # Read the tables
  library(officer)      # Word document
  library(flextable)    # Word tables
})

tables  <- "./tables/encounter_rates/"
figures <- "./figures/encounter_rates/"
read_table <- function(name) fread(file.path(tables, paste0(name, ".csv")))

# Text for numbers
num <- function(x, digits = 2) formatC(x, format = "f", digits = digits)
p_text <- function(p) fifelse(p < 0.001, "<0.001", num(p, 3))
with_ci <- function(x, lower, upper, digits = 2)
  paste0(num(x, digits), " (", num(lower, digits), "\u2013", num(upper, digits), ")")

doc <- read_docx()
heading <- function(text, level = 1) doc <<- body_add_par(doc, text, style = paste("heading", level))
words   <- function(text) doc <<- body_add_par(doc, text, style = "Normal")
add_table <- function(x, caption) {
  words(caption)
  ft <- fontsize(flextable(as.data.frame(x)), size = 9, part = "all")
  ft <- merge_v(ft, j = 1)
  doc <<- body_add_flextable(doc, autofit(valign(bold(theme_booktabs(ft), part = "header"), valign = "top")))
  words("")
}
add_figure <- function(name, height_cm, caption) {
  doc <<- body_add_img(doc, file.path(figures, paste0(name, ".png")), width = 16 / 2.54, height = height_cm / 2.54)
  words(caption); words("")
}

ratios <- read_table("overall_treatment_ratios"); rates <- read_table("overall_rates")
shuffle <- read_table("overall_shuffle_test"); checks <- read_table("overall_model_checks")
p_rates <- read_table("period_rates"); p_ratios <- read_table("period_treatment_ratios")
p_shuffle <- read_table("period_shuffle_tests"); p_checks <- read_table("period_model_checks")

heading("Encounter rates between prey fish and pike")
words(paste("Near means within 2 m of a pike. Each fish's data stop when it was judged to have died or been eaten.",
            "Ratios are exposed divided by control: 1 means no difference. Ranges are 95% confidence intervals.",
            "Time near pike measures exposure to pike, not the chance of being eaten."))

heading("1. Overall: do exposed and control fish differ?", 2)
add_table(ratios[role %in% c("Main", "Second measure"),
                 .(Species, Measure = measure, Lake = lake, `Exposed / control` = with_ci(ratio, lower, upper), p = p_text(p))],
          "Table 1. Treatment ratios from the daily models.")
add_table(rates[role == "Main", .(Species, Lake = lake, Treatment = treatment, `Minutes per hour` = with_ci(rate, lower, upper))],
          "Table 2. Minutes within 2 m of a pike per hour tracked (model averages).")
add_figure("time_near_pike_by_treatment", 11, "Figure 1. Time near pike for each fish (circles) with model averages and 95% intervals (orange).")
add_figure("treatment_ratio_by_lake", 6, "Figure 2. Treatment ratios for time near pike.")
add_table(rbind(ratios[lake == "All lakes" & grepl("^Check", role),
                       .(Species, Check = sub("^Check: ", "", role), `Exposed / control` = with_ci(ratio, lower, upper), p = p_text(p))],
                shuffle[, .(Species, Check = "shuffled treatment labels", `Exposed / control` = num(ratio), p = p_text(p_shuffle))])[order(Species)],
          "Table 3. The same comparison made in other ways, all lakes together.")

heading("2. Time of day", 2)
add_table(p_rates[, .(Species, Lake = lake, Period = period, `Minutes per hour` = with_ci(min_per_h, lower, upper))],
          "Table 4. Minutes within 2 m of a pike per hour, by period. Dawn is nautical dawn to sunrise; dusk is sunset to nautical dusk.")
wide <- dcast(p_shuffle, Species + period ~ compared, value.var = "p_shuffle")
x <- merge(p_ratios, wide, by = c("Species", "period"), sort = FALSE)
add_table(x[, .(Species, Period = period, `Exposed / control` = with_ci(ratio, lower, upper), p = p_text(p),
                `p, corrected for 4 periods` = p_text(p_corrected),
                `Shuffle p: this period` = p_text(`rate in this period`),
                `Shuffle p: relative to rest of day` = p_text(`relative to the rest of the day`))],
          "Table 5. Treatment ratios by period, all lakes together.")
for (i in seq_len(nrow(p_checks)))
  words(sprintf("%s: test of whether the treatment difference changes with period, p = %s.",
                p_checks$Species[i], p_text(p_checks$treatment_by_period_p[i])))
add_figure("treatment_ratio_by_period", 6, "Figure 3. Treatment ratios by period of the day.")
add_figure("time_near_pike_over_24h", 12, "Figure 4. Time near pike over 24 hours (model curves with 95% intervals).")

heading("3. Model checks", 2)
add_table(rbind(checks[role %in% c("Main", "Second measure"), .(Species, Model = measure, Rows = fish_days, D = num(residual_D, 3),
                         `Dispersion p` = p_text(dispersion_p), `Zeros, observed / expected` = num(zero_ratio))],
                p_checks[, .(Species, Model = "By period of the day", Rows = rows, D = num(residual_D, 3),
                         `Dispersion p` = p_text(dispersion_p), `Zeros, observed / expected` = num(zero_ratio))])[order(Species)],
          "Table 6. How well the models reproduce the data. D is the largest gap between observed and expected residuals (0 is perfect).")

print(doc, target = file.path(tables, "encounter_rate_results.docx"))
message("Saved ", file.path(tables, "encounter_rate_results.docx"))
