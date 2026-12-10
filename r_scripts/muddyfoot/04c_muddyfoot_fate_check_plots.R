# =================================================================-
# Lake Muddyfoot - Check pages for proposed fates ####
# =================================================================-
#
# One page per prey fish whose fate needs checking by hand: every fish not
# recovered alive, and any fish recovered alive whose tracking shows a
# signature. Each page shows:
#   A. Daily share of paired tracking time within the encounter distance of
#      each pike (a tag inside a pike stays close to that one pike).
#   B. Daily spread of the fish's positions against the reference-tag
#      threshold (a dead tag stays below the line).
#   C. Positions around the proposed cut time (or the last days of tracking),
#      with the inferred pike's positions over the same period.
# Use the pages to fill in final_fate and final_cut_time in
# muddyfoot_fate_decisions.csv, then rerun script 04b.
#
# Reads the tables written by script 04b.
# =================================================================-

suppressPackageStartupMessages({
  library(ctmm)
  library(data.table)
  library(sf)
  library(ggplot2)
  library(patchwork)
})
Sys.setenv(TZ = "Europe/Stockholm")
source("./R/encounter_functions.R")

paths <- list(
  telem      = "./data/telem_obj/muddyfoot/",
  encounters = "./data/encounters/muddyfoot/",
  polygon    = "./data/lake_params/polygons/muddyfoot_polygon.gpkg",
  figures    = "./figures/muddyfoot/fate_checks/",
  logs       = "./outputs/muddyfoot/logs/"
)
for (p in c(paths$figures, paths$logs)) if (!dir.exists(p)) dir.create(p, recursive = TRUE)
tz <- "Europe/Stockholm"

# Days of positions shown on the map either side of the cut time (or before
# the end of tracking when there is no cut)
map_days <- 2

# Page size (cm) and resolution
page_width_cm  <- 18
page_height_cm <- 20
page_dpi       <- 200

# Colour-blind-safe colours for the pike (Okabe-Ito), with line types
pike_colours <- c("#E69F00", "#56B4E9", "#009E73", "#0072B2", "#D55E00", "#CC79A7")


# =================================================================-
# 1. DATA ####
# =================================================================-

# Times are written as local (Stockholm) clock times; read them as text so
# they are not taken as UTC
fate      <- fread(file.path(paths$encounters, "muddyfoot_fate_table_proposed.csv"),
                   colClasses = list(character = c("proposed_cut_time", "track_end")))
pair_days <- fread(file.path(paths$encounters, "muddyfoot_daily_pair_encounters.csv"))
spread    <- fread(file.path(paths$encounters, "muddyfoot_daily_spread.csv"))
thr       <- fread(file.path(paths$encounters, "muddyfoot_stationary_thresholds.csv"))
fate[, proposed_cut_time := as.POSIXct(fifelse(proposed_cut_time == "", NA_character_, proposed_cut_time), tz = tz)]
fate[, track_end := as.POSIXct(fifelse(track_end == "", NA_character_, track_end), tz = tz)]

tels <- lapply(c(pike = "pike", perch = "perch", roach = "roach"), function(sp)
  readRDS(file.path(paths$telem, paste0(sp, "_muddyfoot_tel_thinned.rds"))))
prey_tels <- c(tels$perch, tels$roach)
track_projection <- unique(vapply(c(tels$pike, prey_tels), ctmm::projection, ""))
stopifnot("Tracks do not share one projection" = length(track_projection) == 1)
lake <- st_transform(st_read(paths$polygon, quiet = TRUE), track_projection)

main_lab  <- dist_label(encounter_distance_m)
close_col <- paste0("close_min_", main_lab)
pike_ids  <- sort(names(tels$pike))
names(pike_colours) <- pike_ids[seq_along(pike_colours)]

to_check <- fate[proposed_fate != "recovered alive" |
                   (!is.na(conflict) & conflict != "") |
                   !signature %in% c("none", "tracking ended early")]
message(nrow(to_check), " fish to check")


# =================================================================-
# 2. ONE PAGE PER FISH ####
# =================================================================-

positions <- function(tel, from, to) {
  d <- data.table(t = tel$t, x = tel$x, y = tel$y)
  d[t >= as.numeric(from) & t <= as.numeric(to)]
}

check_page <- function(r) {
  id  <- r$Prey_ID
  cut <- r$proposed_cut_time

  # A. Daily share of paired time close to each pike
  pd <- pair_days[Prey_ID == id, .(Date = as.Date(Date), Pred_ID,
                                   pct_close = 100 * get(close_col) / (tracked_h * 60))]
  if (!nrow(pd)) pd <- data.table(Date = as.Date(NA), Pred_ID = NA_character_, pct_close = NA_real_)
  pA <- ggplot(pd, aes(Date, pct_close, colour = Pred_ID, linetype = Pred_ID)) +
    geom_line() + geom_point(size = 0.8) +
    scale_colour_manual(values = pike_colours, name = "Pike") +
    scale_linetype_discrete(name = "Pike") +
    labs(x = NULL, y = sprintf("Time within %s m (%%)", encounter_distance_m),
         title = "A. Time close to each pike") +
    theme_classic(base_size = 9)

  # B. Daily spread of positions against the reference threshold
  sd <- spread[Prey_ID == id, .(Date = as.Date(Date), spread_m, stationary)]
  pB <- ggplot(sd, aes(Date, spread_m)) +
    geom_hline(yintercept = thr$daily_spread_m, linetype = "dashed") +
    geom_line(colour = "grey50") +
    geom_point(aes(shape = stationary), size = 1.2, fill = "black") +
    scale_shape_manual(values = c(`FALSE` = 1, `TRUE` = 16), name = "Stationary day") +
    scale_y_log10() +
    labs(x = NULL, y = "Daily spread (m, log scale)",
         title = sprintf("B. Daily spread of positions (dashed: reference tag, %.2f m)",
                         thr$daily_spread_m)) +
    theme_classic(base_size = 9)

  if (all(is.na(pd$pct_close)))
    pA <- pA + annotate("text", x = as.Date(if (is.na(cut)) r$track_end else cut, tz = tz), y = 0,
                        label = "No distances to pike", size = 3)
  if (!is.na(cut)) {
    pA <- pA + geom_vline(xintercept = as.Date(cut, tz = tz), linetype = "dotted")
    pB <- pB + geom_vline(xintercept = as.Date(cut, tz = tz), linetype = "dotted")
  }

  # C. Positions around the cut time, or the last days of tracking
  if (!is.na(cut)) {
    from <- cut - map_days * 86400; to <- cut + map_days * 86400
    window_lab <- sprintf("%d days either side of the cut", map_days)
  } else {
    to <- r$track_end; from <- to - map_days * 86400
    window_lab <- sprintf("last %d days of tracking", map_days)
  }
  prey_pos <- positions(prey_tels[[id]], from, to)
  prey_pos[, hours := (t - as.numeric(from)) / 3600]
  pC <- ggplot() + geom_sf(data = lake, fill = NA, colour = "grey40")
  pike <- r$inferred_pike
  if (!is.na(pike) && pike != "") {
    pike_pos <- positions(tels$pike[[pike]], from, to)
    pC <- pC + geom_point(data = pike_pos, aes(x, y), colour = "grey70", size = 0.3)
    window_lab <- paste0(window_lab, "; grey: pike ", pike)
  }
  pC <- pC +
    geom_point(data = prey_pos, aes(x, y, colour = hours), size = 0.4) +
    scale_colour_viridis_c(name = "Hours from\nwindow start") +
    coord_sf(datum = sf::st_crs(track_projection)) +
    labs(x = "Easting (m)", y = "Northing (m)", title = paste("C. Positions,", window_lab)) +
    theme_classic(base_size = 9)

  header <- sprintf("%s  %s, %s  |  proposed: %s%s\nSignature: %s%s  |  drain-down: %s",
                    id, r$Species, r$prey_treatment, r$proposed_fate,
                    if (!is.na(cut)) paste0(" (cut ", format(cut, "%d %b %H:%M"), ")") else "",
                    r$signature,
                    if (!is.na(pike) && pike != "") paste0(" (pike ", pike, ")") else "",
                    if (is.na(r$drain_down_notes) || r$drain_down_notes == "") "no notes" else r$drain_down_notes)
  if (!is.na(r$conflict) && r$conflict != "") header <- paste0(header, "\nConflict: ", r$conflict)

  (pA / pB / pC) + plot_layout(heights = c(1, 1, 1.6)) +
    plot_annotation(title = header, theme = theme(plot.title = element_text(size = 9)))
}

pages <- list()
for (i in seq_len(nrow(to_check))) {
  r <- to_check[i]
  p <- check_page(r)
  file <- file.path(paths$figures, paste0(gsub("[^A-Za-z]+", "_", r$proposed_fate), "_", r$Prey_ID, ".png"))
  ggsave(file, p, width = page_width_cm, height = page_height_cm, units = "cm", dpi = page_dpi)
  pages[[r$Prey_ID]] <- p
}

# All pages in one PDF
pdf(file.path(paths$figures, "muddyfoot_fate_checks.pdf"),
    width = page_width_cm / 2.54, height = page_height_cm / 2.54)
for (p in pages) print(p)
invisible(dev.off())
message("Check pages written to ", paths$figures)

writeLines(capture.output(sessionInfo()), file.path(paths$logs, "04c_muddyfoot_sessionInfo.txt"))
