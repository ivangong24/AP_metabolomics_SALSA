## ---------------------------
##
## Script name: 15-timeline_figure.R
## Purpose of script: To draw the study timeline figure (Figure S1)
##
## Author: Yufan Gong
##
## Date Created: 2026-09-15
##
## Date Modified: 2026-12-09
##
## Copyright (c) Yufan Gong, 2026
## Email: ivangong@ucla.edu
##
## ---------------------------
##
## Notes: Produces Figure S1
##        (revision_output/figures/cohort/study_timeline.{png,pdf}): (A)
##        calendar coverage of the exposure surfaces, enrollment, the cognitive
##        assessment waves and the plasma specimens drawn per year; (B) six
##        participants spanning the specimen and diagnosis structures, with each
##        draw's 5-year exposure window.
##        Reads: salsa_clean.RData (visit dates, follow-up, dementia/CIND) and
##        combined_data_list_revision.RData (the 1,546 analysed specimens).
##
## ---------------------------

source(here::here("scripts", "stage1_data_preparation", "01-functions.R"))
source(here::here("scripts", "stage2_analysis", "analysis_functions.R"))

rev_announce("15-timeline_figure.R")

load(here::here("data", "processed", "salsa_clean.RData"))
load(rev_here("data", "processed", "combined_data_list_revision.RData"))

WINDOW_YEARS <- 5

PAL <- c(surface_lur = "#436C85",
         surface_nox = "#B73F42",
         enrollment  = "#7E9C7A",
         assessment  = "#5B4B8A",
         draws       = "#DE9960",
         window      = "#7C9A4E",
         draw_pt     = "#DE9960",
         diagnosis   = "#B73F42",
         censor      = "#4A4A4A")

VISITS <- c(bl = "Baseline", av1 = "V1", fv2 = "V2", fv3 = "V3",
            fv4 = "V4", fv5 = "V5", fv6 = "V6")

ASSESS_ROW <- "Cognitive assessment (by visit wave)"

d <- function(x) as.Date(x)

# The specimen frame, with each participant's diagnosis / censoring date ------

clin <- salsa_clean_total |>
  dplyr::mutate(
    rand_id = as.character(.data$rand_id),
    ## dcst is years from baseline to dementia/CIND or to censoring.
    dc_date = .data$bl_date + .data$dcst * 365.25,
    is_case = .data$demcind == "Dementia/CIND") |>
  dplyr::select(rand_id, bl_date, lastdate, dcst, dc_date, is_case)

spec <- combined_data_list_revision[["total"]][["all"]][["covar"]] |>
  dplyr::mutate(rand_id = as.character(.data$rand_id)) |>
  dplyr::select(rand_id, blood_date, wave) |>
  dplyr::left_join(clin, by = "rand_id")

# Cognitive assessment visits, by wave --------------------------------------

visit_long <- salsa_clean_total |>
  dplyr::transmute(rand_id = as.character(.data$rand_id),
                   dplyr::across(dplyr::all_of(paste0(names(VISITS), "_date")))) |>
  tidyr::pivot_longer(-"rand_id", names_to = "visit", values_to = "date") |>
  dplyr::mutate(visit = sub("_date$", "", .data$visit)) |>
  dplyr::filter(!is.na(.data$date))

waves <- visit_long |>
  dplyr::group_by(.data$visit) |>
  dplyr::summarise(n     = dplyr::n(),
                   first = min(.data$date),
                   p10   = stats::quantile(.data$date, 0.10, type = 1),
                   q25   = stats::quantile(.data$date, 0.25, type = 1),
                   med   = stats::median(.data$date),
                   q75   = stats::quantile(.data$date, 0.75, type = 1),
                   p90   = stats::quantile(.data$date, 0.90, type = 1),
                   last  = max(.data$date),
                   .groups = "drop") |>
  dplyr::mutate(visit = factor(.data$visit, levels = names(VISITS)),
                wave  = unname(VISITS[as.character(.data$visit)]),
                row   = ASSESS_ROW) |>
  dplyr::arrange(.data$visit)

# Panel A: the study --------------------------------------------------------

draws_yr <- spec |>
  dplyr::count(year = lubridate::year(.data$blood_date), name = "n") |>
  dplyr::mutate(date = as.Date(paste0(.data$year, "-07-01")),
                row  = "Plasma specimens drawn (by calendar year)")

spans <- tibble::tribble(
  ~row,                                   ~start,        ~end,          ~key,
  "Air toxics and criteria LUR surfaces", "1989-01-01",  "2007-12-31",  "surface_lur",
  "CALINE4 traffic NOx surface",          "1998-01-01",  "2002-12-31",  "surface_nox",
  "Enrollment",                           "1998-02-26",  "1999-09-28",  "enrollment") |>
  dplyr::mutate(start = d(.data$start), end = d(.data$end))

row_levels <- c("Air toxics and criteria LUR surfaces",
                "CALINE4 traffic NOx surface",
                "Enrollment",
                ASSESS_ROW,
                "Plasma specimens drawn (by calendar year)")

spans    <- dplyr::mutate(spans,    row = factor(.data$row, levels = row_levels))
draws_yr <- dplyr::mutate(draws_yr, row = factor(.data$row, levels = row_levels))
waves    <- dplyr::mutate(waves,    row = factor(.data$row, levels = row_levels))

pA <- ggplot() +
  geom_segment(data = spans,
               aes(x = start, xend = end, y = row, yend = row, colour = key),
               linewidth = 7, lineend = "round", alpha = 0.85) +
  geom_segment(data = waves,
               aes(x = p10, xend = p90, y = row, yend = row),
               colour = PAL[["assessment"]], linewidth = 0.7, alpha = 0.8) +
  geom_segment(data = waves,
               aes(x = q25, xend = q75, y = row, yend = row),
               colour = PAL[["assessment"]], linewidth = 5, lineend = "butt",
               alpha = 0.45) +
  geom_point(data = waves, aes(x = med, y = row),
             shape = 21, size = 3.6, fill = PAL[["assessment"]],
             colour = "white", stroke = 0.9) +
  geom_text(data = waves, aes(x = med, y = row, label = wave),
            vjust = -1.7, size = 3.6, colour = PAL[["assessment"]],
            fontface = "bold") +
  geom_text(data = waves, aes(x = med, y = row, label = n),
            vjust = 2.5, size = 3.3, colour = "grey30") +
  geom_point(data = draws_yr,
             aes(x = date, y = row, size = n),
             shape = 21, fill = PAL[["draws"]], colour = "grey20", stroke = 0.6) +
  geom_text(data = draws_yr, aes(x = date, y = row, label = n),
            vjust = -1.9, size = 4, colour = "grey25") +
  scale_colour_manual(values = PAL, guide = "none") +
  scale_size_area(max_size = 13, guide = "none") +
  scale_x_date(date_breaks = "2 years", date_labels = "%Y",
               limits = c(d("1988-06-01"), d("2008-12-31")), expand = c(0.01, 0)) +
  labs(x = NULL, y = NULL,
       title = "A. Study timeline",
       subtitle = paste0(
         "Exposure surfaces, enrollment, the ", nrow(spec),
         " plasma specimens by calendar year of draw, and cognitive assessment\n",
         "Assessment waves: point = median field date, bar = IQR, ",
         "whisker = 10th-90th percentile, count = number assessed")) +
  theme_bw() +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major.y = element_blank(),
        plot.title = element_text(hjust = 0))

# Panel B: six participants, as an illustration -----------------------------

per <- spec |>
  dplyr::group_by(.data$rand_id) |>
  dplyr::summarise(n_draw = dplyr::n(),
                   first  = min(.data$blood_date),
                   last   = max(.data$blood_date),
                   bl     = dplyr::first(.data$bl_date),
                   lastdate = dplyr::first(.data$lastdate),
                   dc_date  = dplyr::first(.data$dc_date),
                   dcst     = dplyr::first(.data$dcst),
                   is_case  = dplyr::first(.data$is_case),
                   .groups = "drop")

pick <- function(df) df |> dplyr::arrange(.data$rand_id) |> dplyr::slice(1) |>
  dplyr::pull(.data$rand_id)

chosen <- c(
  A = pick(per |> dplyr::filter(!is_case, n_draw == 1)),
  B = pick(per |> dplyr::filter(!is_case, n_draw == 2)),
  C = pick(per |> dplyr::filter(!is_case, n_draw >= 3)),
  D = pick(per |> dplyr::filter(is_case, dcst > 0, dc_date > last)),
  E = pick(per |> dplyr::filter(is_case, dcst > 0, dc_date < last)),
  F = pick(per |> dplyr::filter(is_case, dcst == 0)))

label_map <- tibble::tibble(rand_id = unname(chosen), label = names(chosen))
lab_levels <- rev(names(chosen))

draws_b <- spec |>
  dplyr::inner_join(label_map, by = "rand_id") |>
  dplyr::mutate(
    label     = factor(.data$label, levels = lab_levels),
    win_end   = as.Date(paste0(lubridate::year(.data$blood_date) - 1, "-12-31")),
    win_start = as.Date(paste0(lubridate::year(.data$blood_date) - WINDOW_YEARS,
                               "-01-01")))

marks <- per |>
  dplyr::inner_join(label_map, by = "rand_id") |>
  dplyr::mutate(label = factor(.data$label, levels = lab_levels))

visits_b <- visit_long |>
  dplyr::inner_join(label_map, by = "rand_id") |>
  dplyr::mutate(label = factor(.data$label, levels = lab_levels))

draws_b <- draws_b |>
  dplyr::group_by(.data$label) |>
  dplyr::arrange(.data$blood_date, .by_group = TRUE) |>
  dplyr::mutate(offset = (dplyr::row_number() - (dplyr::n() + 1) / 2) * 0.17) |>
  dplyr::ungroup() |>
  dplyr::mutate(ypos = as.numeric(.data$label) + .data$offset)

pB <- ggplot() +
  geom_rect(data = draws_b,
            aes(xmin = win_start, xmax = win_end,
                ymin = ypos - 0.065, ymax = ypos + 0.065),
            fill = PAL[["window"]], alpha = 0.30,
            colour = PAL[["window"]], linewidth = 0.35) +
  geom_segment(data = marks,
               aes(x = bl, xend = lastdate,
                   y = as.numeric(label), yend = as.numeric(label)),
               colour = PAL[["assessment"]], linewidth = 0.6,
               linetype = "dashed") +
  geom_point(data = marks, aes(x = bl, y = as.numeric(label)),
             shape = 124, size = 6, colour = PAL[["assessment"]]) +
  geom_point(data = visits_b, aes(x = date, y = as.numeric(label)),
             shape = 21, size = 2.8, fill = PAL[["assessment"]],
             colour = "white", stroke = 0.6) +
  geom_point(data = draws_b, aes(x = blood_date, y = ypos),
             shape = 21, size = 4.2, fill = PAL[["draw_pt"]],
             colour = "grey20", stroke = 0.6) +
  geom_point(data = marks |> dplyr::filter(is_case),
             aes(x = dc_date, y = as.numeric(label)),
             shape = 4, size = 5.5, stroke = 1.7, colour = PAL[["diagnosis"]]) +
  geom_point(data = marks,
             aes(x = lastdate, y = as.numeric(label)),
             shape = 124, size = 6, colour = PAL[["censor"]]) +
  scale_y_continuous(breaks = seq_along(lab_levels), labels = lab_levels,
                     limits = c(0.4, length(lab_levels) + 0.6)) +
  scale_x_date(date_breaks = "2 years", date_labels = "%Y",
               limits = c(d("1988-06-01"), d("2008-12-31")), expand = c(0.01, 0)) +
  labs(x = "Calendar year", y = "Participant",
       title = "B. Specimen and follow-up structures, illustrated",
       subtitle = paste0(
         "Six participants chosen to span the structures in the cohort, not to represent it\n",
         "Purple dots: cognitive assessment visits, on a dashed thread from baseline to ",
         "last contact · orange circles: plasma draw\n",
         "Green bars: the ", WINDOW_YEARS,
         "-year exposure window preceding each draw · red ×: dementia/CIND diagnosis")) +
  theme_bw() +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major.y = element_blank(),
        plot.title = element_text(hjust = 0))

fig <- pA / pB + patchwork::plot_layout(heights = c(1, 1.3))

rev_save_plot(fig, "study_timeline", "cohort", width = 15, height = 10.5)
ggplot2::ggsave(file.path(rev_dir("figures", "cohort"), "study_timeline.pdf"),
                fig & REV_TEXT, width = 15, height = 10.5)

#--------------------------------End of the code--------------------------------
