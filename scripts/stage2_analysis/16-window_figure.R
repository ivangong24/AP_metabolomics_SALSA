## ---------------------------
##
## Script name: 16-window_figure.R
## Purpose of script: To create the exposure window sensitivity figure (Figure
##                    S6)
##
## Author: Yufan Gong
##
## Date Created: 2026-09-22
##
## Date Modified: 2026-12-09
##
## Copyright (c) Yufan Gong, 2026
## Email: ivangong@ucla.edu
##
## ---------------------------
##
## Notes: Produces Figure S6
##        (revision_output/figures/windows/window_sensitivity_pooled.{png,pdf}),
##        comparing the 3-, 5- and 10-year PC1 indices, all Rubin-pooled at m =
##        10: (A) index distributions, (B) the two Level 1 identifications under
##        each window, (C) feature-level coefficients of the 3- and 10-year
##        windows against the 5-year primary window. Also writes
##        tables/windows/window_sensitivity_summary.xlsx with the sign, nominal
##        and FDR agreement counts reported in the Results.
##        Reads: tables/imputation/mwas_pooled{,_w3,_w10}.xlsx (06-imputation.R)
##        and combined_data_list_revision.RData.
##
## ---------------------------

source(here::here("scripts", "stage1_data_preparation", "01-functions.R"))
source(here::here("scripts", "stage2_analysis", "analysis_functions.R"))

pacman::p_load("ggpubr")

rev_announce("16-window_figure.R")

load(rev_here("data", "processed", "combined_data_list_revision.RData"))

WINDOWS <- tibble::tribble(
  ~key,   ~col,                ~table,               ~label,
  "w3",   "comp_pca_all_w3",   "mwas_pooled_w3",     "3-year",
  "w5",   "comp_pca_all",      "mwas_pooled",        "5-year",
  "w10",  "comp_pca_all_w10",  "mwas_pooled_w10",    "10-year")

WIN_LEVELS <- WINDOWS$label
PLAT_LAB   <- c(c18 = "C18/neg-", hilic = "HILIC/pos+")

LEVEL1 <- c("Taurine"       = "mz_rt_126.022_63.9325",
            "Aspartic acid" = "mz_rt_134.0449_98.2843")

# Pooled results, one frame ----------------------------------------------------

read_window <- function(tbl, label) {
  path <- rev_here("tables", "imputation", paste0(tbl, ".xlsx"))
  if (!file.exists(path)) {
    stop("Missing ", path, "\n  Produced by: 06-imputation.R",
         if (tbl != "mwas_pooled")
           paste0(" with IMPUTATION_EXPOSURE=", sub("mwas_pooled_", "comp_pca_all_", tbl))
         else "")
  }
  readxl::read_xlsx(path) |>
    dplyr::transmute(met = .data$met, platform = .data$platform,
                     window = label, m = .data$m,
                     est = .data$qbar, se = .data$se_pooled,
                     df = .data$df_br, p = .data$p_pooled,
                     fdr = .data$fdr_pooled)
}

pooled <- purrr::pmap(list(WINDOWS$table, WINDOWS$label), read_window) |>
  purrr::list_rbind() |>
  dplyr::mutate(window = factor(.data$window, levels = WIN_LEVELS))

stopifnot(all(pooled$m == 10))
message("  pooled estimates: ", nrow(pooled), " rows, m = ", pooled$m[1])

# Panel A: the index itself ----------------------------------------------------

scores <- combined_data_list_revision[["total"]][["all"]][["covar"]] |>
  dplyr::select(dplyr::all_of(WINDOWS$col)) |>
  tidyr::pivot_longer(dplyr::everything(), names_to = "col",
                      values_to = "score") |>
  dplyr::left_join(dplyr::select(WINDOWS, col, label), by = "col") |>
  dplyr::mutate(window = factor(.data$label, levels = WIN_LEVELS))

score_stats <- scores |>
  dplyr::group_by(.data$window) |>
  dplyr::summarise(sd = stats::sd(.data$score), iqr = stats::IQR(.data$score),
                   top = max(.data$score), .groups = "drop") |>
  dplyr::mutate(lab = sprintf("SD %.2f\nIQR %.2f", .data$sd, .data$iqr))

panel_a <- ggplot(scores, aes(x = window, y = score)) +
  geom_violin(fill = "#436C85", colour = NA, alpha = 0.45, width = 0.9) +
  geom_boxplot(width = 0.16, outlier.size = 0.3, outlier.alpha = 0.3,
               linewidth = 0.35, fill = "white", colour = "grey25") +
  geom_text(data = score_stats, aes(x = window, y = top, label = lab),
            vjust = -0.25, size = 4.2, lineheight = 1.05, colour = "grey25",
            inherit.aes = FALSE) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.22))) +
  labs(x = "Averaging window", y = "PC1 index score",
       title = "Index distribution",
       subtitle = paste0(
         "1,546 specimens, before the divide-by-SD rescaling.\n",
         "The 3-year index uses seven pollutants: CALINE4 NOx covers ",
         "1998-2002 only.")) +
  theme_classic() +
  theme(plot.title    = element_text(face = "bold", size = 16, hjust = 0.5),
        plot.subtitle = element_text(size = 11, colour = "grey30",
                                     hjust = 0.5, lineheight = 1.2),
        axis.title    = element_text(face = "bold", size = 14),
        axis.text     = element_text(size = 13))

# Panel B: the two Level 1 identifications -------------------------------------

level1 <- pooled |>
  dplyr::filter(.data$met %in% LEVEL1) |>
  dplyr::mutate(
    compound = factor(names(LEVEL1)[match(.data$met, LEVEL1)],
                      levels = names(LEVEL1)),
    tcrit = stats::qt(0.975, df = .data$df),
    pct    = (2^.data$est - 1) * 100,
    pct_lo = (2^(.data$est - .data$tcrit * .data$se) - 1) * 100,
    pct_hi = (2^(.data$est + .data$tcrit * .data$se) - 1) * 100,
    star   = dplyr::case_when(.data$fdr < 0.05 ~ "FDR < 0.05",
                              .data$fdr < 0.10 ~ "FDR < 0.10",
                              TRUE             ~ "FDR >= 0.10"))

stopifnot(nrow(level1) == 2 * nrow(WINDOWS))

panel_b <- ggplot(level1, aes(x = window, y = pct, colour = star)) +
  geom_hline(yintercept = 0, linetype = "dotted", colour = "grey60") +
  geom_errorbar(aes(ymin = pct_lo, ymax = pct_hi), width = 0.12,
                linewidth = 0.8) +
  geom_point(size = 3.4) +
  facet_wrap(~ compound) +
  scale_colour_manual(
    values = c("FDR < 0.05" = "#B73F42", "FDR < 0.10" = "#DE9960",
               "FDR >= 0.10" = "#436C85"),
    name = "Pooled FDR", drop = FALSE) +
  labs(x = "Averaging window",
       y = "% difference per SD of the index",
       title = "Confirmed identifications",
       subtitle = paste0("Both are inverse under every window; aspartic acid ",
                         "reaches FDR < 0.05 only at five years.")) +
  theme_classic() +
  theme(plot.title    = element_text(face = "bold", size = 16, hjust = 0.5),
        plot.subtitle = element_text(size = 11, colour = "grey30",
                                     hjust = 0.5, lineheight = 1.2),
        axis.title    = element_text(face = "bold", size = 14),
        axis.text     = element_text(size = 13),
        strip.text    = element_text(face = "bold", size = 14),
        legend.position   = "bottom",
        legend.background = element_rect(colour = "grey80", fill = "white",
                                         linewidth = 0.5),
        legend.margin     = margin(4, 6, 4, 6),
        legend.title      = element_text(face = "bold", size = 13),
        legend.text       = element_text(size = 12))

# Panel C: feature-level coefficients ------------------------------------------

ref <- pooled |> dplyr::filter(.data$window == "5-year")

scatter_dat <- pooled |>
  dplyr::filter(.data$window != "5-year") |>
  dplyr::inner_join(ref, by = c("met", "platform"),
                    suffix = c("_cmp", "_ref")) |>
  dplyr::mutate(
    column_type = unname(PLAT_LAB[.data$platform]),
    panel = factor(paste0(.data$window_cmp, " versus 5-year  |  ",
                          .data$column_type),
                   levels = tidyr::expand_grid(
                     w = setdiff(WIN_LEVELS, "5-year"),
                     p = unname(PLAT_LAB)) |>
                     dplyr::transmute(l = paste0(.data$w,
                                                 " versus 5-year  |  ",
                                                 .data$p)) |>
                     dplyr::pull(.data$l)),
    x = .data$est_ref, y = .data$est_cmp,
    class = si_scatter_class(.data$p_ref, .data$p_cmp,
                             "5-year P < 0.05",
                             "Comparison window P < 0.05"))

## Agreement among the features at FDR < 0.05 in the 5-year primary analysis
keep_note <- scatter_dat |>
  dplyr::filter(.data$fdr_ref < 0.05) |>
  dplyr::group_by(.data$window_cmp, .data$column_type) |>
  dplyr::summarise(n = dplyr::n(),
                   same = sum(sign(.data$x) == sign(.data$y)),
                   nom  = sum(.data$p_cmp < 0.05),
                   fdr  = sum(.data$fdr_cmp < 0.05), .groups = "drop")

print(as.data.frame(keep_note))
rev_save_table(keep_note, "window_sensitivity_summary", "windows")

corner <- keep_note |>
  dplyr::mutate(
    panel = factor(paste0(.data$window_cmp, " versus 5-year  |  ",
                          .data$column_type),
                   levels = levels(scatter_dat$panel)),
    label = sprintf("%d of %d keep sign\n%d stay P < 0.05\n%d stay FDR < 0.05",
                    .data$same, .data$n, .data$nom, .data$fdr)) |>
  dplyr::select(panel, label)

panel_c <- si_agreement_scatter(
  scatter_dat,
  xlab = "Coefficient, 5-year window (primary)",
  ylab = "Coefficient, comparison window",
  title = "Feature-level coefficients by averaging window",
  subtitle = paste0("Among the features the 5-year primary analysis calls ",
                    "significant at FDR < 0.05."),
  corner_labels = corner)

# Compose and save -------------------------------------------------------------

fig <- ((panel_a | panel_b) + patchwork::plot_layout(widths = c(1, 1.5))) /
  panel_c +
  patchwork::plot_layout(heights = c(1, 1.5)) +
  patchwork::plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(face = "bold", size = 22))

out_png <- file.path(rev_dir("figures", "windows"),
                     "window_sensitivity_pooled.png")
ggplot2::ggsave(out_png, fig, width = 16, height = 15, dpi = 300, bg = "white")
ggplot2::ggsave(sub("\\.png$", ".pdf", out_png), fig,
                width = 16, height = 15)
message("  figure -> ", out_png)

#--------------------------------End of the code--------------------------------
