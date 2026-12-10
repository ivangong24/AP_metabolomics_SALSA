## ---------------------------
##
## Script name: 14-table2_taurine.R
## Purpose of script: To build Table 2 (Level 1 identifications) and the taurine
##                    adduct figure (Figure S3)
##
## Author: Yufan Gong
##
## Date Created: 2026-09-12
##
## Date Modified: 2026-12-09
##
## Copyright (c) Yufan Gong, 2026
## Email: ivangong@ucla.edu
##
## ---------------------------
##
## Notes: Produces, for the primary analysis (PC1 index, 5-year window, full
##        cohort, primary covariate set, Rubin-pooled):
##        - Table 2: features at pooled FDR < 0.05 with a Level 1
##          identification, with the change in log2 abundance and the percent
##          difference, 100 * (2^b - 1), per SD of the index and 95% CIs from
##          the Barnard-Rubin degrees of freedom
##          (revision_output/tables/mwas/table2_level1.{xlsx,html,docx});
##        - Figure S3: the three taurine adducts ([M+H]+, [M+Na]+,
##          [M+2Na-H]+), with observed versus theoretical m/z, their pairwise
##          correlation across specimens and their pooled associations
##          (revision_output/figures/annotation/fig_taurine_adducts.png).
##        Reads: tables/imputation/mwas_pooled.xlsx (06-imputation.R),
##        mwas_annotation_revision.RData (04-mwas_annotation.R),
##        combined_data_list_revision.RData, salsa_clean.RData and the
##        ComBat-corrected HILIC feature table (med_hil_raw_combat.Rdata).
##
## ---------------------------

source(here::here("scripts", "stage1_data_preparation", "01-functions.R"))
source(here::here("scripts", "stage2_analysis", "analysis_functions.R"))

pacman::p_load("gt")

rev_announce("14-table2_taurine.R")

EXPOSURE <- "comp_pca_all"

load(rev_here("data", "metabolomics", "results", "mwas_annotation_revision.RData"))
load(rev_here("data", "processed", "combined_data_list_revision.RData"))
load(here::here("data", "processed", "salsa_clean.RData"))
load(here::here("data", "metabolomics", "processed", "med_hil_raw_combat.Rdata"))

pooled <- readxl::read_xlsx(rev_here("tables", "imputation", "mwas_pooled.xlsx"))
M_USED <- pooled$m[1]

PLATFORM_LABEL <- c(c18 = "C18/neg-", hilic = "HILIC/pos+")

add_mz_rt <- function(d) {
  d |> dplyr::mutate(
    mz = as.numeric(stringr::str_extract(.data$met, "(?<=mz_rt_)[0-9.]+")),
    rt = as.numeric(stringr::str_extract(.data$met, "[0-9.]+$")))
}

annot <- purrr::imap(list(c18 = mwas_full_annotated_list_c18,
                          hilic = mwas_full_annotated_list_hilic),
  function(o, pf) {
    o[["total"]][["all"]][["covar"]][[EXPOSURE]] |>
      dplyr::mutate(platform_key = pf)
  }) |> purrr::list_rbind()

# Table 2 ----------------------------------------------------------------------

## Significance criteria, pooled primary analysis
tab <- pooled |>
  dplyr::select(met, platform_key = platform, qbar, se_pooled, df_br,
                p_pooled, fdr_pooled) |>
  dplyr::inner_join(
    annot |> dplyr::select(met, platform_key, compound, confidence_level,
                           reference, adduct, delta_ppm, multiple_match,
                           n_candidates),
    by = c("met", "platform_key")) |>
  dplyr::filter(.data$fdr_pooled < 0.05,
                !is.na(.data$confidence_level), .data$confidence_level == 1) |>
  add_mz_rt() |>
  dplyr::mutate(
    metabolite = candidate_display_name(.data$compound),
    platform   = unname(PLATFORM_LABEL[.data$platform_key]),
    tcrit = stats::qt(0.975, df = .data$df_br),
    lo = .data$qbar - .data$tcrit * .data$se_pooled,
    hi = .data$qbar + .data$tcrit * .data$se_pooled,
    ## Percent difference per SD
    pct = 100 * (2^.data$qbar - 1),
    pct_lo = 100 * (2^.data$lo - 1),
    pct_hi = 100 * (2^.data$hi - 1),
    estimate = sprintf("%.3f (%.3f, %.3f)", .data$qbar, .data$lo, .data$hi),
    pct_str  = sprintf("%.1f (%.1f, %.1f)", .data$pct, .data$pct_lo, .data$pct_hi),
    ident = "Accurate mass + retention time vs authenticated standard",
    candidates = dplyr::if_else(
      .data$multiple_match,
      "1 compound (stereoisomers not resolved)", "1 compound"),
    p_str = formatC(.data$p_pooled, format = "e", digits = 2),
    fdr_str = sprintf("%.3f", .data$fdr_pooled)) |>
  dplyr::arrange(.data$p_pooled)

rev_save_table(tab, "table2_level1", "mwas")

gt_tab <- tab |>
  dplyr::select(metabolite, platform, mz, rt, adduct, delta_ppm,
                ident, candidates, estimate, pct_str, p_str, fdr_str) |>
  gt::gt() |>
  gt::tab_header(
    title = gt::md("**Table 2. Metabolites associated with the air-toxicant index at FDR < 0.05 with Level 1 identification**"),
    subtitle = gt::md(glue::glue(
      "Primary analysis: unsupervised PC1 index, full cohort (1,546 specimens from 952 participants), ",
      "primary covariate set, Rubin-pooled over m = {M_USED} imputations, ",
      "Benjamini–Hochberg within platform."))) |>
  gt::cols_label(
    metabolite = "Metabolite", platform = "Column", mz = gt::md("*m/z*"),
    rt = "RT (s)", adduct = "Adduct", delta_ppm = "Mass error (ppm)",
    ident = "Basis of identification", candidates = "Candidate matches",
    estimate = gt::md("Δ log₂ abundance per SD (95% CI)"),
    pct_str = "% difference per SD (95% CI)",
    p_str = gt::md("*P*"), fdr_str = "FDR") |>
  gt::fmt_number(columns = c(mz), decimals = 4) |>
  gt::fmt_number(columns = c(rt, delta_ppm), decimals = 2) |>
  gt::tab_spanner(label = "Feature and identification",
                  columns = c(platform, mz, rt, adduct, delta_ppm, ident,
                              candidates)) |>
  gt::tab_spanner(label = "Association with the air-toxicant index",
                  columns = c(estimate, pct_str, p_str, fdr_str)) |>
  gt::tab_footnote(
    footnote = gt::md(paste(
      "Level 1 identification: matched to an in-house library of authenticated",
      "standards on both accurate mass and retention time. No Level 2 or Level 3",
      "annotation appears in this table; accurate-mass database candidates are",
      "reported separately in Tables S3a-S8a and are not interpreted as identified",
      "metabolites.")),
    locations = gt::cells_column_labels(columns = ident)) |>
  gt::tab_footnote(
    footnote = gt::md(paste(
      "The separation is achiral, so D- and L-aspartic acid cannot be",
      "distinguished; the library entry covers both and the metabolite is",
      "reported without stereochemical assignment.")),
    locations = gt::cells_column_labels(columns = candidates)) |>
  gt::tab_footnote(
    footnote = gt::md(paste(
      "Taurine is also detected as [M+Na]+ and [M+2Na-H]+ adducts of the same",
      "molecule, which co-elute and give concordant associations; see Figure",
      "S3. Only the [M+H]+ feature is listed here to avoid counting one",
      "metabolite three times.")),
    locations = gt::cells_body(columns = metabolite,
                               rows = grepl("Taurine", tab$metabolite))) |>
  gt::tab_options(table.font.size = gt::px(13),
                  heading.title.font.size = gt::px(15),
                  data_row.padding = gt::px(4))

dir <- rev_dir("tables", "mwas")
gt::gtsave(gt_tab, file.path(dir, "table2_level1.html"))

tryCatch({
  gt::gtsave(gt_tab, file.path(dir, "table2_level1.docx"))
}, error = function(e) {
  message("  gt -> docx unavailable (", conditionMessage(e), "); using flextable")
  flextable::flextable(
    tab |> dplyr::select(Metabolite = metabolite, Column = platform,
                         `m/z` = mz, `RT (s)` = rt, Adduct = adduct,
                         `Mass error (ppm)` = delta_ppm,
                         `Basis of identification` = ident,
                         `Candidate matches` = candidates,
                         `Delta log2 per SD (95% CI)` = estimate,
                         `% difference per SD (95% CI)` = pct_str,
                         `P` = p_str, FDR = fdr_str)) |>
    flextable::autofit() |>
    flextable::save_as_docx(path = file.path(dir, "table2_level1.docx"))
})
message("  table -> ", file.path(dir, "table2_level1.{html,docx}"))
print(as.data.frame(tab[, c("metabolite","platform","mz","rt","adduct",
                            "delta_ppm","estimate","p_str","fdr_str")]))

# Figure S3: the taurine features ----------------------------------------------

TAUR_M  <- 125.014666           # C2H7NO3S, monoisotopic
PROTON  <- 1.0072765
NA_MASS <- 22.9892214

taur <- annot |>
  dplyr::filter(.data$platform_key == "hilic", .data$compound == "Taurine") |>
  dplyr::left_join(pooled |> dplyr::filter(.data$platform == "hilic") |>
                     dplyr::select(met, qbar, se_pooled, df_br, p_pooled,
                                   fdr_pooled),
                   by = "met") |>
  add_mz_rt() |>
  dplyr::mutate(
    theoretical = dplyr::case_when(
      .data$compound == "Taurine" & .data$adduct == "M+H"     ~ TAUR_M + PROTON,
      .data$compound == "Taurine" & .data$adduct == "M+Na"    ~ TAUR_M + NA_MASS,
      .data$compound == "Taurine" & .data$adduct == "M+2Na-H" ~ TAUR_M + 2*NA_MASS - PROTON,
      TRUE ~ NA_real_),
    label = paste0("Taurine [", .data$adduct, "]+"),
    tcrit = stats::qt(0.975, df = .data$df_br),
    lo = .data$qbar - .data$tcrit * .data$se_pooled,
    hi = .data$qbar + .data$tcrit * .data$se_pooled,
    is_taurine = .data$compound == "Taurine") |>
  dplyr::arrange(.data$mz)

## Abundances across the analysed HILIC specimens
A <- med_hil_raw_combat
colnames(A) <- tolower(colnames(A))
link <- salsa_blood_date_hilic |>
  dplyr::transmute(rand_id = as.character(.data$rand_id), blood_date,
                   file.name_new = tolower(.data$file.name_new)) |>
  dplyr::distinct()
frame <- combined_data_list_revision[["total"]][["all"]][["covar"]] |>
  dplyr::mutate(rand_id = as.character(.data$rand_id)) |>
  dplyr::left_join(link, by = c("rand_id", "blood_date")) |>
  dplyr::filter(.data$file.name_new %in% colnames(A))
Asub <- A[taur$met, frame$file.name_new, drop = FALSE]
rownames(Asub) <- taur$label

pairs_r <- stats::cor(t(Asub), use = "pairwise.complete.obs")

bg <- suppressWarnings(stats::cor(
  A[taur$met[taur$adduct == "M+H"], frame$file.name_new],
  t(A[, frame$file.name_new])))
bg <- abs(as.vector(bg)); bg <- bg[is.finite(bg) & bg < 0.999]
BG_MED <- stats::median(bg); BG_P99 <- stats::quantile(bg, 0.99)
message(sprintf("  background |r| across %d HILIC features: median %.2f, 99th pct %.2f",
                length(bg), BG_MED, BG_P99))

COL_TAUR <- "#B73F42"; COL_HYPO <- "#436C85"

NA_H <- NA_MASS - PROTON
taur_row <- taur |> dplyr::filter(.data$is_taurine) |> dplyr::arrange(.data$mz)
gaps <- tibble::tibble(
  y    = utils::head(taur_row$mz, -1),
  yend = utils::tail(taur_row$mz, -1)) |>
  dplyr::mutate(mid = (.data$y + .data$yend) / 2,
                lab = sprintf("+%.4f", .data$yend - .data$y))

pa_dat <- taur |>
  dplyr::mutate(lab = sprintf("%s   %.4f  (%+.2f ppm)   RT %.1f s",
                              .data$label, .data$mz, .data$delta_ppm, .data$rt))

pa <- ggplot(pa_dat, aes(x = 0, y = .data$mz)) +
  geom_segment(data = gaps, aes(x = 0, xend = 0, y = .data$y, yend = .data$yend),
               inherit.aes = FALSE, colour = "grey55", linewidth = 0.5,
               arrow = arrow(length = unit(0.10, "cm"), ends = "both")) +
  geom_text(data = gaps, aes(x = -0.045, y = .data$mid, label = .data$lab),
            inherit.aes = FALSE, size = 3.5, colour = "grey30", hjust = 1) +
  geom_point(aes(colour = .data$is_taurine), size = 4.5) +
  geom_text(aes(label = .data$lab, colour = .data$is_taurine), hjust = 0,
            nudge_x = 0.045, size = 3.6, show.legend = FALSE) +
  scale_colour_manual(values = c(`TRUE` = COL_TAUR, `FALSE` = COL_HYPO),
                      guide = "none") +
  scale_x_continuous(limits = c(-0.42, 1.05), breaks = NULL) +
  scale_y_continuous(breaks = round(sort(pa_dat$mz), 2),
                     expand = expansion(mult = 0.10)) +
  labs(x = NULL, y = expression(bold(italic("m/z")~"observed")),
       subtitle = sprintf("One Na\u2013H exchange = %.4f Da", NA_H)) +
  theme_classic(base_size = 13) +
  theme(plot.subtitle = element_text(face = "italic", colour = "grey30",
                                     size = 11),
        axis.line.x = element_blank())

cm <- as.data.frame(as.table(pairs_r))
names(cm) <- c("f1", "f2", "r")
lev <- c("Taurine [M+H]+", "Taurine [M+Na]+", "Taurine [M+2Na-H]+")
cm$f1 <- factor(cm$f1, levels = lev); cm$f2 <- factor(cm$f2, levels = rev(lev))

pb <- ggplot(cm, aes(x = .data$f1, y = .data$f2, fill = .data$r)) +
  geom_tile(colour = "white", linewidth = 1.5) +
  geom_text(aes(label = sprintf("%.2f", .data$r)), size = 4.4,
            colour = ifelse(cm$r > 0.75, "white", "grey15")) +
  scale_fill_gradient(low = "#EDE7E3", high = COL_TAUR, limits = c(0.4, 1),
                      name = "Pearson r") +
  scale_x_discrete(labels = function(x) stringr::str_wrap(x, 12)) +
  scale_y_discrete(labels = function(x) stringr::str_wrap(x, 12)) +
  labs(x = NULL, y = NULL,
       subtitle = sprintf(
         "Median |r| between the [M+H]+ feature\nand all other HILIC features: %.2f",
         BG_MED)) +
  theme_classic(base_size = 13) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1),
        axis.line = element_blank(), axis.ticks = element_blank(),
        plot.subtitle = element_text(face = "italic", colour = "grey30",
                                     size = 11),
        legend.position = "bottom",
        legend.key.width = unit(1.1, "cm"),
        legend.background = element_rect(colour = "grey80", fill = "white",
                                         linewidth = 0.5))

## Panel C: pooled associations of each adduct with the index
pc <- ggplot(taur, aes(y = forcats::fct_reorder(.data$label, .data$qbar),
                       x = .data$qbar)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey45") +
  geom_errorbar(aes(xmin = .data$lo, xmax = .data$hi), width = 0.16,
                linewidth = 0.8, colour = COL_TAUR, orientation = "y") +
  geom_point(size = 3.2, colour = COL_TAUR) +
  labs(x = expression(bold("Δ log"[2]~"abundance per SD (95% CI)")), y = NULL) +
  theme_classic(base_size = 13)

fig <- (pa | pb | pc) +
  patchwork::plot_layout(widths = c(1.5, 1, 1.05)) +
  patchwork::plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(face = "bold"))

rev_save_plot(fig, "fig_taurine_adducts", "annotation", width = 18, height = 6)

message("\nTaurine features:")
print(as.data.frame(taur[, c("label","mz","theoretical","delta_ppm","rt",
                             "qbar","p_pooled","fdr_pooled")]))
message("\nPairwise correlation across specimens:")
print(round(pairs_r, 3))

#--------------------------------End of the code--------------------------------
