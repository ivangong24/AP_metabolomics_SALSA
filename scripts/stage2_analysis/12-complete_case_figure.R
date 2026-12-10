## ---------------------------
##
## Script name: 12-complete_case_figure.R
## Purpose of script: To compare the complete-case and Rubin-pooled MWAS
##                    estimates (Figure S7)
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
## Notes: Produces Figure S7
##        (revision_output/figures/imputation/fig_si_completecase_primary.png):
##        feature-level coefficients from the complete-case analysis against the
##        Rubin-pooled (m = 10) primary analysis, by platform, shaded by raw
##        p-value, with the FDR < 0.05 counts of both fits in the subtitle.
##        Reads: tables/imputation/mwas_pooled.xlsx and
##        tables/imputation/mwas_completecase.xlsx (both from 06-imputation.R).
##
## ---------------------------

source(here::here("scripts", "stage1_data_preparation", "01-functions.R"))
source(here::here("scripts", "stage2_analysis", "analysis_functions.R"))

rev_announce("12-complete_case_figure.R")

IMP_DIR <- rev_here("tables", "imputation")

read_imp <- function(name, produced_by = "scripts/stage2_analysis/06-imputation.R") {
  path <- file.path(IMP_DIR, paste0(name, ".xlsx"))
  if (!file.exists(path)) {
    stop("Missing input: ", path, "\n  Produced by: ", produced_by)
  }
  readxl::read_xlsx(path)
}

platform_label <- function(x) {
  factor(dplyr::recode(tolower(x), c18 = "C18/neg-", hilic = "HILIC/pos+"),
         levels = c("C18/neg-", "HILIC/pos+"))
}

# Complete case against pooled, primary covariate set --------------------------

read_pair <- function(pooled_file, cc_file, cc_by) {
  pooled <- read_imp(pooled_file) |>
    dplyr::transmute(met = .data$met, platform = platform_label(.data$platform),
                     pooled_est = .data$qbar, pooled_p = .data$p_pooled,
                     pooled_fdr = .data$fdr_pooled)
  cc <- read_imp(cc_file, cc_by) |>
    dplyr::transmute(met = .data$met, platform = platform_label(.data$platform),
                     cc_est = .data$logFC, cc_p = .data$P.Value,
                     cc_fdr = .data$adj.P.Val,
                     n_participants = .data$n_participants)
  dplyr::inner_join(pooled, cc, by = c("met", "platform"))
}

agree <- read_pair("mwas_pooled", "mwas_completecase",
                   "scripts/stage2_analysis/06-imputation.R")

# Figure S7 --------------------------------------------------------------------

cc_si <- agree |>
  dplyr::transmute(
    x = .data$pooled_est, y = .data$cc_est,
    column_type = .data$platform, panel = .data$platform,
    class = si_scatter_class(.data$pooled_p, .data$cc_p,
                             "Pooled P < 0.05", "Complete case P < 0.05"))

cc_si_note <- agree |>
  dplyr::group_by(.data$platform) |>
  dplyr::summarise(
    txt = sprintf("%s: %d pooled, %d complete case at FDR < 0.05 (n = %d participants)",
                  dplyr::first(.data$platform), sum(.data$pooled_fdr < 0.05),
                  sum(.data$cc_fdr < 0.05), min(.data$n_participants)),
    .groups = "drop") |>
  dplyr::pull(.data$txt) |>
  paste(collapse = "  ·  ")

si_agreement_scatter(
  cc_si,
  xlab = "Coefficient, Rubin-pooled (m = 10)",
  ylab = "Coefficient, complete case",
  title = "Pooled versus complete-case coefficients",
  subtitle = paste0(cc_si_note, "\nPrimary covariate set.")) |>
  ggplot2::ggsave(
    filename = file.path(rev_dir("figures", "imputation"),
                         "fig_si_completecase_primary.png"),
    width = 13, height = 7, dpi = 300, bg = "white")
message("  figure -> fig_si_completecase_primary.png")

#--------------------------------End of the code--------------------------------
