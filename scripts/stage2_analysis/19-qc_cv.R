## ---------------------------
##
## Script name: 19-qc_cv.R
## Purpose of script: To compute pooled-QC (Q-std) coefficients of variation,
##                    overall
##                    and for the FDR-significant features (Table S17)
##
## Author: Yufan Gong
##
## Date Created: 2026-10-27
##
## Date Modified: 2026-12-09
##
## Copyright (c) Yufan Gong, 2026
## Email: ivangong@ucla.edu
##
## ---------------------------
##
## Notes: CV = SD / mean x 100% of a feature's Q-std intensities, always on the
##        linear intensity scale. Raw intensities are read as doubles (see
##        read_raw_features() in sensitivity_functions.R); the processed
##        matrices are back-transformed (2^x) before a CV is taken.
##        Produces, under revision_output/r2/tables/:
##        - si_qc_cv_fdr_features.xlsx: per-feature within-batch CV, after
##          median normalization, of the 107 features at FDR < 0.05 in the
##          primary analysis (Table S17, assembled by 21-supplement_tables.R);
##        - qc_cv.xlsx: number of Q-std injections and batches, and the
##          median CVs reported in the Supporting Information HRM section:
##          within batch on raw intensities (non-detects as zeros, non-detects
##          excluded, features detected in every Q-std of the batch), across
##          the full run on raw intensities, and across the full run after
##          normalization and ComBat.
##        Reads: the raw feature tables and sample maps in data/metabolomics/,
##        med_c18_raw_combat.Rdata and med_hil_raw_combat.Rdata, and the stored
##        pooled results mwas_pooled_annotated.xlsx (06-imputation.R).
##
## ---------------------------

source(here::here("scripts", "stage2_analysis", "sensitivity_functions.R"))

STORED_COMBAT <- c(c18 = "med_c18_raw_combat.Rdata", hilic = "med_hil_raw_combat.Rdata")

## Rules for using a feature's Q-std injections in a batch (n_det detected of n)
GT50  <- function(n_det, n) n >= 3 & n_det > 0.5 * n
ALL   <- function(n_det, n) n >= 3 & n_det == n
MIN3  <- function(n_det, n) n_det >= 3

row_cv <- function(m) 100 * matrixStats::rowSds(m, na.rm = TRUE) / rowMeans(m, na.rm = TRUE)

## CV of each feature in each batch, features x batches
within_batch_cv <- function(mat, d, detected_only, usable) {
  vapply(d$qc_batches, function(cols) {
    det <- d$X[, cols, drop = FALSE] > 0
    m <- mat[, cols, drop = FALSE]
    if (detected_only) m[!det] <- NA
    cv <- row_cv(m)
    cv[!usable(rowSums(det), length(cols))] <- NA
    cv
  }, numeric(nrow(d$X)))
}

pooled_median <- function(W) stats::median(W[is.finite(W)])

# 1. Pooled-QC CVs -------------------------------------------------------------

platform_data <- purrr::map(rlang::set_names(names(PLATFORM_DIRS)), function(platform) {
  d  <- read_raw_features(platform)
  qc <- which(d$type == "qc")
  d$qc         <- qc
  d$qc_batches <- split(qc, d$batch[qc])

  ## Log2 and median normalized (the input to ComBat), for Table S17
  L <- log2(d$X + 1)
  d$log2_norm <- sweep(L, 2, apply(L, 2, stats::median) - stats::median(L))

  stored <- load_object(here::here("data", "metabolomics", "processed",
                                   STORED_COMBAT[[platform]])) |>
    lower_cols()
  ## Analyzed matrix (log2, median normalized, ComBat), back-transformed
  d$combat <- 2^stored[rownames(d$X), colnames(d$X)]
  d
})

## Median CVs over features (and batches, for the within-batch CVs)
cv_summary <- purrr::imap(platform_data, function(d, platform) {
  all_qc <- rowSums(d$X[, d$qc] > 0) == length(d$qc)
  tibble::tibble(
    platform  = platform,
    n_qstd    = length(d$qc),
    n_batches = length(d$qc_batches),
    within_raw_zeros_kept    = pooled_median(within_batch_cv(d$X, d, FALSE, GT50)),
    within_raw_detected_only = pooled_median(within_batch_cv(d$X, d, TRUE, GT50)),
    within_raw_all_detected  = pooled_median(within_batch_cv(d$X, d, FALSE, ALL)),
    across_raw_all_detected    = pooled_median(row_cv(d$X[all_qc, d$qc])),
    across_combat_all_detected = pooled_median(row_cv(d$combat[all_qc, d$qc])))
}) |>
  purrr::list_rbind()
print(cv_summary, width = Inf)

# 2. Table S17 -----------------------------------------------------------------

## Per feature: median over batches of the within-batch CV of the
## back-transformed,
## median-normalized intensities, non-detects dropped, batches with >= 3 detects
feature_cv <- purrr::imap(platform_data, function(d, platform) {
  W <- within_batch_cv(2^d$log2_norm, d, TRUE, MIN3)
  tibble::tibble(platform = platform, met = rownames(d$X),
                 cv_within = apply(W, 1, function(x) if (all(is.na(x))) NA_real_
                                   else stats::median(x, na.rm = TRUE)))
}) |>
  purrr::list_rbind()

primary <- load_primary(annotated = TRUE) |>
  dplyr::left_join(feature_cv, by = c("platform", "met"))

si_qc_cv <- primary |>
  dplyr::filter(fdr_pooled < 0.05) |>
  dplyr::arrange(platform, p_pooled) |>
  dplyr::transmute(
    Platform = dplyr::recode(platform, c18 = "C18/neg-", hilic = "HILIC/pos+"),
    Feature = met, Annotation = compound, `Confidence level` = confidence_level,
    `Pooled-QC CV within batch, median normalized (%)` = round(cv_within, 1))

# Save -------------------------------------------------------------------------

writexl::write_xlsx(list(cv_summary = cv_summary),
                    file.path(OUT_DIR, "qc_cv.xlsx"))

writexl::write_xlsx(si_qc_cv, file.path(OUT_DIR, "si_qc_cv_fdr_features.xlsx"))

message("\nDone: 19-qc_cv.R")

#--------------------------------End of the code--------------------------------
