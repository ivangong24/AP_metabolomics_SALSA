## ---------------------------
##
## Script name: 18-detection.R
## Purpose of script: To report the detection filter and detection in the
##                    analyzed
##                    matrices, the detection frequency of the FDR-significant
##                    features, and the primary results restricted to features
##                    detected in at least 95% of specimens (Tables S15 and S16)
##
## Author: Yufan Gong
##
## Date Created: 2026-10-26
##
## Date Modified: 2026-12-09
##
## Copyright (c) Yufan Gong, 2026
## Email: ivangong@ucla.edu
##
## ---------------------------
##
## Notes: Produces, under revision_output/r2/tables/:
##        - si_detection_fdr_features.xlsx: detection frequency of the 107
##          features at FDR < 0.05 in the primary analysis (Table S15);
##        - mwas_pooled_detected95_annotated.xlsx: primary pooled estimates
##          for the features detected in >= 95% of the 1,546 analyzed
##          specimens, with Benjamini-Hochberg re-applied within that set
##          (Table S16; both assembled by 21-supplement_tables.R);
##        - detection.xlsx: features delivered and kept by the > 25%
##          detection filter (9,992 -> 9,703 C18, 10,588 -> 10,422 HILIC),
##          zero and missing cells, median and minimum detection over study
##          specimens (Supporting Information, HRM section), and the size of
##          the >= 95% detection set.
##        Reads: the raw feature tables and sample maps in data/metabolomics/,
##        combined_data_list_revision.RData, salsa_clean.RData and the stored
##        pooled results mwas_pooled_annotated.xlsx (06-imputation.R).
##
## ---------------------------

source(here::here("scripts", "stage2_analysis", "sensitivity_functions.R"))

MIN_DETECTION_PCT <- 95

# Detection per platform -------------------------------------------------------

analysis    <- load_analysis()
sample_link <- load_sample_link()

detection <- purrr::map(names(PLATFORM_DIRS), function(platform) {
  raw <- read_raw_features(platform)
  X   <- raw$X

  mwas_cols <- analysis |>
    dplyr::left_join(sample_link[[platform]], by = c("rand_id", "blood_date")) |>
    dplyr::filter(file.name_new %in% colnames(X)) |>
    dplyr::pull(file.name_new)
  mwas_idx <- match(mwas_cols, colnames(X))

  study <- X[, raw$type == "study", drop = FALSE]

  list(
    filter = tibble::tibble(platform = platform,
                            features_delivered = raw$n_delivered,
                            features_kept = nrow(X)),
    ## Detection over the study specimens, after the filter
    matrix = tibble::tibble(platform = platform,
                            n_features = nrow(study),
                            n_study_specimens = ncol(study),
                            pct_zero_cells = 100 * mean(study == 0),
                            n_na_cells = raw$n_na_cells,
                            median_pct_detected = 100 * stats::median(
                              rowMeans(study > 0)),
                            min_pct_detected = 100 * min(rowMeans(study > 0))),
    rates = tibble::tibble(
      platform  = platform,
      met       = rownames(X),
      pct_study = unname(100 * rowMeans(X[, raw$type == "study"] > 0)),
      pct_mwas  = unname(100 * rowMeans(X[, mwas_idx] > 0))))
})

filter        <- purrr::map(detection, "filter") |> purrr::list_rbind()
matrix_detect <- purrr::map(detection, "matrix") |> purrr::list_rbind()
rates         <- purrr::map(detection, "rates")  |> purrr::list_rbind()

## Least-detected retained feature, over study specimens
least_detected <- rates |>
  dplyr::group_by(platform) |>
  dplyr::slice_min(pct_study, n = 1, with_ties = FALSE) |>
  dplyr::ungroup()

print(filter, width = Inf)
print(matrix_detect, width = Inf)
print(least_detected, width = Inf)

# 1. FDR-significant features (Table S15) --------------------------------------

primary <- load_primary(annotated = TRUE) |>
  dplyr::left_join(rates, by = c("platform", "met"))
stopifnot(!anyNA(primary$pct_mwas))

hits <- primary |>
  dplyr::filter(fdr_pooled < 0.05) |>
  dplyr::arrange(platform, p_pooled)

print(dplyr::count(hits, platform, name = "n_hits"))

si_detection <- hits |>
  dplyr::transmute(
    Platform = dplyr::recode(platform, c18 = "C18/neg-", hilic = "HILIC/pos+"),
    Feature = met, Annotation = compound, `Confidence level` = confidence_level,
    `Detection frequency (%)` = round(pct_mwas, 1))

# 2. Features detected in at least 95% of specimens (Table S16) ----------------

detected95 <- primary |>
  dplyr::filter(pct_mwas >= MIN_DETECTION_PCT) |>
  dplyr::group_by(platform) |>
  dplyr::mutate(fdr_detected95 = stats::p.adjust(p_pooled, method = "BH")) |>
  dplyr::ungroup()

detected95_summary <- detected95 |>
  dplyr::group_by(platform) |>
  dplyr::summarise(n_features       = dplyr::n(),
                   n_fdr05          = sum(fdr_detected95 < 0.05),
                   n_shared_primary = sum(fdr_detected95 < 0.05 & fdr_pooled < 0.05),
                   .groups = "drop")
print(detected95_summary)

# Save -------------------------------------------------------------------------

writexl::write_xlsx(list(filter         = filter,
                         matrix         = matrix_detect,
                         least_detected = least_detected,
                         detected95     = detected95_summary),
                    file.path(OUT_DIR, "detection.xlsx"))

writexl::write_xlsx(si_detection, file.path(OUT_DIR, "si_detection_fdr_features.xlsx"))

detected95 |>
  dplyr::select(met, platform, pct_mwas, pct_diff, pct_diff_lo, pct_diff_hi,
                p_pooled, fdr_pooled = fdr_detected95, compound, confidence_level) |>
  writexl::write_xlsx(file.path(OUT_DIR, "mwas_pooled_detected95_annotated.xlsx"))

message("\nDone: 18-detection.R")

#--------------------------------End of the code--------------------------------
