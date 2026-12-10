## ---------------------------
##
## Script name: 11-whicap_meta.R
## Purpose of script: To pool the SALSA and WHICAP air-pollution MWAS results
##                    across aligned features by fixed-effect meta-analysis
##
## Author: Yufan Gong
##
## Date Created: 2026-08-26
##
## Date Modified: 2026-12-09
##
## Copyright (c) Yufan Gong, 2026
## Email: ivangong@ucla.edu
##
## ---------------------------
##
## Notes:
##   Reads
##   - SALSA MWAS tables (study = total, population = all, covar_set = covar)
##     for comp_pca_all and exp_pm2.5_iqr, from
##     revision_output/tables/mwas_results/ (03-mwas.R).
##   - SALSA exposure frame data/processed/combined_data_list_new.RData and
##     ComBat feature matrices data/metabolomics/processed/
##     med_{c18,hil}_raw_combat.Rdata (exposure and feature SDs).
##   - SALSA-WHICAP alignment crosswalks and WHICAP feature-level summaries in
##     data/metabolomics/alignment/ (05-salsa_whicap_alignment.R).
##   - Published WHICAP PM2.5 MWAS results,
##     data/metabolomics/alignment/20260427_PM25_MWAS_results_annotations.txt.
##   - Level 1 identifications from mwas_annotation_revision.RData
##     (04-mwas_annotation.R).
##   Produces
##   - Figure S10: revision_output/figures/whicap/combined_panel_meta.png.
##   - Figure S11: revision_output/figures/whicap/meta_pathway_pooled.png
##     (Mummichog on the pooled p-values).
##   - revision_output/tables/whicap/meta_pooled_significant.xlsx (read by
##     21-supplement_tables.R for Table S13), meta_pooled.xlsx,
##     meta_pooled_summary.xlsx (aligned-feature counts, pooled FDR hits,
##     SALSA inverse-variance weight share), meta_pooled_level1.xlsx,
##     meta_pathway_pooled.xlsx, concordance_summary.xlsx (direction
##     concordance across aligned features), alignment_false_match_rate.xlsx.
##   - revision_output/data/whicap/whicap_concordance.RData.
##
## ---------------------------

source(here::here("scripts", "stage1_data_preparation", "01-functions.R"))
source(here::here("scripts", "stage2_analysis", "analysis_functions.R"))

rev_announce("11-whicap_meta.R")

# Helpers ----------------------------------------------------------------------

fs_rel_path <- function(files, base) {
  base_norm <- normalizePath(base, winslash = "/", mustWork = FALSE)
  files |>
    normalizePath(winslash = "/", mustWork = FALSE) |>
    stringr::str_remove(stringr::fixed(paste0(base_norm, "/")))
}

parse_feature_names <- function(met) {
  tibble::tibble(met = as.character(met)) |>
    dplyr::mutate(
      mz = stringr::str_extract(met, "(?<=^mz_rt_)[0-9.]+") |> as.numeric(),
      rt = stringr::str_extract(met, "[0-9.]+$") |> as.numeric()
    )
}

list_mwas_files <- function(base = rev_here("tables", "mwas_results")) {
  files <- list.files(base, pattern = "^mwas_.*_covar(_sen)?\\.xlsx$",
                      full.names = TRUE, recursive = TRUE)
  rel <- fs_rel_path(files, base)
  parts <- stringr::str_split(rel, .Platform$file.sep, simplify = TRUE)

  tibble::tibble(
    path       = files,
    file       = basename(files),
    study      = parts[, 1],
    population = parts[, 2],
    covar_set  = parts[, 3]
  ) |>
    dplyr::mutate(
      platform = stringr::str_extract(file, "(?<=^mwas_)(c18|hilic)"),
      exposure = file |>
        stringr::str_remove("^mwas_(c18|hilic)_") |>
        stringr::str_remove(
          stringr::fixed(paste0("_", study, "_", population, "_",
                                covar_set, ".xlsx"))
        )
    ) |>
    dplyr::select(path, file, platform, exposure, study, population, covar_set)
}

read_mwas_xlsx <- function(path) {
  res <- readxl::read_xlsx(path)
  res |>
    dplyr::bind_cols(parse_feature_names(res$met) |> dplyr::select(mz, rt))
}

# Permutations for the alignment false-match rate
N_PERM_ALIGN <- 200

# m/z (ppm) and retention-time (s) tolerances for the false-match-rate grid
FMR_GRID <- tibble::tribble(
  ~ppm, ~rt,
     5,  15,
    10,  30,
    20,  60
)

align_dir <- here::here("data", "metabolomics", "alignment")

whicap_mwas_file <- file.path(align_dir,
                              "20260427_PM25_MWAS_results_annotations.txt")

required <- c(
  whicap_mwas_file,
  file.path(align_dir, "c18neg_feature_level_summary.txt"),
  file.path(align_dir, "hilpos_feature_level_summary.txt"),
  file.path(align_dir, "salsa_c18_link.RData"),
  file.path(align_dir, "whicap_c18_link.RData"),
  file.path(align_dir, "salsa_hil_link.RData"),
  file.path(align_dir, "whicap_hil_link.RData")
)

missing <- required[!file.exists(required)]
if (length(missing) > 0) {
  message("\n", strrep("-", 66))
  message("11-whicap_meta.R SKIPPED - required inputs are not present:")
  purrr::walk(missing, ~ message("  * ", .x))
  message("Alignment crosswalks come from scripts/stage1_data_preparation/05-salsa_whicap_alignment.R.")
  message(strrep("-", 66))
  skip_r9 <- TRUE
} else {
  skip_r9 <- FALSE
}

if (!skip_r9) {

# 1. WHICAP PM2.5 MWAS ---------------------------------------------------------

whicap_raw <- utils::read.delim(whicap_mwas_file, sep = "\t", header = TRUE,
                                check.names = FALSE,
                                stringsAsFactors = FALSE) |>
  tibble::as_tibble()

message("WHICAP MWAS rows as supplied: ", nrow(whicap_raw))

whicap_mwas <- whicap_raw |>
  dplyr::mutate(
    platform = dplyr::case_when(
      column_esi == "C18 -"   ~ "c18",
      column_esi == "HILIC +" ~ "hil",
      TRUE ~ NA_character_
    ),
    ## m/z and RT parsed from `feature`
    whicap_mz   = as.numeric(stringr::str_extract(feature,
                                                  "(?<=_)[0-9.]+(?=_[0-9.]+$)")),
    whicap_time = as.numeric(stringr::str_extract(feature, "[0-9.]+$"))
  ) |>
  dplyr::filter(!is.na(platform), is.finite(whicap_mz), is.finite(whicap_time))

message("  features with a parseable m/z and RT: ",
        dplyr::n_distinct(whicap_mwas$feature))

whicap_mwas <- whicap_mwas |>
  dplyr::mutate(
    conf_rank = suppressWarnings(
      as.integer(stringr::str_extract(confidence, "[0-9]+"))),
    conf_rank = dplyr::coalesce(conf_rank, 99L)
  ) |>
  dplyr::arrange(platform, feature, conf_rank) |>
  dplyr::distinct(platform, feature, .keep_all = TRUE)

message("WHICAP PM2.5 MWAS features carried forward: ", nrow(whicap_mwas))
print(dplyr::count(whicap_mwas, platform))

# 2. WHICAP feature-level summaries --------------------------------------------

# The WHICAP coefficients are already expressed per 1 SD of PM2.5 and per 1 SD
# of (auto-scaled) feature abundance, so they are used as supplied. The
# feature-level summaries are the WHICAP feature list that entered the
# alignment; they are used here for the false-match-rate check.

whicap_summary <- list(
  c18 = "c18neg_feature_level_summary.txt",
  hil = "hilpos_feature_level_summary.txt"
) |>
  purrr::imap(function(f, platform) {
    utils::read.delim(file.path(align_dir, f), sep = "\t", header = TRUE,
                      check.names = FALSE) |>
      tibble::as_tibble() |>
      dplyr::transmute(platform, whicap_mz = mz, whicap_time = time,
                       raw_mean = mean, raw_sd = sd, cv = sd / mean)
  }) |>
  purrr::list_rbind()

# 3. The two SALSA exposures compared with WHICAP ------------------------------

read_salsa_exposure <- function(exposure_var, label) {
  list_mwas_files() |>
    dplyr::filter(exposure == exposure_var, study == "total",
                  population == "all", covar_set == "covar") |>
    dplyr::mutate(data = purrr::map(path, read_mwas_xlsx)) |>
    dplyr::select(platform, data) |>
    tidyr::unnest(data) |>
    dplyr::mutate(platform = dplyr::if_else(platform == "hilic", "hil", platform),
                  exposure_lab = label)
}

salsa_pm25 <- read_salsa_exposure("exp_pm2.5_iqr", "PM2.5 (5-year)")
salsa_pc1  <- read_salsa_exposure("comp_pca_all",  "PC1 index")

salsa_both <- dplyr::bind_rows(salsa_pm25, salsa_pc1)

message("\nSALSA MWAS features loaded:")
print(dplyr::count(salsa_both, exposure_lab, platform))

# 4. Exposure SD in model units ------------------------------------------------

# PM2.5 enters the SALSA MWAS per IQR; its SD in IQR units converts the
# coefficient to per 1 SD of exposure. The PC1 index is already scaled to SD 1.
load(here::here("data", "processed", "combined_data_list_new.RData"))
dat <- combined_data_list_new[["total"]][["all"]][["covar"]]

salsa_sd_in_iqr_units <- stats::sd(dat$exp_pm2.5_iqr, na.rm = TRUE)

pc1_sd_units <- 1

# 5. Standardize both cohorts' coefficients ------------------------------------

# Per 1 SD of exposure and per 1 SD of log2 feature abundance

load(here::here("data", "metabolomics", "processed", "med_c18_raw_combat.Rdata"))
load(here::here("data", "metabolomics", "processed", "med_hil_raw_combat.Rdata"))

salsa_feature_sd <- list(c18 = med_c18_raw_combat, hil = med_hil_raw_combat) |>
  purrr::imap(function(m, platform) {
    tibble::tibble(
      met = rownames(m),
      salsa_sd_log2 = apply(m, 1, stats::sd, na.rm = TRUE),
      platform = platform
    )
  }) |>
  purrr::list_rbind()

salsa_std <- salsa_both |>
  dplyr::left_join(salsa_feature_sd, by = c("met", "platform")) |>
  dplyr::mutate(
    salsa_se_logfc = abs(logFC / t),
    sd_exposure_units = dplyr::if_else(exposure_lab == "PC1 index",
                                       pc1_sd_units, salsa_sd_in_iqr_units),
    salsa_beta_std = logFC * sd_exposure_units / salsa_sd_log2,
    salsa_se_std   = salsa_se_logfc * sd_exposure_units / salsa_sd_log2
  )

whicap_std <- whicap_mwas |>
  dplyr::mutate(
    ## used as supplied: already per 1 SD exposure, per 1 SD feature
    whicap_beta_std  = estimate,
    whicap_se_std    = std.error
  )

# 6. Map aligned features across cohorts ---------------------------------------

load_link <- function(f) {
  e <- new.env(); load(file.path(align_dir, f), envir = e)
  get(ls(e)[1], envir = e) |> tibble::as_tibble()
}

align_xwalk <- list(
  c18 = list(salsa = "salsa_c18_link.RData", whicap = "whicap_c18_link.RData"),
  hil = list(salsa = "salsa_hil_link.RData", whicap = "whicap_hil_link.RData")
) |>
  purrr::imap(function(files, platform) {
    salsa_side <- load_link(files$salsa) |>
      dplyr::transmute(alg_match,
                       met = paste0("mz_rt_", mz, "_", time)) |>
      dplyr::distinct(alg_match, .keep_all = TRUE)

    whicap_side <- load_link(files$whicap) |>
      dplyr::transmute(alg_match, whicap_mz = mz, whicap_time = time) |>
      dplyr::distinct(alg_match, .keep_all = TRUE)

    dplyr::inner_join(salsa_side, whicap_side, by = "alg_match") |>
      dplyr::mutate(platform = platform)
  }) |>
  purrr::list_rbind() |>
  dplyr::distinct(platform, met, whicap_mz, whicap_time, .keep_all = TRUE)

message("\nAligned feature pairs in the crosswalk: ", nrow(align_xwalk))
print(dplyr::count(align_xwalk, platform))

# 7. Join the standardized estimates on aligned features -----------------------

# `same_direction` is the sign agreement shown in Figure S10 (B, D).

concordance_all <- align_xwalk |>
  dplyr::inner_join(
    salsa_std |>
      dplyr::select(met, platform, exposure_lab, logFC, P.Value, adj.P.Val,
                    salsa_sd_log2, salsa_se_logfc,
                    salsa_beta_std, salsa_se_std),
    by = c("met", "platform"), relationship = "many-to-many"
  ) |>
  dplyr::inner_join(
    whicap_std |>
      dplyr::select(platform, whicap_mz, whicap_time,
                    whicap_feature = feature, whicap_name = name,
                    whicap_confidence = confidence,
                    whicap_estimate = estimate, whicap_se = std.error,
                    whicap_p = p_value, whicap_fdr = fdr_q_value,
                    whicap_beta_std, whicap_se_std),
    by = c("platform", "whicap_mz", "whicap_time"),
    relationship = "many-to-one"
  ) |>
  dplyr::distinct(exposure_lab, platform, met, whicap_feature, .keep_all = TRUE) |>
  dplyr::mutate(same_direction = sign(logFC) == sign(whicap_estimate))

message("\nAligned features with an estimate in BOTH cohorts:")
print(dplyr::count(concordance_all, exposure_lab, platform))

## 7a. Direction concordance across all aligned features ----------------------

# Share of aligned features whose SALSA and WHICAP coefficients agree in sign
# (exact binomial test against 50%), with Pearson and Spearman correlations of
# the coefficients, for each pairing, per platform and combined.

concordance_stats <- function(d, exposure_lab, platform_lab) {
  if (nrow(d) < 3) return(NULL)
  bt <- stats::binom.test(sum(d$same_direction, na.rm = TRUE),
                          sum(!is.na(d$same_direction)), p = 0.5)
  ct <- stats::cor.test(d$logFC, d$whicap_estimate)
  sp <- stats::cor.test(d$logFC, d$whicap_estimate, method = "spearman",
                        exact = FALSE)
  tibble::tibble(
    exposure = exposure_lab, platform = platform_lab, n = nrow(d),
    pct_same_direction = round(100 * mean(d$same_direction, na.rm = TRUE), 1),
    dir_lo = round(100 * bt$conf.int[1], 1),
    dir_hi = round(100 * bt$conf.int[2], 1),
    direction_p = signif(bt$p.value, 3),
    pearson_r = round(unname(ct$estimate), 3),
    pearson_lo = round(ct$conf.int[1], 3),
    pearson_hi = round(ct$conf.int[2], 3),
    pearson_p = signif(ct$p.value, 3),
    spearman_r = round(unname(sp$estimate), 3),
    spearman_p = signif(sp$p.value, 3))
}

by_exposure_platform <- function(data, fn) {
  tidyr::expand_grid(
    exposure_lab = unique(data$exposure_lab),
    platform_lab = c("Both platforms", "C18/neg-", "HILIC/pos+")) |>
    purrr::pmap(function(exposure_lab, platform_lab) {
      d <- dplyr::filter(data, exposure_lab == !!exposure_lab)
      d <- switch(platform_lab,
                  "Both platforms" = d,
                  "C18/neg-"       = dplyr::filter(d, platform == "c18"),
                  "HILIC/pos+"     = dplyr::filter(d, platform == "hil"))
      fn(d, exposure_lab, platform_lab)
    }) |>
    purrr::list_rbind()
}

concordance_summary <- by_exposure_platform(concordance_all, concordance_stats)

rev_save_table(concordance_summary, "concordance_summary", "whicap")
print(concordance_summary, width = Inf)

# 8. Alignment false-match rate ------------------------------------------------

# Expected share of naive m/z-RT tolerance matches attributable to chance,
# estimated by permuting WHICAP retention times within platform. The seed also
# fixes the random-number stream used by the Mummichog permutations below.

count_matches <- function(a_mz, a_rt, b_mz, b_rt, ppm, rt_tol) {
  keep_a <- is.finite(a_mz) & is.finite(a_rt)
  a_mz <- a_mz[keep_a]; a_rt <- a_rt[keep_a]
  keep_b <- is.finite(b_mz) & is.finite(b_rt)
  b_mz <- b_mz[keep_b]; b_rt <- b_rt[keep_b]
  if (length(a_mz) == 0 || length(b_mz) == 0) return(0L)

  ord <- order(b_mz)
  b_mz <- b_mz[ord]; b_rt <- b_rt[ord]

  sum(purrr::map_int(seq_along(a_mz), function(i) {
    tol <- a_mz[i] * ppm / 1e6
    lo <- findInterval(a_mz[i] - tol, b_mz) + 1L
    hi <- findInterval(a_mz[i] + tol, b_mz)
    if (hi < lo) return(0L)
    sum(abs(b_rt[lo:hi] - a_rt[i]) <= rt_tol)
  }))
}

salsa_features <- salsa_pm25 |>
  dplyr::distinct(platform, mz, rt)
whicap_features <- whicap_summary |>
  dplyr::distinct(platform, whicap_mz, whicap_time)

## Seed for the false-match rates
set.seed(20260913)

alignment_fmr <- tidyr::expand_grid(
  platform = c("c18", "hil"),
  FMR_GRID
) |>
  purrr::pmap(function(platform, ppm, rt) {
    s <- salsa_features  |> dplyr::filter(platform == !!platform)
    w <- whicap_features |> dplyr::filter(platform == !!platform)

    observed <- count_matches(s$mz, s$rt, w$whicap_mz, w$whicap_time, ppm, rt)
    null <- purrr::map_int(seq_len(N_PERM_ALIGN), function(i) {
      count_matches(s$mz, s$rt, w$whicap_mz, sample(w$whicap_time), ppm, rt)
    })

    tibble::tibble(
      platform         = platform,
      ppm_tol          = ppm,
      rt_tol_s         = rt,
      n_salsa          = nrow(s),
      n_whicap         = nrow(w),
      observed_matches = observed,
      null_mean        = round(mean(null), 1),
      null_p95         = round(unname(stats::quantile(null, 0.95)), 1),
      expected_fmr     = round(mean(null) / max(observed, 1), 4),
      n_permutations   = N_PERM_ALIGN
    )
  }) |>
  purrr::list_rbind()

aplcms_counts <- align_xwalk |>
  dplyr::count(platform, name = "aplcms_aligned_pairs") |>
  dplyr::left_join(
    ## one row per aligned pair
    concordance_all |>
      dplyr::distinct(platform, met, whicap_feature) |>
      dplyr::count(platform, name = "pairs_with_both_estimates"),
    by = "platform")

alignment_fmr <- alignment_fmr |>
  dplyr::left_join(aplcms_counts, by = "platform")

rev_save_table(alignment_fmr, "alignment_false_match_rate", "whicap")
print(alignment_fmr, width = Inf)

# 9. Fixed-effect meta-analysis ------------------------------------------------

# Inverse-variance common-effect pooling per aligned feature, for SALSA PC1 and
# SALSA PM2.5 each paired with WHICAP PM2.5. BH FDR is applied within platform.

pacman::p_load("patchwork", "ggrepel")

META_EXPOSURES <- c("PC1 index", "PM2.5 (5-year)")
ANNOT_KEY <- c("PM2.5 (5-year)" = "exp_pm2.5_iqr", "PC1 index" = "comp_pca_all")

annot_path <- rev_here("data", "metabolomics", "results",
                       "mwas_annotation_revision.RData")
level1_names <- function(exposure_var) {
  if (!file.exists(annot_path)) return(tibble::tibble(met = character(),
                                                      compound_display = character()))
  if (!exists(".annot_env", envir = globalenv())) {
    ae <- new.env(); load(annot_path, envir = ae)
    assign(".annot_env", ae, envir = globalenv())
  }
  ae <- get(".annot_env", envir = globalenv())
  grab <- function(lst) {
    d <- lst[["total"]][["all"]][["covar"]][[exposure_var]]
    if (is.null(d) || nrow(d) == 0) return(NULL)
    d |>
      dplyr::filter(confidence_level == 1, !is.na(compound), compound != "") |>
      dplyr::group_by(met) |> dplyr::slice_head(n = 1) |> dplyr::ungroup() |>
      dplyr::transmute(met, compound_display = candidate_display_name(compound))
  }
  dplyr::bind_rows(grab(ae$mwas_full_annotated_list_c18),
                   grab(ae$mwas_full_annotated_list_hilic))
}

pool_one <- function(lab) {
  d <- concordance_all |>
    dplyr::filter(exposure_lab == lab,
                  is.finite(salsa_beta_std), is.finite(whicap_beta_std),
                  is.finite(salsa_se_std),   is.finite(whicap_se_std),
                  salsa_se_std > 0, whicap_se_std > 0)
  d |>
    dplyr::mutate(
      w_salsa  = 1 / salsa_se_std^2,
      w_whicap = 1 / whicap_se_std^2,
      w_total  = w_salsa + w_whicap,
      beta_pooled = (w_salsa * salsa_beta_std + w_whicap * whicap_beta_std) / w_total,
      se_pooled   = sqrt(1 / w_total),
      z_pooled    = beta_pooled / se_pooled,
      p_pooled    = 2 * stats::pnorm(-abs(z_pooled)),
      Q   = w_salsa  * (salsa_beta_std  - beta_pooled)^2 +
            w_whicap * (whicap_beta_std - beta_pooled)^2,
      p_Q = stats::pchisq(Q, df = 1, lower.tail = FALSE),
      I2  = pmax(0, (Q - 1) / Q) * 100,
      pct_weight_salsa = round(100 * w_salsa / w_total, 1)) |>
    dplyr::group_by(platform) |>
    dplyr::mutate(fdr_pooled = stats::p.adjust(p_pooled, method = "BH")) |>
    dplyr::ungroup() |>
    dplyr::left_join(level1_names(ANNOT_KEY[[lab]]), by = "met")
}

meta_all <- META_EXPOSURES |> purrr::map(pool_one) |> purrr::list_rbind()

message("\nFeatures entering the meta-analysis:")
print(dplyr::count(meta_all, exposure_lab, platform))
message("Carrying a SALSA Level 1 identification:")
print(meta_all |> dplyr::filter(!is.na(compound_display)) |>
        dplyr::count(exposure_lab))

reorder_within <- function(x, by, within, sep = "___") {
  stats::reorder(paste(x, within, sep = sep), by)
}
scale_y_reordered <- function(..., sep = "___") {
  ggplot2::scale_y_discrete(labels = function(x) sub(paste0(sep, ".+$"), "", x),
                            ...)
}

## Tables: meta_pooled_significant feeds Table S13; meta_pooled_summary gives
## the pooled FDR counts and SALSA's share of the inverse-variance weight -----

meta_table <- meta_all |>
  dplyr::transmute(
    exposure = exposure_lab, platform, met, compound_display, whicap_feature,
    salsa_beta_std, salsa_se_std, salsa_p = P.Value, salsa_fdr = adj.P.Val,
    whicap_beta_std, whicap_se_std, whicap_p, whicap_fdr,
    beta_pooled, se_pooled,
    ci_lo = beta_pooled - 1.96 * se_pooled,
    ci_hi = beta_pooled + 1.96 * se_pooled,
    z_pooled, p_pooled, fdr_pooled,
    pct_weight_salsa, Q, p_Q, I2, same_direction) |>
  dplyr::arrange(exposure, p_pooled)

rev_save_table(meta_table, "meta_pooled", "whicap")
rev_save_table(dplyr::filter(meta_table, fdr_pooled < 0.05),
               "meta_pooled_significant", "whicap")

meta_summary <- meta_all |>
  dplyr::group_by(exposure_lab, platform) |>
  dplyr::summarise(
    n_features         = dplyr::n(),
    n_salsa_fdr05      = sum(adj.P.Val < 0.05, na.rm = TRUE),
    n_whicap_fdr05     = sum(whicap_fdr < 0.05, na.rm = TRUE),
    n_pooled_fdr05     = sum(fdr_pooled < 0.05),
    n_both_p05_same_dir = sum(P.Value < 0.05 & whicap_p < 0.05 &
                                same_direction, na.rm = TRUE),
    pct_same_direction = round(100 * mean(same_direction), 1),
    median_pct_weight_salsa = round(stats::median(pct_weight_salsa), 1),
    pct_Q_rejects      = round(100 * mean(p_Q < 0.05, na.rm = TRUE), 1),
    median_I2          = round(stats::median(I2, na.rm = TRUE), 1),
    .groups = "drop")

rev_save_table(meta_summary, "meta_pooled_summary", "whicap")
message("\nFixed-effect meta-analysis with WHICAP PM2.5:")
print(meta_summary, width = Inf)

## Named metabolites
meta_level1 <- meta_table |>
  dplyr::filter(!is.na(compound_display)) |>
  dplyr::arrange(exposure, p_pooled) |>
  dplyr::transmute(exposure, compound = compound_display, platform,
                   salsa_p = signif(salsa_p, 2), whicap_p = signif(whicap_p, 2),
                   pooled_p = signif(p_pooled, 2),
                   pooled_fdr = signif(fdr_pooled, 2),
                   direction = dplyr::if_else(same_direction, "same", "opposite"),
                   pct_weight_salsa)
rev_save_table(meta_level1, "meta_pooled_level1", "whicap")
message("\nLevel 1 identifications, strongest pooled evidence per exposure:")
print(meta_level1 |> dplyr::group_by(exposure) |> dplyr::slice_head(n = 8),
      width = Inf, n = 20)

## 9a. Figure S10: pooled volcano and cohort-specific estimates ----------------

PLATFORM_LAB <- c(c18 = "C18/neg-", hil = "HILIC/pos+")

CONC_LEVELS <- c("Both P < 0.05 (same direction)",
                 "Both P < 0.05 (opposite direction)",
                 "P < 0.05 in WHICAP", "P < 0.05 in SALSA", "NS")
CONC_COLORS <- c("Both P < 0.05 (same direction)"     = "#B73F42",
                 "Both P < 0.05 (opposite direction)" = "#436C85",
                 "P < 0.05 in WHICAP"                 = "#7E9A6C",
                 "P < 0.05 in SALSA"                  = "#DE9960",
                 "NS"                                 = "grey75")

panel_data <- function(lab) {
  meta_all |>
    dplyr::filter(exposure_lab == lab) |>
    dplyr::mutate(
      platform_lab = unname(PLATFORM_LAB[platform]),
      significant  = sig_class(p_pooled, fdr_pooled),
      concordance = factor(dplyr::case_when(
        P.Value < 0.05 & whicap_p < 0.05 & same_direction ~ CONC_LEVELS[1],
        P.Value < 0.05 & whicap_p < 0.05                  ~ CONC_LEVELS[2],
        whicap_p < 0.05                                   ~ CONC_LEVELS[3],
        P.Value  < 0.05                                   ~ CONC_LEVELS[4],
        TRUE                                              ~ "NS"),
        levels = CONC_LEVELS),
      neg_log10_p  = -log10(p_pooled))
}

volcano_panel <- function(d, title_txt, tag_txt) {
  labelable <- dplyr::filter(d, !is.na(compound_display))
  labs_df <- dplyr::bind_rows(
    dplyr::filter(labelable, fdr_pooled < 0.10),
    labelable |> dplyr::filter(p_pooled < 0.05) |>
      dplyr::arrange(p_pooled) |> dplyr::slice_head(n = 8)) |>
    dplyr::distinct(met, .keep_all = TRUE) |>
    dplyr::mutate(label = paste0(stringr::str_trunc(compound_display, 22), " (",
                                 dplyr::if_else(platform == "c18", "C18", "HILIC"),
                                 ")"))

  ggplot(d, aes(x = beta_pooled, y = neg_log10_p)) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey40") +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed", colour = "grey40") +
    geom_point(data = ~ dplyr::filter(.x, concordance == "NS"),
               aes(colour = concordance, shape = platform_lab),
               alpha = 0.40, size = 1.2) +
    geom_point(data = ~ dplyr::filter(.x, concordance %in% CONC_LEVELS[3:4]),
               aes(colour = concordance, shape = platform_lab),
               alpha = 0.80, size = 1.9) +
    geom_point(data = ~ dplyr::filter(.x, concordance == CONC_LEVELS[2]),
               aes(colour = concordance, shape = platform_lab),
               alpha = 0.90, size = 2.4) +
    geom_point(data = ~ dplyr::filter(.x, concordance == CONC_LEVELS[1]),
               aes(colour = concordance, shape = platform_lab),
               alpha = 0.95, size = 2.8) +
    ggrepel::geom_label_repel(
      data = labs_df, aes(label = label), size = 3.3,
      max.overlaps = Inf, box.padding = 0.9, point.padding = 0.4,
      force = 12, max.iter = 50000, min.segment.length = 0,
      segment.colour = "grey50", segment.size = 0.3, seed = 42,
      show.legend = FALSE) +
    scale_colour_manual(values = CONC_COLORS, name = "Cross-cohort",
                        breaks = CONC_LEVELS, drop = FALSE,
                        guide = guide_legend(
                          override.aes = list(size = 2.8, alpha = 1))) +
    scale_shape_manual(values = c("C18/neg-" = 16, "HILIC/pos+" = 17),
                       name = "Column",
                       guide = guide_legend(override.aes = list(size = 2.8))) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.20))) +
    scale_x_continuous(expand = expansion(mult = 0.12)) +
    labs(title = title_txt, x = "Pooled standardized coefficient",
         y = expression(-log[10](italic(P))), tag = tag_txt) +
    theme_bw(base_size = 11)
}

cohort_panel <- function(d, title_txt, tag_txt) {
  lab_df <- c("c18", "hil") |>
    purrr::map(function(pf) {
      dd <- dplyr::filter(d, platform == pf)
      tibble::tibble(
        platform_lab = unname(PLATFORM_LAB[pf]),
        label = paste0("n = ", nrow(dd), "\nsame direction ",
                       sprintf("%.1f", 100 * mean(dd$same_direction)), "%",
                       "\nboth P < 0.05, same sign: ",
                       sum(dd$concordance == CONC_LEVELS[1])))
    }) |>
    purrr::list_rbind()

  ggplot(d, aes(x = salsa_beta_std, y = whicap_beta_std)) +
    geom_hline(yintercept = 0, colour = "grey80", linewidth = 0.3) +
    geom_vline(xintercept = 0, colour = "grey80", linewidth = 0.3) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed",
                colour = "grey55", linewidth = 0.4) +
    geom_point(data = ~ dplyr::filter(.x, concordance == "NS"),
               aes(colour = concordance), alpha = 0.35, size = 1.0) +
    geom_point(data = ~ dplyr::filter(.x, concordance %in% CONC_LEVELS[3:4]),
               aes(colour = concordance), alpha = 0.80, size = 1.8) +
    geom_point(data = ~ dplyr::filter(.x, concordance == CONC_LEVELS[2]),
               aes(colour = concordance), alpha = 0.90, size = 2.2) +
    geom_point(data = ~ dplyr::filter(.x, concordance == CONC_LEVELS[1]),
               aes(colour = concordance), alpha = 0.95, size = 2.6) +
    geom_text(data = lab_df, aes(x = -Inf, y = Inf, label = label),
              hjust = -0.08, vjust = 1.15, size = 3.1, lineheight = 1.05,
              inherit.aes = FALSE) +
    scale_colour_manual(values = CONC_COLORS, breaks = CONC_LEVELS,
                        drop = FALSE, guide = "none") +
    facet_wrap(~ platform_lab, scales = "free") +
    labs(title = title_txt, x = "SALSA standardized coefficient",
         y = "WHICAP standardized coefficient", tag = tag_txt) +
    theme_bw(base_size = 11) +
    theme(strip.background = element_rect(fill = "grey95", colour = NA),
          strip.text = element_text(face = "bold"))
}

d_pm <- panel_data("PM2.5 (5-year)")
d_pc <- panel_data("PC1 index")

PANEL_TEXT <- theme(
  panel.grid    = element_blank(),
  plot.title    = element_text(face = "bold", size = 13, hjust = 0.5),
  plot.subtitle = element_text(size = 10, hjust = 0.5, colour = "grey30"),
  axis.title    = element_text(face = "bold", size = 12),
  axis.text     = element_text(size = 11),
  strip.text    = element_text(face = "bold", size = 11),
  legend.title  = element_text(face = "bold", size = 11),
  legend.text   = element_text(size = 10),
  plot.tag      = element_text(face = "bold", size = 22))

panels <- list(
  volcano_panel(d_pc, "Pooled analysis: SALSA PC1 mixture & WHICAP PM2.5", "A"),
  cohort_panel(d_pc,  "Cohort-specific estimates: SALSA PC1 mixture", "B"),
  volcano_panel(d_pm, "Pooled analysis: SALSA PM2.5 & WHICAP PM2.5", "C"),
  cohort_panel(d_pm,  "Cohort-specific estimates: SALSA PM2.5", "D")) |>
  purrr::map(~ .x + PANEL_TEXT)

meta_panel <- patchwork::wrap_plots(panels, ncol = 2, widths = c(4.6, 5.4)) +
  patchwork::plot_layout(guides = "collect") &
  theme(legend.position = "bottom", legend.box = "horizontal",
        legend.justification = "center",
        legend.background = element_rect(colour = "grey45", fill = NA,
                                         linewidth = 0.4),
        legend.margin = margin(5, 9, 5, 9),
        legend.spacing.x = unit(10, "pt"),
        legend.box.margin = margin(4, 0, 2, 0))

ggplot2::ggsave(rev_here("figures", "whicap", "combined_panel_meta.png"),
                meta_panel, width = 17, height = 13, dpi = 300, bg = "white")
message("  combined panel -> ",
        rev_here("figures", "whicap", "combined_panel_meta.png"))

## 9b. Figure S11: Mummichog on each pooled result -----------------------------

source(here::here("scripts", "stage2_analysis", "mummichog_pathway.R"))
MUMMICHOG_PERM <- 1000

pooled_pathway_tables <- META_EXPOSURES |>
  purrr::set_names() |>
  purrr::map(function(lab) {
    slug <- if (lab == "PC1 index") "pc1" else "pm25"
    cache <- file.path(rev_dir("data", "whicap"),
                       paste0("meta_pathway_pooled_", slug, ".RData"))
    if (!file.exists(cache)) {
      d <- dplyr::filter(meta_all, exposure_lab == lab)
      inp <- d |>
        dplyr::transmute(
          `m.z` = as.numeric(stringr::str_extract(met, "(?<=^mz_rt_)[0-9.]+")),
          rt    = as.numeric(stringr::str_extract(met, "[0-9.]+$")),
          `p.value` = p_pooled, t.score = z_pooled,
          mode = dplyr::if_else(platform == "c18", "negative", "positive")) |>
        dplyr::filter(is.finite(`m.z`), is.finite(rt), is.finite(`p.value`)) |>
        dplyr::arrange(`p.value`)
      in_dir  <- rev_dir("metaboAnalyst", "Input",  paste0("whicap_meta_", slug))
      out_dir <- rev_dir("metaboAnalyst", "Output", paste0("whicap_meta_", slug))
      in_file <- file.path(in_dir, paste0("mwas_meta_pooled_", slug, ".txt"))
      utils::write.table(inp, file = in_file, row.names = FALSE,
                         col.names = TRUE, quote = FALSE, sep = "\t")
      res <- tryCatch(
        run_mummichog(input_file = in_file, output_dir = out_dir, p_cutoff = 0.1,
                      organism = "hsa_mfn", instrument_ppm = 10.0,
                      ion_mode = "mixed",
                      adducts = c("M-H [1-]", "M-2H [2-]", "M-H2O-H [1-]",
                                  "M [1+]", "M+H [1+]", "M+Na [1+]"),
                      min_hits = 3, num_permutations = MUMMICHOG_PERM),
        error = function(e) { warning("Mummichog failed for ", lab, ": ",
                                      e$message, call. = FALSE); NULL })
      pooled_pathway_table <- if (!is.null(res)) as.data.frame(res$result_table) else NULL
      save(pooled_pathway_table, file = cache)
    }
    e <- new.env(); load(cache, envir = e); e$pooled_pathway_table
  })

# Pathways at Fisher P < 0.05 with at least two significant hits; the
# enrichment factor is the pathway hit ratio over the library-wide hit ratio
path_plot_dat <- META_EXPOSURES |>
  purrr::map(function(lab) {
    tbl <- pooled_pathway_tables[[lab]]
    if (is.null(tbl) || nrow(tbl) == 0) return(NULL)
    pcol <- intersect(c("P(Fisher)", "FET", "P(Gamma)", "Gamma"), names(tbl))[1]
    hcol <- intersect(c("Hits.sig", "Hits_sig"), names(tbl))[1]
    tcol <- intersect(c("Hits.total", "Pathway.total", "Hits.all"), names(tbl))[1]
    all_p <- tbl |> tibble::as_tibble() |>
      dplyr::transmute(pathway, p_value = .data[[pcol]],
                       n_sig = .data[[hcol]], n_total = .data[[tcol]]) |>
      dplyr::filter(is.finite(p_value), n_total > 0)
    overall <- sum(all_p$n_sig) / sum(all_p$n_total)
    all_p |>
      dplyr::filter(p_value < 0.05, n_sig >= 2) |>
      dplyr::mutate(exposure = lab,
                    enrichment = (n_sig / n_total) / overall,
                    neg_log10_p = -log10(p_value))
  }) |>
  purrr::list_rbind()

if (!is.null(path_plot_dat) && nrow(path_plot_dat) > 0) {
  rev_save_table(path_plot_dat, "meta_pathway_pooled", "whicap")

  pd <- path_plot_dat |>
    dplyr::mutate(exposure = factor(exposure, levels = META_EXPOSURES),
                  pathway = stringr::str_trunc(pathway, 40),
                  row = reorder_within(pathway, neg_log10_p, exposure))

  p_pathway <- ggplot(pd, aes(x = neg_log10_p, y = row)) +
    geom_vline(xintercept = -log10(0.05), linetype = "dashed", colour = "grey55") +
    geom_segment(aes(x = 0, xend = neg_log10_p, yend = row),
                 colour = "grey78", linewidth = 0.4) +
    geom_point(aes(size = n_sig, fill = enrichment), shape = 21,
               colour = "grey25", stroke = 0.3) +
    scale_fill_gradient(low = "#F3E4E4", high = "#B73F42",
                        name = "Enrichment\nfactor") +
    scale_size_continuous(range = c(3, 9), name = "Significant\nhits") +
    scale_x_continuous(expand = expansion(mult = c(0.02, 0.12))) +
    scale_y_reordered() +
    facet_wrap(~ exposure, scales = "free_y", ncol = 1) +
    labs(title = "Pathway enrichment, pooled with WHICAP PM2.5",
         x = expression(bold(-log[10](italic(P)))), y = NULL) +
    theme_bw(base_size = 11) +
    theme(panel.grid = element_blank(),
          strip.background = element_rect(fill = "grey95", colour = NA),
          strip.text = element_text(face = "bold"),
          legend.position = "right")

  rev_save_plot(p_pathway, "meta_pathway_pooled", "whicap",
                width = 11, height = 8)

  message("\nPooled pathways at P < 0.05:")
  print(pd |> dplyr::select(exposure, pathway, p_value, n_sig, n_total,
                            enrichment) |>
          dplyr::mutate(p_value = signif(p_value, 3),
                        enrichment = round(enrichment, 2)),
        n = 40, width = Inf)
}

# 10. Save ---------------------------------------------------------------------

save(concordance_all, concordance_summary, alignment_fmr,
     meta_all, meta_table, meta_summary, meta_level1,
     pooled_pathway_tables,
     whicap_std, salsa_std, align_xwalk,
     file = file.path(rev_dir("data", "whicap"), "whicap_concordance.RData"))

message("\nR9 SALSA-WHICAP meta-analysis complete.")

}  # end if (!skip_r9)

#--------------------------------End of the code--------------------------------
