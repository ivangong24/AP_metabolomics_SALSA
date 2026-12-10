## ---------------------------
##
## Script name: 21-supplement_tables.R
## Purpose of script: To build the Supporting Information tables
##
## Author: Yufan Gong
##
## Date Created: 2026-09-23
##
## Date Modified: 2026-12-09
##
## Copyright (c) Yufan Gong, 2026
## Email: ivangong@ucla.edu
##
## ---------------------------
##
## Notes: Assembles Supporting Information Tables S1-S18, with the annotation
##        evidence sheets S3a-S8a, into one workbook,
##        Supplement/SI_tables/SI_tables_combined_FDR05_R2.xlsx (row 1 the table
##        title, row 2 the column headers), plus a sheet -> row-count manifest,
##        SI_tables_manifest_FDR05_R2.csv. Feature-level tables are restricted
##        to FDR < 0.05. Sources, under revision_output/:
##        - Table S1: tables/cohort/included_vs_excluded*.xlsx
##          (08-cohort_comparison.R);
##        - Table S2: computed from data/processed/
##          combined_data_list_revision.RData (02-composites.R);
##        - Tables S3-S8: tables/mwas_results/total/... (03-mwas.R,
##          07-imputation_covar_sen.R), with the Rubin-pooled estimates in
##          tables/imputation/ (06-imputation.R) replacing the single-imputation
##          estimates where they exist; Tables S3a-S8a add the feature
##          annotations in
##          data/metabolomics/results/mwas_annotation_revision.RData
##          (04-mwas_annotation.R);
##        - Tables S9-S12: tables/pathway/ and tables/mummichog_results/
##          (05-pathway.R), with metaboAnalyst/Output/ for the matched
##          compounds; compound names are looked up in KEGG and cached in
##          tables/pathway/kegg_compound_names.csv;
##        - Table S13: tables/whicap/meta_pooled_significant.xlsx
##          (11-whicap_meta.R);
##        - Tables S14-S18: r2/tables/, written by the scripts in
##          scripts/stage2_analysis/ (S14 17-nox_1998.R, S15-S16 18-detection.R,
##          S17 19-qc_cv.R, S18 20-season.R).
##
## ---------------------------

source(here::here("scripts", "stage1_data_preparation", "01-functions.R"))
source(here::here("scripts", "stage2_analysis", "analysis_functions.R"))

pacman::p_load(openxlsx, KEGGREST)

rev_announce("21-supplement_tables.R")

OUT_DIR  <- here::here("Supplement", "SI_tables")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
OUT_XLSX     <- file.path(OUT_DIR, "SI_tables_combined_FDR05_R2.xlsx")
OUT_MANIFEST <- file.path(OUT_DIR, "SI_tables_manifest_FDR05_R2.csv")

STYLE_ROW_LIMIT <- 20000L

# 1. Constants ---------------------------------------------------------------

## Calculated column void time, midpoint of the range at the starting flow
## rate (C18 15.6-18.2 s, HILIC 17.8-20.8 s). Retention factor
## k' = (tR - t0) / t0, so k' < 1 means tR below 33.8 s (C18) or 38.6 s (HILIC).
VOID_MID <- c(c18 = (15.6 + 18.2) / 2, hilic = (17.8 + 20.8) / 2)

PLATFORM_LABEL <- c(c18 = "C18/neg-", hilic = "HILIC/pos+")

platform_label <- function(x) {
  dplyr::recode(x, c18 = "C18/neg-", hil = "HILIC/pos+", hilic = "HILIC/pos+",
                .default = NA_character_)
}

POPULATIONS <- c("all", "all predx", "no demcind", "demcind")
POP_LABEL   <- c("all"        = "Full cohort",
                 "all predx"  = "Pre-diagnosis specimens",
                 "no demcind" = "Cognitively intact",
                 "demcind"    = "Dementia/CIND")

COVAR_LABEL <- c(covar     = "primary covariates",
                 covar_sen = "sensitivity covariates")

POLLUTANTS <- c(benzene   = "Benzene",   butadiene = "1,3-Butadiene",
                chromium  = "Chromium",  lead      = "Lead",
                nickel    = "Nickel",    no2       = "NO2",
                nox       = "NOx",       "pm2.5"   = "PM2.5")

## Exposure averaging window from the exposure name suffix
window_of <- function(exposure) {
  dplyr::case_when(
    grepl("_w10(_|$)", exposure) ~ "10-year",
    grepl("_w3(_|$)",  exposure) ~ "3-year",
    TRUE                         ~ "5-year")
}
WINDOW_LEVELS <- c("3-year", "5-year", "10-year")

k_prime <- function(rt, platform) (rt - VOID_MID[platform]) / VOID_MID[platform]

rt_of <- function(met) as.numeric(stringr::str_split_i(met, "_", 4))

format_ci <- function(lo, hi) {
  dplyr::if_else(is.na(lo) | is.na(hi), NA_character_,
                 sprintf("(%.1f, %.1f)", lo, hi))
}

# 2. Exposure sets (Tables S3-S8) ---------------------------------------------

exposure_set <- function(kind) {
  base <- switch(
    kind,
    pca = tibble::tibble(exposure = c("comp_pca_all", "comp_pca_all_w3",
                                      "comp_pca_all_w10"),
                         exposure_label = "PC1 air toxicant index"),
    wqs = tibble::tibble(exposure = c("comp_wqs_cf_all", "comp_wqs_cf_all_w3",
                                      "comp_wqs_cf_all_w10"),
                         exposure_label = "Cross-fitted WQS index"),
    pollutant = tidyr::expand_grid(
      stem = names(POLLUTANTS),
      suffix = c("", "_w3", "_w10")) |>
      dplyr::mutate(exposure = paste0("exp_", stem, suffix, "_iqr"),
                    exposure_label = unname(POLLUTANTS[stem])) |>
      dplyr::select(exposure, exposure_label),
    stop("unknown exposure set: ", kind))
  base |> dplyr::mutate(window = window_of(exposure))
}

# 3. Slice readers -----------------------------------------------------------

## One single-imputation MWAS result file (exposure x population x covariate
## set x platform)
read_slice <- function(platform, exposure, population, covar) {
  f <- rev_here("tables", "mwas_results", "total", population, covar,
                sprintf("mwas_%s_%s_total_%s_%s.xlsx",
                        platform, exposure, population, covar))
  if (!file.exists(f)) return(NULL)
  d <- suppressMessages(readxl::read_xlsx(f))
  if (!nrow(d)) return(NULL)
  d |>
    add_percent_difference() |>
    dplyr::mutate(
      platform_key = platform,
      rt           = rt_of(.data$met),
      k_prime      = k_prime(.data$rt, platform),
      population   = population,
      exposure     = exposure)
}

## Rubin-pooled (m = 10) results, available for the full cohort only
POOLED_FILES <- tibble::tribble(
  ~exposure,           ~covar,       ~file,
  "comp_pca_all",      "covar",      "mwas_pooled_annotated.xlsx",
  "comp_pca_all",      "covar_sen",  "mwas_pooled_covar_sen_annotated.xlsx",
  "comp_pca_all_w3",   "covar",      "mwas_pooled_w3_annotated.xlsx",
  "comp_pca_all_w10",  "covar",      "mwas_pooled_w10_annotated.xlsx")

pooled_slice <- function(exposure, covar) {
  row <- POOLED_FILES |>
    dplyr::filter(.data$exposure == !!exposure, .data$covar == !!covar)
  if (!nrow(row)) return(NULL)
  f <- rev_here("tables", "imputation", row$file[[1]])
  if (!file.exists(f)) return(NULL)
  suppressMessages(readxl::read_xlsx(f)) |>
    dplyr::transmute(
      met, platform_key = .data$platform,
      logFC = .data$qbar, pct_diff = .data$pct_diff,
      pct_diff_lo = .data$pct_diff_lo, pct_diff_hi = .data$pct_diff_hi,
      P.Value = .data$p_pooled, adj.P.Val = .data$fdr_pooled)
}

# 4. MWAS tables (S3-S8) ----------------------------------------------------

## All populations, windows and platforms for one exposure set and covariate
## set, stacked, restricted to FDR < 0.05
build_mwas_long <- function(kind, covar) {
  exposures <- exposure_set(kind)

  purrr::pmap(exposures, function(exposure, exposure_label, window) {
    pooled <- pooled_slice(exposure, covar)
    purrr::map(POPULATIONS, function(pop) {
      purrr::map(names(PLATFORM_LABEL), function(plat) {
        d <- read_slice(plat, exposure, pop, covar)
        if (is.null(d)) return(NULL)
        est <- "Single imputation"
        ## Pooled estimates exist for the full cohort only.
        if (!is.null(pooled) && pop == "all") {
          p <- pooled |> dplyr::filter(.data$platform_key == plat)
          if (nrow(p)) {
            d <- d |>
              dplyr::select(-dplyr::any_of(c("logFC", "pct_diff",
                                             "pct_diff_lo", "pct_diff_hi",
                                             "P.Value", "adj.P.Val"))) |>
              dplyr::inner_join(p, by = c("met", "platform_key"))
            est <- "Rubin-pooled (m = 10)"
          }
        }
        d <- dplyr::filter(d, !is.na(.data$adj.P.Val), .data$adj.P.Val < 0.05)
        if (!nrow(d)) return(NULL)
        d |> dplyr::mutate(exposure_label = exposure_label,
                           window = window, Estimation = est)
      })
    })
  }) |>
    unlist(recursive = FALSE) |> unlist(recursive = FALSE) |>
    purrr::compact() |>
    purrr::list_rbind()
}

shape_stats <- function(long) {
  if (!nrow(long)) return(tibble::tibble())
  long |>
    dplyr::transmute(
      met,
      log2FC         = round(.data$logFC, 4),
      `% difference` = round(.data$pct_diff, 2),
      `95% CI`       = format_ci(.data$pct_diff_lo, .data$pct_diff_hi),
      p              = signif(.data$P.Value, 3),
      FDR            = signif(.data$adj.P.Val, 3),
      VIP            = round(.data$VIP_comp1, 3),
      `k'`           = round(.data$k_prime, 2),
      platform   = unname(PLATFORM_LABEL[.data$platform_key]),
      population = unname(POP_LABEL[.data$population]),
      window     = factor(.data$window, levels = WINDOW_LEVELS),
      exposure   = .data$exposure_label,
      Estimation = .data$Estimation) |>
    dplyr::arrange(.data$exposure, .data$population, .data$window,
                   .data$platform, .data$FDR) |>
    dplyr::mutate(window = as.character(.data$window))
}

## Tables S3a-S8a: annotation evidence for the annotated FDR < 0.05 features
shape_annotation <- function(long) {
  if (!nrow(long)) return(tibble::tibble())
  long |>
    dplyr::filter(!is.na(.data$adj.P.Val), .data$adj.P.Val < 0.05) |>
    dplyr::left_join(pooled_annotation_lookup(),
                     by = c("platform_key" = "platform", "met" = "met")) |>
    dplyr::filter(!is.na(.data$compound), nzchar(.data$compound)) |>
    dplyr::transmute(
      met,
      annotation           = gsub(";\\s*", "\n", .data$compound),
      adduct               = .data$adduct,
      `mass error (ppm)`   = round(as.numeric(.data$delta_ppm), 2),
      `chemical ID`        = gsub(";\\s*", "\n", .data$chemical_id),
      `confidence level`   = .data$confidence_level,
      `reference database` = .data$reference,
      `MS/MS evidence`     = .data$ms2_evidence,
      platform   = unname(PLATFORM_LABEL[.data$platform_key]),
      `k'`       = round(.data$k_prime, 2),
      population = unname(POP_LABEL[.data$population]),
      window     = .data$window,
      exposure   = .data$exposure_label) |>
    dplyr::distinct() |>
    dplyr::arrange(.data$exposure, .data$population, .data$window,
                   .data$platform, .data$met)
}

# 5. Tables S1, S2 and S9-S13 -----------------------------------------------

## Table S1: participants with versus without a plasma specimen
build_s1 <- function() {
  demo <- suppressMessages(
    readxl::read_xlsx(rev_here("tables", "cohort", "included_vs_excluded.xlsx")))
  expo <- suppressMessages(
    readxl::read_xlsx(rev_here("tables", "cohort",
                               "included_vs_excluded_exposure.xlsx")))
  lbl <- c(age = "Age at enrollment, years", edu_year = "Education, years",
           pa = "Low physical activity (pa3_met_if_ca)",
           dcst = "dcst (SALSA variable)",
           "sex [1]" = "Sex: male, %", "sex [2]" = "Sex: female, %",
           "smoking [1]" = "Smoking: never, %",
           "smoking [2]" = "Smoking: former, %",
           "smoking [3]" = "Smoking: current, %",
           "demcind [0]" = "Dementia/CIND: no, %",
           "demcind [1]" = "Dementia/CIND: yes, %",
           "ruca_metro [0]" = "Residence: rural, %",
           "ruca_metro [1]" = "Residence: urban, %",
           "quin [1]" = "Neighborhood SES quintile 1, %",
           "quin [2]" = "Neighborhood SES quintile 2, %",
           "quin [3]" = "Neighborhood SES quintile 3, %",
           "quin [4]" = "Neighborhood SES quintile 4, %",
           "quin [5]" = "Neighborhood SES quintile 5, %")
  top <- demo |>
    dplyr::transmute(
      Characteristic = dplyr::coalesce(unname(lbl[.data$variable]),
                                       .data$variable),
      Type = .data$type,
      `With metabolomics (n = 952)`    = .data$with_metabolomics,
      `Without metabolomics (n = 837)` = .data$without_metabolomics,
      `Standardized mean difference`   = .data$smd,
      `p-value` = signif(.data$p_value, 3))
  bottom <- expo |>
    dplyr::transmute(
      Characteristic = paste0("  ", .data$toxicant),
      Type = "numeric",
      `With metabolomics (n = 952)` = sprintf("%.4g (%.3g)", .data$mean_with,
                                              .data$sd_with),
      `Without metabolomics (n = 837)` = sprintf("%.4g (%.3g)",
                                                 .data$mean_without,
                                                 .data$sd_without),
      `Standardized mean difference` = .data$smd,
      `p-value` = signif(.data$p_value, 3))
  dplyr::bind_rows(
    dplyr::mutate(top, dplyr::across(3:4, as.character)),
    tibble::tibble(Characteristic = "Residential exposures, 1998-2002 mean (SD)",
                   Type = ""),
    bottom)
}

## Table S2: pollutant distributions in the 5-year window and the Pearson
## correlation of each pollutant with the PC1 index
## Computed over the 1,546 analysed specimens; 1,3-butadiene is converted from
## ppt to ppb, metals are shown to 5 decimals and the rest to 2.
build_s2 <- function() {
  env <- new.env()
  load(rev_here("data", "processed", "combined_data_list_revision.RData"),
       envir = env)
  d <- env$combined_data_list_revision$total$all$covar

  tibble::tribble(
    ~var,            ~Pollutant,                        ~scale,  ~digits,
    "exp_benzene",   "Benzene (ppb)",                   1,       2,
    "exp_butadiene", "1,3-Butadiene (ppb)",             1/1000,  2,
    "exp_chromium",  "Chromium (\u00b5g/m\u00b3)",      1,       5,
    "exp_lead",      "Lead (\u00b5g/m\u00b3)",          1,       5,
    "exp_nickel",    "Nickel (\u00b5g/m\u00b3)",        1,       5,
    "exp_no2",       "NO\u2082 (ppb)",                  1,       2,
    "exp_pm2.5",     "PM\u2082.\u2085 (\u00b5g/m\u00b3)", 1,     2,
    "exp_nox",       "NOx (ppb)",                       1,       2) |>
    purrr::pmap(function(var, Pollutant, scale, digits) {
      x <- d[[var]] * scale
      tibble::tibble(Pollutant   = Pollutant,
                     `Pearson r` = round(stats::cor(d[[var]], d$comp_pca_all), 2),
                     Mean   = round(mean(x), digits),
                     SD     = round(stats::sd(x), digits),
                     Min    = round(min(x), digits),
                     Median = round(stats::median(x), digits),
                     Max    = round(max(x), digits),
                     IQR    = round(stats::IQR(x), digits))
    }) |>
    purrr::list_rbind()
}

## Tables S9 and S10: mummichog enrichment for the PC1 index, full cohort,
## 3-, 5- and 10-year windows
PATHWAY_WINDOWS <- tibble::tribble(
  ~exposure,          ~window,
  "comp_pca_all_w3",  "3-year",
  "comp_pca_all",     "5-year",
  "comp_pca_all_w10", "10-year")

pathway_long <- function() {
  suppressMessages(
    readxl::read_xlsx(rev_here("tables", "pathway",
                               "pathway_results_long.xlsx"))) |>
    dplyr::filter(.data$study == "total", .data$population == "all",
                  .data$exposure %in% PATHWAY_WINDOWS$exposure)
}

pathway_size <- function(covar) {
  purrr::map(PATHWAY_WINDOWS$exposure, function(exposure) {
    f <- rev_here("tables", "mummichog_results", "total", "all", covar,
                  sprintf("mummichog_%s_total_all_%s.xlsx", exposure, covar))
    suppressMessages(readxl::read_xlsx(f)) |>
      dplyr::transmute(exposure = exposure, pathway = .data$pathway,
                       size = .data$`Pathway total`)
  }) |>
    purrr::list_rbind()
}

build_pathway_enrichment <- function(covar) {
  d <- pathway_long() |>
    dplyr::filter(.data$algorithm == "mummichog", .data$covar_set == covar) |>
    dplyr::left_join(pathway_size(covar), by = c("exposure", "pathway"))
  base <- d |>
    dplyr::group_by(.data$exposure, .data$covar_set) |>
    dplyr::summarise(rate = sum(.data$n_sig, na.rm = TRUE) /
                       sum(.data$n_total, na.rm = TRUE), .groups = "drop")
  d |>
    dplyr::left_join(base, by = c("exposure", "covar_set")) |>
    dplyr::left_join(PATHWAY_WINDOWS, by = "exposure") |>
    ## Pathways with at least 3 hits (min_hits = 3, as in 05-pathway.R)
    dplyr::filter(!is.na(.data$n_sig), .data$n_sig >= 3) |>
    dplyr::transmute(
      Pathway = .data$pathway,
      Window  = factor(.data$window, levels = PATHWAY_WINDOWS$window),
      `Significant / matched compounds` = sprintf("%.0f / %.0f", .data$n_sig,
                                                  .data$n_total),
      `Pathway size` = .data$size,
      `Enrichment factor` = round((.data$n_sig / .data$n_total) / .data$rate, 3),
      p   = signif(.data$p_value, 3),
      FDR = signif(.data$p_fdr, 3)) |>
    dplyr::arrange(.data$Window, .data$p) |>
    dplyr::mutate(Window = as.character(.data$Window))
}

## Tables S11 and S12: feature-to-pathway mapping, compound names from KEGG
KEGG_CACHE_FILE <- function() rev_here("tables", "pathway",
                                       "kegg_compound_names.csv")

.kegg_cache <- new.env(parent = emptyenv())

kegg_cache_load <- function() {
  f <- KEGG_CACHE_FILE()
  if (!file.exists(f)) return(invisible(NULL))
  d <- utils::read.csv(f, stringsAsFactors = FALSE)
  purrr::walk2(d$id, d$name, function(id, nm) {
    assign(id, if (is.na(nm) || !nzchar(nm)) NA_character_ else nm,
           envir = .kegg_cache)
  })
  message("  KEGG cache: ", nrow(d), " names loaded from disk")
}

kegg_cache_save <- function() {
  ids <- ls(.kegg_cache)
  if (!length(ids)) return(invisible(NULL))
  utils::write.csv(
    data.frame(id = ids,
               name = vapply(ids, function(x) get(x, envir = .kegg_cache),
                             character(1)),
               row.names = NULL),
    KEGG_CACHE_FILE(), row.names = FALSE)
}

get_kegg_names <- function(ids) {
  ids <- unique(ids[!is.na(ids)])
  to_query <- ids[grepl("^C[0-9]+$", ids) &
                    !vapply(ids, exists, logical(1), envir = .kegg_cache)]
  if (length(to_query)) {
    message("  KEGG: looking up ", length(to_query), " compound names ...")
    chunks <- split(to_query, ceiling(seq_along(to_query) / 10))
    purrr::walk(chunks, function(ch) {
      res <- tryCatch(KEGGREST::keggGet(ch), error = function(e) NULL)
      purrr::walk(res, function(e) {
        nm <- if (!is.null(e$NAME)) trimws(gsub(";$", "", e$NAME[[1]]))
              else NA_character_
        if (is.null(nm) || !nzchar(nm)) nm <- NA_character_
        assign(e$ENTRY, nm, envir = .kegg_cache)
      })
      ## identifiers KEGG returned nothing for are cached as NA
      hit <- purrr::map_chr(res, "ENTRY")
      purrr::walk(setdiff(ch, hit),
                  ~ assign(.x, NA_character_, envir = .kegg_cache))
    })
    kegg_cache_save()
  }
  stats::setNames(
    vapply(ids, function(x) if (exists(x, envir = .kegg_cache))
      get(x, envir = .kegg_cache) else NA_character_, character(1)),
    ids)
}

build_pathway_mapping <- function(covar) {
  kegg_cache_load()

  (function() {
    mum_f <- rev_here("tables", "mummichog_results", "total", "all", covar,
                      sprintf("mummichog_comp_pca_all_total_all_%s.xlsx",
                              covar))
    cpd_f <- rev_here("metaboAnalyst", "Output", "total", "all", covar,
                      "comp_pca_all", "mummichog_matched_compound_all.csv")
    if (!file.exists(mum_f) || !file.exists(cpd_f)) {
      warning("Feature-to-pathway sources missing for ", covar, call. = FALSE)
      return(NULL)
    }
    sig <- suppressMessages(readxl::read_xlsx(mum_f)) |>
      dplyr::filter(.data$`P(Fisher)` < 0.05, .data$Hits.sig >= 3) |>
      dplyr::arrange(.data$`P(Fisher)`)
    matched <- utils::read.csv(cpd_f, check.names = FALSE,
                               stringsAsFactors = FALSE)
    sig |>
      dplyr::select(pathway, cpd.hits) |>
      dplyr::mutate(ec = strsplit(.data$cpd.hits, ";")) |>
      tidyr::unnest(ec) |>
      dplyr::mutate(ec = trimws(.data$ec)) |>
      dplyr::left_join(matched, by = c("ec" = "Empirical.Compound"),
                       relationship = "many-to-many") |>
      dplyr::transmute(
        Pathway = .data$pathway,
        `Matched compound (MFN)` = .data$Matched.Compound,
        `Query m/z`          = round(.data$Query.Mass, 5),
        `Retention time (s)` = round(.data$Retention.Time, 2),
        `Adduct form`        = .data$Matched.Form,
        `Mass difference`    = signif(.data$Mass.Diff, 3))
  })() |>
    (\(d) {
      if (is.null(d)) return(tibble::tibble())
      if (!nrow(d)) return(d)
      nm <- get_kegg_names(d$`Matched compound (MFN)`)
      d |>
        dplyr::mutate(`Compound name` = unname(nm[d$`Matched compound (MFN)`]))
    })() |>
    dplyr::relocate(`Compound name`, .after = `Matched compound (MFN)`) |>
    dplyr::distinct()
}

## Table S13: SALSA-WHICAP fixed-effect meta-analysis, pooled FDR < 0.05
build_s13 <- function() {
  suppressMessages(readxl::read_xlsx(
    rev_here("tables", "whicap", "meta_pooled_significant.xlsx"))) |>
    dplyr::transmute(
      `SALSA exposure` = .data$exposure,
      platform = platform_label(.data$platform),
      `SALSA feature` = .data$met,
      `WHICAP feature` = .data$whicap_feature,
      annotation = .data$compound_display,
      `SALSA beta (per SD)` = round(.data$salsa_beta_std, 4),
      `SALSA SE` = round(.data$salsa_se_std, 4),
      `SALSA p` = signif(.data$salsa_p, 3),
      `SALSA FDR` = signif(.data$salsa_fdr, 3),
      `WHICAP beta (per SD)` = round(.data$whicap_beta_std, 4),
      `WHICAP SE` = round(.data$whicap_se_std, 4),
      `WHICAP p` = signif(.data$whicap_p, 3),
      `Pooled beta` = round(.data$beta_pooled, 4),
      `Pooled SE` = round(.data$se_pooled, 4),
      `Pooled p` = signif(.data$p_pooled, 3),
      `Pooled FDR` = signif(.data$fdr_pooled, 3),
      `I2 (%)` = round(.data$I2, 1),
      `Cochran Q p` = signif(.data$p_Q, 3)) |>
    dplyr::arrange(.data$`SALSA exposure`, .data$`Pooled p`)
}

# 6. Tables S14-S18 (outputs of steps 17-20) -----------------------------------

R2_TABLES <- here::here("revision_output", "r2", "tables")

read_pooled <- function(f) {
  suppressMessages(readxl::read_xlsx(f)) |>
    dplyr::select(met, platform, pct_diff, pct_diff_lo, pct_diff_hi,
                  p_pooled, fdr_pooled, dplyr::any_of(c("compound",
                                                        "confidence_level")))
}

shape_fdr <- function(d) {
  d |>
    dplyr::filter(.data$fdr_pooled < 0.05) |>
    dplyr::transmute(
      met,
      annotation     = .data$compound,
      `confidence level` = .data$confidence_level,
      `% difference` = round(.data$pct_diff, 2),
      `95% CI`       = format_ci(.data$pct_diff_lo, .data$pct_diff_hi),
      FDR            = signif(.data$fdr_pooled, 3),
      `k'`           = round(k_prime(rt_of(.data$met), .data$platform), 2),
      platform       = unname(PLATFORM_LABEL[.data$platform])) |>
    dplyr::arrange(.data$platform, .data$FDR)
}

## Table S14: PC1 index rebuilt with the 1998 CALINE4 NOx value (17-nox_1998.R)
build_s14 <- function() {
  r2 <- function(f) read_pooled(file.path(R2_TABLES, f))
  dplyr::bind_rows(
    shape_fdr(r2("mwas_pooled_nox98_annotated.xlsx")) |>
      dplyr::mutate(window = "5-year"),
    shape_fdr(r2("mwas_pooled_w10_nox98_annotated.xlsx")) |>
      dplyr::mutate(window = "10-year"))
}

## Table S15: detection frequency of the FDR < 0.05 features (18-detection.R)
build_s15 <- function() {
  suppressMessages(readxl::read_xlsx(
    file.path(R2_TABLES, "si_detection_fdr_features.xlsx")))
}

## Table S16: features detected in at least 95% of specimens (18-detection.R)
build_s16 <- function() {
  shape_fdr(read_pooled(file.path(R2_TABLES,
                                  "mwas_pooled_detected95_annotated.xlsx")))
}

## Table S17: pooled-QC CVs of the FDR < 0.05 features (19-qc_cv.R)
build_s17 <- function() {
  suppressMessages(readxl::read_xlsx(
    file.path(R2_TABLES, "si_qc_cv_fdr_features.xlsx")))
}

## Table S18: primary model plus season of blood draw (20-season.R)
build_s18 <- function() {
  shape_fdr(read_pooled(file.path(R2_TABLES,
                                  "mwas_pooled_season_annotated.xlsx")))
}

# 7. Workbook writer ---------------------------------------------------------

title_style  <- openxlsx::createStyle(fontName = "Times New Roman",
                                      fontSize = 12, textDecoration = "bold",
                                      wrapText = TRUE, valign = "top")
header_style <- openxlsx::createStyle(fontName = "Times New Roman",
                                      fontSize = 11, textDecoration = "bold",
                                      border = "TopBottom", wrapText = TRUE,
                                      valign = "bottom")
body_style   <- openxlsx::createStyle(fontName = "Times New Roman",
                                      fontSize = 11)
wrap_style   <- openxlsx::createStyle(fontName = "Times New Roman",
                                      fontSize = 11, wrapText = TRUE,
                                      valign = "top")
WRAP_COLS <- c("annotation", "chemical ID", "Pathway", "Characteristic",
               "Matched compound (MFN)", "Compound name")

write_sheet <- function(wb, sheet, title, data) {
  openxlsx::addWorksheet(wb, sheet)
  ncols <- max(1L, ncol(data))
  openxlsx::writeData(wb, sheet, x = title, startRow = 1, startCol = 1)
  if (ncols > 1) openxlsx::mergeCells(wb, sheet, cols = 1:ncols, rows = 1)
  openxlsx::addStyle(wb, sheet, title_style, rows = 1, cols = 1)
  openxlsx::writeData(wb, sheet, x = data, startRow = 2, startCol = 1)
  openxlsx::addStyle(wb, sheet, header_style, rows = 2, cols = 1:ncols,
                     gridExpand = TRUE)
  openxlsx::freezePane(wb, sheet, firstActiveRow = 3, firstActiveCol = 1)

  n <- nrow(data)
  if (n > 0 && n <= STYLE_ROW_LIMIT) {
    rows <- 3:(2 + n)
    openxlsx::addStyle(wb, sheet, body_style, rows = rows, cols = 1:ncols,
                       gridExpand = TRUE)
    wrap_idx <- which(colnames(data) %in% WRAP_COLS)
    if (length(wrap_idx)) {
      openxlsx::addStyle(wb, sheet, wrap_style, rows = rows, cols = wrap_idx,
                         gridExpand = TRUE, stack = TRUE)
    }
  }

  smp <- utils::head(data, 500)
  widths <- vapply(seq_len(ncols), function(ci) {
    cn  <- colnames(data)[ci]
    val <- as.character(smp[[ci]])
    val <- val[!is.na(val)]
    w   <- if (length(val)) max(nchar(val)) else 0L
    if (cn %in% WRAP_COLS) w <- min(w, 30L)
    as.numeric(min(max(nchar(cn), w) + 2, 46))
  }, numeric(1))
  openxlsx::setColWidths(wb, sheet, cols = seq_len(ncols), widths = widths)
  openxlsx::setRowHeights(wb, sheet, rows = 1,
                          heights = max(15, 13 * ceiling(nchar(title) /
                                                           max(1, sum(widths) * 0.9))))
}


# 8. Assemble ----------------------------------------------------------------

MWAS_PLAN <- list(
  list(sheet = "S3", kind = "pca",       covar = "covar"),
  list(sheet = "S4", kind = "pca",       covar = "covar_sen"),
  list(sheet = "S5", kind = "wqs",       covar = "covar"),
  list(sheet = "S6", kind = "wqs",       covar = "covar_sen"),
  list(sheet = "S7", kind = "pollutant", covar = "covar"),
  list(sheet = "S8", kind = "pollutant", covar = "covar_sen"))

KIND_LABEL <- c(pca = "the unsupervised PC1 air toxicant index",
                wqs = "the cross-fitted WQS index",
                pollutant = "each of the eight air toxicants individually")

FILTER_CLAUSE <- "Restricted to features reaching FDR < 0.05."

## PLS was fitted for the composite indices only.
VIP_CLAUSE <- c(pca = "", wqs = "",
                pollutant = paste(" PLS was fitted for the composite indices",
                                  "only, so the VIP column is empty here."))

FULL_RESULTS_NOTE <- paste(
  "Full feature-level results for every exposure, population and averaging",
  "window are in the repository deposit.")

manifest <- list()
wb <- openxlsx::createWorkbook()
record <- function(sheet, title, data) {
  manifest[[sheet]] <<- nrow(data)
  write_sheet(wb, sheet, title, data)
}

message("Table S1, S2 ...")
record("Table S1", paste(
  "Table S1. Comparison of SALSA participants with and without an assayed",
  "plasma specimen. Continuous variables are means; categorical variables",
  "are percentages. Standardized mean differences and p-values compare the",
  "952 included participants with the 837 enrolled participants who",
  "contributed no specimen."), build_s1())

record("Table S2", paste(
  "Table S2. Descriptive statistics for the eight air toxicants across",
  "1,546 specimens, each averaged over the five calendar years preceding",
  "the blood draw. Values are on the native scale of each exposure surface,",
  "before interquartile-range scaling. CALINE4 NOx is available for model",
  "years 1998-2002 and is averaged over the model years inside each window.",
  "The NOx minimum of 0.00 ppb corresponds to the 16 specimens drawn in",
  "1998, whose window (1993-1997) contains no model year and which were",
  "assigned zero; Table S14 repeats the analysis with these specimens",
  "assigned their 1998 value."), build_s2())

purrr::walk(MWAS_PLAN, function(spec) {
  message("Table ", spec$sheet, " / ", spec$sheet, "a (", spec$kind, ", ",
          spec$covar, ") ...")
  long  <- build_mwas_long(spec$kind, spec$covar)
  stats <- shape_stats(long)
  anno  <- shape_annotation(long)

  record(paste0("Table ", spec$sheet), paste0(
    "Table ", spec$sheet, ". Metabolome-wide association results for ",
    KIND_LABEL[[spec$kind]], " under the ", COVAR_LABEL[[spec$covar]],
    ", pooled repeated-measures models over 1,546 specimens from 952",
    " participants. Cognitive strata and the 3-, 5- and 10-year exposure",
    " averaging windows are stacked and identified by their own columns.",
    " The percent difference is per one-SD increase in the index (per",
    " interquartile range for single pollutants), with its 95% confidence",
    " interval. ", FILTER_CLAUSE, " ", FULL_RESULTS_NOTE,
    VIP_CLAUSE[[spec$kind]],
    " Retention factor k' = (tR - t0) / t0 is computed against the",
    " calculated column void midpoint, 16.9 s on C18 and 19.3 s on HILIC;",
    " features with k' < 1 are poorly retained and are not interpreted."),
  stats)

  record(paste0("Table ", spec$sheet, "a"), paste0(
    "Table ", spec$sheet, "a. Annotation evidence for the FDR < 0.05",
    " features in Table ", spec$sheet, " that carry an annotation.",
    " Confidence level 1 denotes a match to an authenticated standard in the",
    " in-house library on both accurate mass and retention time; all other",
    " candidates are Level 3 accurate-mass matches from xMSannotator and are",
    " reported here as candidates only, not as identified metabolites.",
    " Features matching more than one compound list every candidate. No",
    " MS/MS spectra were acquired. Features with retention factor k' < 1 are",
    " poorly retained and are not interpreted."), anno)
})

message("Table S9-S13 ...")
PATHWAY_SHEETS <- list(
  list(sheet = "Table S9",  covar = "covar"),
  list(sheet = "Table S10", covar = "covar_sen"))
MAPPING_SHEETS <- list(
  list(sheet = "Table S11", covar = "covar"),
  list(sheet = "Table S12", covar = "covar_sen"))

purrr::walk(PATHWAY_SHEETS, function(ps) {
  record(ps$sheet, paste0(
    ps$sheet, ". Mummichog pathway enrichment for the PC1 air toxicant",
    " index in the full cohort under the ", COVAR_LABEL[[ps$covar]],
    ", across the 3-, 5- and 10-year exposure averaging windows. Significant",
    " / matched compounds gives the significant hits over the compounds",
    " matched in the pathway, and pathway size is the number of compounds in",
    " the pathway. p is the Fisher exact test p-value and FDR is",
    " Benjamini-Hochberg on the Fisher p-values within each window. The",
    " enrichment factor is the pathway's share of significant matched",
    " compounds divided by that share across all pathways tested in the same",
    " window. Pathways with fewer than three significant hits are not",
    " reported, matching the min_hits = 3 rule of the mummichog call.",
    if (ps$covar == "covar")
      " This is the full table behind Figure 4." else ""),
    build_pathway_enrichment(ps$covar))
})

purrr::walk(MAPPING_SHEETS, function(ms) {
  record(ms$sheet, paste0(
    ms$sheet, ". Feature-to-pathway mapping for the pathways reaching",
    " p < 0.05 in the mummichog analysis under the ",
    COVAR_LABEL[[ms$covar]], ". Each row is one m/z feature matched to one",
    " reference compound in the human MFN network, with the adduct form and",
    " mass difference used to make the match. Compound names are resolved",
    " from the KEGG identifier through KEGGREST; a blank name means KEGG",
    " returns no name for that identifier, not that the match failed.",
    " Because mummichog groups the adducts and isotopes of one molecule",
    " together, a compound may appear under more than one pathway."),
    build_pathway_mapping(ms$covar))
})

record("Table S13", paste(
  "Table S13. Metabolic features reaching pooled FDR < 0.05 in the",
  "cross-cohort fixed-effect meta-analysis of SALSA and WHICAP, across the",
  "3,325 features that could be aligned between the two studies. SALSA",
  "estimates are per SD of the exposure named in the first column; WHICAP",
  "estimates are per SD of PM2.5 throughout. With only two studies,",
  "Cochran's Q has limited power, and low heterogeneity should not be read",
  "as evidence of agreement."), build_s13())

message("Table S14-S18 ...")
record("Table S14", paste(
  "Table S14. Metabolome-wide association results for the PC1 air toxicant",
  "index rebuilt after assigning the 1998 CALINE4 NOx value to the 16",
  "specimens drawn in 1998, whose averaging window contains no CALINE4",
  "model year, under the primary covariates and pooled over the ten",
  "imputations. The 5-year (primary) and 10-year windows are stacked and",
  "identified by the window column. Restricted to features reaching",
  "FDR < 0.05. The percent difference is per one-SD increase in the index,",
  "with its 95% confidence interval. Features with retention factor",
  "k' < 1 are poorly retained and are not interpreted."),
  build_s14())

record("Table S15", paste(
  "Table S15. Detection frequency of the 107 features reaching FDR < 0.05",
  "in the primary analysis. Detection frequency is the percentage of the",
  "1,546 analyzed specimens with a non-zero intensity. The feature filter",
  "retained features detected in more than 25% of all injections (study",
  "specimens, pooled QC and NIST samples), so a feature can be detected in",
  "fewer than 25% of study specimens."), build_s15())

record("Table S16", paste(
  "Table S16. Metabolome-wide association results for the PC1 air toxicant",
  "index restricted to features detected in at least 95% of the 1,546",
  "analyzed specimens (3,645 C18 and 3,622 HILIC features), with the",
  "Benjamini-Hochberg procedure re-applied within that set. Estimates are",
  "those of the primary analysis, pooled over the ten imputations.",
  "Restricted to features reaching FDR < 0.05 within the set. The percent",
  "difference is per one-SD increase in the index, with its 95% confidence",
  "interval. Features with retention factor k' < 1 are poorly retained and",
  "are not interpreted."), build_s16())

record("Table S17", paste(
  "Table S17. Pooled-QC (Q-std) coefficients of variation of the 107",
  "features reaching FDR < 0.05 in the primary analysis. The within-batch",
  "CV is SD/mean x 100% across the detected Q-std injections of each batch,",
  "after median normalization and on back-transformed intensities,",
  "summarized as the median over batches."),
  build_s17())

record("Table S18", paste(
  "Table S18. Metabolome-wide association results for the PC1 air toxicant",
  "index with season of blood draw (December-February, March-May,",
  "June-August, September-November) added to the primary covariates,",
  "pooled over the ten imputations. Restricted to features reaching",
  "FDR < 0.05. The percent difference is per one-SD increase in the index,",
  "with its 95% confidence interval. Features with retention factor",
  "k' < 1 are poorly retained and are not interpreted."), build_s18())

message("Saving ", OUT_XLSX, " ...")
openxlsx::saveWorkbook(wb, OUT_XLSX, overwrite = TRUE)

manifest <- tibble::tibble(sheet = names(manifest),
                           rows  = unlist(manifest, use.names = FALSE))
utils::write.csv(manifest, OUT_MANIFEST, row.names = FALSE)

message("\n=== row counts ===")
print(as.data.frame(manifest))

#--------------------------------End of the code--------------------------------
