## ---------------------------
##
## Script name: sensitivity_functions.R
## Purpose of script: To load the inputs and define the helpers shared by steps
##                    17-20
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
## Notes: Sourced by 17-nox_1998.R, 18-detection.R, 19-qc_cv.R and 20-season.R
##        (Tables S14-S18 and the HRM quality numbers in the Supporting
##        Information). Defines the output folder revision_output/r2/tables/,
##        the primary-model settings (PC1 index, primary covariates, m = 10 mice
##        imputations), and helpers to
##        - load the MWAS analysis frame, the ComBat feature matrices, the
##          specimen-to-injection links and the stored within-participant
##          correlation (combined_data_list_revision.RData,
##          med_*_raw_combat.Rdata, salsa_clean.RData,
##          duplicate_correlation_revision.RData);
##        - read the raw (pre-normalization) feature tables with the > 25%
##          detection filter applied;
##        - refit the Rubin-pooled primary MWAS with a modified exposure or
##          covariate set, using fit_one() and rubin_pool() taken from
##          scripts/stage2_analysis/06-imputation.R so the model code
##          is identical to the primary analysis;
##        - compare a refit with the primary results (FDR < 0.05 counts,
##          coefficient correlation, sign concordance).
##
## ---------------------------

source(here::here("scripts", "stage1_data_preparation", "01-functions.R"))
source(here::here("scripts", "stage2_analysis", "analysis_functions.R"))

OUT_DIR <- here::here("revision_output", "r2", "tables")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

M_IMPUTATIONS <- 10
MAXIT         <- 50
SEED          <- 42
EXPOSURE      <- "comp_pca_all"
COVARS        <- c("age_at_blooddraw", "gender", "edu_year", "mh62",
                   "ruca_metro", "nses", "wave")

## Features are kept if detected (non-zero) in > 25% of all injections
DETECTION_FRACTION <- 0.25
PLATFORM_DIRS      <- c(c18 = "c18neg", hilic = "hilicpos")

# Model code of the primary pooled MWAS, taken from 06-imputation.R ------------

r10_env <- new.env()
r10_exprs <- parse(here::here("scripts", "stage2_analysis", "06-imputation.R"))
purrr::walk(as.list(r10_exprs), function(e) {
  if (is.call(e) && as.character(e[[1]])[1] %in% c("<-", "=") &&
      as.character(e[[2]])[1] %in% c("fit_one", "rubin_pool")) {
    eval(e, envir = r10_env)
  }
})
stopifnot(exists("fit_one", r10_env), exists("rubin_pool", r10_env))

# Inputs -----------------------------------------------------------------------

lc <- function(d) dplyr::rename_all(d, stringr::str_to_lower)
lower_cols <- function(m) { colnames(m) <- tolower(colnames(m)); m }

load_object <- function(path) {
  env <- new.env()
  load(path, envir = env)
  get(ls(env)[1], envir = env)
}

## MWAS input frame (as in 06-imputation.R)
load_analysis <- function() {
  env <- new.env()
  load(rev_here("data", "processed", "combined_data_list_revision.RData"), envir = env)
  env$combined_data_list_revision[["total"]][["all"]][["covar"]] |>
    dplyr::mutate(rand_id = as.character(rand_id))
}

load_sample_link <- function() {
  env <- new.env()
  load(here::here("data", "processed", "salsa_clean.RData"), envir = env)
  list(c18 = env$salsa_blood_date_c18, hilic = env$salsa_blood_date_hilic) |>
    purrr::map(~ .x |>
                 dplyr::transmute(rand_id = as.character(rand_id), blood_date,
                                  file.name_new = tolower(file.name_new)) |>
                 dplyr::distinct())
}

## Everything a pooled MWAS needs besides the exposure (as in 06-imputation.R)
load_mwas_inputs <- function() {
  raw <- lc(haven::read_sas(here::here("data", "salsa", "original_salsa_data",
                                       "salsa_data_04212016.sas7bdat")))
  pa  <- lc(haven::read_sas(here::here("data", "salsa", "original_salsa_data",
                                       "pa_nses_08042023.sas7bdat")))

  raw_covars <- raw |>
    dplyr::transmute(rand_id = as.character(rand_id), blage_raw = blage,
                     edu_year_raw = ses3, mh62_raw = mh62, mh65, mh66, mh67) |>
    dplyr::mutate(alcohol_raw = dplyr::case_when(
      mh65 == 1 | mh66 == 1 | mh67 == 1 ~ 1,
      mh65 == 0 & mh66 == 0 & mh67 == 0 ~ 0,
      TRUE ~ NA_real_)) |>
    dplyr::select(-mh65, -mh66, -mh67) |>
    dplyr::left_join(pa |> dplyr::transmute(rand_id = as.character(rand_id),
                                            pa_raw = pa3_met_if_ca),
                     by = "rand_id")

  metabo <- c(c18 = "med_c18_raw_combat.Rdata", hilic = "med_hil_raw_combat.Rdata") |>
    purrr::map(~ lower_cols(load_object(
      here::here("data", "metabolomics", "processed", .x))))

  env <- new.env()
  load(rev_here("data", "metabolomics", "results",
                "duplicate_correlation_revision.RData"), envir = env)
  consensus <- list(
    c18   = env$dupcor_c18_list[["total"]][["all"]][["covar"]][[1]]$consensus.correlation,
    hilic = env$dupcor_hilic_list[["total"]][["all"]][["covar"]][[1]]$consensus.correlation)

  list(raw_covars = raw_covars, metabo = metabo, consensus = consensus,
       sample_link = load_sample_link())
}

## Stored primary MWAS (06-imputation.R)
load_primary <- function(annotated = FALSE) {
  readxl::read_xlsx(rev_here("tables", "imputation",
                             if (annotated) "mwas_pooled_annotated.xlsx"
                             else "mwas_pooled.xlsx"))
}

## Raw feature table (linear intensities, triplicates median-summarized) after
## the detection filter, with each injection's type (study, qc, nist) and batch
read_raw_features <- function(platform) {
  dir  <- PLATFORM_DIRS[[platform]]
  path <- function(file) here::here("data", "metabolomics", dir, file)

  mapping <- data.table::fread(path(paste0("SALSA_mapping_", dir, ".txt"))) |>
    tibble::as_tibble() |>
    dplyr::transmute(
      sample = tolower(paste0(File.Name, ".mzXML")), batch = Batch,
      type = dplyr::case_when(grepl("^q", Sample.ID, ignore.case = TRUE) ~ "qc",
                              grepl("^nist", Sample.ID, ignore.case = TRUE) ~ "nist",
                              TRUE ~ "study")) |>
    dplyr::distinct(sample, .keep_all = TRUE)

  ## integer64 = "double": one HILIC Q-std column is otherwise read as integer64
  raw <- data.table::fread(
    path("RAW_mzcalibrated_untargeted_mediansummarized_featuretable.txt"),
    integer64 = "double") |>
    as.data.frame()
  sample_cols <- setdiff(names(raw), c("mz", "time"))

  X <- as.matrix(raw[sample_cols])
  na_cells <- is.na(X)
  X[na_cells] <- 0
  rownames(X) <- paste0("mz_rt_", round(raw$mz, 4), "_", round(raw$time, 4))
  colnames(X) <- tolower(sample_cols)

  info <- mapping[match(colnames(X), mapping$sample), ]
  stopifnot(!anyNA(info$type))

  keep <- rowSums(X > 0) > DETECTION_FRACTION * ncol(X)
  stopifnot(!anyDuplicated(rownames(X)[keep]))

  list(X = X[keep, , drop = FALSE], n_delivered = nrow(X),
       n_na_cells = sum(na_cells[keep, ]),
       type = info$type, batch = info$batch)
}

# Pooled MWAS ------------------------------------------------------------------

## SD-scale the exposure and impute the covariates (as in 06-imputation.R)
impute_covariates <- function(analysis, exposure, raw_covars) {
  analysis[[exposure]] <- analysis[[exposure]] /
    stats::sd(analysis[[exposure]], na.rm = TRUE)

  impute_frame <- analysis |>
    dplyr::distinct(rand_id, .keep_all = TRUE) |>
    dplyr::select(rand_id, gender, ruca_metro, nses, wave, demcind,
                  dplyr::all_of(exposure)) |>
    dplyr::left_join(raw_covars, by = "rand_id")

  mids <- impute_frame |>
    dplyr::select(-rand_id) |>
    dplyr::mutate(dplyr::across(dplyr::where(is.character), as.factor)) |>
    mice::mice(m = M_IMPUTATIONS, maxit = MAXIT, method = "pmm", seed = SEED,
               printFlag = FALSE)

  list(analysis = analysis, impute_frame = impute_frame, mids = mids,
       exposure = exposure)
}

## One Rubin-pooled MWAS (as in 06-imputation.R)
fit_pooled <- function(imputed, inputs, covars = COVARS) {
  message("\n=== ", imputed$exposure, ": ", paste(covars, collapse = " + "), " ===")
  run_env <- list2env(list(
    mids = imputed$mids, analysis = imputed$analysis,
    impute_frame = imputed$impute_frame, PRIMARY_EXPOSURE = imputed$exposure,
    metabo = inputs$metabo, consensus = inputs$consensus,
    sample_link = inputs$sample_link,
    COVARS = covars), parent = globalenv())
  fit_one <- r10_env$fit_one
  environment(fit_one) <- run_env

  fit_imputations(fit_one, M_IMPUTATIONS) |>
    r10_env$rubin_pool()
}

## Agreement of a refit with the primary results: FDR < 0.05 counts and
## overlap, correlation of the coefficients and sign changes among the hits
compare_pooled <- function(ref, alt, comparison) {
  ref |>
    dplyr::select(met, platform, qbar_ref = qbar, fdr_ref = fdr_pooled) |>
    dplyr::inner_join(alt |> dplyr::select(met, platform, qbar_alt = qbar,
                                           fdr_alt = fdr_pooled),
                      by = c("met", "platform")) |>
    dplyr::group_by(platform) |>
    dplyr::summarise(
      comparison          = comparison,
      n_features          = dplyr::n(),
      n_fdr05_ref         = sum(fdr_ref < 0.05),
      n_fdr05_alt         = sum(fdr_alt < 0.05),
      n_fdr05_both        = sum(fdr_ref < 0.05 & fdr_alt < 0.05),
      r_estimates         = stats::cor(qbar_ref, qbar_alt),
      n_sign_flip_ref_hits = sum(sign(qbar_alt) != sign(qbar_ref) & fdr_ref < 0.05),
      n_sign_flip_alt_hits = sum(sign(qbar_alt) != sign(qbar_ref) & fdr_alt < 0.05),
      .groups = "drop") |>
    dplyr::relocate(comparison)
}

#--------------------------------End of the code--------------------------------
