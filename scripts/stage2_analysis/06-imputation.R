## ---------------------------
##
## Script name: 06-imputation.R
## Purpose of script: To run the primary MWAS with multiple imputation (Rubin's
##                    rules) and the complete-case analysis
##
## Author: Yufan Gong
##
## Date Created: 
##
## Date Modified: 2026-12-09
##
## Copyright (c) Yufan Gong, 2026
## Email: ivangong@ucla.edu
##
## ---------------------------
##
## Notes: Multiple imputation of the missing covariates at the participant level
##        (mice, predictive mean matching, m = 10, 50 iterations), the PC1-index
##        MWAS refitted in each completed dataset with the within-participant
##        correlation held fixed at the 03-mwas.R consensus value, and Rubin's
##        rules pooling with Barnard-Rubin degrees of freedom (limma total
##        degrees of freedom as the complete-data value) and BH FDR within
##        platform. The primary run (5-year index) also fits the complete-case
##        analysis.
##        Run once per window: IMPUTATION_EXPOSURE unset (comp_pca_all), then
##        IMPUTATION_EXPOSURE=comp_pca_all_w3 and
##        IMPUTATION_EXPOSURE=comp_pca_all_w10.
##        Reads: combined_data_list_revision.RData (02-composites.R),
##        duplicate_correlation_revision.RData (03-mwas.R), the SALSA SAS files
##        and the ComBat-corrected feature tables.
##        Writes (tables/imputation/):
##        - mwas_pooled.xlsx / mwas_pooled_w3.xlsx / mwas_pooled_w10.xlsx and
##          their _annotated versions (Figure 3, Tables S3 and 2, Figure S6);
##        - missingness_summary.xlsx (covariate missingness, Methods);
##        - mwas_completecase.xlsx (Figure S7);
##        - data/processed/imputation_revision.RData (mids, used by
##          07-imputation_covar_sen.R).
##
## ---------------------------

source(here::here("scripts", "stage1_data_preparation", "01-functions.R"))
source(here::here("scripts", "stage2_analysis", "analysis_functions.R"))

rev_announce("06-imputation.R")

M_IMPUTATIONS <- 10
MAXIT         <- 50
SEED          <- 42
PRIMARY_EXPOSURE <- Sys.getenv("IMPUTATION_EXPOSURE", "comp_pca_all")
IS_PRIMARY       <- PRIMARY_EXPOSURE == "comp_pca_all"
OUT_SUFFIX       <- if (IS_PRIMARY) "" else
  paste0("_", sub("^comp_pca_all_", "", PRIMARY_EXPOSURE))
message("Exposure: ", PRIMARY_EXPOSURE,
        if (IS_PRIMARY) " (primary)" else " (window sensitivity)")

lc <- function(d) dplyr::rename_all(d, stringr::str_to_lower)

# 1. Frames -------------------------------------------------------------------

load(rev_here("data", "processed", "combined_data_list_revision.RData"))
analysis <- combined_data_list_revision[["total"]][["all"]][["covar"]] |>
  dplyr::mutate(rand_id = as.character(rand_id))

message("Analysis frame: ", nrow(analysis), " specimens from ",
        dplyr::n_distinct(analysis$rand_id), " participants")

composite_sd <- stats::sd(analysis[[PRIMARY_EXPOSURE]], na.rm = TRUE)
analysis[[PRIMARY_EXPOSURE]] <- analysis[[PRIMARY_EXPOSURE]] / composite_sd
message("  ", PRIMARY_EXPOSURE, " standardized by SD = ",
        round(composite_sd, 4))

raw <- lc(haven::read_sas(
  here::here("data", "salsa", "original_salsa_data",
             "salsa_data_04212016.sas7bdat")))
pa <- lc(haven::read_sas(
  here::here("data", "salsa", "original_salsa_data",
             "pa_nses_08042023.sas7bdat")))

raw_covars <- raw |>
  dplyr::transmute(
    rand_id  = as.character(rand_id),
    blage_raw = blage,
    edu_year_raw = ses3,
    mh62_raw = mh62,
    mh65, mh66, mh67
  ) |>
  dplyr::mutate(alcohol_raw = dplyr::case_when(
    mh65 == 1 | mh66 == 1 | mh67 == 1 ~ 1,
    mh65 == 0 & mh66 == 0 & mh67 == 0 ~ 0,
    TRUE ~ NA_real_)) |>
  dplyr::select(-mh65, -mh66, -mh67) |>
  dplyr::left_join(
    pa |> dplyr::transmute(rand_id = as.character(rand_id),
                           pa_raw = pa3_met_if_ca),
    by = "rand_id")

## One row per participant, for the imputation model. Only edu_year and mh62
## (and, in 07-imputation_covar_sen.R, alcohol and physical activity) are
## replaced by their imputed
## values in the outcome models.
impute_frame <- analysis |>
  dplyr::distinct(rand_id, .keep_all = TRUE) |>
  dplyr::select(rand_id, gender, ruca_metro, nses, wave, demcind,
                dplyr::all_of(PRIMARY_EXPOSURE)) |>
  dplyr::left_join(raw_covars, by = "rand_id")

missingness <- impute_frame |>
  dplyr::summarise(dplyr::across(dplyr::everything(),
                                 ~ sum(is.na(.x)))) |>
  tidyr::pivot_longer(dplyr::everything(), names_to = "variable",
                      values_to = "n_missing") |>
  dplyr::mutate(n_total = nrow(impute_frame),
                pct_missing = round(100 * n_missing / n_total, 2)) |>
  dplyr::arrange(dplyr::desc(n_missing))

message("\nPre-imputation missingness among the ", nrow(impute_frame),
        " participants:")
print(missingness |> dplyr::filter(n_missing > 0))
if (IS_PRIMARY) rev_save_table(missingness, "missingness_summary", "imputation")

# 2. Multiple imputation ------------------------------------------------------

message("\nRunning mice: m = ", M_IMPUTATIONS, ", maxit = ", MAXIT,
        ", method = pmm")

mice_input <- impute_frame |>
  dplyr::select(-rand_id) |>
  dplyr::mutate(dplyr::across(dplyr::where(is.character), as.factor))

mids <- mice::mice(mice_input, m = M_IMPUTATIONS, maxit = MAXIT,
                   method = "pmm", seed = SEED, printFlag = FALSE)

# 3. Metabolite matrices and the stored consensus correlation -----------------

load(here::here("data", "metabolomics", "processed", "med_c18_raw_combat.Rdata"))
load(here::here("data", "metabolomics", "processed", "med_hil_raw_combat.Rdata"))
metabo <- list(c18 = med_c18_raw_combat, hilic = med_hil_raw_combat) |>
  purrr::map(function(m) { colnames(m) <- tolower(colnames(m)); m })

## Within-participant correlation estimated once by duplicateCorrelation in
## 03-mwas.R (full cohort, primary covariates, PC1 design) and held fixed across
## the
## imputations and windows
load(rev_here("data", "metabolomics", "results",
              "duplicate_correlation_revision.RData"))
consensus <- list(
  c18   = dupcor_c18_list[["total"]][["all"]][["covar"]][[1]]$consensus.correlation,
  hilic = dupcor_hilic_list[["total"]][["all"]][["covar"]][[1]]$consensus.correlation
)
message("\nConsensus within-participant correlation reused from 03-mwas.R: C18 = ",
        round(consensus$c18, 5), ", HILIC = ", round(consensus$hilic, 5))

load(here::here("data", "processed", "salsa_clean.RData"))
sample_link <- list(c18 = salsa_blood_date_c18, hilic = salsa_blood_date_hilic) |>
  purrr::map(~ .x |>
               dplyr::transmute(rand_id = as.character(rand_id), blood_date,
                                file.name_new = tolower(file.name_new)) |>
               dplyr::distinct())

COVARS <- c("age_at_blooddraw", "gender", "edu_year", "mh62",
            "ruca_metro", "nses", "wave")

# 4. Fit the primary MWAS in one completed dataset ----------------------------

fit_one <- function(imp_index, platform) {
  completed <- mice::complete(mids, imp_index) |>
    dplyr::mutate(rand_id = impute_frame$rand_id) |>
    dplyr::select(rand_id, edu_year_imp = edu_year_raw, mh62_imp = mh62_raw)

  df <- analysis |>
    dplyr::left_join(completed, by = "rand_id") |>
    ## the imputed values replace the single-imputation ones
    ## smoking enters as never / former / current, as in the analysis frames
    dplyr::mutate(edu_year = edu_year_imp,
                  mh62 = factor(mh62_imp, levels = 1:3,
                                labels = c("Never smoker", "Former smoker",
                                           "Current smoker"))) |>
    dplyr::left_join(sample_link[[platform]], by = c("rand_id", "blood_date"))

  mat <- metabo[[platform]]
  df <- df |> dplyr::filter(file.name_new %in% colnames(mat))
  mat <- mat[, df$file.name_new, drop = FALSE]

  design <- stats::model.matrix(
    stats::as.formula(paste("~", PRIMARY_EXPOSURE, "+",
                            paste(COVARS, collapse = " + "))),
    data = df)
  keep <- rownames(design)
  mat <- mat[, as.integer(keep), drop = FALSE]

  fit <- limma::lmFit(mat, design, block = df$rand_id[as.integer(keep)],
                      correlation = consensus[[platform]]) |>
    limma::eBayes()

  tibble::tibble(
    met      = rownames(fit$coefficients),
    estimate = fit$coefficients[, 2],
    se       = fit$stdev.unscaled[, 2] * sqrt(fit$s2.post),
    df       = fit$df.total,
    imp      = imp_index,
    platform = platform
  )
}

# 5. Run every imputation and pool with Rubin's rules -------------------------

rubin_pool <- function(d) {
  d |>
    dplyr::group_by(met, platform) |>
    dplyr::summarise(
      m          = dplyr::n(),
      qbar       = mean(estimate),                       # pooled estimate
      ubar       = mean(se^2),                           # within-imputation var
      b          = stats::var(estimate),                 # between-imputation var
      total_var  = ubar + (1 + 1 / m) * b,
      se_pooled  = sqrt(total_var),
      lambda     = ((1 + 1 / m) * b) / total_var,
      nu_com    = mean(df),
      nu_obs    = ((nu_com + 1) / (nu_com + 3)) * nu_com * (1 - lambda),
      nu_old    = ifelse(lambda > 0, (m - 1) / lambda^2, Inf),
      df_br     = ifelse(lambda > 0,
                         (nu_old * nu_obs) / (nu_old + nu_obs), nu_com),
      .groups = "drop"
    ) |>
    dplyr::mutate(
      r_increase = ((1 + 1 / m) * b) / ubar,
      fmi        = (r_increase + 2 / (df_br + 3)) / (r_increase + 1),
      t_pooled = qbar / se_pooled,
      p_pooled = 2 * stats::pt(-abs(t_pooled), df = df_br)
    ) |>
    dplyr::group_by(platform) |>
    dplyr::mutate(fdr_pooled = stats::p.adjust(p_pooled, method = "BH")) |>
    dplyr::ungroup()
}

message("\nFitting the primary MWAS in each of ", M_IMPUTATIONS,
        " completed datasets, per platform ...")
system.time({
  per_imp <- fit_imputations(fit_one, M_IMPUTATIONS)
})

mwas_pooled <- rubin_pool(per_imp)
rev_save_table(mwas_pooled, paste0("mwas_pooled", OUT_SUFFIX), "imputation")
save_pooled_annotated(mwas_pooled, paste0("mwas_pooled", OUT_SUFFIX))

message("\nRubin-pooled MWAS (", PRIMARY_EXPOSURE, "), FDR < 0.05 by platform:")
print(mwas_pooled |> dplyr::group_by(platform) |>
        dplyr::summarise(n_features = dplyr::n(),
                         n_fdr05 = sum(fdr_pooled < 0.05),
                         n_fdr10 = sum(fdr_pooled < 0.10),
                         .groups = "drop"))

if (!IS_PRIMARY) {
  message("\nWindow run complete; the complete-case analysis and the ",
          ".RData are produced by the primary run only.")
  quit(save = "no", status = 0)
}

# 6. Complete-case sensitivity analysis ---------------------------------------

incomplete_ids <- impute_frame |>
  dplyr::filter(is.na(edu_year_raw) | is.na(mh62_raw)) |>
  dplyr::pull(rand_id)

message("\nComplete-case: dropping ", length(incomplete_ids),
        " participants with a missing primary covariate")

fit_complete_case <- function(platform) {
  df <- analysis |>
    dplyr::filter(!rand_id %in% incomplete_ids) |>
    dplyr::left_join(sample_link[[platform]], by = c("rand_id", "blood_date"))
  mat <- metabo[[platform]]
  df <- df |> dplyr::filter(file.name_new %in% colnames(mat))
  mat <- mat[, df$file.name_new, drop = FALSE]

  design <- stats::model.matrix(
    stats::as.formula(paste("~", PRIMARY_EXPOSURE, "+",
                            paste(COVARS, collapse = " + "))), data = df)
  keep <- as.integer(rownames(design))
  fit <- limma::lmFit(mat[, keep, drop = FALSE], design,
                      block = df$rand_id[keep],
                      correlation = consensus[[platform]]) |>
    limma::eBayes()
  limma::topTable(fit, coef = 2, number = Inf, sort.by = "none",
                  adjust.method = "BH") |>
    tibble::rownames_to_column("met") |>
    dplyr::mutate(platform = platform,
                  n_specimens = length(keep),
                  n_participants = dplyr::n_distinct(df$rand_id[keep]))
}

mwas_cc <- c("c18", "hilic") |> purrr::map(fit_complete_case) |>
  purrr::list_rbind()
rev_save_table(mwas_cc, "mwas_completecase", "imputation")

message("\nComplete-case primary MWAS:")
print(mwas_cc |> dplyr::group_by(platform) |>
        dplyr::summarise(n_specimens = dplyr::first(n_specimens),
                         n_participants = dplyr::first(n_participants),
                         n_fdr05 = sum(adj.P.Val < 0.05), .groups = "drop"))

rev_dir("data", "processed")
save(mids, mwas_pooled, mwas_cc, missingness,
     file = rev_here("data", "processed", "imputation_revision.RData"))

message("\nMultiple imputation completed.")
message("  tables -> ", rev_here("tables", "imputation"))

#--------------------------------End of the code--------------------------------
