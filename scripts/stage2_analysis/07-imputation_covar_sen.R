## ---------------------------
##
## Script name: 07-imputation_covar_sen.R
## Purpose of script: To run the Rubin-pooled MWAS for the sensitivity covariate
##                    set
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
## Notes: Rubin-pooled PC1-index MWAS (5-year window) under the sensitivity
##        covariate set, using the m = 10 imputations from 06-imputation.R and
##        the 03-mwas.R consensus within-participant correlation for this
##        covariate set, plus the complete-case analysis for this covariate set
##        (910 participants, Methods).
##        Reads: combined_data_list_revision.RData (02-composites.R),
##        imputation_revision.RData (06-imputation.R),
##        duplicate_correlation_revision.RData (03-mwas.R), salsa_clean.RData
##        and the ComBat-corrected feature tables.
##        Writes (tables/imputation/): mwas_pooled_covar_sen.xlsx and
##        mwas_pooled_covar_sen_annotated.xlsx (Table S4),
##        mwas_completecase_covar_sen.xlsx, and
##        data/processed/imputation_covar_sen_revision.RData.
##
## ---------------------------

source(here::here("scripts", "stage1_data_preparation", "01-functions.R"))
source(here::here("scripts", "stage2_analysis", "analysis_functions.R"))

rev_announce("07-imputation_covar_sen.R")

PRIMARY_EXPOSURE <- "comp_pca_all"
COVAR_SET        <- "covar_sen"
COVARS_SEN       <- covars_list_new[[COVAR_SET]]

message("Sensitivity covariate set: ", paste(COVARS_SEN, collapse = ", "))

# Inputs ----------------------------------------------------------------------

load(rev_here("data", "processed", "combined_data_list_revision.RData"))
load(rev_here("data", "processed", "imputation_revision.RData"))   # mids
load(rev_here("data", "metabolomics", "results",
              "duplicate_correlation_revision.RData"))
load(here::here("data", "processed", "salsa_clean.RData"))
load(here::here("data", "metabolomics", "processed", "med_c18_raw_combat.Rdata"))
load(here::here("data", "metabolomics", "processed", "med_hil_raw_combat.Rdata"))

metabo <- list(c18 = med_c18_raw_combat, hilic = med_hil_raw_combat) |>
  purrr::map(function(m) { colnames(m) <- tolower(colnames(m)); m })

sample_link <- list(c18 = salsa_blood_date_c18, hilic = salsa_blood_date_hilic) |>
  purrr::map(~ .x |>
               dplyr::transmute(rand_id = as.character(.data$rand_id),
                                blood_date,
                                file.name_new = tolower(.data$file.name_new)) |>
               dplyr::distinct())

consensus <- list(
  c18   = dupcor_c18_list[["total"]][["all"]][[COVAR_SET]][[
    PRIMARY_EXPOSURE]]$consensus.correlation,
  hilic = dupcor_hilic_list[["total"]][["all"]][[COVAR_SET]][[
    PRIMARY_EXPOSURE]]$consensus.correlation)

message("Consensus within-participant correlation reused from 03-mwas.R: C18 = ",
        round(consensus$c18, 5), ", HILIC = ", round(consensus$hilic, 5))

composite_sd <- stats::sd(
  combined_data_list_revision[["total"]][["all"]][["covar"]][[
    PRIMARY_EXPOSURE]], na.rm = TRUE)

analysis <- combined_data_list_revision[["total"]][["all"]][[COVAR_SET]] |>
  dplyr::mutate(rand_id = as.character(.data$rand_id))
analysis[[PRIMARY_EXPOSURE]] <- analysis[[PRIMARY_EXPOSURE]] / composite_sd

message("Analysis frame: ", nrow(analysis), " specimens from ",
        dplyr::n_distinct(analysis$rand_id), " participants; ",
        PRIMARY_EXPOSURE, " standardized by SD = ", round(composite_sd, 4))

# Participant ordering of the mids rows ----------------------------------------

impute_ids <- combined_data_list_revision[["total"]][["all"]][["covar"]] |>
  dplyr::mutate(rand_id = as.character(.data$rand_id)) |>
  dplyr::distinct(.data$rand_id, .keep_all = TRUE) |>
  dplyr::pull(.data$rand_id)

stopifnot(length(impute_ids) == nrow(mids$data))
stopifnot(setequal(impute_ids, unique(analysis$rand_id)))
message("mids rows mapped to ", length(impute_ids), " participants")

# Fit one completed dataset ----------------------------------------------------

fit_one <- function(imp_index, platform) {
  completed <- mice::complete(mids, imp_index) |>
    dplyr::mutate(rand_id = impute_ids) |>
    dplyr::select(rand_id,
                  edu_year_imp = .data$edu_year_raw,
                  mh62_imp     = .data$mh62_raw,
                  alcohol_imp  = .data$alcohol_raw,
                  pa_imp       = .data$pa_raw)

  df <- analysis |>
    dplyr::left_join(completed, by = "rand_id") |>
    dplyr::mutate(edu_year         = .data$edu_year_imp,
                  mh62             = factor(.data$mh62_imp, levels = 1:3,
                                            labels = c("Never smoker",
                                                       "Former smoker",
                                                       "Current smoker")),
                  alcohol_drinking = .data$alcohol_imp,
                  pa3_met_if_ca    = .data$pa_imp) |>
    dplyr::left_join(sample_link[[platform]], by = c("rand_id", "blood_date"))

  mat <- metabo[[platform]]
  df  <- df |> dplyr::filter(.data$file.name_new %in% colnames(mat))
  mat <- mat[, df$file.name_new, drop = FALSE]

  design <- stats::model.matrix(
    stats::as.formula(paste("~", PRIMARY_EXPOSURE, "+",
                            paste(COVARS_SEN, collapse = " + "))),
    data = df)
  keep <- as.integer(rownames(design))

  fit <- limma::lmFit(mat[, keep, drop = FALSE], design,
                      block = df$rand_id[keep],
                      correlation = consensus[[platform]]) |>
    limma::eBayes()

  tibble::tibble(
    met      = rownames(fit$coefficients),
    estimate = fit$coefficients[, 2],
    se       = fit$stdev.unscaled[, 2] * sqrt(fit$s2.post),
    df       = fit$df.total,
    imp      = imp_index,
    platform = platform)
}

# Pool -------------------------------------------------------------------------

rubin_pool <- function(d) {
  d |>
    dplyr::group_by(.data$met, .data$platform) |>
    dplyr::summarise(
      m         = dplyr::n(),
      qbar      = mean(.data$estimate),
      ubar      = mean(.data$se^2),
      b         = stats::var(.data$estimate),
      total_var = .data$ubar + (1 + 1 / .data$m) * .data$b,
      se_pooled = sqrt(.data$total_var),
      lambda    = ((1 + 1 / .data$m) * .data$b) / .data$total_var,
      nu_com    = mean(.data$df),
      nu_obs    = ((.data$nu_com + 1) / (.data$nu_com + 3)) *
                    .data$nu_com * (1 - .data$lambda),
      nu_old    = ifelse(.data$lambda > 0,
                         (.data$m - 1) / .data$lambda^2, Inf),
      df_br     = ifelse(.data$lambda > 0,
                         (.data$nu_old * .data$nu_obs) /
                           (.data$nu_old + .data$nu_obs), .data$nu_com),
      .groups = "drop") |>
    dplyr::mutate(
      r_increase = ((1 + 1 / .data$m) * .data$b) / .data$ubar,
      fmi        = (.data$r_increase + 2 / (.data$df_br + 3)) /
                     (.data$r_increase + 1),
      t_pooled = .data$qbar / .data$se_pooled,
      p_pooled = 2 * stats::pt(-abs(.data$t_pooled), df = .data$df_br)) |>
    dplyr::group_by(.data$platform) |>
    dplyr::mutate(fdr_pooled = stats::p.adjust(.data$p_pooled, method = "BH")) |>
    dplyr::ungroup()
}

message("\nFitting the sensitivity MWAS in each of ", mids$m,
        " completed datasets, per platform ...")
system.time({
  per_imp <- fit_imputations(fit_one, mids$m)
})

mwas_pooled_sen <- rubin_pool(per_imp)
rev_save_table(mwas_pooled_sen, "mwas_pooled_covar_sen", "imputation")
save_pooled_annotated(mwas_pooled_sen, "mwas_pooled_covar_sen")

message("\nRubin-pooled sensitivity MWAS, by platform:")
print(mwas_pooled_sen |> dplyr::group_by(.data$platform) |>
        dplyr::summarise(n_features = dplyr::n(),
                         n_fdr05 = sum(.data$fdr_pooled < 0.05),
                         median_lambda = signif(stats::median(.data$lambda), 3),
                         max_lambda = signif(max(.data$lambda), 3),
                         .groups = "drop"))

# Complete-case sensitivity analysis, sensitivity covariate set ----------------

incomplete_ids <- impute_ids[
  !stats::complete.cases(mids$data[, c("edu_year_raw", "mh62_raw",
                                       "alcohol_raw", "pa_raw")])]

message("\nComplete-case: dropping ", length(incomplete_ids),
        " participants with any missing sensitivity covariate")

fit_complete_case <- function(platform) {
  df <- analysis |>
    dplyr::filter(!.data$rand_id %in% incomplete_ids) |>
    dplyr::left_join(sample_link[[platform]], by = c("rand_id", "blood_date"))
  mat <- metabo[[platform]]
  df  <- df |> dplyr::filter(.data$file.name_new %in% colnames(mat))
  mat <- mat[, df$file.name_new, drop = FALSE]

  design <- stats::model.matrix(
    stats::as.formula(paste("~", PRIMARY_EXPOSURE, "+",
                            paste(COVARS_SEN, collapse = " + "))), data = df)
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

mwas_cc_sen <- c("c18", "hilic") |> purrr::map(fit_complete_case) |>
  purrr::list_rbind()
rev_save_table(mwas_cc_sen, "mwas_completecase_covar_sen", "imputation")

message("\nComplete-case sensitivity MWAS:")
print(mwas_cc_sen |> dplyr::group_by(.data$platform) |>
        dplyr::summarise(n_specimens = dplyr::first(.data$n_specimens),
                         n_participants = dplyr::first(.data$n_participants),
                         n_fdr05 = sum(.data$adj.P.Val < 0.05),
                         .groups = "drop"))

save(mwas_pooled_sen, mwas_cc_sen,
     file = rev_here("data", "processed", "imputation_covar_sen_revision.RData"))

message("\nSensitivity-set pooling complete.")

#--------------------------------End of the code--------------------------------
