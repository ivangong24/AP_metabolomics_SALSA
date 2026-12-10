## ---------------------------
##
## Script name: 03-mwas.R
## Purpose of script: To perform the pooled repeated-measures MWAS (limma with
##                    duplicateCorrelation, PLS-VIP)
##
## Author: Yufan Gong
##
## Date Created: 2026-08-27
##
## Date Modified: 2026-12-09
##
## Copyright (c) Yufan Gong, 2026
## Email: ivangong@ucla.edu
##
## ---------------------------
##
## Notes: For every exposure x population x covariate set x platform: limma
##        lmFit + eBayes with the within-participant correlation from
##        duplicateCorrelation (blocking on participant), Benjamini-Hochberg FDR
##        within platform, and PLS-VIP on covariate-residualized data (VIP is
##        reported as a column only and selects nothing). Exposures: PC1 index
##        (5-, 3-, 10-year), cross-fitted WQS index (5-, 3-, 10-year), eight
##        single pollutants per IQR (5-, 3-, 10-year); composites are divided by
##        their SD. Populations: all, all predx (specimens drawn before a
##        dementia/CIND diagnosis), no demcind, demcind. Covariate sets: covar,
##        covar_sen. These are the single-imputation fits; 06-imputation.R and
##        07-imputation_covar_sen.R Rubin-pool the PC1 index over m = 10
##        imputations.
##        Reads: combined_data_list_revision.RData (02-composites.R),
##        salsa_clean.RData, the processed feature tables and in-house
##        annotation.
##        Writes:
##        - tables/mwas_results/total/<population>/<covar>/
##          mwas_<platform>_<exposure>_total_<population>_<covar>.xlsx (full
##          results; Tables S3-S8 via 21-supplement_tables.R);
##        - data/metabolomics/results/mwas_results_all_revision.RData
##          (used by 04-mwas_annotation.R, 05-pathway.R, 09-figures.R,
##          13-mwas_panel.R);
##        - data/metabolomics/results/duplicate_correlation_revision.RData
##          (consensus correlations reused by 11-whicap_meta.R, 06-imputation.R,
##          07-imputation_covar_sen.R and steps 17-20);
##        - data/processed/exposure_response_extract_revision.RData
##          (in-house-library features for the partial-residual panels,
##          Figure 3D);
##        - tables/composites/composite_standardization_sd.xlsx and
##          pollutant_standardization_iqr.xlsx (scaling constants).
##
## ---------------------------

source(here::here("scripts", "stage1_data_preparation", "01-functions.R"))

# Load exposure and metabolomics data ----------------------------------------

source(here::here("scripts", "stage1_data_preparation", "02-load_data.R"))
source(here::here("scripts", "stage2_analysis", "analysis_functions.R"))

rev_announce("03-mwas.R")

load(here::here("data", "processed", "salsa_clean.RData"))
load(here::here("data", "processed", "air_toxicants_exposure.RData"))
load(rev_here("data", "processed", "combined_data_list_revision.RData"))

DUPCOR_WORKERS      <- 16

PLS_NCOMP           <- 3
FDR_THRESHOLD       <- 0.05

## PLS is fitted for the composite indices only
pls_eligible <- function(exposures) {
  exposures |>
    purrr::discard(is_single_pollutant)
}

# Prepare exposure data for MWAS ---------------------------------------------

combined_data_list_new <- combined_data_list_revision

## Pre-diagnosis population ("all predx") -------------------------------------
## Drops every specimen of a prevalent case and every specimen an incident
## case gave after diagnosis (baseline date + time to dementia/CIND, from the
## follow-up frame salsa_clean_cox, which excludes prevalent cases).
PREDX_STUDIES <- "total"

dx_dates <- salsa_clean_cox |>
  dplyr::select(rand_id, bl_date, dcst, demcind_incident = demcind) |>
  dplyr::mutate(dx_date = dplyr::if_else(
    demcind_incident == "Dementia/CIND",
    as.Date(bl_date) + dcst * 365.25, as.Date(NA)))

drop_post_diagnosis <- function(data) {
  data |>
    dplyr::left_join(dplyr::select(dx_dates, rand_id, dx_date,
                                   demcind_incident),
                     by = "rand_id") |>
    dplyr::filter(!(
      (is.na(demcind_incident) & demcind == "Dementia/CIND") |
      (!is.na(dx_date) & as.Date(blood_date) > dx_date)
    )) |>
    dplyr::select(-dx_date, -demcind_incident)
}

combined_data_list_new[PREDX_STUDIES] <-
  combined_data_list_new[PREDX_STUDIES] |>
  purrr::map(function(datalist){
    predx <- datalist[["all"]] |> purrr::map(drop_post_diagnosis)
    message("  post-diagnosis exclusion: ", nrow(datalist[["all"]][["covar"]]),
            " -> ", nrow(predx[["covar"]]), " specimens (",
            dplyr::n_distinct(predx[["covar"]]$rand_id), " participants)")
    c(datalist, list(`all predx` = predx))
  })

## Standardize the scored composites to SD = 1 -------------------------------
composite_sds <- combined_data_list_new |>
  purrr::map(function(datalist){
    ref <- datalist[["all"]][["covar"]]
    ref |>
      dplyr::select(dplyr::starts_with("comp_")) |>
      purrr::map_dbl(~ stats::sd(.x, na.rm = TRUE))
  })

combined_data_list_new <- list(combined_data_list_new, composite_sds) |>
  purrr::pmap(function(datalist, sds){
    datalist |>
      purrr::map(function(data_list){
        data_list |>
          purrr::map(function(d){
            for (nm in names(sds)) {
              if (nm %in% names(d) && is.finite(sds[[nm]]) && sds[[nm]] > 0) {
                d[[nm]] <- d[[nm]] / sds[[nm]]
              }
            }
            d
          })
      })
  })

purrr::iwalk(composite_sds, function(sds, study){
  message("  ", study, " composite SDs used for standardization: ",
          paste(names(sds), round(sds, 4), sep = " = ", collapse = ", "))
})

rev_dir("tables", "composites")
writexl::write_xlsx(
  composite_sds |>
    purrr::imap(function(sds, study){
      tibble::tibble(study = study, composite = names(sds),
                     sd_used = unname(sds))
    }) |>
    purrr::list_rbind(),
  rev_here("tables", "composites", "composite_standardization_sd.xlsx"))

## Re-derive the single-pollutant IQR scaling, once per study ------------------
pollutant_iqrs <- combined_data_list_new |>
  purrr::map(function(datalist){
    ref <- datalist[["all"]][["covar"]]
    intersect(all_raw_pollutants, names(ref)) |>
      purrr::set_names() |>
      purrr::map_dbl(~ stats::IQR(ref[[.x]], na.rm = TRUE))
  })

combined_data_list_new <- list(combined_data_list_new, pollutant_iqrs) |>
  purrr::pmap(function(datalist, iqrs){
    datalist |>
      purrr::map(function(data_list){
        data_list |>
          purrr::map(function(d){
            for (nm in names(iqrs)) {
              col <- paste0(nm, "_iqr")
              if (nm %in% names(d) && is.finite(iqrs[[nm]]) && iqrs[[nm]] > 0) {
                d[[col]] <- d[[nm]] / iqrs[[nm]]
              }
            }
            d
          })
      })
  })

purrr::iwalk(pollutant_iqrs, function(iqrs, study){
  message("  ", study, " pollutant IQRs used for scaling (from the `all` ",
          "frame): ", paste(names(iqrs), signif(iqrs, 4), sep = " = ",
                            collapse = ", "))
})

writexl::write_xlsx(
  pollutant_iqrs |>
    purrr::imap(function(iqrs, study){
      tibble::tibble(study = study, pollutant = names(iqrs),
                     iqr_used = unname(iqrs))
    }) |>
    purrr::list_rbind(),
  rev_here("tables", "composites", "pollutant_standardization_iqr.xlsx"))

exposure_vars_list <- combined_data_list_new |>
  purrr::imap(function(datalist, study){
    frame   <- datalist[["all"]][["covar"]]
    present <- frame |> dplyr::select(starts_with("comp_")) |> colnames()
    present <- c(present,
                 intersect(all_single_pollutant_exposures, colnames(frame)))
    intersect(rev_exposure_vars_list[[study]], present)
  })

## finalize the metabolite matrix

list(
  list(salsa_blood_date_c18, salsa_blood_date_hilic),
  list(med_c18_raw_combat_processed, med_hil_raw_combat_processed)
) |>
  purrr::pmap(function(data1, data2){
    data1 |>
      select(rand_id, blood_date, wave, batch, file.name_new) |>
      filter(file.name_new %in% colnames(data2)) |>
      filter(!is.na(rand_id)) |>
      distinct()
  }) |>
  set_names("sample_link_c18", "sample_link_hilic") |>
  list2env(envir = .GlobalEnv)

list(
  list(sample_link_c18, sample_link_hilic),
  list(med_c18_raw_combat_processed, med_hil_raw_combat_processed)
) |>
  purrr::pmap(function(sample_link, metabo){
    combined_data_list_new |>
      purrr::map(function(datalist){
        datalist |>
          purrr::map(function(data_list){
            link <- data_list[["covar"]] |>
              dplyr::select(rand_id, blood_date) |>
              dplyr::inner_join(sample_link, by = c("rand_id", "blood_date")) |>
              dplyr::arrange(match(file.name_new, colnames(metabo)))

            metabo |>
              dplyr::select(all_of(link$file.name_new))
          })
      })
  }) |>
  purrr::set_names("metabo_list_c18_final", "metabo_list_hilic_final") |>
  list2env(.GlobalEnv)

## Merge air toxicants exposure with sample link files

list(
  list(sample_link_c18, sample_link_hilic),
  list(metabo_list_c18_final, metabo_list_hilic_final)
) |>
  purrr::pmap(function(sample_link, metabo_list){
    list(combined_data_list_new,
         metabo_list) |>
      purrr::pmap(function(datalist, metabolist){
        list(datalist, metabolist) |>
          purrr::pmap(function(data_list, metabo){
            data_list |>
              purrr::map(function(data){
                data |>
                  dplyr::inner_join(sample_link, by = c("rand_id", "blood_date",
                                                        "wave", "batch")) |>
                  dplyr::arrange(match(file.name_new, colnames(metabo)))
              })
          })
      })
  }) |>
  purrr::set_names("combined_data_list_c18", "combined_data_list_hilic") |>
  list2env(.GlobalEnv)

# Verify sample ordering -----------------------------------------------------

list(
  list("C18", "HILIC"),
  list(combined_data_list_c18, combined_data_list_hilic),
  list(metabo_list_c18_final, metabo_list_hilic_final)
) |>
  purrr::pmap(function(mode, combined_data_list, metabo_list) {
    message(paste0(mode, " sample ordering check:"))
    list(combined_data_list, metabo_list) |>
      purrr::pmap(function(datalist, metabolist){
        list(datalist, metabolist) |>
          purrr::pmap(function(combined_dflist, metabo) {
            combined_dflist |>
              purrr::map(function(combined_data){
                print(table(combined_data$file.name_new == colnames(metabo)))
              })
          })
      })
  }) |>
  invisible()

# Exposure-response extract for the identified metabolites ---------------------

message("\n=== Exposure-response extract for the annotated features ===")

load(here::here("data", "metabolomics", "annotation",
                "annotation_cleaned_wide.RData"))

inhouse_feature_ids <- list(annotation_c18_wide, annotation_hilic_wide) |>
  purrr::map(function(annot){
    annot |>
      dplyr::filter(reference == "In House Library") |>
      dplyr::pull(id) |>
      unique()
  }) |>
  purrr::set_names("c18", "hilic")

purrr::iwalk(inhouse_feature_ids, function(ids, platform){
  message("  ", platform, ": ", length(ids),
          " in-house-library features requested for the extract")
})

build_er_abundance <- function(metabo, sample_link, feature_ids) {
  keep <- intersect(feature_ids, rownames(metabo))
  cols <- intersect(sample_link$file.name_new, colnames(metabo))
  if (length(keep) == 0 || length(cols) == 0) return(NULL)

  metabo[keep, cols, drop = FALSE] |>
    as.matrix() |>
    t() |>
    as.data.frame() |>
    tibble::rownames_to_column("file.name_new") |>
    dplyr::inner_join(
      sample_link |> dplyr::select(rand_id, blood_date, file.name_new),
      by = "file.name_new") |>
    dplyr::relocate(rand_id, blood_date, file.name_new)
}

list(
  list(med_c18_raw_combat_processed, med_hil_raw_combat_processed),
  list(sample_link_c18, sample_link_hilic),
  inhouse_feature_ids
) |>
  purrr::pmap(build_er_abundance) |>
  purrr::set_names("er_abundance_c18", "er_abundance_hilic") |>
  list2env(.GlobalEnv)

purrr::iwalk(list(c18 = er_abundance_c18, hilic = er_abundance_hilic),
             function(df, platform){
               message("  ", platform, " extract: ", nrow(df), " samples x ",
                       ncol(df) - 3, " features")
             })

er_data_list_c18   <- combined_data_list_c18
er_data_list_hilic <- combined_data_list_hilic
er_covars_list     <- covars_list_new

er_extract_path <- rev_here("data", "processed",
                            "exposure_response_extract_revision.RData")

save(er_abundance_c18, er_abundance_hilic,
     er_data_list_c18, er_data_list_hilic, er_covars_list,
     file = er_extract_path)

message("  extract -> ", er_extract_path)

message("Exposure variables for the revision MWAS:")
print(exposure_vars_list)

message("Covariates for MWAS:")
print(covars_list_new)

# =============================================================================
# =============================================================================

# Create design matrices for each exposure -----------------------------------

create_design_matrix <- function(combined_data, exposure_var, covars) {
  formula_matrix <- as.formula(str_c("~ ", exposure_var,
                                     " + ", paste(covars, collapse = " + ")))
  model.matrix(formula_matrix, data = combined_data)
}

## Create design matrices for all exposures
list(
  list(combined_data_list_c18, combined_data_list_hilic),
  list("C18", "Hilic")
) |>
  purrr::pmap(function(combined_data_list, mode){
    list(combined_data_list, names(combined_data_list)) |>
      purrr::pmap(function(combined_df_list, study){
        combined_df_list |>
          purrr::imap(function(combined_dflist, population){
            list(combined_dflist, covars_list_new, names(covars_list_new)) |>
              purrr::pmap(function(combined_data, covars, covar_name){
                message(paste0("Creating design matrices for ", study,
                               "_", population, " in ", mode,
                               " with covariates set: ", covar_name, " ..."))

                exposures_for(study, population) |>
                  purrr::set_names() |>
                  purrr::map(~ create_design_matrix(combined_data, .x, covars))
              })
          })
      })
  }) |>
  purrr::set_names("design_c18_list", "design_hilic_list") |>
  list2env(.GlobalEnv)

# Estimate within-subject correlation for duplicate measures -------------------

## Set up parallel backend
n_workers <- max(1, future::availableCores() - 1)
message(paste0("Setting up parallel plan with ", n_workers, " workers..."))

dupcor_path <- rev_here("data", "metabolomics", "results",
                        "duplicate_correlation_revision.RData")

## One consensus correlation per platform x study x population x covariate
## set, estimated on the design of the first exposure (comp_pca_all) and
## reused for every exposure in that stratum.
dupcor_jobs <- list(
  list(mode = "C18",   metabo = metabo_list_c18_final,
       design = design_c18_list,   combined = combined_data_list_c18),
  list(mode = "HILIC", metabo = metabo_list_hilic_final,
       design = design_hilic_list, combined = combined_data_list_hilic)
) |>
  purrr::map(function(platform){
    platform$design |>
      purrr::imap(function(design_list, study){
        design_list |>
          purrr::imap(function(design_ls, population){
            design_ls |>
              purrr::imap(function(designls, covar_name){
                metabo <- platform$metabo[[study]][[population]]
                combined_data <-
                  platform$combined[[study]][[population]][[covar_name]]

                stopifnot(
                  nrow(combined_data) == ncol(metabo),
                  all(combined_data$file.name_new == colnames(metabo)))

                list(platform   = platform$mode,
                     study      = study,
                     population = population,
                     covar_set  = covar_name,
                     exposures  = names(designls),
                     design     = designls[[1]],
                     metabo     = metabo,
                     block      = combined_data$rand_id)
              })
          })
      })
  }) |>
  purrr::list_flatten() |>
  purrr::list_flatten() |>
  purrr::list_flatten()

names(dupcor_jobs) <- dupcor_jobs |>
  purrr::map_chr(~ paste(.x$platform, .x$study, .x$population, .x$covar_set,
                         sep = "|"))

message("Estimating duplicate correlation for ", length(dupcor_jobs),
        " strata ...")

options(future.globals.maxSize = 4 * 1024^3)
future::plan(future::multisession, workers = min(n_workers, DUPCOR_WORKERS))

system.time({
  dupcor_flat <- dupcor_jobs |>
    furrr::future_map(function(job) {
      limma::duplicateCorrelation(job$metabo, job$design, block = job$block)
    },
    .options = furrr_options(seed = TRUE, chunk_size = 1),
    .progress = TRUE)
})

repair_consensus <- function(dupcor, fallback = NA_real_) {
  if (is.finite(dupcor$consensus.correlation)) return(dupcor)

  ac <- dupcor$atanh.correlations
  ac <- ac[is.finite(ac)]
  if (length(ac) > 0) {
    dupcor$consensus.correlation <- tanh(mean(ac, trim = 0.15))
  }
  if (!is.finite(dupcor$consensus.correlation)) {
    dupcor$consensus.correlation <- fallback
  }
  dupcor$cor <- dupcor$consensus.correlation
  dupcor
}

dupcor_flat <- dupcor_flat |> purrr::map(repair_consensus)

consensus_median <- dupcor_flat |>
  purrr::map_dbl(~ .x$consensus.correlation) |>
  stats::median(na.rm = TRUE)

dupcor_flat <- dupcor_flat |>
  purrr::imap(function(dupcor, stratum){
    if (is.finite(dupcor$consensus.correlation)) return(dupcor)
    warning("Non-finite consensus correlation for stratum ", stratum,
            "; substituting the median across strata (",
            round(consensus_median, 5), ").", call. = FALSE)
    repair_consensus(dupcor, fallback = consensus_median)
  })

stopifnot(all(purrr::map_lgl(dupcor_flat,
                             ~ is.finite(.x$consensus.correlation))))

expand_dupcor <- function(design_data_list, mode) {
  design_data_list |>
    purrr::imap(function(design_list, study){
      design_list |>
        purrr::imap(function(design_ls, population){
          design_ls |>
            purrr::imap(function(designls, covar_name){
              dupcor <- dupcor_flat[[paste(mode, study, population,
                                           covar_name, sep = "|")]]
              message(mode, " ", study, "_", population, " [", covar_name,
                      "]: consensus correlation = ",
                      round(dupcor$consensus.correlation, 5),
                      " (estimated on ", names(designls)[1],
                      ", reused for ", length(designls), " exposures)")
              designls |> purrr::map(~ dupcor)
            })
        })
    })
}

dupcor_c18_list   <- expand_dupcor(design_c18_list,   "C18")
dupcor_hilic_list <- expand_dupcor(design_hilic_list, "HILIC")

rm(dupcor_jobs, dupcor_flat)
gc()

rev_dir("data", "metabolomics", "results")
save(dupcor_c18_list, dupcor_hilic_list, file = dupcor_path)
message("Consensus correlations written: ", dupcor_path)

# Fit limma models -----------------------------------------------------------

fit_limma <- function(metabolome_matrix, design_matrix, block, correlation) {
  fit <- limma::lmFit(metabolome_matrix, design_matrix,
                      block = block, correlation = correlation)
  fit <- limma::eBayes(fit)
  return(fit)
}

future::plan(future::multicore, workers = n_workers)

system.time({
  list(
    list("C18", "HILIC"),
    list(design_c18_list, design_hilic_list),
    list(metabo_list_c18_final, metabo_list_hilic_final),
    list(dupcor_c18_list, dupcor_hilic_list),
    list(combined_data_list_c18, combined_data_list_hilic)
  ) |>
    purrr::pmap(function(mode, design_data_list, metabo_data_list,
                         dupcor_data_list, combined_data_list) {
      list(design_data_list, metabo_data_list,
           dupcor_data_list, combined_data_list, names(combined_data_list)) |>
        purrr::pmap(function(design_list, metabo_list, dupcor_list,
                             combined_df_list, study){
          list(design_list, metabo_list, dupcor_list,
               combined_df_list, names(combined_df_list)) |>
            purrr::pmap(function(design_ls, metabo, dupcor_ls,
                                 combined_dflist, population){
              list(design_ls, dupcor_ls, combined_dflist,
                   names(combined_dflist)) |>
                purrr::pmap(function(designls, dupcorls,
                                     combined_data, covar_name){

                  message(paste0("Fitting limma models for ", mode,
                                 " in ", study, "_", population,
                                 " with covariates set: ", covar_name,
                                 " (", length(designls), " exposures) ..."))

                  block <- combined_data$rand_id

                  list(designls, dupcorls) |>
                    furrr::future_pmap(function(design, dupcor) {
                      fit_limma(metabo, design,
                                block = block,
                                correlation = dupcor$consensus.correlation)
                    }, .options = furrr_options(seed = TRUE), .progress = TRUE)
                })
            })
        })
    }) |>
    purrr::set_names("limma_fit_c18", "limma_fit_hilic") |>
    list2env(.GlobalEnv)
})

## Reset to sequential plan
plan(sequential)

# Extract MWAS results -------------------------------------------------------

## Coefficient of the exposure (column 2), BH FDR across the features of
## one platform
extract_toptable <- function(fit, design, metabolome_matrix) {
  limma::topTable(
    fit,
    coef = 2,
    sort.by = "p",
    number = nrow(metabolome_matrix),
    adjust.method = "BH"  # Benjamini-Hochberg FDR adjustment
  )
}

list(
  list("C18", "HILIC"),
  list(limma_fit_c18, limma_fit_hilic),
  list(design_c18_list, design_hilic_list),
  list(metabo_list_c18_final, metabo_list_hilic_final)
) |>
  purrr::pmap(function(mode, fit_data_list, design_data_list, metabo_data_list){
    list(fit_data_list, design_data_list,
         metabo_data_list, names(metabo_data_list)) |>
      purrr::pmap(function(fit_list, design_list, metabo_list, study){
        list(fit_list, design_list, metabo_list, names(metabo_list)) |>
          purrr::pmap(function(fit_ls, design_ls, metabo, population) {
            list(fit_ls, design_ls, names(design_ls)) |>
              purrr::pmap(function(fitls, designls, covar_name){
                message(paste0("Extracting MWAS results for ", mode,
                               " in ", study, "_", population,
                               " with covariates set: ",
                               covar_name, " ..."))
                list(fitls, designls) |>
                  purrr::pmap(function(fit, design) {
                    extract_toptable(fit, design, metabo)
                  })
              })
          })
      })
  }) |>
  purrr::set_names("mwas_results_list_c18", "mwas_results_list_hilic") |>
  list2env(.GlobalEnv) |>
  invisible()

# Summarize significant results ----------------------------------------------

## Function to summarize significant metabolites
summarize_significant <- function(results_list, fdr_threshold = 0.05) {
  results_list |>
    purrr::imap(function(tbl, exp_name) {
      sig_count <- sum(tbl$adj.P.Val < fdr_threshold, na.rm = TRUE)
      tibble(
        exposure = exp_name,
        n_significant = sig_count,
        n_total = nrow(tbl),
        pct_significant = round(sig_count / nrow(tbl) * 100, 2)
      )
    }) |>
    purrr::list_rbind()
}

list(
  list("C18", "HILIC"),
  list(mwas_results_list_c18, mwas_results_list_hilic)
) |>
  purrr::pmap(function(mode, mwas_data_list){
    message(paste0(mode, " MWAS Summary (FDR < 0.05):"))
    print(
      mwas_data_list |>
        purrr::map(function(mwas_list){
          mwas_list |>
            purrr::map(function(result_list){
              result_list |>
                purrr::map(~ summarize_significant(.x,
                                                   fdr_threshold = FDR_THRESHOLD))
            })
        })
    )
  }) |>
  invisible()

# =============================================================================
# =============================================================================

# Prepare metabolomics matrices for PLS --------------------------------------

make_metabo_matrix_list <- function(metabo_data_list, sample_link, mode) {
  metabo_data_list |>
    purrr::imap(function(metabo_list, study){
      metabo_list |>
        purrr::imap(function(metabo, population){
          message(paste0("Preparing metabolomics matrix for ", mode,
                         " in ", study, "_", population, "..."))
          metabo |>
            t() |>
            as.data.frame() |>
            tibble::rownames_to_column("file.name_new") |>
            dplyr::inner_join(sample_link, by = "file.name_new") |>
            dplyr::select(-c(rand_id, blood_date, wave, batch)) |>
            tibble::column_to_rownames("file.name_new") |>
            as.matrix()
        })
    })
}

## Confirm the PLS matrix rows line up with the exposure/covariate rows
check_pls_ordering <- function(combined_data_list, metabo_matrix_list, mode) {
  message(paste0(mode, " PLS sample ordering check:"))
  list(combined_data_list, metabo_matrix_list) |>
    purrr::pmap(function(combined_df_list, metabo_list){
      list(combined_df_list, metabo_list) |>
        purrr::pmap(function(combined_dflist, metabo_matrix) {
          combined_dflist |>
            purrr::map(function(combined_data) {
              stopifnot(all(combined_data$file.name_new ==
                              rownames(metabo_matrix)))
            })
        })
    }) |>
    invisible()
}

# Fit PLS models for each exposure -------------------------------------------

## Fit PLS on covariate-residualized features and exposure; return VIP
fit_pls_vip <- function(X, Y, covars_df = NULL, ncomp = 3) {
  # Remove NA values
  valid_idx <- complete.cases(Y, covars_df)
  X_valid <- X[valid_idx, ]
  Y_valid <- Y[valid_idx]

  # Residualize X and Y on covariates to adjust for confounders
  if (!is.null(covars_df)) {
    covars_valid <- covars_df[valid_idx, , drop = FALSE]
    covar_matrix <- model.matrix(~ ., data = covars_valid)

    # Residualize Y
    Y_valid <- residuals(lm.fit(covar_matrix, Y_valid))

    # Residualize each column of X
    X_valid <- apply(X_valid, 2, function(x) {
      residuals(lm.fit(covar_matrix, x))
    })
  }

  # Fit PLS
  pls_fit <- mixOmics::pls(X_valid, Y_valid, ncomp = ncomp)

  # Extract VIP scores
  vip_scores <- mixOmics::vip(pls_fit) |>
    as.data.frame() |>
    arrange(desc(comp1))

  return(list(pls_fit = pls_fit, vip = vip_scores))
}

run_pls_platform <- function(combined_data_list, metabo_matrix_list, mode) {
  list(combined_data_list, metabo_matrix_list,
       names(combined_data_list)) |>
    purrr::pmap(function(combined_df_list, metabo_list, study) {
      list(combined_df_list, metabo_list, names(combined_df_list)) |>
        purrr::pmap(function(combined_dflist, metabo_matrix, population) {
          list(combined_dflist, covars_list_new, names(covars_list_new)) |>
            purrr::pmap(function(combined_data, covars, covar_name) {
              message(paste0("Run PLS in ", mode, " for ", study, "_",
                             population, " with covariates set: ",
                             covar_name, " ..."))
              covars_df <- combined_data |>
                dplyr::select(all_of(covars))

              exposures_for(study, population) |>
                pls_eligible() |>
                purrr::set_names() |>
                purrr::map(function(exp_var) {
                  fit_pls_vip(
                    X = metabo_matrix,
                    Y = combined_data[[exp_var]],
                    covars_df = covars_df,
                    ncomp = PLS_NCOMP
                  )
                })
            })
        })
    })
}

extract_vip <- function(pls_results) {
  pls_results |>
    purrr::map(function(pls_result_list){
      pls_result_list |>
        purrr::map(function(pls_result_ls){
          pls_result_ls |>
            purrr::map(function(pls_results){
              pls_results |> purrr::map(~ .x$vip)
            })
        })
    })
}

# Set maximum vector size for PLS to avoid memory issues
mem.maxVSize(vsize = 65536)

pls_specs <- list(
  list(mode      = "C18",
       vip_name  = "vip_c18_list",
       metabo    = "metabo_list_c18_final",
       link      = "sample_link_c18",
       combined  = "combined_data_list_c18"),
  list(mode      = "HILIC",
       vip_name  = "vip_hilic_list",
       metabo    = "metabo_list_hilic_final",
       link      = "sample_link_hilic",
       combined  = "combined_data_list_hilic")
)

purrr::walk(pls_specs, function(spec) {

  message("=== Running PLS for ", spec$mode, " ===")

  metabo_matrix_list <- make_metabo_matrix_list(
    get(spec$metabo), get(spec$link), spec$mode)
  check_pls_ordering(get(spec$combined), metabo_matrix_list, spec$mode)

  pls_results <- run_pls_platform(get(spec$combined), metabo_matrix_list,
                                  spec$mode)

  assign(spec$vip_name, extract_vip(pls_results), envir = globalenv())

  rm(metabo_matrix_list, pls_results)
  gc()
})

# =============================================================================
# =============================================================================

# Function to combine MWAS and VIP results -----------------------------------

## VIP (components 1-3) joined as exploratory columns; NA where no PLS was fit
combine_mwas_vip <- function(mwas_results, vip_results, annotation_df = NULL) {
  names(mwas_results) |>
    purrr::set_names() |>
    purrr::map(function(exp_name) {
      out <- mwas_results[[exp_name]] |>
        tibble::rownames_to_column("met")

      vip <- vip_results[[exp_name]]
      if (is.null(vip)) {
        out <- out |>
          dplyr::mutate(VIP_comp1 = NA_real_, VIP_comp2 = NA_real_,
                        VIP_comp3 = NA_real_)
      } else {
        out <- out |>
          dplyr::left_join(
            vip |>
              tibble::rownames_to_column("met") |>
              dplyr::select(met, VIP_comp1 = comp1,
                            VIP_comp2 = comp2, VIP_comp3 = comp3),
            by = "met"
          )
      }
      out |> dplyr::arrange(adj.P.Val)
    })
}

list(
  list("C18", "HILIC"),
  list(mwas_results_list_c18, mwas_results_list_hilic),
  list(vip_c18_list, vip_hilic_list)
) |>
  purrr::pmap(function(mode, mwas_data_list, vip_data_list){
    list(mwas_data_list, vip_data_list, names(mwas_data_list)) |>
      purrr::pmap(function(mwas_list, vip_list, study){
        list(mwas_list, vip_list, names(mwas_list)) |>
          purrr::pmap(function(mwas_results_ls, vip_results_ls, population){
            list(mwas_results_ls, vip_results_ls, names(mwas_results_ls)) |>
              purrr::pmap(function(mwas_results, vip_results, covar_name){
                message(paste0("Combining MWAS and VIP results for ", mode,
                               " in ", study, "_", population,
                               " with covariates set: ",
                               covar_name, " ..."))

                combine_mwas_vip(mwas_results, vip_results)
              })
          })
      })
  }) |>
  purrr::set_names("combined_results_list_c18",
                   "combined_results_list_hilic") |>
  list2env(.GlobalEnv)

# Filter significant metabolites ---------------------------------------------

## FDR < 0.05 subsets, annotated by 04-mwas_annotation.R
filter_significant <- function(combined_results, fdr_thresh = 0.05) {
  combined_results |>
    purrr::map(function(df) {
      df |>
        dplyr::filter(adj.P.Val < fdr_thresh) |>
        dplyr::arrange(adj.P.Val)
    })
}

list(
  list("C18", "HILIC"),
  list(combined_results_list_c18, combined_results_list_hilic)
) |>
  purrr::pmap(function(mode, combined_results_data_list){
    combined_results_data_list |>
      purrr::imap(function(combined_results_list, study){
        combined_results_list |>
          purrr::imap(function(dflist, population){
            dflist |>
              purrr::imap(function(df, covar_name){
                message(paste0("Filtering significant metabolites for ", mode,
                               " in ", study, "_", population,
                               " with covariates set: ",
                               covar_name, " ..."))
                filter_significant(df, fdr_thresh = FDR_THRESHOLD)
              })
          })
      })
  }) |>
  purrr::set_names("significant_results_list_c18",
                   "significant_results_list_hilic") |>
  list2env(.GlobalEnv)

# =============================================================================
# =============================================================================

# Create output directories --------------------------------------------------

combined_data_list_c18 |>
  purrr::imap(function(data, study){
    names(data) |>
      purrr::walk(function(population){
        names(covar_list) |>
          purrr::walk(function(covar_name){
            rev_dir("tables", "mwas_results", study, population, covar_name)
          })
      })
  })

rev_dir("data", "metabolomics", "results")

# Save MWAS results to Excel -------------------------------------------------

## Save combined MWAS + VIP results

list(
  list(combined_results_list_c18, combined_results_list_hilic),
  list("c18", "hilic")
) |>
  purrr::pmap(function(data_list, mode){
    data_list |>
      purrr::imap(function(datalist, study){
        datalist |>
          purrr::imap(function(dflist, population){
            dflist |>
              purrr::imap(function(df_ls, covar_name){
                message(paste0("Saving combined MWAS + VIP results for ", mode,
                               " in ", study, "_", population,
                               " with covariates set: ",
                               covar_name, " ..."))
                df_ls |>
                  purrr::imap(function(df, exp_name) {
                    writexl::write_xlsx(
                      df,
                      path = rev_here(
                        "tables", "mwas_results", study, population, covar_name,
                        glue::glue(
                          "mwas_{mode}_{exp_name}_{study}_{population}_{covar_name}.xlsx"
                        ))
                    )
                  })
              })
          })
      })
  })

# Save R objects for downstream analysis -------------------------------------

save(mwas_results_list_c18, mwas_results_list_hilic,
     vip_c18_list, vip_hilic_list,
     combined_results_list_c18, combined_results_list_hilic,
     significant_results_list_c18, significant_results_list_hilic,
     dupcor_c18_list, dupcor_hilic_list,
     limma_fit_c18, limma_fit_hilic,
     exposure_vars_list,
     file = rev_here("data", "metabolomics", "results",
                     "mwas_results_all_revision.RData"))

message("MWAS analysis completed! Results saved to ",
        rev_here("tables", "mwas_results"))

#--------------------------------End of the code--------------------------------
