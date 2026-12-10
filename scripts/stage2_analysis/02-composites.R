## ---------------------------
##
## Script name: 02-composites.R
## Purpose of script: To build the unsupervised PC1 index and the cross-fitted
##                    WQS index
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
## Notes: 1. PC1 of the standardized quartile-score matrix of the eight
##           5-year pollutants (primary exposure): variance explained and
##           loadings (Methods; Figure 2B).
##        2. Cross-fitted WQS index (sensitivity exposure): five-fold
##           participant-level cross-fitting, 40/60 training/validation
##           split repeated five times, B = 200 bootstraps, for the 5-, 3-
##           and 10-year windows under both covariate sets (Tables S5-S6,
##           Figure S4).
##        3. PC1 versus cross-fitted WQS correlation (r = 0.94, Methods) and
##           descriptive statistics of each index (mean, SD, IQR, range).
##        Reads: data/processed/combined_data_list_new.RData and
##        exposure_windows_revision.RData from 01-exposure_windows.R.
##        Writes: tables/composites/pca_loadings.xlsx,
##        pca_variance_explained.xlsx, composite_correlations.xlsx,
##        composite_descriptives.xlsx, and
##        data/processed/combined_data_list_revision.RData, the analysis frames
##        (study "total"; populations all, no demcind, demcind; both covariate
##        sets) with every exposure attached, used by 03-mwas.R onward.
##
## ---------------------------

source(here::here("scripts", "stage1_data_preparation", "01-functions.R"))
source(here::here("scripts", "stage2_analysis", "analysis_functions.R"))

pacman::p_load("gWQS")

source(here::here("scripts", "stage2_analysis", "wqs_modified.R"))

rev_announce("02-composites.R")

set.seed(42)

K_FOLDS <- 5     # cross-fitting folds
B_WQS   <- 200   # bootstrap samples per training set
RH_WQS  <- 5     # repeated 40/60 training/validation splits

# Load exposure data ---------------------------------------------------------

load(here::here("data", "processed", "combined_data_list_new.RData"))

## Cross-sectional pooled repeated-measures frames only
combined_data_list_new <- combined_data_list_new["total"]

dat_total <- combined_data_list_new[["total"]][["all"]][["covar"]]

dat_total_sen <- combined_data_list_new[["total"]][["all"]][["covar_sen"]]

dat_total_list <- list(covar = dat_total, covar_sen = dat_total_sen)

exp_groups <- make_exp_groups(dat_total)

# Windowed pollutant columns -------------------------------------------------

window_path <- rev_here("data", "processed", "exposure_windows_revision.RData")

if (file.exists(window_path)) {
  load(window_path)
  message("Exposure-window indices loaded: ",
          paste(setdiff(names(window_pca_df), c("rand_id", "blood_date")),
                collapse = ", "))
  message("Windowed pollutant columns loaded: ",
          paste(setdiff(names(window_exposure_df), c("rand_id", "blood_date")),
                collapse = ", "))
} else {
  window_pca_df      <- tibble::tibble(rand_id = character(),
                                       blood_date = as.Date(character()))
  window_exposure_df <- window_pca_df
  warning("No exposure-window extract at ", window_path,
          " -- run 01-exposure_windows.R first for the window ",
          "sensitivity analysis.", call. = FALSE)
}

window_cols <- setdiff(names(window_exposure_df), c("rand_id", "blood_date"))

crossfit_windows <- MWAS_WINDOWS |>
  purrr::keep(function(w) all(pollutants_for_window(w) %in% window_cols))

if (!identical(sort(crossfit_windows), sort(MWAS_WINDOWS))) {
  warning("Cross-fitted indices will not be built for window(s) ",
          paste(setdiff(MWAS_WINDOWS, crossfit_windows), collapse = ", "),
          ": their pollutant columns are missing from 01-exposure_windows.R's extract.",
          call. = FALSE)
}

attach_windows <- function(data) {
  data |> dplyr::left_join(window_exposure_df,
                           by = c("rand_id", "blood_date"))
}

dat_total_list <- dat_total_list |> purrr::map(attach_windows)
dat_total      <- dat_total_list[["covar"]]

message("Mixture groupings:")
purrr::iwalk(exp_groups, ~ message("  ", .y, " (", length(.x), "): ",
                                   paste(.x, collapse = ", ")))

message("\nSpecimens: ", nrow(dat_total), " from ",
        dplyr::n_distinct(dat_total$rand_id), " participants")

# =============================================================================
# =============================================================================

message("\n=== Section 1: unsupervised PCA index ===")

pca_index_list <- exp_groups |>
  purrr::imap(function(vars, grouping){
    message("  grouping: ", grouping)
    make_pca_index(dat_total, vars, name = paste0("comp_pca_", grouping))
  })

pca_df <- pca_index_list |>
  purrr::map("composites") |>
  purrr::reduce(dplyr::full_join, by = c("rand_id", "blood_date"))

# PC1 loadings and variance explained ----------------------------------------

pca_loadings <- pca_index_list |>
  purrr::imap(function(pca_obj, grouping){
    tibble::tibble(
      grouping    = grouping,
      pollutant   = names(pca_obj$loadings) |> str_remove("^exp_"),
      pc1_loading = round(unname(pca_obj$loadings), 4),
      pc1_pve     = round(unname(pca_obj$pve[1]), 4)
    )
  }) |>
  purrr::list_rbind()

pca_variance <- pca_index_list |>
  purrr::imap(function(pca_obj, grouping){
    tibble::tibble(
      grouping   = grouping,
      component  = names(pca_obj$pve),
      prop_var   = round(unname(pca_obj$pve), 4),
      cum_var    = round(cumsum(unname(pca_obj$pve)), 4)
    )
  }) |>
  purrr::list_rbind()

rev_save_table(pca_loadings, "pca_loadings", "composites")
rev_save_table(pca_variance, "pca_variance_explained", "composites")

print(pca_loadings, n = 30)

# =============================================================================
# =============================================================================

message("\n=== Section 2: cross-fitted WQS index (K = ", K_FOLDS, ") ===")

## One index per covariate set and window. crossfit_composite() re-seeds
## before assigning folds and gWQS re-seeds before resampling, so every
## index is reproducible on its own.
crossfit_specs <- tidyr::expand_grid(
  covar_set = names(covars_weight_list),
  grouping  = names(exp_groups),
  method    = "wqs",
  window    = c("", crossfit_windows)
) |>
  dplyr::mutate(
    study     = "total",
    prefix    = "comp_wqs_cf_",
    comp_name = purrr::map2_chr(prefix, window,
                                ~ crossfit_exposure_for(.x, .y))
  )

crossfit_vars <- crossfit_specs$window |> purrr::map(pollutants_for_window)

print(crossfit_specs, n = 40)

crossfit_fits <- seq_len(nrow(crossfit_specs)) |>
  purrr::map(function(i){
    spec <- crossfit_specs[i, ]
    vars <- crossfit_vars[[i]]

    message("\n  ", spec$comp_name, " [", spec$covar_set, "] over ",
            length(vars), " pollutants")

    crossfit_composite(
      data          = dat_total_list[[spec$covar_set]],
      vars          = vars,
      covars_weight = covars_weight_list[[spec$covar_set]],
      k             = K_FOLDS,
      b_wqs         = B_WQS,
      rh_wqs        = RH_WQS,
      seed          = 42
    )
  })

names(crossfit_fits) <- paste(crossfit_specs$covar_set,
                              crossfit_specs$comp_name, sep = "|")

# Assemble one composite table per covariate set -----------------------------

crossfit_df_list <- names(covars_weight_list) |>
  purrr::set_names() |>
  purrr::map(function(covar_set){
    idx <- which(crossfit_specs$covar_set == covar_set)

    idx |>
      purrr::map(function(i){
        crossfit_fits[[i]]$scores |>
          dplyr::select(rand_id, blood_date, score) |>
          dplyr::rename(!!crossfit_specs$comp_name[i] := score)
      }) |>
      purrr::reduce(dplyr::full_join, by = c("rand_id", "blood_date"))
  })

# Fold-level weights ---------------------------------------------------------

crossfit_weights <- seq_len(nrow(crossfit_specs)) |>
  purrr::map(function(i){
    spec <- crossfit_specs[i, ]
    crossfit_fits[[i]]$weights |>
      dplyr::mutate(covar_set = spec$covar_set,
                    composite = spec$comp_name,
                    window    = dplyr::if_else(spec$window == "", "w5",
                                               spec$window),
                    pollutant = str_remove(pollutant, "^exp_") |>
                      str_remove(paste0("_", spec$window, "$")),
                    .before = 1)
  }) |>
  purrr::list_rbind()

# =============================================================================
# =============================================================================

message("\n=== Section 3: index agreement and descriptives ===")

comparison_df_list <- names(covars_weight_list) |>
  purrr::set_names() |>
  purrr::map(function(covar_set){
    dat_total |>
      dplyr::select(rand_id, blood_date) |>
      dplyr::left_join(pca_df, by = c("rand_id", "blood_date")) |>
      dplyr::left_join(crossfit_df_list[[covar_set]],
                       by = c("rand_id", "blood_date")) |>
      dplyr::left_join(window_pca_df, by = c("rand_id", "blood_date"))
  })

## PC1 versus cross-fitted WQS (Methods: r = 0.94)
comparison_pairs <- tibble::tribble(
  ~comparison,                        ~a,             ~b,
  "PCA all vs cross-fitted WQS all",  "comp_pca_all", "comp_wqs_cf_all"
)

cor_pair <- function(data, a, b) {
  if (!all(c(a, b) %in% names(data))) return(NA_real_)
  ok <- stats::complete.cases(data[[a]], data[[b]])
  if (sum(ok) < 3) return(NA_real_)
  round(stats::cor(data[[a]][ok], data[[b]][ok]), 3)
}

composite_correlations <- comparison_df_list |>
  purrr::imap(function(data, covar_set){
    comparison_pairs |>
      dplyr::mutate(
        covar_set = covar_set,
        n = purrr::map2_int(a, b, function(x, y){
          if (!all(c(x, y) %in% names(data))) return(NA_integer_)
          sum(stats::complete.cases(data[[x]], data[[y]]))
        }),
        r = purrr::map2_dbl(a, b, ~ cor_pair(data, .x, .y)),
        .before = 1
      )
  }) |>
  purrr::list_rbind()

rev_save_table(composite_correlations, "composite_correlations", "composites")
print(composite_correlations, n = 20)

## Distribution of each index before the divide-by-SD scaling in 03-mwas.R
## (Methods: PC1 mean 0, SD 1.92, IQR 3.28, range -3.59 to 3.60)
composite_descriptives <- comparison_df_list |>
  purrr::imap(function(data, covar_set){
    data |>
      dplyr::select(dplyr::starts_with("comp_")) |>
      tidyr::pivot_longer(dplyr::everything(),
                          names_to = "composite", values_to = "value") |>
      dplyr::group_by(composite) |>
      dplyr::summarise(
        covar_set = covar_set,
        n_nonmiss = sum(!is.na(value)),
        mean = round(mean(value, na.rm = TRUE), 4),
        sd   = round(stats::sd(value, na.rm = TRUE), 4),
        iqr  = round(stats::IQR(value, na.rm = TRUE), 4),
        min  = round(min(value, na.rm = TRUE), 4),
        max  = round(max(value, na.rm = TRUE), 4),
        .groups = "drop"
      ) |>
      dplyr::relocate(covar_set)
  }) |>
  purrr::list_rbind()

rev_save_table(composite_descriptives, "composite_descriptives", "composites")

# =============================================================================
# =============================================================================

message("\n=== Section 4: assembling combined_data_list_revision ===")

window_raw_cols <- crossfit_windows |>
  purrr::map(pollutants_for_window) |>
  unlist(use.names = FALSE)

combined_data_list_revision <- combined_data_list_new |>
  purrr::imap(function(datalist, study){
    datalist |>
      purrr::imap(function(data_list, population){
        data_list |>
          purrr::imap(function(data, covar_name){
            message("  ", study, "_", population, " [", covar_name, "]")

            data |>
              dplyr::select(-dplyr::starts_with("comp_")) |>
              dplyr::left_join(pca_df, by = c("rand_id", "blood_date")) |>
              dplyr::left_join(crossfit_df_list[[covar_name]],
                               by = c("rand_id", "blood_date")) |>
              dplyr::left_join(window_pca_df,
                               by = c("rand_id", "blood_date")) |>
              dplyr::left_join(window_exposure_df,
                               by = c("rand_id", "blood_date")) |>
              dplyr::select(dplyr::any_of(c(
                names(data)[!str_detect(names(data), "^comp_")],
                window_raw_cols,
                rev_exposure_vars_list[[study]]
              )))
          })
      })
  })

## Every exposure 03-mwas.R analyses must be present (single pollutants as their
## raw columns; 03-mwas.R derives the _iqr scaling)
frame   <- combined_data_list_revision[["total"]][["all"]][["covar"]]
wanted  <- rev_exposure_vars_list[["total"]]
needed  <- c(purrr::discard(wanted, is_single_pollutant),
             stringr::str_remove(purrr::keep(wanted, is_single_pollutant),
                                 "_iqr$"))
missing <- setdiff(needed, names(frame))
if (length(missing) > 0) {
  warning("Missing exposure columns: ", paste(missing, collapse = ", "),
          call. = FALSE)
}
message("Exposures available: ",
        paste(names(frame)[startsWith(names(frame), "comp_")], collapse = ", "))

# Save R objects for downstream analysis -------------------------------------

rev_dir("data", "processed")

save(combined_data_list_revision,
     pca_index_list, pca_df, pca_loadings, pca_variance,
     crossfit_df_list, crossfit_weights,
     crossfit_specs, crossfit_windows,
     window_pca_df, window_exposure_df,
     composite_correlations, composite_descriptives,
     exp_groups, K_FOLDS,
     file = rev_here("data", "processed",
                     "combined_data_list_revision.RData"))

message("\nComposite construction completed!")
message("Results saved to:")
message("  - ", rev_here("data", "processed",
                         "combined_data_list_revision.RData"))
message("  - ", rev_here("tables", "composites"))

#--------------------------------End of the code--------------------------------
