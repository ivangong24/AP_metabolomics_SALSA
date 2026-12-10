## ---------------------------
##
## Script name: 17-nox_1998.R
## Purpose of script: To assign the 1998 CALINE4 NOx value to the 16 specimens
##                    drawn
##                    in 1998, rebuild the PC1 index and refit the 5- and
##                    10-year
##                    pooled MWAS (Table S14)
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
## Notes: CALINE4 NOx covers model years 1998-2002 and is averaged over the
##        model years inside each exposure window, so the 16 specimens drawn
##        in 1998 (window 1993-1997) were assigned zero in the primary
##        analysis. Here they receive their 1998 value instead, the PC1 index
##        is rebuilt for the 5-year (primary) and 10-year windows, and the
##        Rubin-pooled MWAS is refitted under the primary covariates.
##        Produces, under revision_output/r2/tables/:
##        - mwas_pooled_nox98_annotated.xlsx and
##          mwas_pooled_w10_nox98_annotated.xlsx: the refitted results (Table
##          S14, assembled by 21-supplement_tables.R);
##        - nox_window.xlsx: specimens by number of CALINE4 years in the
##          5-year window, the year-to-year correlation of the CALINE4
##          surface, and agreement of each refit with the original results.
##        Reads: combined_data_list_revision.RData,
##        combined_data_list_new.RData, exposure_windows_revision.RData
##        (01-exposure_windows.R), the CALINE4 NOx file, and the stored pooled
##        results mwas_pooled.xlsx and mwas_pooled_w10.xlsx (06-imputation.R).
##
## ---------------------------

source(here::here("scripts", "stage2_analysis", "sensitivity_functions.R"))

CALINE_YEARS <- 1998:2002

# Data -------------------------------------------------------------------------

analysis <- load_analysis()

## NOx, long format, winsorized as in 03-clean_data.R
nox_long <- haven::read_sas(
  here::here("data", "caline", "salsa_CALINE4_11032016_JW",
             "caline1789_nox_1998_2002.sas7bdat")) |>
  dplyr::rename_with(stringr::str_to_lower) |>
  dplyr::select(rand_id, dplyr::starts_with("nox_")) |>
  tidyr::pivot_longer(dplyr::starts_with("nox_"),
                      names_to = "year", names_prefix = "nox_",
                      values_to = "nox") |>
  dplyr::mutate(rand_id = as.character(rand_id),
                year    = as.integer(year),
                nox     = extreme_remove_percentile_win(nox))

# 1. CALINE4 years in the 5-year window ---------------------------------------

nox_by_years <- analysis |>
  dplyr::mutate(draw_year = lubridate::year(blood_date),
                n_years = purrr::map_int(draw_year, ~ sum(CALINE_YEARS >= .x - 5 &
                                                            CALINE_YEARS < .x))) |>
  dplyr::group_by(n_years) |>
  dplyr::summarise(draw_years     = paste(sort(unique(draw_year)), collapse = ", "),
                   n_specimens    = dplyr::n(),
                   n_participants = dplyr::n_distinct(rand_id),
                   mean_nox       = mean(exp_nox),
                   .groups = "drop")

## Year-to-year correlation of the surface (it is nearly constant over
## 1998-2002)
year_correlation <- nox_long |>
  tidyr::pivot_wider(names_from = year, values_from = nox,
                     names_prefix = "nox_") |>
  dplyr::select(-rand_id) |>
  stats::cor() |>
  as.data.frame() |>
  tibble::rownames_to_column("year")

print(nox_by_years, width = Inf)
print(year_correlation)

# 2. 1998 NOx assigned to the 16 specimens drawn in 1998 -----------------------

nox_1998 <- nox_long |>
  dplyr::filter(year == 1998) |>
  dplyr::select(rand_id, nox_1998 = nox)

fill_1998 <- function(data) {
  data |>
    dplyr::mutate(rand_id = as.character(rand_id)) |>
    dplyr::left_join(nox_1998, by = "rand_id") |>
    dplyr::mutate(exp_nox = dplyr::if_else(lubridate::year(blood_date) == 1998,
                                           nox_1998, exp_nox)) |>
    dplyr::select(-nox_1998)
}

## PC1 input frames: 5-year (as in 02-composites.R) and 10-year (as in
## 01-exposure_windows.R)
load(here::here("data", "processed", "combined_data_list_new.RData"))
dat_w5 <- combined_data_list_new[["total"]][["all"]][["covar"]]
load(rev_here("data", "processed", "exposure_windows_revision.RData"))
dat_w10 <- window_wide[["w10"]]

## Check: the fill changes only the 16 structural zeros in each window
purrr::walk(list(dat_w5, dat_w10), function(d) {
  stopifnot(sum(d$exp_nox == 0) == 16,
            all(d$exp_nox[lubridate::year(d$blood_date) == 1998] == 0))
})

corrected <- list(
  make_pca_index(fill_1998(dat_w5), make_exp_groups(dat_w5)$all,
                 name = "comp_pca_all_nox98"),
  make_pca_index(fill_1998(dat_w10), window_pca[["w10"]]$vars,
                 name = "comp_pca_all_w10_nox98")) |>
  purrr::map(~ dplyr::mutate(.x$composites, rand_id = as.character(rand_id))) |>
  purrr::reduce(dplyr::full_join, by = c("rand_id", "blood_date"))

analysis <- analysis |>
  dplyr::left_join(corrected, by = c("rand_id", "blood_date"))

# 3. Refit the 5- and 10-year MWAS ---------------------------------------------

inputs <- load_mwas_inputs()

pooled <- c(`5-year` = "comp_pca_all_nox98", `10-year` = "comp_pca_all_w10_nox98") |>
  purrr::map(~ fit_pooled(impute_covariates(analysis, .x, inputs$raw_covars), inputs))

original <- list(
  `5-year`  = load_primary(),
  `10-year` = readxl::read_xlsx(rev_here("tables", "imputation", "mwas_pooled_w10.xlsx")))

summary_tbl <- names(pooled) |>
  purrr::map(~ compare_pooled(original[[.x]], pooled[[.x]],
                              paste0(.x, ": original (ref) vs 1998 NOx (alt)"))) |>
  purrr::list_rbind()
print(summary_tbl, width = Inf)

annotated <- purrr::map(pooled, annotate_pooled_table)

# Save -------------------------------------------------------------------------

writexl::write_xlsx(list(caline_years     = nox_by_years,
                         year_correlation = year_correlation,
                         summary          = summary_tbl),
                    file.path(OUT_DIR, "nox_window.xlsx"))

writexl::write_xlsx(annotated[["5-year"]],
                    file.path(OUT_DIR, "mwas_pooled_nox98_annotated.xlsx"))
writexl::write_xlsx(annotated[["10-year"]],
                    file.path(OUT_DIR, "mwas_pooled_w10_nox98_annotated.xlsx"))

message("\nDone: 17-nox_1998.R")

#--------------------------------End of the code--------------------------------
