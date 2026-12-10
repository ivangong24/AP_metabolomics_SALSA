## ---------------------------
##
## Script name: 01-exposure_windows.R
## Purpose of script: To compute the 3- and 10-year exposure averages and their
##                    PC1 indices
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
## Notes: Rebuilds the annual exposure table (99th-percentile winsorized) and
##        averages each pollutant over the 3, 5 and 10 calendar years before the
##        year of each blood draw. A pollutant enters a window only if at least
##        80% of specimens have an exposure year inside it, so the 3-year window
##        has no CALINE4 NOx. Builds the PC1 index of each comparison window
##        (window sensitivity analysis; Figure 2C, Figure S6) and checks that
##        the recomputed 5-year averages match those of
##        scripts/stage1_data_preparation/03-clean_data.R.
##        Reads: data/processed/air_toxicants_exposure.RData and the raw
##        exposure files loaded by
##        scripts/stage1_data_preparation/02-load_data.R.
##        Writes: tables/windows/window_pollutant_coverage.xlsx (share of
##        specimens with data per pollutant and window), window_missing.xlsx,
##        window_pca_loadings.xlsx, window_5yr_reproduction_check.xlsx, and
##        data/processed/exposure_windows_revision.RData (window_pca_df,
##        window_pca, window_pca_loadings, window_wide, window_exposure_df,
##        window_missing, WINDOWS), used by 02-composites.R, 09-figures.R and
##        17-nox_1998.R.
##
## ---------------------------

source(here::here("scripts", "stage1_data_preparation", "01-functions.R"))
source(here::here("scripts", "stage1_data_preparation", "02-load_data.R"))
source(here::here("scripts", "stage2_analysis", "analysis_functions.R"))

rev_announce("01-exposure_windows.R")

load(here::here("data", "processed", "air_toxicants_exposure.RData"))

# The specimen list ----------------------------------------------------------

specimens <- air_toxicants_avg_list[["total"]][["all"]] |>
  dplyr::select(rand_id, blood_date, wave, batch) |>
  dplyr::distinct()

message("Specimens carried into the window analysis: ", nrow(specimens),
        " from ", dplyr::n_distinct(specimens$rand_id), " participants")

# Rebuild the year-level exposure table --------------------------------------

col_common <- quote_all(rand_id, date, .source_dir)

exp_data_names_new <- c(exp_data_names, "nox")

exp_pattern  <- stringr::regex(stringr::str_c(exp_data_names_new,
                                              collapse = "|"),
                               ignore_case = TRUE)
drop_pattern <- stringr::regex("caline|final", ignore_case = TRUE)

exp_obj_names <- ls(envir = .GlobalEnv, all.names = TRUE) |>
  purrr::keep(~ stringr::str_detect(.x, exp_pattern)) |>
  purrr::discard(~ stringr::str_detect(.x, drop_pattern)) |>
  purrr::keep(~ exists(.x, envir = .GlobalEnv, inherits = TRUE)) |>
  sort()

exp_long <- mget(exp_obj_names, envir = .GlobalEnv, inherits = TRUE) |>
  purrr::imap(function(data, nm) {
    data |>
      dplyr::rename(
        value    = dplyr::all_of(setdiff(names(data), col_common)),
        toxicant = .source_dir
      ) |>
      dplyr::mutate(value = extreme_remove_percentile_win(value))
  }) |>
  purrr::list_rbind()

nox_long <- caline1789_nox_1998_2002 |>
  dplyr::select(-unique_id) |>
  tidyr::pivot_longer(cols = dplyr::starts_with("nox_"), names_to = "date",
                      names_prefix = "nox_", values_to = "value") |>
  dplyr::mutate(toxicant = "nox",
                date  = lubridate::ymd(stringr::str_c(date, "-01-01")),
                value = extreme_remove_percentile_win(value)) |>
  dplyr::select(rand_id, date, toxicant, value)

exp_long_all <- dplyr::bind_rows(
  exp_long |> dplyr::select(rand_id, date, toxicant, value),
  nox_long
) |>
  dplyr::mutate(toxicant = stringr::str_to_lower(toxicant))

message("Daily exposure rows: ", nrow(exp_long_all), " across ",
        dplyr::n_distinct(exp_long_all$toxicant), " toxicants, ",
        min(lubridate::year(exp_long_all$date)), "-",
        max(lubridate::year(exp_long_all$date)))

## Table S1: mean exposure over 1998-2002, a period covered for every enrolled
## participant, averaged over the daily rows (read by 08-cohort_comparison.R)
exposure_1998_2002 <- exp_long_all |>
  dplyr::filter(lubridate::year(date) %in% 1998:2002,
                toxicant %in% stringr::str_remove(mixture_pollutants, "^exp_")) |>
  dplyr::group_by(rand_id = as.character(rand_id), toxicant) |>
  dplyr::summarise(value = mean(value, na.rm = TRUE), .groups = "drop") |>
  dplyr::mutate(toxicant = dplyr::recode(
    toxicant, benzene = "Benzene", butadiene = "Butadiene",
    chromium = "Chromium", lead = "Lead", nickel = "Nickel", no2 = "NO2",
    pm2.5 = "PM2.5"))

exp_year <- exp_long_all |>
  dplyr::mutate(year = lubridate::year(date)) |>
  dplyr::group_by(rand_id, toxicant, year) |>
  dplyr::summarize(value = mean(value, na.rm = TRUE), .groups = "drop")

message("Participant-toxicant-year rows: ", nrow(exp_year))

# Windowed averages ----------------------------------------------------------

## Sensitivity windows, in calendar years before the year of the draw; the
## 5-year primary window is rebuilt alongside them as a reference.
WINDOWS <- c(w3 = 3, w10 = 10)

WINDOW_REFERENCE <- c(w5 = 5)

ALL_POLLUTANTS <- stringr::str_remove(mixture_pollutants, "^exp_")

## Which pollutants each window can carry ------------------------------------
WINDOW_MIN_COVERAGE <- 80

specimen_coverage <- function(w) {
  exp_year |>
    dplyr::right_join(specimens, by = "rand_id",
                      relationship = "many-to-many") |>
    dplyr::mutate(blood_year = lubridate::year(blood_date)) |>
    dplyr::filter(year >= blood_year - w, year < blood_year) |>
    dplyr::distinct(rand_id, blood_date, toxicant) |>
    dplyr::count(toxicant, name = "n_with_data") |>
    dplyr::mutate(pct_with_data = round(100 * n_with_data / nrow(specimens), 1))
}

window_pollutant_coverage <- c(WINDOWS, WINDOW_REFERENCE) |>
  purrr::imap(function(w, tag){
    specimen_coverage(w) |>
      dplyr::filter(toxicant %in% ALL_POLLUTANTS) |>
      dplyr::right_join(tibble::tibble(toxicant = ALL_POLLUTANTS),
                        by = "toxicant") |>
      dplyr::mutate(
        n_with_data   = dplyr::coalesce(n_with_data, 0L),
        pct_with_data = dplyr::coalesce(pct_with_data, 0),
        window        = tag,
        window_years  = w,
        carried       = pct_with_data >= WINDOW_MIN_COVERAGE
      )
  }) |>
  purrr::list_rbind() |>
  dplyr::arrange(window_years, toxicant)

message("\nPollutant coverage by window (carried if >= ",
        WINDOW_MIN_COVERAGE, "% of specimens have an exposure year):")
print(window_pollutant_coverage |>
        dplyr::select(window, window_years, toxicant, pct_with_data, carried),
      n = 40)
rev_save_table(window_pollutant_coverage, "window_pollutant_coverage",
               "windows")

dropped <- window_pollutant_coverage |> dplyr::filter(!carried)
if (nrow(dropped) > 0) {
  message("\nDROPPED from their window's index for insufficient coverage:")
  dropped |>
    purrr::pwalk(function(toxicant, window, window_years, pct_with_data, ...){
      message("  ", window, " (", window_years, "-year): ", toxicant,
              " -- only ", pct_with_data, "% of specimens have any data")
    })
}

window_pollutants <- function(w) {
  window_pollutant_coverage |>
    dplyr::filter(window_years == w, carried) |>
    dplyr::pull(toxicant)
}

average_window <- function(w) {
  message("  window: ", w, " year(s); pollutants: ",
          paste(window_pollutants(w), collapse = ", "))

  exp_year |>
    dplyr::filter(toxicant %in% window_pollutants(w)) |>
    dplyr::right_join(specimens, by = "rand_id",
                      relationship = "many-to-many") |>
    dplyr::mutate(blood_year = lubridate::year(blood_date)) |>
    dplyr::filter(year >= blood_year - w, year < blood_year) |>
    dplyr::group_by(rand_id, blood_date, wave, toxicant) |>
    dplyr::summarize(avg_exp  = mean(value, na.rm = TRUE),
                     n_years  = dplyr::n(),
                     .groups  = "drop")
}

window_long <- c(WINDOWS, WINDOW_REFERENCE) |>
  purrr::imap(function(w, tag){
    average_window(w) |> dplyr::mutate(window = tag, window_years = w)
  }) |>
  purrr::list_rbind()

# Specimens with no exposure year in a window --------------------------------

window_missing <- c(WINDOWS, WINDOW_REFERENCE) |>
  purrr::imap(function(w, tag){
    tidyr::expand_grid(
      specimens |> dplyr::select(rand_id, blood_date),
      toxicant = window_pollutants(w)
    ) |>
      dplyr::anti_join(
        window_long |> dplyr::filter(window == tag) |>
          dplyr::select(rand_id, blood_date, toxicant),
        by = c("rand_id", "blood_date", "toxicant")
      ) |>
      dplyr::count(toxicant, name = "n_specimens_no_data") |>
      dplyr::mutate(window = tag, window_years = w,
                    pct = round(100 * n_specimens_no_data / nrow(specimens), 1))
  }) |>
  purrr::list_rbind()

if (nrow(window_missing) > 0) {
  message("\nSpecimens with NO exposure year in the window (these take the ",
          "NA -> 0 fill):")
  print(window_missing, n = 40)
} else {
  message("\nEvery specimen has at least one exposure year in every window.")
}
rev_save_table(window_missing, "window_missing", "windows")

# Wide exposure frames, one per window ---------------------------------------

window_wide <- c(WINDOWS, WINDOW_REFERENCE) |>
  purrr::imap(function(w, tag){
    wide <- window_long |>
      dplyr::filter(window == tag) |>
      dplyr::select(rand_id, blood_date, wave, toxicant, avg_exp) |>
      tidyr::pivot_wider(names_from = toxicant, values_from = avg_exp,
                         names_prefix = "exp_")

    ## NA -> 0 fill, as in the primary pipeline
    specimens |>
      dplyr::select(rand_id, blood_date, wave) |>
      dplyr::left_join(wide, by = c("rand_id", "blood_date", "wave")) |>
      dplyr::mutate(dplyr::across(dplyr::starts_with("exp_"),
                                  ~ dplyr::if_else(is.na(.x), 0, .x)))
  })

# PC1 index per window -------------------------------------------------------

message("\n=== Unsupervised PC1 index per exposure window ===")

window_pca <- list(WINDOWS, names(WINDOWS)) |>
  purrr::pmap(function(w, tag){
    vars <- paste0("exp_", window_pollutants(w))
    message("  ", tag, " (", w, "-year, ", length(vars), " pollutants)")
    make_pca_index(window_wide[[tag]], vars,
                   name = paste0("comp_pca_all_", tag))
  }) |>
  purrr::set_names(names(WINDOWS))

window_pca_df <- window_pca |>
  purrr::map("composites") |>
  purrr::reduce(dplyr::full_join, by = c("rand_id", "blood_date"))

window_pca_loadings <- window_pca |>
  purrr::imap(function(obj, tag){
    tibble::tibble(
      window       = tag,
      window_years = unname(WINDOWS[[tag]]),
      n_pollutants = length(obj$vars),
      pollutant    = names(obj$loadings) |> stringr::str_remove("^exp_"),
      pc1_loading  = round(unname(obj$loadings), 4),
      pc1_pve      = round(unname(obj$pve[1]), 4)
    )
  }) |>
  purrr::list_rbind()

rev_save_table(window_pca_loadings, "window_pca_loadings", "windows")
print(window_pca_loadings, n = 40)

# Check the recomputed 5-year averages against 03-clean_data.R ----------------

stored_5yr <- air_toxicants_avg_list[["total"]][["all"]] |>
  dplyr::select(rand_id, blood_date,
                dplyr::all_of(paste0("exp_", window_pollutants(5)))) |>
  dplyr::distinct()

recheck <- window_wide[["w5"]] |>
  dplyr::inner_join(stored_5yr, by = c("rand_id", "blood_date"),
                    suffix = c("_new", "_stored"))

recheck_cor <- window_pollutants(5) |>
  purrr::set_names() |>
  purrr::map_dbl(function(p){
    stats::cor(recheck[[paste0("exp_", p, "_new")]],
               recheck[[paste0("exp_", p, "_stored")]],
               use = "pairwise.complete.obs")
  })

message("\n5-year reproduction check (recomputed vs stored, should be 1.000):")
message("  ", paste(names(recheck_cor), round(recheck_cor, 5),
                    sep = " = ", collapse = ", "))
if (any(recheck_cor < 0.999, na.rm = TRUE)) {
  warning("The recomputed 5-year exposures do not reproduce those of ",
          "scripts/stage1_data_preparation/03-clean_data.R.", call. = FALSE)
}

rev_save_table(
  tibble::tibble(pollutant = names(recheck_cor),
                 r_recomputed_vs_stored = round(unname(recheck_cor), 5)),
  "window_5yr_reproduction_check", "windows")

# The windowed pollutant columns, for 02-composites.R and 03-mwas.R ------------

window_exposure_df <- MWAS_WINDOWS |>
  purrr::map(function(tag){
    vars <- paste0("exp_", window_pollutants(WINDOWS[[tag]]))
    window_wide[[tag]] |>
      dplyr::select(rand_id, blood_date, dplyr::all_of(vars)) |>
      dplyr::rename_with(~ paste0(.x, "_", tag), dplyr::all_of(vars))
  }) |>
  purrr::reduce(dplyr::full_join, by = c("rand_id", "blood_date"))

message("\nWindowed pollutant columns carried downstream (",
        nrow(window_exposure_df), " specimens):")
message("  ", paste(setdiff(names(window_exposure_df),
                            c("rand_id", "blood_date")), collapse = ", "))

purrr::walk(MWAS_WINDOWS, function(tag){
  expected <- paste0(pollutants_for_window(tag), "_iqr")
  present  <- paste0(intersect(names(window_exposure_df),
                               pollutants_for_window(tag)), "_iqr")
  if (!setequal(expected, present)) {
    warning("Window ", tag, " carries ", length(present), " pollutant ",
            "columns but WINDOW_POLLUTANTS in analysis_functions.R expects ",
            length(expected), "; re-source analysis_functions.R after this script has saved ",
            "its loadings table.", call. = FALSE)
  }
})

# Save -----------------------------------------------------------------------

rev_dir("data", "processed")

save(window_pca_df, window_pca, window_pca_loadings, window_wide,
     window_exposure_df, window_missing, WINDOWS, exposure_1998_2002,
     file = rev_here("data", "processed", "exposure_windows_revision.RData"))

message("\nExposure window construction completed!")
message("  data  -> ", rev_here("data", "processed",
                                "exposure_windows_revision.RData"))
message("  tables-> ", rev_here("tables", "windows"))

#--------------------------------End of the code--------------------------------
