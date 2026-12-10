## ---------------------------
##
## Script name: 08-cohort_comparison.R
## Purpose of script: To compare participants with and without metabolomics
##                    data (Table S1) and summarise the residential address
##                    records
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
## Notes: Produces, under revision_output/tables/cohort/:
##        - included_vs_excluded.xlsx and included_vs_excluded_exposure.xlsx:
##          the 952 participants with metabolomics versus the 837 without, on
##          baseline characteristics and on 1998-2002 mean residential
##          exposure (read by 21-supplement_tables.R for Table S1);
##        - included_vs_excluded_table.{docx,html}: the same comparison as a
##          formatted table (Table S1);
##        - residential_mobility.xlsx and address_coverage.xlsx: address
##          records, their calendar coverage and county changes (Methods).
##        Reads: salsa_clean.RData, the SALSA SAS extracts (baseline data,
##        physical activity / nSES, RUCA), the 1998-2002 exposure means in
##        exposure_windows_revision.RData (01-exposure_windows.R) and the
##        CALINE4 geocode file.
##
## ---------------------------

source(here::here("scripts", "stage1_data_preparation", "01-functions.R"))
source(here::here("scripts", "stage2_analysis", "analysis_functions.R"))

rev_announce("08-cohort_comparison.R")

lc <- function(d) dplyr::rename_all(d, stringr::str_to_lower)

# 1. Included versus excluded (Table S1) ---------------------------------------

load(here::here("data", "processed", "salsa_clean.RData"))

raw <- lc(haven::read_sas(here::here("data", "salsa", "original_salsa_data",
                                     "salsa_data_04212016.sas7bdat")))
pa  <- lc(haven::read_sas(here::here("data", "salsa", "original_salsa_data",
                                     "pa_nses_08042023.sas7bdat")))
ruca <- lc(haven::read_sas(here::here("data", "salsa", "original_salsa_data",
                                      "salsa_ruca_07102015.sas7bdat")))

included_ids <- unique(as.character(salsa_clean_total$rand_id))

full <- raw |>
  dplyr::transmute(
    rand_id = as.character(rand_id),
    age = blage, sex = gender, edu_year = ses3, smoking = mh62,
    demcind = demcind, dem = dem, cind = cind,
    dcst = dcst
  ) |>
  dplyr::left_join(pa |> dplyr::transmute(rand_id = as.character(rand_id),
                                          pa = pa3_met_if_ca,
                                          quin = quinyostct), by = "rand_id") |>
  dplyr::left_join(ruca |> dplyr::transmute(rand_id = as.character(rand_id),
                                            ruca_metro), by = "rand_id") |>
  dplyr::mutate(group = dplyr::if_else(rand_id %in% included_ids,
                                       "With metabolomics",
                                       "Without metabolomics"))

message("Cohort split: ", paste(names(table(full$group)), table(full$group),
                                sep = " = ", collapse = ", "))

smd <- function(x, g) {
  a <- x[g == "With metabolomics"]; b <- x[g == "Without metabolomics"]
  a <- a[!is.na(a)]; b <- b[!is.na(b)]
  if (length(a) < 2 || length(b) < 2) return(NA_real_)
  (mean(a) - mean(b)) /
    sqrt((stats::var(a) + stats::var(b)) / 2)
}

## pa = pa3_met_if_ca (1 = low physical activity, < 35 MET-hours/week);
## dcst = years from baseline to dementia/CIND diagnosis or censoring.
num_vars <- c(age = "age", edu_year = "edu_year", pa = "pa", dcst = "dcst")
cat_vars <- c(sex = "sex", smoking = "smoking", demcind = "demcind",
              ruca_metro = "ruca_metro", quin = "quin")

incl_num <- purrr::imap(num_vars, function(v, nm) {
  d <- full[[v]]
  tt <- suppressWarnings(stats::t.test(d ~ full$group))
  tibble::tibble(
    variable = nm, type = "numeric",
    with_metabolomics    = round(mean(d[full$group == "With metabolomics"],
                                      na.rm = TRUE), 2),
    without_metabolomics = round(mean(d[full$group == "Without metabolomics"],
                                      na.rm = TRUE), 2),
    smd = round(smd(d, full$group), 3),
    p_value = signif(tt$p.value, 3))
}) |> purrr::list_rbind()

incl_cat <- purrr::imap(cat_vars, function(v, nm) {
  tb <- table(full[[v]], full$group)
  if (nrow(tb) < 2 || ncol(tb) < 2) return(NULL)
  pv <- suppressWarnings(stats::chisq.test(tb)$p.value)
  pct <- round(100 * prop.table(tb, 2), 1)
  tibble::tibble(
    variable = paste0(nm, " [", rownames(tb), "]"), type = "categorical",
    with_metabolomics    = pct[, "With metabolomics"],
    without_metabolomics = pct[, "Without metabolomics"],
    smd = NA_real_, p_value = signif(pv, 3))
}) |> purrr::list_rbind()

included_vs_excluded <- dplyr::bind_rows(incl_num, incl_cat)
message("\nIncluded versus excluded:")
print(included_vs_excluded, n = 40)
rev_save_table(included_vs_excluded, "included_vs_excluded", "cohort")

## Exposure over 1998-2002, a window shared by both groups (built by
## 01-exposure_windows.R)
EXP_WINDOW      <- 1998:2002
exp_window_path <- rev_here("data", "processed", "exposure_windows_revision.RData")

if (file.exists(exp_window_path)) {
  exp_env <- new.env()
  load(exp_window_path, envir = exp_env)

  exposure_included <- exp_env$exposure_1998_2002 |>
    dplyr::mutate(included = rand_id %in% included_ids)

  exposure_compare <- exposure_included |>
    dplyr::group_by(toxicant) |>
    dplyr::group_modify(function(d, k) {
      a <- d$value[d$included]; b <- d$value[!d$included]
      tt <- stats::t.test(a, b)
      ## pooled SD for the SMD
      sp <- sqrt(((length(a) - 1) * stats::var(a) +
                  (length(b) - 1) * stats::var(b)) /
                 (length(a) + length(b) - 2))
      tibble::tibble(
        n_with = length(a), n_without = length(b),
        mean_with = mean(a), sd_with = stats::sd(a),
        mean_without = mean(b), sd_without = stats::sd(b),
        smd = round((mean(a) - mean(b)) / sp, 3),
        p_value = signif(tt$p.value, 3))
    }) |>
    dplyr::ungroup() |>
    dplyr::mutate(dplyr::across(dplyr::starts_with(c("mean_", "sd_")),
                                ~ signif(.x, 4)),
                  window = paste0(min(EXP_WINDOW), "-", max(EXP_WINDOW)),
                  .before = 1)

  message("\nExposure, included versus excluded (", min(EXP_WINDOW), "-",
          max(EXP_WINDOW), " mean at the address of record):")
  print(exposure_compare, n = 10)
  rev_save_table(exposure_compare, "included_vs_excluded_exposure", "cohort")
  rm(exp_env)
} else {
  warning("exposure_windows_revision.RData not found (run 01-exposure_windows.R first); ",
          "skipping the exposure comparison.",
          call. = FALSE)
}

# 1b. Formatted Table S1 -------------------------------------------------------

smd_numeric <- function(a, b) {
  a <- a[is.finite(a)]; b <- b[is.finite(b)]
  sp <- sqrt(((length(a) - 1) * stats::var(a) +
              (length(b) - 1) * stats::var(b)) /
             (length(a) + length(b) - 2))
  (mean(a) - mean(b)) / sp
}

smd_binary <- function(a, b) {
  p1 <- mean(a, na.rm = TRUE); p2 <- mean(b, na.rm = TRUE)
  (p1 - p2) / sqrt((p1 * (1 - p1) + p2 * (1 - p2)) / 2)
}

sel_base <- raw |>
  dplyr::transmute(
    rand_id = as.character(rand_id),
    age = as.numeric(blage), edu_year = as.numeric(ses3),
    followup = as.numeric(dcst),
    female = as.numeric(gender) == 2,
    current_smoker = as.numeric(mh62) == 3,
    former_smoker  = as.numeric(mh62) == 2,
    prevalent   = as.numeric(demcind) == 1 & as.numeric(dcyear) == 0,
    incident    = as.numeric(demcind) == 1 & as.numeric(dcyear) >  0) |>
  dplyr::left_join(
    pa |> dplyr::transmute(rand_id = as.character(rand_id),
                           ## pa3_met_if_ca = 1 is low activity
                           active = as.numeric(pa3_met_if_ca) == 0,
                           nses   = as.numeric(quinyostct)),
    by = "rand_id") |>
  dplyr::left_join(
    ruca |> dplyr::transmute(rand_id = as.character(rand_id),
                             urban = as.numeric(ruca_metro) == 1),
    by = "rand_id") |>
  dplyr::distinct(rand_id, .keep_all = TRUE) |>
  dplyr::mutate(included = rand_id %in% included_ids)

sel_table_data <- sel_base |>
  dplyr::transmute(
    Group = factor(dplyr::if_else(included, "With metabolomics",
                                  "Without metabolomics"),
                   levels = c("With metabolomics", "Without metabolomics")),
    `Age at baseline (years)`   = age,
    Sex                         = factor(dplyr::if_else(female, "Female", "Male")),
    `Education (years)`         = edu_year,
    `Smoking status`            = factor(dplyr::case_when(
                                    current_smoker ~ "Current",
                                    former_smoker  ~ "Former",
                                    TRUE           ~ "Never"),
                                    levels = c("Never", "Former", "Current")),
    `High physical activity`    = factor(dplyr::if_else(active, "Yes", "No"),
                                         levels = c("No", "Yes")),
    `Neighbourhood SES quintile` = nses,
    `Urban residence`           = factor(dplyr::if_else(urban, "Yes", "No"),
                                         levels = c("No", "Yes")),
    `Cognitive follow-up (years)` = followup,
    `Cognitive status`          = factor(dplyr::case_when(
                                    prevalent ~ "Prevalent case at baseline",
                                    incident  ~ "Incident case during follow-up",
                                    TRUE      ~ "Remained cognitively intact"),
                                    levels = c("Remained cognitively intact",
                                               "Incident case during follow-up",
                                               "Prevalent case at baseline")))

## the eight toxicants, one column each, joined on participant
if (exists("exposure_included")) {
  BUTADIENE_PPT_PER_PPB <- 1000

  exposure_wide <- exposure_included |>
    dplyr::mutate(
      value = dplyr::if_else(toxicant == "Butadiene",
                             value / BUTADIENE_PPT_PER_PPB, value),
      toxicant = dplyr::recode(
        toxicant,
        Benzene   = "Benzene (ppb)",
        Butadiene = "1,3-Butadiene (ppb)",
        Chromium  = "Chromium (\u00b5g/m\u00b3)",
        Lead      = "Lead (\u00b5g/m\u00b3)",
        Nickel    = "Nickel (\u00b5g/m\u00b3)",
        NO2       = "NO2 (ppb)",
        `PM2.5`   = "PM2.5 (\u00b5g/m\u00b3)",
        nox       = "NOx (ppb)")) |>
    dplyr::select(rand_id, toxicant, value) |>
    tidyr::pivot_wider(names_from = toxicant, values_from = value)

  sel_table_data <- sel_base |>
    dplyr::select(rand_id) |>
    dplyr::bind_cols(sel_table_data) |>
    dplyr::left_join(exposure_wide, by = "rand_id") |>
    dplyr::select(-rand_id)
}

smd_lookup <- names(sel_table_data) |>
  setdiff("Group") |>
  purrr::map(function(v) {
    x  <- sel_table_data[[v]]
    ok <- !is.na(x)
    g  <- sel_table_data$Group == "With metabolomics"
    if (is.numeric(x)) {
      tibble::tibble(variable = v, row_type = "label", label = v,
                     smd_value = smd_numeric(x[ok & g], x[ok & !g]))
    } else {
      levels(droplevels(factor(x))) |>
        purrr::map(function(lv) {
          ind <- as.numeric(x == lv)
          tibble::tibble(variable = v, row_type = "level", label = lv,
                         smd_value = smd_binary(ind[ok & g], ind[ok & !g]))
        }) |>
        purrr::list_rbind()
    }
  }) |>
  purrr::list_rbind() |>
  dplyr::mutate(smd = gtsummary::style_number(smd_value, digits = 3)) |>
  dplyr::select(-smd_value)

included_vs_excluded_tbl <- sel_table_data |>
  gtsummary::tbl_summary(
    by = Group,
    type = list(gtsummary::all_continuous()  ~ "continuous",
                gtsummary::all_categorical() ~ "categorical"),
    statistic = list(gtsummary::all_continuous()  ~ "{mean} ({sd})",
                     gtsummary::all_categorical() ~ "{n} ({p}%)"),
    digits = list(gtsummary::all_continuous()  ~ 2,
                  gtsummary::all_categorical() ~ c(0, 1),
                  dplyr::any_of(c("Chromium (\u00b5g/m\u00b3)",
                                  "Lead (\u00b5g/m\u00b3)",
                                  "Nickel (\u00b5g/m\u00b3)")) ~
                    function(x) formatC(x, format = "e", digits = 2),
                  dplyr::any_of("Benzene (ppb)") ~ 3),
    missing = "ifany", missing_text = "Missing") |>
  gtsummary::modify_table_body(function(tb) {
    tb |>
      dplyr::left_join(smd_lookup, by = c("variable", "row_type", "label")) |>
      dplyr::relocate(smd, .after = dplyr::last_col())
  }) |>
  gtsummary::modify_header(
    label = "**Characteristic**",
    smd   = "**SMD**") |>
  gtsummary::modify_column_alignment(columns = smd, align = "right") |>
  gtsummary::modify_caption(paste0(
    "**Table S1. Selection into the plasma metabolomics subsample: ",
    "participants with (N = 952) and without (N = 837) an assayed plasma ",
    "specimen, of 1,789 enrolled in SALSA.** Air toxicants are the mean ",
    "concentration over 1998-2002 at the participant's address of record, ",
    "a window identical for both groups. SMD = standardised mean difference ",
    "(with metabolomics minus without); |SMD| < 0.1 is conventionally ",
    "regarded as negligible imbalance. No p-values are reported: with 1,789 ",
    "participants a difference of no practical size reaches significance.")) |>
  gtsummary::bold_labels()

rev_dir("tables", "cohort")
included_vs_excluded_tbl |>
  gtsummary::as_flex_table() |>
  flextable::save_as_docx(
    path = rev_here("tables", "cohort", "included_vs_excluded_table.docx"))

included_vs_excluded_tbl |>
  gtsummary::as_gt() |>
  gt::gtsave(rev_here("tables", "cohort", "included_vs_excluded_table.html"))

message("\nIncluded versus excluded, gtsummary table:")
print(included_vs_excluded_tbl)

# 2. Residential address records ----------------------------------------------

geo <- readxl::read_excel(
  here::here("data", "caline", "salsa_CALINE4_11032016_JW",
             "Salsa_geocode_unique_CA.xlsx")) |>
  dplyr::mutate(rand_id = as.character(rand_ID))

mobility <- geo |>
  dplyr::group_by(rand_id) |>
  dplyr::summarise(n_records = dplyr::n(),
                   n_counties = dplyr::n_distinct(County),
                   first_year = min(Year, na.rm = TRUE),
                   last_year  = max(Year, na.rm = TRUE),
                   .groups = "drop") |>
  dplyr::mutate(moved = n_counties > 1,
                in_metabolomics = rand_id %in% included_ids)

mobility_summary <- mobility |>
  dplyr::group_by(cohort = dplyr::if_else(in_metabolomics,
                                          "With metabolomics", "Without metabolomics")) |>
  dplyr::summarise(
    n_participants = dplyr::n(),
    n_with_multiple_records = sum(n_records > 1),
    median_records = stats::median(n_records),
    max_records = max(n_records),
    n_changed_county = sum(moved),
    pct_changed_county_of_those_with_multiple =
      round(100 * sum(moved) / pmax(sum(n_records > 1), 1), 1),
    .groups = "drop")

## the same over the whole geocoded file
mobility_overall <- tibble::tibble(
  cohort = "All geocoded participants",
  n_participants = nrow(mobility),
  n_with_multiple_records = sum(mobility$n_records > 1),
  median_records = stats::median(mobility$n_records),
  max_records = max(mobility$n_records),
  n_changed_county = sum(mobility$moved),
  pct_changed_county_of_those_with_multiple =
    round(100 * sum(mobility$moved) / sum(mobility$n_records > 1), 1))

mobility_summary <- dplyr::bind_rows(mobility_summary, mobility_overall)
message("\nResidential mobility (county change is a LOWER BOUND on moving; ",
        "this file carries no stable address key or coordinates):")
print(mobility_summary)
rev_save_table(mobility_summary, "residential_mobility", "cohort")

## Temporal coverage of the address records
coverage <- geo |>
  dplyr::summarise(first_year = min(Year, na.rm = TRUE),
                   last_year  = max(Year, na.rm = TRUE),
                   n_records  = dplyr::n(),
                   n_participants = dplyr::n_distinct(rand_id))
message("\nAddress record coverage: ", coverage$first_year, "-",
        coverage$last_year, " (", coverage$n_records, " records, ",
        coverage$n_participants, " participants)")
rev_save_table(coverage, "address_coverage", "cohort")

message("\nCohort and exposure checks complete -> ",
        rev_here("tables", "cohort"))

#--------------------------------End of the code--------------------------------
