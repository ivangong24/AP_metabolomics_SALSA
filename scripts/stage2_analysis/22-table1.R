## ---------------------------
##
## Script name: 22-table1.R
## Purpose of script: To create Table 1 (participant characteristics by
##                    dementia/CIND status)
##
## Author: Yufan Gong
##
## Date Created: 2026-02-03
##
## Date Modified: 2026-12-09
##
## Copyright (c) Yufan Gong, 2026
## Email: ivangong@ucla.edu
##
## ---------------------------
##
## Notes: Produces Table 1, "Characteristics of participants with
##        metabolomics data by dementia/CIND status (N = 952)": an overall
##        column plus participants who remained cognitively intact (n = 811)
##        and those with prevalent or incident dementia/CIND (n = 141).
##        Reads salsa_clean_total from data/processed/salsa_clean.RData
##        (03-clean_data.R), one row per participant with metabolomics data, and
##        takes age, education, smoking, alcohol and physical activity from the
##        first of the m = 10 imputations saved by
##        scripts/stage2_analysis/06-imputation.R, so it runs after the revision
##        scripts.
##        Writes tables/table 1/table1_by_demcind.docx, table1_by_demcind.html
##        and table1_objects.RData.
##
## ---------------------------

# Load required packages -----------------------------------------------------

source(here::here("scripts", "stage1_data_preparation", "01-functions.R"))

# Load cleaned data ----------------------------------------------------------

load(here::here("data", "processed", "salsa_clean.RData"))

# Analysis dataset for Table 1 -----------------------------------------------

## Covariates with missing values are taken from the first of the m = 10
## participant-level imputations (scripts/stage2_analysis/06-imputation.R),
## whose rows follow the participant order of the analysis frame
load(here::here("revision_output", "data", "processed", "imputation_revision.RData"))
load(here::here("revision_output", "data", "processed",
                "combined_data_list_revision.RData"))
imputed_1 <- mice::complete(mids, 1) |>
  dplyr::mutate(rand_id = combined_data_list_revision[["total"]][["all"]][["covar"]] |>
                  dplyr::distinct(rand_id) |> dplyr::pull() |> as.character())
stopifnot(nrow(imputed_1) == nrow(mids$data))

## one row per participant with metabolomics data
table1_data <- salsa_clean_total |>
  dplyr::mutate(rand_id = as.character(rand_id)) |>
  dplyr::left_join(imputed_1 |>
                     dplyr::select(rand_id, blage_raw, edu_year_raw, mh62_raw,
                                   alcohol_raw, pa_raw),
                   by = "rand_id") |>
  dplyr::mutate(
    blage            = blage_raw,
    edu_year         = edu_year_raw,
    mh62             = factor(mh62_raw, levels = 1:3,
                              labels = c("Never smoker", "Former smoker",
                                         "Current smoker")),
    alcohol_drinking = factor(alcohol_raw, levels = 0:1,
                              labels = c("Never drinker", "Ever Drinker")),
    pa3_met_if_ca    = factor(pa_raw, levels = 1:0, labels = c("Low", "High"))) |>
  labelled::set_variable_labels(
    blage            = "Baseline age",
    edu_year         = "Years of education",
    mh62             = "Baseline Smoking status",
    alcohol_drinking = "Baseline Alcohol drinking status",
    pa3_met_if_ca    = "Baseline Physical activity status")
stopifnot(!anyNA(table1_data$blage), nrow(table1_data) == 952)

message("Sample size for Table 1: ", nrow(table1_data))


# Table 1: by dementia/CIND status -------------------------------------------

## demcind is ever dementia/CIND: prevalent at baseline or incident during
## follow-up
tbl1_by_demcind <- table1_data |>
  dplyr::select(
    # Demographics
    blage, gender, edu_year, mh62, alcohol_drinking, pa3_met_if_ca, nses,
    # Health outcomes
    demcind
  ) |>
  gtsummary::tbl_summary(
    by = demcind,
    type = list(
      all_continuous() ~ "continuous2",
      c(gender, mh62) ~ "categorical"
    ),
    statistic = list(
      all_continuous() ~ c("{mean} ({sd})", "{median} [{p25}, {p75}]"),
      all_categorical() ~ "{n} ({p}%)"
    ),
    digits = list(
      all_continuous() ~ 1,
      all_categorical() ~ c(0, 1)
    ),
    missing = "ifany",
    missing_text = "Missing"
  ) |>
  gtsummary::add_overall() |>
  gtsummary::modify_header(label = "**Characteristic**") |>
  gtsummary::modify_spanning_header(c("stat_1", "stat_2") ~ "**Dementia/CIND Status**") |>
  gtsummary::modify_caption("**Table 1. Characteristics by dementia/CIND status (N = {N})**") |>
  gtsummary::bold_labels()


# Convert to huxtable and flextable ------------------------------------------

tbl1_by_demcind_output <- table1(tbl1_by_demcind)


# Save tables ----------------------------------------------------------------

dir.create(here::here("tables", "table 1"), showWarnings = FALSE)

## Word
flextable::save_as_docx(
  tbl1_by_demcind_output$flex,
  path = here::here("tables", "table 1", "table1_by_demcind.docx")
)

## HTML
gtsummary::as_gt(tbl1_by_demcind) |>
  gt::gtsave(here::here("tables", "table 1", "table1_by_demcind.html"))

print(tbl1_by_demcind)

## R objects
save(tbl1_by_demcind, table1_data,
     file = here::here("tables", "table 1", "table1_objects.RData"))

message("\nTable 1 saved to tables/table 1/")

#--------------------------------End of the code--------------------------------
