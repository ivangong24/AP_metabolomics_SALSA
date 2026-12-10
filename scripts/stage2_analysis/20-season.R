## ---------------------------
##
## Script name: 20-season.R
## Purpose of script: To refit the primary MWAS with season of blood draw as an
##                    additional
##                    covariate (Table S18), and to compute the share of
##                    draw-date
##                    variance explained by visit wave (Methods)
##
## Author: Yufan Gong
##
## Date Created: 2026-10-28
##
## Date Modified: 2026-12-09
##
## Copyright (c) Yufan Gong, 2026
## Email: ivangong@ucla.edu
##
## ---------------------------
##
## Notes: Produces, under revision_output/r2/tables/:
##        - mwas_pooled_season_annotated.xlsx: Rubin-pooled MWAS of the PC1
##          index with season of draw (Dec-Feb, Mar-May, Jun-Aug, Sep-Nov)
##          added to the primary covariates (Table S18, assembled by
##          21-supplement_tables.R);
##        - season.xlsx: R-squared of draw date on visit wave entered as a
##          linear term (92.2%, Methods), and agreement of the season-adjusted
##          refit with the primary results.
##        Reads: combined_data_list_revision.RData, the inputs listed in
##        sensitivity_functions.R, and the stored pooled results
##        mwas_pooled.xlsx (06-imputation.R).
##
## ---------------------------

source(here::here("scripts", "stage2_analysis", "sensitivity_functions.R"))

SEASONS <- c("Dec-Feb", "Mar-May", "Jun-Aug", "Sep-Nov")

analysis <- load_analysis() |>
  dplyr::mutate(
    season = lubridate::month(as.Date(blood_date)) |>
      dplyr::case_match(c(12, 1, 2) ~ SEASONS[1], 3:5 ~ SEASONS[2],
                        6:8 ~ SEASONS[3], 9:11 ~ SEASONS[4]) |>
      factor(levels = SEASONS))
stopifnot(!anyNA(analysis$season))

# 1. Draw-date variance explained by visit wave, as a linear term --------------

wave_r2 <- summary(stats::lm(as.numeric(as.Date(blood_date)) ~ wave,
                             data = analysis))$r.squared
message("\nDraw date ~ wave (linear): R2 = ", round(wave_r2, 4))

# 2. Primary model + season ----------------------------------------------------

inputs <- load_mwas_inputs()
imputed <- impute_covariates(analysis, EXPOSURE, inputs$raw_covars)

pooled_season <- fit_pooled(imputed, inputs, covars = c(COVARS, "season"))

summary_tbl <- compare_pooled(load_primary(), pooled_season,
                              "primary (ref) vs primary + season (alt)")
print(summary_tbl, width = Inf)

annotated <- annotate_pooled_table(pooled_season)

# Save -------------------------------------------------------------------------

writexl::write_xlsx(list(wave_r2 = tibble::tibble(model = "draw date ~ wave (linear)",
                                                  r_squared = wave_r2),
                         summary = summary_tbl),
                    file.path(OUT_DIR, "season.xlsx"))
writexl::write_xlsx(annotated, file.path(OUT_DIR, "mwas_pooled_season_annotated.xlsx"))

message("\nDone: 20-season.R")

#--------------------------------End of the code--------------------------------
