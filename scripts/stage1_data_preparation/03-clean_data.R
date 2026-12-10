## ---------------------------
##
## Script name: 03-clean_data.R
## Purpose of script: To build the analytic cohort, the specimen-level
##                    exposure averages, the covariate frames, and the
##                    unsupervised PC1 air toxicant index
##
## Author: Yufan Gong
##
## Date Created: 2025-11-12
##
## Date Modified: 2026-12-09
##
## Copyright (c) Yufan Gong, 2025
## Email: ivangong@ucla.edu
##
## ---------------------------
##
## Notes: Reads the raw cohort, exposure, CALINE4, linkage and metabolomics
##        files through 02-load_data.R.
##        Saves to data/processed/:
##          - salsa_clean.RData: participant-level cohort (salsa_clean_total,
##            the 952 participants with metabolomics data), the incident cohort
##            with diagnosis timing (salsa_clean_cox), specimen-level frames and
##            the specimen-to-draw-date links (salsa_blood_date_c18,
##            salsa_blood_date_hilic)
##          - air_toxicants_exposure.RData: five-year exposure averages
##          - combined_data_list_new.RData: specimen-level analysis frames
##            (covariates, raw and IQR-scaled pollutants, PC1 index) by
##            population (all, no demcind, demcind) and covariate set
##          - covar_matrices.RData: covariate frames by platform
##          - metabolomics_met_link.RData: feature-name links for annotation
##        These objects feed Table 1 (22-table1.R), 04-annotation.R and
##        the scripts under scripts/revision/.
##
## ---------------------------

# Load required packages -----------------------------------------------------

source(here::here("scripts", "stage1_data_preparation", "01-functions.R"))

# Load raw data --------------------------------------------------------------

source(here::here("scripts", "stage1_data_preparation", "02-load_data.R"))

# Clean the SALSA cohort data ------------------------------------------------
{
  salsa_clean_total <- salsa_data_04212016 |>
    dplyr::left_join(pa_nses_08042023, by = "rand_id") |>
    dplyr::left_join(salsa_ruca_07102015, by = "rand_id") |>
    dplyr::select(rand_id, bl_date, enrollment, birth_date,
                  gender, blage, ageatcind, ageatdem, ageatdc,
                  ses3, dem, cind, demcind,
                  mh62, mh65, mh66, mh67, finalapoe,
                  pa3_met_if_ca, quinyostct, county, ruca_metro) |>
    dplyr::rename(
      edu_year = ses3
    ) |>
    dplyr::mutate(
      bl_date = if_else(is.na(bl_date), enrollment, bl_date),
      bl_date = lubridate::ymd(bl_date),
      alcohol_drinking = case_when(
        mh65 == 1 | mh66 == 1 | mh67 == 1 ~ 1,
        mh65 == 0 & mh66 == 0 & mh67 == 0 ~ 0,
        TRUE ~ NA
      ),
      nses = case_when(
        quinyostct %in% c(1, "1") ~ 1,
        quinyostct %in% c(2, "2") ~ 2,
        quinyostct %in% c(3, "3") ~ 3,
        quinyostct %in% c(4, "4", 5, "5") ~ 4
      ),
      apoe = case_when(
        finalapoe %in% c(1, 3, "1", "3") ~ "Non Apoe4 carrier",
        finalapoe %in% c(2, 4, 5, "2", "4", "5") ~ "Apoe4 carrier",
        TRUE ~ NA_character_
      )) |>
    dplyr::select(-c(mh65, mh66, mh67)) |>
    # Single imputation of missing baseline covariates by predictive mean
    # matching on all 1,789 enrolled participants (first completed dataset).
    # These values are used for Table 1 and the covariate frames below.
    mice::mice(m = 5, maxit = 50, method = "pmm", seed = 42) |>
    mice::complete(1) |>
    dplyr::left_join(salsa_id, by = "rand_id") |>
    # restrict to the 952 participants with metabolomics data; before
    # imputation, 2 of them missed baseline age, 6 education, 8 smoking
    # status, 41 physical activity and 8 alcohol drinking
    dplyr::filter(
      id %in% salsa_mapping_c18neg_surveylinked_03jun2025$id |
        id %in% salsa_mapping_hilicpos_surveylinked_03jun2025$id) |>
    # join the follow-up visit dates, diagnosis timing and visit-level
    # measurements back
    dplyr::left_join(salsa_data_04212016 |>
                       dplyr::select(rand_id, dyear, dcyear, dcst, demst,
                                     contains("mse3"),
                                     ends_with("date"), ends_with("diab"),
                                     ends_with("bmi"), ends_with("age"),
                                     ends_with("weight"), ends_with("height")
                                     ) |>
                       dplyr::select(-matches("sa|bl_date|birth_date|blage")),
                     by = "rand_id") |>
    dplyr::mutate(mse3_ultimate = coalesce(fv6_mse3_new, fv5_mse3_new,
                                           fv4_mse3_new, fv3_mse3_new,
                                           av1_mse3_new, bl_mse3_new)
    ) |>
    # convert weight from lbs to kg and height from inches to cm,
    # and calculate BMI for each visit
    dplyr::mutate(
      across(ends_with("weight"), ~ .x * 0.45359237, .names = "{.col}_kg"),
      across(ends_with("height"), ~ .x * 2.54, .names = "{.col}_cm")) |>
    dplyr::mutate(
      bl_bmi_new = bl_weight_kg / (bl_height_cm/100)^2,
      av1_bmi_new = av1_weight_kg / (av1_height_cm/100)^2,
      fv3_bmi_new = fv3_weight_kg / (fv3_height_cm/100)^2,
      fv4_bmi_new = fv4_weight_kg / (fv4_height_cm/100)^2,
      fv5_bmi_new = fv5_weight_kg / (fv5_height_cm/100)^2,
      fv6_bmi_new = fv6_weight_kg / (fv6_height_cm/100)^2,
      bmi_ultimate = coalesce(fv6_weight_kg, fv5_weight_kg, fv4_weight_kg,
                              fv3_weight_kg, av1_weight_kg, bl_weight_kg) /
        (coalesce(fv6_height_cm, fv5_height_cm, fv4_height_cm,
                  fv3_height_cm, av1_height_cm, bl_height_cm)/100)^2
    ) |>
    set_variable_labels(
      mh62 = "Baseline Smoking status",
      bl_date = "Baseline visit date",
      county = "County of residence",
      alcohol_drinking = "Baseline Alcohol drinking status",
      nses = "Neighborhood socioeconomic status",
      apoe = "Apoe4 carrier status",
      pa3_met_if_ca = "Baseline Physical activity status",
      ruca_metro = "Urban Residence",
      edu_year = "Years of education",
      gender = "Gender",
      blage = "Baseline age",
      ageatcind = "Age at CIND diagnosis",
      ageatdem = "Age at dementia diagnosis",
      ageatdc = "Age at dementia/CIND",
      cind = "Cognitive impairment no dementia (CIND)",
      demcind = "Dementia or CIND",
      enrollment = "Enrollment date"
    ) |>
    set_value_labels(
      gender = c("Male" = 1, "Female" = 2),
      mh62 = c("Never smoker" = 1, "Former smoker" = 2, "Current smoker" = 3),
      alcohol_drinking = c("Never drinker" = 0, "Ever Drinker" = 1),
      ## 1 = below 35 MET-hours/week (low activity)
      pa3_met_if_ca = c("High" = 0, "Low" = 1),
      nses = c("Low" = 1, "Low-Middle" = 2, "Middle" = 3, "Middle-High" = 4),
      ruca_metro = c("Rural" = 0, "Urban" = 1),
      demcind = c("No Dementia/CIND" = 0, "Dementia/CIND" = 1),
      cind = c("No CIND" = 0, "CIND" = 1)
    ) |>
    modify_if(is.labelled, to_factor)

  # Participants free of dementia/CIND at baseline with at least one
  # follow-up visit. Its diagnosis timing (dcst) separates prevalent from
  # incident cases (42 and 99) and flags specimens drawn after diagnosis.
  salsa_clean_cox <- salsa_clean_total |>
    # remove participants with dementia/CIND at baseline, n = 42
    dplyr::filter(!(demcind == "Dementia/CIND" & dcyear == 0)) |>
    # remove participants without follow-up, n = 2
    dplyr::filter(!(dplyr::if_all(av1_date:fv6_date, is.na)))

}

# Process metabolomic data ------------------------------------------------

## clean the specimen linkage files

salsa_mapping_list <- ls(envir = .GlobalEnv, all.names = TRUE) |>
  keep(~ str_detect(.x, regex("salsa_mapping", ignore_case = TRUE))) |>
  discard(~ str_detect(.x, regex("list",ignore_case = TRUE))) |>
  keep(~ exists(.x, envir = .GlobalEnv, inherits = TRUE)) |>
  mget(envir = .GlobalEnv, inherits = TRUE) |>
  (\(x) x[order(names(x))])()

salsa_mapping_list |>
  purrr::map(function(data){
    data |>
      dplyr::mutate(file.name_new = str_c(file.name, "mzXML", sep = ".")) |>
      dplyr::mutate(file.name_new = str_to_lower(file.name_new))
  }) |>
  purrr::set_names(names(salsa_mapping_list)) |>
  list2env(envir = .GlobalEnv)

## link feature names at 4-decimal and 1-decimal retention-time precision

list(raw_mzcalibrated_untargeted_mediansummarized_featuretable_c18neg,
     raw_mzcalibrated_untargeted_mediansummarized_featuretable_hilicpos) |>
  purrr::map(function(data){
    data |>
      dplyr::mutate(met_new = str_c("mz_rt", round(mz, 4),
                                    round(time, 4), sep = "_"),
                    met = str_c("mz_rt", round(mz, 4),
                                round(time, 1), sep = "_")) |>
      select(met, met_new)
  }) |>
  purrr::set_names("met_c18", "met_hilic") |>
  list2env(envir = .GlobalEnv)


## clean air toxicants exposure data

### CALINE4 NOx, model years 1998-2002, in long format

nox <- caline1789_nox_1998_2002 |>
  select(-unique_id) |>
  tidyr::pivot_longer(
    cols = starts_with("nox_"),
    names_to = "date",
    names_prefix = "nox_",
    values_to = "nox"
  ) |>
  dplyr::mutate(
    .source_dir = "nox",
    date = lubridate::ymd(
      stringr::str_c(date, "-01-01")
    )
  )

### five-year average exposure preceding each blood draw
{
  # assign each specimen its blood-draw date from the visit wave
  list(salsa_mapping_c18neg_surveylinked_03jun2025,
       salsa_mapping_hilicpos_surveylinked_03jun2025) |>
    purrr::map(function(data){
      data |>
        dplyr::left_join(salsa_clean_total |>
                    select(rand_id, id, ends_with("date")), by = "id") |>
        dplyr::mutate(blood_date = case_when(
          wave == 0 ~ bl_date,
          wave == 1 ~ av1_date,
          wave == 2 ~ fv2_date,
          wave == 3 ~ fv3_date,
          wave == 4 ~ fv4_date,
          wave == 5 ~ fv5_date,
          wave == 6 ~ fv6_date,
          TRUE ~ NA_Date_
        ))
    }) |>
    purrr::set_names("salsa_blood_date_c18", "salsa_blood_date_hilic") |>
    list2env(.GlobalEnv)

   # merge the draw dates into the cohort data (one row per specimen) and
   # derive age, BMI, diabetes status and 3MSE at each blood draw

   list(salsa_blood_date_c18, salsa_blood_date_hilic) |>
     purrr::map(function(data){
       list(salsa_clean_total) |>
         purrr::map(function(df){
           df |>
             dplyr::left_join(data |>
                                dplyr::select(rand_id, file.name_new,
                                              blood_date, batch, wave),
                              by = "rand_id") |>
             dplyr::mutate(
               final_diab_status = dplyr::coalesce(fv6_diab, fv5_diab, fv4_diab,
                                                   fv3_diab, fv2_diab, av1_diab,
                                                   diab),
               bmi_at_blooddraw = dplyr::case_when(
                 blood_date == bl_date ~ bl_bmi,
                 blood_date == av1_date ~ dplyr::coalesce(av1_bmi, bl_bmi),
                 blood_date == fv2_date ~ dplyr::coalesce(av1_bmi, bl_bmi),
                 blood_date == fv3_date ~ dplyr::coalesce(fv3_bmi, av1_bmi,
                                                          bl_bmi),
                 blood_date == fv4_date ~ dplyr::coalesce(fv4_bmi, fv3_bmi,
                                                          av1_bmi, bl_bmi),
                 blood_date == fv5_date ~ dplyr::coalesce(fv5_bmi, fv4_bmi,
                                                          fv3_bmi, av1_bmi,
                                                          bl_bmi),
                 blood_date == fv6_date ~ dplyr::coalesce(fv6_bmi, fv5_bmi,
                                                          fv4_bmi, fv3_bmi,
                                                          av1_bmi, bl_bmi),
                 TRUE ~ NA
               ),
               bmi_at_blooddraw = dplyr::if_else(
                 is.na(bmi_at_blooddraw),
                 bmi_ultimate, bmi_at_blooddraw),
               diab_at_blooddraw = dplyr::case_when(
                 blood_date == bl_date ~ diab,
                 blood_date == av1_date ~ av1_diab,
                 blood_date == fv2_date ~ fv2_diab,
                 blood_date == fv3_date ~ fv3_diab,
                 blood_date == fv4_date ~ fv4_diab,
                 blood_date == fv5_date ~ fv5_diab,
                 blood_date == fv6_date ~ fv6_diab,
                 TRUE ~ NA
               ),
               diab_at_blooddraw = dplyr::if_else(
                 is.na(diab_at_blooddraw),
                 final_diab_status, diab_at_blooddraw),
               mse3_at_blooddraw = dplyr::case_when(
                 blood_date == bl_date ~ bl_mse3_new,
                 blood_date == av1_date ~ coalesce(av1_mse3_new, bl_mse3_new),
                 blood_date == fv2_date ~ coalesce(fv2_mse3_new, av1_mse3_new,
                                                   bl_mse3_new),
                 blood_date == fv3_date ~ coalesce(fv3_mse3_new, fv2_mse3_new,
                                                   av1_mse3_new, bl_mse3_new),
                 blood_date == fv4_date ~ coalesce(fv4_mse3_new, fv3_mse3_new,
                                                   fv2_mse3_new, av1_mse3_new,
                                                   bl_mse3_new),
                 blood_date == fv5_date ~ coalesce(fv5_mse3_new, fv4_mse3_new,
                                                   fv3_mse3_new, fv2_mse3_new,
                                                   av1_mse3_new, bl_mse3_new),
                 blood_date == fv6_date ~ coalesce(fv6_mse3_new, fv5_mse3_new,
                                                   fv4_mse3_new, fv3_mse3_new,
                                                   fv2_mse3_new, av1_mse3_new,
                                                   bl_mse3_new),
                 TRUE ~ NA
               ),
               mse3_at_blooddraw = dplyr::if_else(
                 is.na(mse3_at_blooddraw),
                 mse3_ultimate, mse3_at_blooddraw),
               age_at_blooddraw = dplyr::case_when(
                 blood_date == bl_date ~ blage,
                 blood_date == av1_date ~ av1age,
                 blood_date == fv2_date ~ fv2age,
                 blood_date == fv3_date ~ fv3age,
                 blood_date == fv4_date ~ fv4age,
                 blood_date == fv5_date ~ fv5age,
                 blood_date == fv6_date ~ fv6age,
                 TRUE ~ NA
               ),
             ) |>
             dplyr::select(-starts_with("av"), -starts_with("fv"),
                           -starts_with("bl_"),
                           -c(diab, blage, bl_date, dyear, dcyear)) |>
             # one participant has no BMI or diabetes record at any visit;
             # assign the sample median
             dplyr::mutate(
               bmi_at_blooddraw = dplyr::if_else(
                 rand_id == "296898", median(bmi_at_blooddraw, na.rm = TRUE),
                 bmi_at_blooddraw),
               diab_at_blooddraw = dplyr::if_else(
                 rand_id == "296898",
                 median(diab_at_blooddraw, na.rm = TRUE),
                 diab_at_blooddraw),
               bmi_ultimate = dplyr::if_else(
                 rand_id == "296898",
                 median(bmi_ultimate, na.rm = TRUE),
                 bmi_ultimate),
               final_diab_status = dplyr::if_else(
                 rand_id == "296898",
                 median(final_diab_status, na.rm = TRUE),
                 final_diab_status))
         })

     }) |>
     purrr::set_names("salsa_clean_long_list_c18",
                      "salsa_clean_long_list_hilic") |>
     list2env(.GlobalEnv)

   # one specimen-level frame for all participants, and one per
   # dementia/CIND stratum

   salsa_clean_new_list <- salsa_clean_long_list_c18 |>
     purrr::map(function(data){
       total <- data |>
         dplyr::select(-c(file.name_new)) |>
         dplyr::relocate(blood_date, .after = rand_id) |>
         dplyr::relocate(lastdate, .after = enrollment) |>
         dplyr::distinct()

       stratified <- total |>
         group_by(demcind) |>
         group_split()

       combined <- c(list(total), stratified) |>
         set_names("all", "no demcind", "demcind")
     }) |>
     set_names("total")

  col_common <- quote_all(rand_id, date, .source_dir)

  exp_data_names_new <- c(exp_data_names, "nox")


  # parallel plan for the exposure averaging; allow globals up to 8 GB
  future::plan(future::multisession,
               workers = max(1, future::availableCores() - 1))
  progressr::handlers(global = TRUE)
  progressr::handlers("txtprogressbar")
  options(future.globals.maxSize = 8000 * 1024^2)
  system.time({

    # 1) exposure object names
    exp_pattern <- stringr::regex(stringr::str_c(exp_data_names_new, collapse = "|"),
                                  ignore_case = TRUE)

    drop_pattern <- stringr::regex("caline|final", ignore_case = TRUE)

    exp_obj_names <- ls(envir = .GlobalEnv, all.names = TRUE) |>
      purrr::keep(~ stringr::str_detect(.x, exp_pattern)) |>
      purrr::discard(~ stringr::str_detect(.x, drop_pattern)) |>
      purrr::keep(~ exists(.x, envir = .GlobalEnv, inherits = TRUE)) |>
      sort()

    # 2) exposure objects as a named list
    exp_obj_list <- mget(exp_obj_names, envir = .GlobalEnv, inherits = TRUE)

    # 3) one long table of annual values (value, toxicant), each pollutant
    #    winsorized at its 99th percentile across all participant-years
    exp_long <- exp_obj_list |>
      purrr::imap(function(data, nm) {
        data |>
          dplyr::rename(
            value = dplyr::all_of(setdiff(names(data), col_common)),
            toxicant = .source_dir
          ) |>
          dplyr::mutate(value = extreme_remove_percentile_win(value))
      }) |>
      purrr::list_rbind()

    # average each pollutant over the five calendar years preceding the
    # draw year (e.g., 1999-2003 for a 2004 draw)
    process_one <- function(salsa_data) {
      exp_long |>
        dplyr::right_join(
          salsa_data |> dplyr::select(rand_id, id, blood_date, wave),
          by = "rand_id"
        ) |>
        dplyr::mutate(
          blood_year = lubridate::year(blood_date),
          year = lubridate::year(date)
        ) |>
        dplyr::filter(year >= blood_year - 5, year < blood_year) |>
        dplyr::group_by(rand_id, year, blood_date, wave, toxicant) |>
        dplyr::summarize(value = mean(value, na.rm = TRUE), .groups = "drop") |>
        dplyr::group_by(rand_id, blood_date, wave, toxicant) |>
        dplyr::summarize(avg_exp = mean(value, na.rm = TRUE),
                         .groups = "drop") |>
        tidyr::pivot_wider(
          names_from = toxicant,
          values_from = avg_exp,
          names_prefix = "exp_"
        ) |>
        # no model year inside the window (CALINE4 NOx for the 16 draws in
        # 1998, window 1993-1997) is set to 0
        dplyr::mutate(across(starts_with("exp_"),
                             ~ if_else(is.na(.x), 0, .x))) |>
        dplyr::rename_all(stringr::str_to_lower) |>
        dplyr::left_join(
          salsa_data |> dplyr::select(rand_id, blood_date, batch, wave),
          by = c("rand_id", "blood_date", "wave")
        ) |>
        dplyr::relocate(batch, .after = wave)
    }

    # 4) run over the population frames in parallel
    air_toxicants_avg_list <-
      progressr::with_progress({
        total <- sum(purrr::map_int(salsa_clean_new_list, length))
        p <- progressr::progressor(steps = total)

        purrr::map(salsa_clean_new_list, function(dflist) {
          furrr::future_map(
            dflist,
            ~ { p(); process_one(.x) },
            .options = furrr::furrr_options(seed = TRUE)
          )
        })
      })

  })


  air_toxicants_avg_iqr_list <- air_toxicants_avg_list |>
    purrr::map(function(dflist){
      dflist |>
        purrr::map(function(data){
          data |>
            dplyr::mutate(
              across(starts_with("exp_"),
                     ~ as.numeric(.x) / IQR(.x, na.rm = TRUE),
                     .names = "{.col}_iqr"))
        })
    })

}

# Define covariates ----------------------------------------------------------

# Columns carried into each analysis frame: the primary set and the
# sensitivity set. demcind is carried for stratification and batch for
# reference; the MWAS model formulas are set in
# scripts/stage2_analysis/analysis_functions.R.

covar_list <- list(
  covar = quote_all(age_at_blooddraw, gender, edu_year, mh62,
                    ruca_metro, nses,
                    wave, batch, demcind),

  covar_sen = quote_all(age_at_blooddraw, gender, edu_year, mh62,
                        ruca_metro, nses,
                        alcohol_drinking, pa3_met_if_ca,
                        bmi_at_blooddraw, diab_at_blooddraw,
                        wave, batch, demcind)

)


# Prepare covariate matrices -------------------------------------------------

# one frame per specimen with a processed feature profile, by platform,
# population and covariate set

list(
  list(salsa_clean_long_list_c18, salsa_clean_long_list_hilic),
  list(salsa_mapping_c18neg_surveylinked_03jun2025,
       salsa_mapping_hilicpos_surveylinked_03jun2025),
  list(med_c18_raw_combat_processed, med_hil_raw_combat_processed)
) |>
  purrr::pmap(function(datalist, data1, data2){
    list(salsa_clean_new_list, datalist) |>
      purrr::pmap(function(dflist, salsa_data){
        dflist |>
          purrr::map(function(data){
            covar_list |>
              purrr::map(function(covars){
                data |>
                  dplyr::left_join(salsa_data |>
                                     dplyr::select(rand_id, id,
                                                   blood_date, file.name_new),
                                   by = c("rand_id", "id", "blood_date")) |>
                  dplyr::inner_join(
                    data1 |>
                      dplyr::select(-c(wave, batch)) |>
                      dplyr::rename_all(str_to_lower),
                    by = c("id", "file.name_new")) |>
                  dplyr::select(file.name_new, rand_id, blood_date,
                                all_of(covars)) |>
                  dplyr::filter(file.name_new %in% colnames(data2)) |>
                  tibble::column_to_rownames(var = "file.name_new")
              })
          })
      })
  }) |>
  set_names("covar_list_c18", "covar_list_hilic") |>
  list2env(.GlobalEnv)

# Analysis frames: covariates plus pollutants --------------------------------

## the eight pollutants
exp_vars <- air_toxicants_avg_list[["total"]][["all"]] |>
  dplyr::select(starts_with("exp_")) |>
  dplyr::select(-matches("o3|zinc")) |>
  names()

combined_data_list <- list(covar_list_c18, air_toxicants_avg_list) |>
  purrr::pmap(function(covar_datalist, exp_datalist){
    list(covar_datalist, exp_datalist) |>
      purrr::pmap(function(covar_df_list, exp_df){
        covar_df_list |>
           purrr::map(function(covar_df){
             covar_df |>
               dplyr::left_join(exp_df |>
                                  dplyr::select(rand_id, blood_date,
                                                all_of(exp_vars)),
                                by = c("rand_id", "blood_date"))
           })
      })
  })


# PC1 air toxicant index -----------------------------------------------------
#
# First principal component of the standardized quartile-score matrix of the
# eight pollutants. Quartile scores (0-3) are cut within the analytic sample
# of specimens. The sign is set so that most loadings are positive, i.e.
# higher scores mean higher overall exposure.

pca_composite_list <- list(
  all     = exp_vars
) |>
  purrr::map(function(exp_list) {
    dat <- combined_data_list[["total"]][["all"]][["covar"]] |>
      dplyr::select(rand_id, blood_date, all_of(exp_list)) |>
      tidyr::drop_na()

    # quartile-score each pollutant (0, 1, 2, 3)
    dat_q <- dat |>
      dplyr::mutate(
        across(all_of(exp_list),
               ~ as.integer(cut(.x,
                                breaks = quantile(.x, probs = 0:4 / 4, na.rm = TRUE),
                                include.lowest = TRUE, labels = FALSE)) - 1L)
      )

    # PCA on the quartile-scored matrix (centered and scaled)
    pca_fit <- prcomp(dat_q[exp_list], center = TRUE, scale. = TRUE)

    # proportion of variance explained by PC1
    pve <- summary(pca_fit)$importance[2, 1]
    message("PCA on ", length(exp_list), " pollutants: PC1 explains ",
            round(pve * 100, 1), "% of variance")

    # flip the sign so that most PC1 loadings are positive
    loadings_pc1 <- pca_fit$rotation[, 1]
    if (sum(loadings_pc1 < 0) > sum(loadings_pc1 > 0)) {
      pca_fit$x[, 1] <- -pca_fit$x[, 1]
      loadings_pc1   <- -loadings_pc1
      message("  -> PC1 sign flipped so majority of loadings are positive")
    }
    message("  PC1 loadings: ",
            paste(names(loadings_pc1), round(loadings_pc1, 3),
                  sep = "=", collapse = ", "))

    # specimen-level PC1 score
    comp_tbl <- dat |>
      dplyr::select(rand_id, blood_date) |>
      dplyr::mutate(comp_pca = as.numeric(pca_fit$x[, 1]))

    list(pca_fit = pca_fit, composites = comp_tbl,
         loadings = loadings_pc1, pve = pve)
  })

pca_df <- pca_composite_list[["all"]]$composites |>
  dplyr::select(rand_id, blood_date, comp_pca_all = comp_pca)

# PC1 is unsupervised, so the same scores apply to every covariate set
covar_set_names <- names(covar_list)
pca_df_list <- purrr::set_names(
  purrr::map(covar_set_names, ~ pca_df),
  covar_set_names
)


# Add IQR-scaled pollutants and the PC1 index --------------------------------

combined_data_list |>
  purrr::map(function(dflist){
    dflist |>
      purrr::map(function(datalist){
        list(datalist, pca_df_list) |>
          purrr::pmap(function(data, pca_df){
            data |>
              dplyr::mutate(
                across(all_of(exp_vars),
                       ~ as.numeric(.x) / IQR(.x, na.rm = TRUE),
                       .names = "{.col}_iqr")) |>
              dplyr::left_join(pca_df,
                               by = c("rand_id", "blood_date"))
          })
      })
  }) -> combined_data_list_new

air_toxicants_avg_list |>
  map(function(dflist){
    dflist |>
      map(function(data){
        pca_df_list |>
          purrr::map(function(pca_df){
            data |>
              dplyr::mutate(
                across(all_of(exp_vars),
                       ~ as.numeric(.x) / IQR(.x, na.rm = TRUE),
                       .names = "{.col}_iqr")) |>
              dplyr::left_join(pca_df,
                               by = c("rand_id", "blood_date"))
          })
      })
  }) -> air_toxicants_avg_list_new


# Save cleaned data ----------------------------------------------------------

dir.create(here::here("data", "processed"),
           showWarnings = FALSE, recursive = TRUE)

save(salsa_clean_total, salsa_clean_cox, salsa_clean_new_list,
     salsa_clean_long_list_c18, salsa_clean_long_list_hilic,
     salsa_blood_date_c18, salsa_blood_date_hilic,
     file = here::here("data", "processed", "salsa_clean.RData"))

save(air_toxicants_avg_list, air_toxicants_avg_iqr_list,
     air_toxicants_avg_list_new,
     file = here::here("data", "processed", "air_toxicants_exposure.RData"))

save(combined_data_list_new, file = here::here("data", "processed",
                                               "combined_data_list_new.RData"))

save(covar_list_c18, covar_list_hilic,
     file = here::here("data", "processed", "covar_matrices.RData"))

save(met_c18, met_hilic,
     file = here::here("data", "processed", "metabolomics_met_link.RData"))

message("\nCleaned data saved to data/processed/")
message("  - salsa_clean.RData")
message("  - air_toxicants_exposure.RData")
message("  - combined_data_list_new.RData")
message("  - covar_matrices.RData")
message("  - metabolomics_met_link.RData")

#--------------------------------End of the code--------------------------------
