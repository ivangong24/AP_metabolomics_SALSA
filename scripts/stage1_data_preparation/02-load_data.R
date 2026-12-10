## ---------------------------
##
## Script name: 02-load_data.R
## Purpose of script: To load the raw input data into the workspace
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
## Notes: Sourced after 01-functions.R.
##        Reads every data file under data/exposure/AP_DATA (annual air toxicant
##        surfaces, one object per pollutant), data/caline (CALINE4 NOx),
##        data/salsa (cohort data), data/links (specimen-to-participant links)
##        and data/metabolomics (feature tables and ComBat-corrected
##        intensities), and assigns each to the global environment under its
##        lower-case file name.
##        Produces no output files.
##
## ---------------------------

# 1. Load the data --------------------------------------------------

{
  # air toxicant exposure object names (one subdirectory per pollutant)
  exp_data_names <- list.dirs(here("data", "exposure", "AP_DATA"), 
                              recursive = TRUE) |> 
    purrr::discard(~ str_detect(basename(.x), 
                                regex("ap_data", ignore_case = TRUE))) |> 
    purrr::keep(~ length(list.files(.x,
      pattern = "\\.(csv|xlsx|txt|sas7bdat)$",
      ignore.case = TRUE)) > 0) |>
    basename() |>
    janitor::make_clean_names() |> 
    make.unique(sep = "_")
  
  # load the exposure data in parallel
  future::plan(multisession)

  system.time({
    list.dirs(here("data", "exposure", "AP_DATA"), recursive = TRUE) |> 
      purrr::discard(~ str_detect(basename(.x), 
        regex("ap_data", ignore_case = TRUE))) |> 
      purrr::keep(~ length(list.files(.x,
        pattern = "\\.(csv|xlsx|txt|sas7bdat)$",
        ignore.case = TRUE)) > 0) |>
      furrr::future_map(sdir_merge, .progress = TRUE) |>
      purrr::set_names(exp_data_names) |>
      list2env(.GlobalEnv)
  })

  # CALINE4 NOx object names
  caline_data_names <- list.dirs(here("data", "caline"), recursive = TRUE) |> 
    list.files(pattern = "\\.(csv|xlsx|sas7bdat)$", 
      full.names = TRUE, recursive = FALSE) |> 
    (\(files) {
      files |>
        stringr::str_extract("[^/]+$") |>         # extract file name from full path
        stringr::str_remove("\\.[^.]+$") |>       # remove file extension
        stringr::str_to_lower()                   # convert to lower case
    })()

  # load CALINE4 NOx data
  list.dirs(here("data", "caline"), recursive = TRUE) |> 
    list.files("\\.(csv|xlsx|sas7bdat)$", full.names = TRUE, recursive = F) |> 
    purrr::map(read_file) |> 
    purrr::map(~rename_all(.x, str_to_lower)) |> 
    purrr::set_names(caline_data_names) |> 
    list2env(.GlobalEnv)

  # SALSA cohort object names
  salsa_data_names <- list.dirs(here("data", "salsa"), recursive = FALSE) |>
    list.files(pattern = "\\.(csv|xlsx|txt|sas7bdat)$", 
      full.names = TRUE, recursive = TRUE) |>
    (\(files) {
      files |>
        stringr::str_extract("[^/]+$") |>         # extract file name from full path
        stringr::str_remove("\\.[^.]+$") |>       # remove file extension
        stringr::str_to_lower()                   # convert to lower case
    })()

  # load SALSA cohort data
  list.dirs(here("data", "salsa"),recursive = FALSE) |> 
    list.files("\\.(csv|xlsx|txt|sas7bdat)$",
               full.names = TRUE, recursive = T) |> 
    purrr::map(read_file) |> 
    purrr::map(~rename_all(.x, str_to_lower)) |> 
    purrr::set_names(salsa_data_names) |> 
    list2env(.GlobalEnv)

  # specimen link object names
  
  link_data_names <- list.dirs(here("data", "links"), recursive = FALSE) |>
    list.files(pattern = "\\.(csv|txt|Rdata)$", 
      full.names = TRUE, recursive = TRUE) |>
    (\(files) {
      files |>
        stringr::str_extract("[^/]+$") |>         # extract file name from full path
        stringr::str_remove("\\.[^.]+$") |>       # remove file extension
        stringr::str_to_lower()                   # convert to lower case
    })()
  
  # load link data
  list.dirs(here("data", "links"),recursive = FALSE) |> 
    list.files("\\.(csv|txt|Rdata)$", full.names = TRUE, recursive = T) |> 
    purrr::map(read_file) |> 
    purrr::map(~rename_all(.x, str_to_lower)) |> 
    purrr::set_names(link_data_names) |> 
    list2env(.GlobalEnv)


  # metabolomics object names, suffixed with their subdirectory
  metabolomics_data_names <- list.dirs(here("data", "metabolomics"), 
                                       recursive = FALSE) |> 
    purrr::map(function(dir){
      dir |> 
        list.files(pattern = "\\.(csv|txt|Rdata)$", 
          full.names = TRUE, recursive = TRUE) |>
        (\(files) {
          files |>
          stringr::str_extract("[^/]+$") |>         # extract file name from full path
          stringr::str_remove("\\.[^.]+$") |>       # remove file extension
          stringr::str_to_lower()                   # convert to lower case
        })()
    })


  # load metabolomics data
  list(
    list.dirs(here::here("data", "metabolomics"),recursive = FALSE),
    metabolomics_data_names,
    list.dirs(here::here("data", "metabolomics"),recursive = FALSE) |> 
      basename()
  ) |> 
    purrr::pmap(function(dir, dataname, dirname){
      dir |> 
        list.files("\\.(csv|txt|Rdata)$", full.names = TRUE, recursive = T) |> 
        purrr::map(read_file) |>
        purrr::map(~rename_all(.x, str_to_lower)) |>
        purrr::set_names(
          str_c(dataname, dirname, sep = "_")
        ) |> 
        list2env(.GlobalEnv)
    })
  
}

#--------------------------------End of the code--------------------------------
