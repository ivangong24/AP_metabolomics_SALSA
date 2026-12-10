## ---------------------------
##
## Script name: 05-pathway.R
## Purpose of script: To perform pathway analysis (mummichog, metapone) for the
##                    revision MWAS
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
## Notes: Pathway enrichment for the PC1 air toxicant index (3-, 5- and
##        10-year windows) in the full cohort. The input to both algorithms is
##        the full feature-level MWAS result (C18/negative and HILIC/positive
##        stacked: m/z, RT, p-value, t-score) from 03-mwas.R.
##        - Mummichog (MetaboAnalystR; hsa_mfn, mixed mode, 10 ppm,
##          1,000 permutations) under both covariate sets: Figure 4 and
##          Tables S9-S12.
##        - metapone (HMDB compound masses, 10 ppm, feature p < 0.05,
##          1,000 permutations, mode-specific adducts) under the primary
##          covariates: Figure S9.
##        Benjamini-Hochberg FDR is computed across all pathways returned
##        within each algorithm x covariate set x window. The rule of at least
##        3 significant hits per pathway is applied where the results are
##        tabulated and plotted (09-figures.R, 21-supplement_tables.R).
##
##        Reads: mwas_results_all_revision.RData (03-mwas.R) and the m/z-RT
##        links.
##        Saves: metaboAnalyst/{Input,Output}/total/all/{covar,covar_sen}/
##               (Output/.../comp_pca_all/mummichog_matched_compound_all.csv
##               feeds Tables S11-S12), Metapone/Input/total/all/covar/,
##               tables/mummichog_results/total/all/{covar,covar_sen}/
##               (Tables S9-S12), and tables/pathway/pathway_results_long.xlsx
##               (Figure 4, Figure S9, Tables S9-S10).
##
## ---------------------------

source(here::here("scripts", "stage1_data_preparation", "01-functions.R"))
source(here::here("scripts", "stage2_analysis", "analysis_functions.R"))

rev_announce("05-pathway.R")

MUMMICHOG_PERM <- 1000
METAPONE_PERM  <- 1000

load(rev_here("data", "metabolomics", "results",
              "mwas_results_all_revision.RData"))

load(here::here("data", "metabolomics", "mz_links", "c18_mz_rt_link.Rdata"))
load(here::here("data", "metabolomics", "mz_links", "hil_mz_rt_link.Rdata"))

c18_mz_rt_link_mz_links <- c18_mz_rt_link
hil_mz_rt_link_mz_links <- hil_mz_rt_link

# Analysis grid ----------------------------------------------------------------

# PC1 index, 3-, 5- and 10-year windows, full cohort. Mummichog is run under
# both covariate sets; metapone under the primary set only.
PATHWAY_STUDY       <- "total"
PATHWAY_POPULATION  <- "all"
PATHWAY_EXPOSURES   <- c("comp_pca_all", "comp_pca_all_w3", "comp_pca_all_w10")
METAPONE_COVAR_SETS <- "covar"

trim_grid <- function(x) {
  x[PATHWAY_STUDY] |>
    purrr::map(~ .x[PATHWAY_POPULATION])
}

mwas_results_list_c18   <- trim_grid(mwas_results_list_c18)
mwas_results_list_hilic <- trim_grid(mwas_results_list_hilic)

# Per-cell progress log -------------------------------------------------------

progress_path <- function(stage) {
  rev_dir("logs")
  rev_here("logs", paste0(stage, "_progress_",
                          format(Sys.Date(), "%Y%m%d"), ".log"))
}

log_cell <- function(path, stage, key, seconds, status = "ok") {
  cat(sprintf("%s\t%s\t%s\t%s\t%.1f\n",
              format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
              stage, key, status, seconds),
      file = path, append = TRUE)
}

MUMMICHOG_PROGRESS <- progress_path("mummichog")
METAPONE_PROGRESS  <- progress_path("metapone")

# MetaboAnalystR reference libraries are cached here and copied into each
# output directory (see run_mummichog())
MUMMICHOG_LIB_CACHE <- rev_dir("metaboAnalyst", "lib_cache")

# Create output directories --------------------------------------------------

list("Input", "Output") |>
  purrr::map(function(dir){
    mwas_results_list_c18 |>
      purrr::imap(function(data, study){
        names(data) |>
          purrr::walk(function(population){
            names(covar_list) |>
              purrr::walk(function(covar_name){
                rev_dir("metaboAnalyst", dir, study, population, covar_name)
              })
          })
      })
  })

# =============================================================================
# =============================================================================

# Function to create Mummichog input format ----------------------------------

create_mummichog_input <- function(mwas_result, mz_rt_link_df, mode) {

  # Get chemical_ID column name (may vary)
  id_col <- intersect(
    c("met", "mz_rt"),
    tolower(colnames(mz_rt_link_df))
  )[1]

  # Get m/z and retention time columns
  mz_col <- intersect(c("mz", "m.z", "mass"),
                      tolower(colnames(mz_rt_link_df)))[1]
  rt_col <- intersect(c("time", "rt", "retention_time"),
                      tolower(colnames(mz_rt_link_df)))[1]

  mwas_result |>
    tibble::rownames_to_column("met") |>
    dplyr::left_join(
      mz_rt_link_df |>
        dplyr::rename(met = !!sym(id_col)),
      by = "met"
    ) |>
    dplyr::transmute(
      `m.z` = .data[[mz_col]],
      `rt` = .data[[rt_col]],
      `p.value` = P.Value,
      `t.score` = t,
      mode = mode
    ) |>
    dplyr::filter(!is.na(`m.z`)) |>
    dplyr::arrange(`p.value`)
}

# Create input files for each exposure ---------------------------------------

list(
  list(mwas_results_list_c18, mwas_results_list_hilic),
  list(c18_mz_rt_link_mz_links, hil_mz_rt_link_mz_links),
  list("negative", "positive")
) |>
  purrr::pmap(function(mwas_results_data_list, mz_rt_link_df, mode){
    list(mwas_results_data_list, names(mwas_results_data_list)) |>
      purrr::pmap(function(mwas_results_list, study){
        mwas_results_list |>
          purrr::imap(function(mwas_results_ls, population){
            mwas_results_ls |>
              purrr::imap(function(mwas_results, covar_name){
                message(paste0("Creating Mummichog input for: ",
                               study, "_", population,
                               " - ", covar_name, " (", mode, ")"))
                PATHWAY_EXPOSURES |>
                  purrr::set_names() |>
                  purrr::map(function(exp) {
                    create_mummichog_input(
                      mwas_results[[exp]],
                      mz_rt_link_df,
                      mode = mode
                    )
                  })
              })
          })
      })
  }) |>
  purrr::set_names("mummichog_input_list_c18", "mummichog_input_list_hilic") |>
  list2env(.GlobalEnv)

# Combine C18 and HILIC for each exposure ------------------------------------

list(mummichog_input_list_c18, mummichog_input_list_hilic) |>
  purrr::pmap(function(c18_datalist, hilic_datalist){
    list(c18_datalist, hilic_datalist) |>
      purrr::pmap(function(c18_list_ls, hilic_list_ls){
        list(c18_list_ls, hilic_list_ls) |>
          purrr::pmap(function(c18_list, hilic_list){
            names(c18_list) |>
              purrr::set_names() |>
              purrr::map(function(exp) {
                dplyr::bind_rows(
                  c18_list[[exp]],
                  hilic_list[[exp]]
                ) |>
                  dplyr::arrange(`p.value`)
              })
          })
      })
  }) -> mummichog_input_list_combined

# Write input files ----------------------------------------------------------

mummichog_input_list_combined |>
  purrr::imap(function(datalist, study){
    datalist |>
      purrr::imap(function(dflist, population) {
        dflist |>
          purrr::imap(function(dfls, covar_name){
            dfls |>
              purrr::imap(function(df, exp) {
                message(paste0("Writing Mummichog input for: ",
                               study, "_", population,
                               " - ", covar_name, " - ", exp))
                write.table(
                  df,
                  file = rev_here("metaboAnalyst", "Input", study, population,
                                  covar_name,
                                  paste0("mwas_", exp, "_",
                                         study, "_", population,
                                         "_", covar_name, ".txt")),
                  row.names = FALSE,
                  col.names = TRUE,
                  quote = FALSE,
                  sep = "\t"
                )
              })
          })
      })
  })

message("Mummichog input files created in ",
        rev_here("metaboAnalyst", "Input"))

# =============================================================================
# =============================================================================

source(here::here("scripts", "stage2_analysis", "mummichog_pathway.R"))

# Create output directories for each exposure ---------------------------------

list(mwas_results_list_c18, names(mwas_results_list_c18)) |>
  purrr::pmap(function(data, study){
    names(data) |>
      purrr::walk(function(population) {
        names(covar_list) |>
          purrr::walk(function(covar_name) {
            PATHWAY_EXPOSURES |>
              purrr::walk(function(exp_name) {
                rev_dir("metaboAnalyst", "Output", study,
                        population, covar_name, exp_name)
              })
          })
      })
  })

# Run Mummichog for each exposure and population ------------------------------

message("Running Mummichog pathway analysis (",
        MUMMICHOG_PERM, " permutations)...")

## One job per study x population x covariate set x exposure. The jobs run in
## parallel; MetaboAnalystR resets the RNG (set.seed(123)) inside
## SanityCheckMummichogData(), so each job's permutations are reproducible on
## their own and do not depend on the number of workers. seed = NULL keeps
## the workers on R's default generator, which set.seed(123) expects.
mummichog_jobs <- mwas_results_list_c18 |>
  purrr::imap(function(data, study) {
    tidyr::expand_grid(study = study, population = names(data),
                       covar_name = names(covar_list),
                       exp_name = PATHWAY_EXPOSURES)
  }) |>
  purrr::list_rbind() |>
  dplyr::mutate(
    input_file = rev_here("metaboAnalyst", "Input", study, population,
                          covar_name,
                          paste0("mwas_", exp_name, "_", study, "_",
                                 population, "_", covar_name, ".txt")),
    output_dir = rev_here("metaboAnalyst", "Output", study, population,
                          covar_name, exp_name))

run_mummichog_job <- function(study, population, covar_name, exp_name,
                              input_file, output_dir) {
  cell_key <- paste(study, population, covar_name, exp_name, sep = "|")
  t0 <- Sys.time()
  result <- tryCatch(
    run_mummichog(
      input_file = input_file,
      output_dir = output_dir,
      p_cutoff = 0.1,
      organism = "hsa_mfn",
      instrument_ppm = 10.0,
      ion_mode = "mixed",
      adducts = c("M-H [1-]", "M-2H [2-]",
                  "M-H2O-H [1-]", "M [1+]",
                  "M+H [1+]", "M+Na [1+]"),
      min_hits = 3,
      num_permutations = MUMMICHOG_PERM,
      lib_cache = MUMMICHOG_LIB_CACHE
    ),
    error = function(e) {
      warning(paste0("Mummichog failed for ", cell_key, ": ", e$message))
      return(NULL)
    }
  )
  log_cell(MUMMICHOG_PROGRESS, "mummichog", cell_key,
           as.numeric(difftime(Sys.time(), t0, units = "secs")),
           status = if (is.null(result)) "failed" else "ok")
  # Remove the large mum.RData written by MetaboAnalystR
  mum_rdata <- file.path(output_dir, "mum.RData")
  if (file.exists(mum_rdata)) file.remove(mum_rdata)
  result
}

future::plan(future::multisession,
             workers = min(rev_workers(), nrow(mummichog_jobs)))
mummichog_jobs$result <- furrr::future_pmap(
  dplyr::select(mummichog_jobs, -dplyr::any_of("result")),
  run_mummichog_job,
  .options = furrr::furrr_options(seed = NULL, packages = "MetaboAnalystR"))
future::plan(future::sequential)

## Same nesting as before: study > population > covariate set > exposure
mummichog_results_combined <- mummichog_jobs |>
  split(~ study) |>
  purrr::map(function(d) {
    split(d, ~ population, drop = TRUE) |>
      purrr::map(function(d) {
        split(d, ~ covar_name, drop = TRUE) |>
          purrr::map(~ purrr::set_names(.x$result, .x$exp_name))
      })
  })

mummichog_failures <- mummichog_results_combined |>
  purrr::imap(function(pop_list, study) {
    pop_list |>
      purrr::imap(function(covar_list_res, population) {
        covar_list_res |>
          purrr::imap(function(result_list, covar_name) {
            names(result_list)[purrr::map_lgl(result_list, is.null)] |>
              purrr::map_chr(~ paste(study, population, covar_name, .x,
                                     sep = " / "))
          })
      })
  }) |>
  unlist(use.names = FALSE)

if (length(mummichog_failures) > 0) {
  message("\n", strrep("!", 78))
  message("Mummichog produced no result for ", length(mummichog_failures),
          " stratum/strata:")
  purrr::walk(mummichog_failures, ~ message("  - ", .x))
  message("Re-run those strata before reporting. If the log shows ",
          "'Loading files from server unsuccessful', delete the stale ",
          "mixed_adduct.qs in the output folder first -- a served error page ",
          "is cached there and reused.")
  message(strrep("!", 78), "\n")
}

# Save Mummichog result tables (Tables S9-S12) --------------------------------

mummichog_results_combined |>
  purrr::imap(function(pop_list, study) {
    pop_list |>
      purrr::imap(function(covar_list_res, population) {
        covar_list_res |>
          purrr::imap(function(result_list, covar_name) {
            # Save result tables to Excel
            result_tables <- result_list |>
              purrr::compact() |>
              purrr::map(~ .x$result_table)

            if (length(result_tables) > 0) {
              rev_dir("tables", "mummichog_results", study,
                      population, covar_name)

              result_tables |>
                purrr::imap(function(tbl, exp_name) {
                  writexl::write_xlsx(
                    tbl,
                    path = rev_here(
                      "tables", "mummichog_results", study, population,
                      covar_name,
                      glue::glue("mummichog_{exp_name}_{study}_{population}_{covar_name}.xlsx"))
                  )
                })
            }
          })
      })
  })

message("Mummichog pathway analysis completed!")

# =============================================================================
# =============================================================================

source(here::here("scripts", "stage2_analysis", "metapone_pathway.R"))

# Write metapone input files (same combined feature tables as mummichog) ------

mummichog_input_list_combined |>
  purrr::imap(function(datalist, study) {
    datalist |>
      purrr::imap(function(dflist, population) {
        dflist[METAPONE_COVAR_SETS] |>
          purrr::imap(function(dfls, covar_name){
            rev_dir("Metapone", "Input", study, population, covar_name)
            dfls |>
              purrr::imap(function(df, exp) {
                message(paste0("Writing Metapone input for: ",
                               study, "_", population,
                               " - ", covar_name, " - ", exp))
                write.table(
                  df,
                  file = rev_here("Metapone", "Input", study,
                                  population, covar_name,
                                  paste0("mwas_", exp, "_", study, "_",
                                         population, "_",
                                         covar_name, ".txt")),
                  row.names = FALSE,
                  col.names = TRUE,
                  quote = FALSE,
                  sep = "\t"
                )
              })
          })
      })
  })

message("Metapone input files created in ", rev_here("Metapone", "Input"))

# Run metapone for each window -------------------------------------------------

METAPONE_WORKERS <- as.integer(
  Sys.getenv("SALSA_METAPONE_WORKERS",
             unset = max(1, min(16, future::availableCores() - 2))))

message("Running metapone pathway analysis (", METAPONE_PERM,
        " permutations) on ", METAPONE_WORKERS, " workers...")

metapone_jobs <- tidyr::expand_grid(
  study      = PATHWAY_STUDY,
  population = PATHWAY_POPULATION,
  covar_set  = METAPONE_COVAR_SETS,
  exposure   = PATHWAY_EXPOSURES
) |>
  purrr::pmap(function(study, population, covar_set, exposure) {
    list(study = study, population = population,
         covar_set = covar_set, exposure = exposure,
         input_file = rev_here("Metapone", "Input", study, population,
                               covar_set,
                               paste0("mwas_", exposure, "_", study, "_",
                                      population, "_", covar_set, ".txt")))
  })

names(metapone_jobs) <- metapone_jobs |>
  purrr::map_chr(~ paste(.x$study, .x$population, .x$covar_set, .x$exposure,
                         sep = "|"))

message("  ", length(metapone_jobs), " metapone cells queued")

progress_file <- METAPONE_PROGRESS

# metapone permutes with R's RNG. Each job gets its own L'Ecuyer-CMRG stream,
# drawn in sequence from set.seed(42) as furrr does with `seed = TRUE`. The
# stream position of each window is fixed (5-year: 1, 10-year: 3,
# 3-year: 4) so that the reported results are reproduced exactly; position 2
# was taken by an averaging window that is not reported.
METAPONE_STREAM <- c(comp_pca_all = 1L, comp_pca_all_w10 = 3L,
                     comp_pca_all_w3 = 4L)

set.seed(42)
future::plan(future::multisession, workers = METAPONE_WORKERS)

metapone_streams <- furrr::future_map(
  seq_len(max(METAPONE_STREAM)),
  function(i) get(".Random.seed", envir = globalenv()),
  .options = furrr::furrr_options(seed = TRUE))

metapone_seeds <- metapone_jobs |>
  purrr::map(~ metapone_streams[[METAPONE_STREAM[[.x$exposure]]]]) |>
  unname()

metapone_flat <- metapone_jobs |>
  furrr::future_map(function(job) {
    t0 <- Sys.time()
    out <- tryCatch(
      run_metapone(
        input_file = job$input_file,
        p_cutoff = 0.05,
        num_permutations = METAPONE_PERM,
        match_tol_ppm = 10,
        pos.adductlist = c("M+H", "M+Na", "M+"),
        neg.adductlist = c("M-H", "M-2H", "M-H2O-H")
      ),
      error = function(e) {
        warning(paste0("metapone failed for ", job$exposure,
                       " (", job$study, "_", job$population, " - ",
                       job$covar_set, "): ", e$message), call. = FALSE)
        NULL
      }
    )
    log_cell(progress_file, "metapone",
             paste(job$study, job$population, job$covar_set, job$exposure,
                   sep = "|"),
             as.numeric(difftime(Sys.time(), t0, units = "secs")),
             status = if (is.null(out)) "failed" else "ok")
    out
  },
  .options = furrr::furrr_options(
    seed = metapone_seeds, chunk_size = 1,
    packages = c("metapone", "dplyr", "tibble")),
  .progress = TRUE)

future::plan(future::sequential)

n_failed <- sum(purrr::map_lgl(metapone_flat, is.null))
if (n_failed > 0) {
  message("  ", n_failed, " of ", length(metapone_flat),
          " metapone cells returned NULL (see warnings above)")
}

metapone_results_combined <- PATHWAY_STUDY |>
  purrr::set_names() |>
  purrr::map(function(study){
    PATHWAY_POPULATION |>
      purrr::set_names() |>
      purrr::map(function(population) {
        METAPONE_COVAR_SETS |>
          purrr::set_names() |>
          purrr::map(function(covar_name) {
            keys <- names(metapone_jobs) |>
              purrr::keep(~ startsWith(.x, paste(study, population, covar_name,
                                                 "", sep = "|")))
            metapone_flat[keys] |>
              purrr::set_names(purrr::map_chr(metapone_jobs[keys],
                                              ~ .x$exposure))
          })
      })
  })

rm(metapone_flat, metapone_jobs)

message("metapone pathway analysis completed!")

# =============================================================================
# =============================================================================

# Long table of pathway results (Figure 4, Figure S9, Tables S9-S10) ----------

extract_pathway_rows <- function(results, algorithm) {
  results |>
    purrr::imap(function(pop_list, study) {
      pop_list |>
        purrr::imap(function(covar_res, population) {
          covar_res |>
            purrr::imap(function(result_list, covar_name) {
              result_list |>
                purrr::compact() |>
                purrr::imap(function(res, exp_name) {
                  tbl <- res$result_table
                  if (is.null(tbl) || nrow(tbl) == 0) return(NULL)

                  p_col <- intersect(
                    c("P(Fisher)", "FET", "p_value", "p-value",
                      "P(Gamma)", "Gamma"),
                    names(tbl))[1]
                  if (is.na(p_col)) {
                    p_col <- intersect(c("adjust.p", "lfdr"), names(tbl))[1]
                  }
                  if (is.na(p_col)) return(NULL)

                  hit_col <- intersect(
                    c("Hits.sig", "n_significant_metabolites"), names(tbl))[1]
                  tot_col <- intersect(
                    c("Hits.total", "Pathway.total", "Hits.all",
                      "n_mapped_metabolites"), names(tbl))[1]

                  tibble::tibble(
                    algorithm  = algorithm,
                    study      = study,
                    population = population,
                    covar_set  = covar_name,
                    exposure   = exp_name,
                    label      = unname(rev_label(exp_name)),
                    pathway    = tbl$pathway,
                    p_value    = as.numeric(tbl[[p_col]]),
                    p_column   = p_col,
                    n_sig      = if (is.na(hit_col)) NA_real_
                                 else as.numeric(tbl[[hit_col]]),
                    n_total    = if (is.na(tot_col)) NA_real_
                                 else as.numeric(tbl[[tot_col]])
                  )
                }) |>
                purrr::list_rbind()
            }) |>
            purrr::list_rbind()
        }) |>
        purrr::list_rbind()
    }) |>
    purrr::list_rbind()
}

pathway_results_long <- dplyr::bind_rows(
  extract_pathway_rows(mummichog_results_combined, "mummichog"),
  extract_pathway_rows(metapone_results_combined,  "metapone")
) |>
  dplyr::filter(!is.na(p_value)) |>
  dplyr::group_by(algorithm, study, population, covar_set, exposure) |>
  dplyr::mutate(
    p_fdr = stats::p.adjust(p_value, method = "BH"),
    p_plot = pmax(p_value,
                  min(c(p_value[p_value > 0], 1), na.rm = TRUE) / 2)
  ) |>
  dplyr::ungroup() |>
  dplyr::arrange(algorithm, study, population, covar_set, exposure, p_value)

rev_save_table(pathway_results_long, "pathway_results_long", "pathway")

message("\nPathway analysis completed!")

#--------------------------------End of the code--------------------------------
