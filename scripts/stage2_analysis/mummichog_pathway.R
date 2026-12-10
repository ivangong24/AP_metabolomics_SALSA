## ---------------------------
##
## Script name: mummichog_pathway.R
## Purpose of script: Function to run pathway analysis using Mummichog
##                    (via MetaboAnalystR)
##
## Author: Yufan Gong
##
## Date Created: 2026-01-29
##
## Date Modified: 2026-12-09
##
## Copyright (c) Yufan Gong, 2026
## Email: ivangong@ucla.edu
##
## ---------------------------
##
## Notes: Defines run_mummichog(), which runs the MetaboAnalystR mummichog
##        workflow on a combined C18/negative + HILIC/positive feature table and
##        returns the pathway enrichment table. Used by 05-pathway.R (Figure 4,
##        Tables S9-S12) and 11-whicap_meta.R (Figure S11).
##
##        Input: tab-delimited table with columns m.z, rt, p.value, t.score,
##               mode ("negative" or "positive").
##        Output: the mSet object and the pathway result table.
##
##        Dependencies: MetaboAnalystR
## ---------------------------

library(MetaboAnalystR)

#' Run Mummichog pathway analysis from a combined feature table file
#'
#' @param input_file Path to the tab-delimited input file. Must contain
#'   columns: m.z, rt, p.value, t.score, mode (where mode is "negative"
#'   or "positive"). This is the same combined C18 + HILIC feature table.
#' @param output_dir Path to the output directory for MetaboAnalystR results.
#'   MetaboAnalystR writes files to the working directory, so this function
#'   temporarily sets the working directory to output_dir.
#' @param p_cutoff Numeric, p-value cutoff for significant features
#'   (default 0.1).
#' @param organism Character, organism code for pathway database
#'   (default "hsa_mfn").
#' @param instrument_ppm Numeric, mass tolerance in ppm (default 10.0).
#' @param ion_mode Character, ionization mode: "mixed", "positive", or
#'   "negative" (default "mixed").
#' @param adducts Character vector of adduct types to consider.
#' @param min_hits Integer, passed to PerformPSEA() as the minimum number of
#'   library compounds a pathway must contain to be tested (default 3).
#' @param num_permutations Integer, number of permutations (default 100).
#' @param lib_cache Optional path to a directory holding the MetaboAnalystR
#'   reference libraries. MetaboAnalystR caches them in the WORKING directory,
#'   and this function gives every analysis its own working directory, so
#'   without a shared cache each run re-downloads them. See the note below.
#'
#' @return A list containing:
#'   - mSet: MetaboAnalystR mSet object
#'   - result_table: data frame of pathway results
run_mummichog <- function(input_file,
                          output_dir,
                          p_cutoff = 0.1,
                          organism = "hsa_mfn",
                          instrument_ppm = 10.0,
                          ion_mode = "mixed",
                          adducts = c("M-H [1-]", "M-2H [2-]",
                                      "M-H2O-H [1-]", "M [1+]",
                                      "M+H [1+]", "M+Na [1+]"),
                          min_hits = 3,
                          num_permutations = 100,
                          lib_cache = NULL) {

  # --- 1. Run MetaboAnalystR in the output directory ---
  wd_orig <- getwd()
  on.exit(setwd(wd_orig), add = TRUE)

  dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

  ## Reference libraries: MetaboAnalystR looks for the library files
  ## (e.g., hsa_mfn.qs) in the working directory and downloads them when they
  ## are absent. Each analysis runs in its own output directory, so the files
  ## are copied in from a shared cache (and the cache is filled after the first
  ## download) rather than downloaded for every analysis. They are copied, not
  ## symlinked, because MetaboAnalystR treats them as working files.
  lib_files <- c(paste0(organism, ".qs"),
                 paste0(ion_mode, "_adduct.qs"))

  if (!is.null(lib_cache)) {
    dir.create(lib_cache, showWarnings = FALSE, recursive = TRUE)
    purrr::walk(lib_files, function(f) {
      from <- file.path(lib_cache, f)
      to   <- file.path(output_dir, f)
      if (file.exists(from) && !file.exists(to)) {
        file.copy(from, to, overwrite = FALSE)
      }
    })
  }

  setwd(output_dir)

  mSet <- InitDataObjects("mass_all", "mummichog", FALSE, default.dpi = 300)
  mSet <- SetPeakFormat(mSet, "rmp")
  mSet <- UpdateInstrumentParameters(mSet, instrument_ppm, ion_mode, "yes", 0.02)
  mSet <- Read.PeakListData(mSet, input_file)
  mSet <- SanityCheckMummichogData(mSet)
  mSet <- Setup.AdductData(mSet, adducts)
  mSet <- PerformAdductMapping(mSet, ion_mode)
  mSet <- SetPeakEnrichMethod(mSet, "mum", "v2")
  mSet <- SetMummichogPval(mSet, p_cutoff)
  mSet <- PerformPSEA(mSet, organism, "current", min_hits, num_permutations)
  mSet <- PlotPeaks2Paths(mSet, "peaks_to_paths_0_", "png", 300, width = 10)

  setwd(wd_orig)

  ## Add any library files this run downloaded to the cache
  if (!is.null(lib_cache)) {
    purrr::walk(lib_files, function(f) {
      from <- file.path(output_dir, f)
      to   <- file.path(lib_cache, f)
      if (file.exists(from) && !file.exists(to)) {
        file.copy(from, to, overwrite = FALSE)
      }
    })
  }

  # --- 2. Read the enrichment result table. PerformPSEA writes
  #        `mummichog_pathway_enrichment_mummichog.csv` with P(Fisher),
  #        P(EASE), P(Gamma) and their adjusted versions, Hits.sig,
  #        Hits.total and cpd.hits; the in-memory resmat is the fallback.
  #        Rank by the Fisher p-value. ---
  csv_file <- list.files(
    output_dir, pattern = "^mummichog_pathway_enrichment.*\\.csv$",
    full.names = TRUE)
  if (length(csv_file) > 0) {
    result_table <- readr::read_csv(csv_file[1], show_col_types = FALSE) |>
      dplyr::rename(pathway = 1)
  } else {
    result_table <- mSet$mummi.resmat |>
      as.data.frame() |>
      tibble::rownames_to_column("pathway")
  }
  p_col <- intersect(c("P(Fisher)", "FET", "P(Gamma)", "Gamma"),
                     names(result_table))[1]
  if (!is.na(p_col)) {
    result_table <- dplyr::arrange(result_table, .data[[p_col]])
  }

  return(list(
    mSet = mSet,
    result_table = result_table
  ))
}
