## ---------------------------
##
## Script name: metapone_pathway.R
## Purpose of script: Function to run pathway analysis using metapone
##
## Author: Yufan Gong
##
## Date Created: 2026-03-10
##
## Date Modified: 2026-12-09
##
## Copyright (c) Yufan Gong, 2026
## Email: ivangong@ucla.edu
##
## ---------------------------
##
## Notes: Defines run_metapone(), which runs metapone permutation-based pathway
##        testing on a combined C18/negative + HILIC/positive feature table and
##        returns the pathway result table. Used by 05-pathway.R (Figure S9).
##
##        Input: tab-delimited table with columns m.z, rt, p.value, t.score,
##               mode (same format as the mummichog input).
##        Output: the metapone result object and the pathway result table.
##
##        Dependencies: metapone (Bioconductor)
## ---------------------------

library(metapone)

#' Run metapone pathway analysis from a combined feature table file
#'
#' @param input_file Path to the tab-delimited input file. Must contain
#'   columns: m.z, rt, p.value, t.score, mode (where mode is "negative"
#'   or "positive"). This is the same combined C18 + HILIC feature table
#'   used for Mummichog.
#' @param p_cutoff Numeric, p-value cutoff for significant features
#'   (default 0.05).
#' @param num_permutations Integer, number of permutations (default 200).
#' @param match_tol_ppm Numeric, mass tolerance in ppm (default 10).
#' @param pos.adductlist,neg.adductlist Adducts considered in positive and
#'   negative mode.
#'
#' @return A list containing:
#'   - result: metapone result object (metaponeResult S4 class)
#'   - result_table: data frame of pathway results
run_metapone <- function(input_file,
                         p_cutoff = 0.05,
                         num_permutations = 200,
                         match_tol_ppm = 10,
                         pos.adductlist = c("M+H", "M+Na", "M+"),
                         neg.adductlist = c("M-H", "M-2H", "M-H2O-H")
                         ) {

  # --- 1. Read and split by ionization mode ---
  feat_df <- read.delim(input_file, sep = "\t", header = TRUE,
                        stringsAsFactors = FALSE)

  # metapone expects a list of matrices with columns: mz, time, p-value, t-stat
  # Split by mode and convert to matrices
  dat_list <- list()
  type_list <- list()

  mode_map <- c("negative" = "neg", "positive" = "pos")

  for (m in intersect(names(mode_map), unique(feat_df$mode))) {
    mat <- feat_df |>
      dplyr::filter(mode == m) |>
      dplyr::transmute(
        mz = m.z,
        time = rt,
        `p-value` = p.value,
        `t-statistics` = t.score
      ) |>
      dplyr::filter(!is.na(mz)) |>
      as.matrix()

    if (nrow(mat) > 0) {
      dat_list <- c(dat_list, list(mat))
      type_list <- c(type_list, list(mode_map[[m]]))
      message(paste0("  ", m, " features: ", nrow(mat)))
    }
  }

  if (length(dat_list) == 0) {
    warning("No valid features found in input file: ", input_file)
    return(NULL)
  }

  # --- 2. Load pathway and compound databases ---
  data(hmdbCompMZ, package = "metapone", envir = environment())
  data(pa, package = "metapone", envir = environment())

  # --- 3. Run metapone ---
  message(paste0("  Running metapone (", num_permutations, " permutations)..."))

  result <- metapone::metapone(
    dat = dat_list,
    type = type_list,
    pa = pa,
    hmdbCompMZ = hmdbCompMZ,
    pos.adductlist = pos.adductlist, 
    neg.adductlist = neg.adductlist,
    p.threshold = p_cutoff,
    n.permu = num_permutations,
    fractional.count.power = 0.5,
    max.match.count=10, 
    use.fgsea = FALSE,
    match.tol.ppm = match_tol_ppm
  )

  # --- 4. Extract result table ---
  result_table <- result@test.result |>
    as.data.frame() |>
    tibble::rownames_to_column("pathway")

  # Convert numeric columns
  num_cols <- c("n_significant_metabolites", "n_mapped_metabolites",
                "n_metabolites", "lfdr", "adjust.p")
  existing_num_cols <- intersect(num_cols, colnames(result_table))
  if (length(existing_num_cols) > 0) {
    result_table <- result_table |>
      dplyr::mutate(
        dplyr::across(dplyr::all_of(existing_num_cols), as.numeric)
      )
  }

  # Sort by adjusted p-value
  if ("adjust.p" %in% colnames(result_table)) {
    result_table <- result_table |> dplyr::arrange(adjust.p)
  } else if ("lfdr" %in% colnames(result_table)) {
    result_table <- result_table |> dplyr::arrange(lfdr)
  }

  return(list(
    result = result,
    result_table = result_table
  ))
}
