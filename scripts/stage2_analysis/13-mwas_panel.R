## ---------------------------
##
## Script name: 13-mwas_panel.R
## Purpose of script: To build the main-text MWAS panel (Figure 3) from the
##                    Rubin-pooled estimates
##
## Author: Yufan Gong
##
## Date Created: 2026-09-12
##
## Date Modified: 2026-12-09
##
## Copyright (c) Yufan Gong, 2026
## Email: ivangong@ucla.edu
##
## ---------------------------
##
## Notes: Produces Figure 3 for the primary analysis (PC1 index, 5-year window,
##        full cohort, primary covariate set):
##        revision_output/figures/mwas/total/all/covar/comp_pca_all/
##          combined_panel_comp_pca_all_pooled_m10.png
##        (A) volcano plot, (B) Manhattan-style plot by m/z, (C) the twelve
##        lowest-p Level 1 identifications with the eight single-pollutant
##        estimates alongside, (D) partial residuals for the four lowest-p Level
##        1 metabolites. The panel functions are defined in 09-figures.R; this
##        script evaluates 09-figures.R's top-level assignments only
##        (09-figures.R's figure loops do not run) and then swaps the PC1
##        estimates for the Rubin-pooled ones before drawing.
##        Reads: mwas_results_all_revision.RData,
##        mwas_annotation_revision.RData, combined_data_list_revision.RData,
##        salsa_clean.RData, exposure_response_extract_revision.RData
##        (03-mwas.R), and tables/imputation/mwas_pooled.xlsx (06-imputation.R).
##
## ---------------------------

source(here::here("scripts", "stage1_data_preparation", "01-functions.R"))
source(here::here("scripts", "stage2_analysis", "analysis_functions.R"))

pacman::p_load("ggh4x", "ggtext")

rev_announce("13-mwas_panel.R")

STUDY      <- "total"
POPULATION <- "all"
COVAR_SET  <- "covar"
EXPOSURE   <- "comp_pca_all"

# Inputs -----------------------------------------------------------------------

load(rev_here("data", "metabolomics", "results", "mwas_results_all_revision.RData"))
load(rev_here("data", "metabolomics", "results", "mwas_annotation_revision.RData"))
load(rev_here("data", "processed", "combined_data_list_revision.RData"))
load(here::here("data", "processed", "salsa_clean.RData"))

# Evaluate 09-figures.R's definitions, and only its definitions ----------------
## Only top-level assignments are evaluated, so 09-figures.R's plotting loops do
## not
## run. Assignments that fail here belong to 09-figures.R's other
## figures and are not needed for Figure 3.

r7_exprs <- parse(here::here("scripts", "stage2_analysis", "09-figures.R"))

is_assignment <- function(e) {
  is.call(e) && as.character(e[[1]])[1] %in% c("<-", "=")
}

assigns <- Filter(is_assignment, as.list(r7_exprs))
message("  evaluating ", length(assigns), " of ", length(r7_exprs),
        " top-level expressions from 09-figures.R (assignments only)")

evaluated <- purrr::map_lgl(assigns, function(e) {
  tryCatch({
    suppressWarnings(suppressMessages(eval(e, envir = globalenv())))
    TRUE
  }, error = function(err) FALSE)
})
skipped <- purrr::map_chr(assigns[!evaluated], function(e) {
  tryCatch(as.character(e[[2]])[1], error = function(err) "<unnamed>")
})
if (length(skipped) > 0) {
  message("  skipped ", length(skipped),
          " assignment(s) belonging to 09-figures.R's other figures: ",
          paste(utils::head(skipped, 6), collapse = ", "),
          if (length(skipped) > 6) ", ..." else "")
}

if (exists("ER_AVAILABLE") && isTRUE(ER_AVAILABLE)) {
  load(er_extract_path)
  message("  exposure-response extract loaded for panel D")
} else {
  warning("No exposure-response extract -- panel D will be omitted. ",
          "Re-run 03-mwas.R to build it.")
}

stopifnot(exists("create_combined_panel"), exists("create_volcano_plot"),
          exists("create_identified_forest"),
          exists("create_exposure_response_panel"))

study_names      <- names(mwas_results_list_c18)
population_names <- populations_for("total")
covar_names      <- names(covar_list)

# Substitute the pooled estimates ----------------------------------------------
## Only the PC1 cell is pooled. The single-pollutant tiles in panel C and the
## partial residuals in panel D come from 03-mwas.R's single-imputation fits.

pooled_path <- rev_here("tables", "imputation", "mwas_pooled.xlsx")
if (!file.exists(pooled_path)) {
  stop("Missing ", pooled_path,
       "\n  Produced by: scripts/stage2_analysis/06-imputation.R")
}
pooled_raw <- readxl::read_xlsx(pooled_path)
M_USED <- pooled_raw$m[1]
message("  substituting Rubin-pooled estimates at m = ", M_USED)

pooled <- pooled_raw |>
  dplyr::transmute(platform_key = .data$platform, met = .data$met,
                   p_logFC = .data$qbar, p_t = .data$t_pooled,
                   p_P = .data$p_pooled, p_fdr = .data$fdr_pooled)

swap_pooled <- function(df, platform_key) {
  if (is.null(df) || nrow(df) == 0) return(df)
  had_rownames <- !"met" %in% names(df)
  if (had_rownames) df <- tibble::rownames_to_column(df, "met")

  p <- pooled |> dplyr::filter(.data$platform_key == !!platform_key) |>
    dplyr::select(-platform_key)

  out <- df |> dplyr::left_join(p, by = "met")
  matched <- sum(!is.na(out$p_P))
  if (matched == 0) {
    stop("No pooled estimates matched for platform ", platform_key,
         " -- the feature names do not line up.")
  }

  out <- out |>
    dplyr::mutate(
      logFC     = dplyr::coalesce(.data$p_logFC, .data$logFC),
      t         = dplyr::coalesce(.data$p_t, .data$t),
      P.Value   = dplyr::coalesce(.data$p_P, .data$P.Value),
      adj.P.Val = dplyr::coalesce(.data$p_fdr, .data$adj.P.Val)) |>
    dplyr::select(-p_logFC, -p_t, -p_P, -p_fdr)

  if ("pct_diff" %in% names(out)) {
    out <- out |> dplyr::select(-dplyr::any_of(c("pct_diff", "pct_diff_lo",
                                                 "pct_diff_hi")))
    out <- add_percent_difference(out)
  }

  message("    ", platform_key, ": ", matched, " of ", nrow(out),
          " features replaced")
  if (had_rownames) {
    out <- as.data.frame(out)
    rownames(out) <- out$met
    out$met <- NULL
  }
  out
}

tidyr::expand_grid(pf = c("c18", "hilic"),
                   obj = c("mwas_results_list_", "combined_results_list_",
                           "mwas_full_annotated_list_",
                           "mwas_annotated_list_")) |>
  purrr::pwalk(function(pf, obj) {
    nm <- paste0(obj, pf)
    if (!exists(nm)) return(invisible())
    lst <- get(nm, envir = globalenv())
    cell <- lst[[STUDY]][[POPULATION]][[COVAR_SET]][[EXPOSURE]]
    if (is.null(cell)) return(invisible())
    message("  ", nm)
    lst[[STUDY]][[POPULATION]][[COVAR_SET]][[EXPOSURE]] <- swap_pooled(cell, pf)
    assign(nm, lst, envir = globalenv())
  })

# Build and save ---------------------------------------------------------------

message("\nBuilding the combined panel from 09-figures.R's own layout ...")
main <- create_combined_panel(EXPOSURE, POPULATION, COVAR_SET, STUDY)
message("  panels: ", main$n, " in ", main$nrow, " row(s)")

out_dir <- rev_dir("figures", "mwas", STUDY, POPULATION, COVAR_SET, EXPOSURE)
out_file <- file.path(
  out_dir, glue::glue("combined_panel_{EXPOSURE}_pooled_m{M_USED}.png"))

ggsave(filename = out_file, plot = main$panel,
       width  = if (main$nrow > 1) 21 else 14,
       height = if (main$nrow > 1) 14 else 6,
       dpi = 300, bg = "white")

message("  figure -> ", out_file)

#--------------------------------End of the code--------------------------------
