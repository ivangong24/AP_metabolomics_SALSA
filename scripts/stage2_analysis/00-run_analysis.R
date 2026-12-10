## ---------------------------
##
## Script name: 00-run_analysis.R
## Purpose of script: To run the analysis, figure and table scripts in
##                    scripts/stage2_analysis/ in order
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
## Notes: Runs every script in scripts/stage2_analysis/ in order, each in a
##        fresh R session (Rscript --vanilla), and writes one log per step plus
##        a run summary to <REV_ROOT>/logs/. Outputs go under REV_ROOT
##        (environment variable SALSA_OUTPUT_ROOT, default "revision_output").
##        Select steps with a comma-separated argument, e.g. Rscript
##        scripts/stage2_analysis/00-run_analysis.R 09,13
##
##        Prerequisite: stage 1 (scripts/stage1_data_preparation/), run by
##        scripts/00-run_all.R.
##
##        analysis_functions.R holds the shared configuration and helpers
##        sourced by every step; sensitivity_functions.R holds the helpers
##        shared by steps 17-20. Steps and what they produce:
##          01  3- and 10-year exposure windows and their PC1 indices
##          02  PC1 index and cross-fitted WQS index
##          03  MWAS (limma + duplicateCorrelation) and PLS-VIP
##          04  annotation of the MWAS results
##          05  pathway analysis (mummichog, metapone)
##          06  Rubin-pooled MWAS (m = 10) and complete-case analysis, run for
##              the 5-, 3- and 10-year PC1 index (steps 06, 06_w3, 06_w10)
##          07  Rubin-pooled MWAS under the sensitivity covariates
##          08  included versus excluded participants (Table S1)
##          09  Figures 1, 2, 4 and S4, S5, S8, S9
##          10  causal diagram (Figure S2)
##          11  SALSA-WHICAP meta-analysis (Figures S10, S11; Table S13)
##          12  complete-case comparison (Figure S7)
##          13  MWAS panel (Figure 3)
##          14  Table 2 and taurine adducts (Figure S3)
##          15  study timeline (Figure S1)
##          16  exposure-window sensitivity (Figure S6)
##          17  1998 CALINE4 NOx assignment (Table S14)
##          18  detection frequency (Tables S15, S16)
##          19  pooled-QC coefficients of variation (Table S17)
##          20  season of blood draw (Table S18)
##          21  Supporting Information tables (Tables S1-S18)
##          22  Table 1
##
## ---------------------------

library(here)

REV_ROOT <- Sys.getenv("SALSA_OUTPUT_ROOT", unset = "revision_output")

step <- function(script, ...) list(file.path("scripts", "stage2_analysis", script), ...)

## step id = list(script, environment variables)
revision_steps <- list(
  `01`     = step("01-exposure_windows.R"),
  `02`     = step("02-composites.R"),
  `03`     = step("03-mwas.R"),
  `04`     = step("04-mwas_annotation.R"),
  `05`     = step("05-pathway.R"),
  `06`     = step("06-imputation.R"),
  `06_w3`  = step("06-imputation.R", "IMPUTATION_EXPOSURE=comp_pca_all_w3"),
  `06_w10` = step("06-imputation.R", "IMPUTATION_EXPOSURE=comp_pca_all_w10"),
  `07`     = step("07-imputation_covar_sen.R"),
  `08`     = step("08-cohort_comparison.R"),
  `09`     = step("09-figures.R"),
  `10`     = step("10-dag_figure.R"),
  `11`     = step("11-whicap_meta.R"),
  `12`     = step("12-complete_case_figure.R"),
  `13`     = step("13-mwas_panel.R"),
  `14`     = step("14-table2_taurine.R"),
  `15`     = step("15-timeline_figure.R"),
  `16`     = step("16-window_figure.R"),
  `17`     = step("17-nox_1998.R"),
  `18`     = step("18-detection.R"),
  `19`     = step("19-qc_cv.R"),
  `20`     = step("20-season.R"),
  `21`     = step("21-supplement_tables.R"),
  `22`     = step("22-table1.R")
)

## Which steps to run: command line argument, the STEPS object, or all of them
if (!exists("STEPS")) {
  args <- commandArgs(trailingOnly = TRUE)
  STEPS <- if (length(args) > 0) {
    trimws(unlist(strsplit(args[1], ",")))
  } else {
    names(revision_steps)
  }
}

unknown <- setdiff(STEPS, names(revision_steps))
if (length(unknown) > 0) {
  stop("Unknown step(s): ", paste(unknown, collapse = ", "),
       ". Valid steps: ", paste(names(revision_steps), collapse = ", "))
}

log_dir <- here::here(REV_ROOT, "logs")
dir.create(log_dir, showWarnings = FALSE, recursive = TRUE)

stamp <- format(Sys.time(), "%Y%m%d_%H%M%S")

message(strrep("=", 78))
message("  SALSA air toxicants - analysis pipeline")
message("  output root : ", here::here(REV_ROOT))
message("  steps       : ", paste(STEPS, collapse = ", "))
message(strrep("=", 78))

run_summary <- STEPS |>
  lapply(function(step) {
    script <- revision_steps[[step]][[1]]
    env    <- c(paste0("SALSA_OUTPUT_ROOT=", REV_ROOT),
                unlist(revision_steps[[step]][-1]))
    path   <- here::here(script)
    log    <- file.path(log_dir, paste0(stamp, "_", step, ".log"))

    message("\n>>> ", step, ": ", script)
    message("    log -> ", log)

    started <- Sys.time()
    status <- system2(
      file.path(R.home("bin"), "Rscript"),
      args = c("--vanilla", shQuote(path)),
      stdout = log, stderr = log, env = env
    )
    elapsed <- round(as.numeric(difftime(Sys.time(), started, units = "mins")), 1)

    message("    ", if (status == 0) "OK" else paste0("FAILED (status ",
                                                      status, ")"),
            " in ", elapsed, " min")

    data.frame(step = step, script = script, status = status,
               ok = status == 0, minutes = elapsed, log = log)
  }) |>
  do.call(what = rbind)

message("\n", strrep("=", 78))
message("  Run summary")
message(strrep("=", 78))
print(run_summary[, c("step", "ok", "minutes")], row.names = FALSE)

summary_path <- file.path(log_dir, paste0(stamp, "_run_summary.csv"))
utils::write.csv(run_summary, summary_path, row.names = FALSE)
message("\nSummary written to ", summary_path)

if (any(!run_summary$ok)) {
  message("\nFailed steps: ",
          paste(run_summary$step[!run_summary$ok], collapse = ", "))
  message("Check the logs listed above.")
}

#--------------------------------End of the code--------------------------------
