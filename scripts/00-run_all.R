## ---------------------------
##
## Script name: 00-run_all.R
## Purpose of script: Master script to reproduce the analysis of air toxicant
##                    exposure and the plasma metabolome in SALSA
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
## Notes: Run from the project root. Two stages:
##
##        Stage 1, scripts/stage1_data_preparation/: sourced in this session,
##        in order (04-annotation.R uses objects created by 01 and 02).
##          01-functions.R               packages and shared helpers
##          02-load_data.R               exposure, CALINE4, SALSA, metabolomics
##          03-clean_data.R              cohort cleaning, exposure averaging,
##                                       quartile scores and the PC1 index
##          04-annotation.R              in-house library and xMSannotator
##          05-salsa_whicap_alignment.R  SALSA-WHICAP feature alignment
##
##        Stage 2, scripts/stage2_analysis/: analysis, figures and tables,
##        including Table 1. 00-run_analysis.R runs steps 01-22 in order,
##        each in a fresh R session with its own log.
##
## ---------------------------

rm(list = ls())

start_time <- Sys.time()

stage1_steps <- c("01-functions.R", "02-load_data.R", "03-clean_data.R",
                  "04-annotation.R", "05-salsa_whicap_alignment.R")

for (script in stage1_steps) {
  message("\n>>> Stage 1: ", script)
  source(here::here("scripts", "stage1_data_preparation", script))
}

message("\n>>> Stage 2")
source(here::here("scripts", "stage2_analysis", "00-run_analysis.R"))

message("\nTotal time: ",
        round(as.numeric(difftime(Sys.time(), start_time, units = "mins")), 1),
        " min")

writeLines(capture.output(sessionInfo()),
           here::here("revision_output", "logs", "sessionInfo.txt"))

#--------------------------------End of the code--------------------------------
