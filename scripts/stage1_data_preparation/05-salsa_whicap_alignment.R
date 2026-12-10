## ---------------------------
##
## Script name: 05-salsa_whicap_alignment.R
## Purpose of script: To align SALSA and WHICAP LC-HRMS features with apLCMS,
##                    within platform, for the cross-cohort meta-analysis
##
## Author: Yufan Gong
##
## Date Created: 2026-05-11
##
## Date Modified: 2026-12-09
##
## Copyright (c) Yufan Gong, 2026
## Email: ivangong@ucla.edu
##
## ---------------------------
##
## Notes:
##   Reads
##   - SALSA ComBat-corrected feature matrices
##     data/metabolomics/processed/{c18,hil}_raw_combat.Rdata (rownames
##     mz_rt_<mz>_<time>, one column per specimen).
##   - WHICAP feature-level summaries provided by the WHICAP investigators,
##     data/metabolomics/alignment/{c18neg,hilpos}_feature_level_summary.txt
##     (columns mz, time, mean, sd; features detected in >= 70% of WHICAP
##     samples, untransformed intensities).
##   Does
##   - apLCMS retention-time correction (adjust.time) and feature alignment
##     (feature.align) separately for C18/negative and HILIC/positive, keeping
##     only features present in both cohorts (min.exp = 2) at 10 ppm m/z and
##     30 s retention-time tolerance.
##   Saves (data/metabolomics/alignment/)
##   - Comb_features_{c18,hilic}_salsa_whicap.RData: aligned feature tables.
##   - {salsa,whicap}_{c18,hil}_link.RData: aligned features linked back to
##     each cohort's own m/z and retention time. These crosswalks are read by
##     scripts/stage2_analysis/11-whicap_meta.R (Figures S10, S11;
##     Table S13).
##
## ---------------------------

# 0. Setup -------------------------------------------------------------

# apLCMS is installed from GitHub: remotes::install_github("yufree/apLCMS")
pacman::p_load(apLCMS, here, tidyverse,
               matrixStats, doParallel, parallelly)

options(stringsAsFactors = FALSE)

# parallel backend (apLCMS uses foreach internally)
cl <- makeCluster(max(1, parallelly::availableCores() - 1))
registerDoParallel(cl)

# output directory for aligned features
align_dir <- here::here("data", "metabolomics", "alignment")
dir.create(align_dir, showWarnings = FALSE, recursive = TRUE)

# 1. Helpers ----------------------------------------------------------

# Load a SALSA ComBat-corrected feature matrix (`c18_raw_combat` /
# `hil_raw_combat`) from `.Rdata` and return:
#   $df  — a data frame with mz, time, and one column per sample
#   $mat — the apLCMS feature matrix with columns:
#            col 1 = mz, col 2 = pos (retention time),
#            col 3 = SD of peak intensity, col 4 = mean peak area
# Matrix and data frame are both sorted by (mz, RT), the order in which
# adjust.time() returns features, so adjusted RTs line up row-for-row with
# `df` in the link step even when features share an m/z.
load_salsa_combat <- function(combat_path) {

  env <- new.env()
  load(combat_path, envir = env)
  obj_names <- ls(env)
  stopifnot(length(obj_names) == 1L)
  combat_mat <- get(obj_names[1], envir = env)

  # rownames format: "mz_rt_<mz>_<time>"  →  parts[3] = mz, parts[4] = time
  parts <- stringr::str_split_fixed(rownames(combat_mat), "_", 4)
  mz  <- as.numeric(parts[, 3])
  pos <- as.numeric(parts[, 4])

  intensities <- as.matrix(combat_mat)
  area <- rowMeans(intensities, na.rm = TRUE)
  sd1  <- matrixStats::rowSds(intensities, na.rm = TRUE)

  keep <- !is.na(mz) & !is.na(pos)
  ord  <- order(mz[keep], pos[keep])

  mat <- cbind(mz = mz[keep][ord],  pos = pos[keep][ord],
               sd1 = sd1[keep][ord], area = area[keep][ord])

  df <- intensities[keep, , drop = FALSE][ord, , drop = FALSE] |>
    as.data.frame(check.names = FALSE) |>
    (\(x) cbind(mz = mat[, "mz"], time = mat[, "pos"], x))()

  list(df = df, mat = mat)
}

# Read a WHICAP feature-level summary file (mz, time, mean, sd) and
# return $df (cleaned, sorted by mz and RT) and $mat (apLCMS feature matrix).
load_whicap_summary <- function(path) {

  df <- read.table(path, sep = "\t", header = TRUE,
                   colClasses = "numeric", check.names = FALSE) |>
    dplyr::filter(!is.na(mz), !is.na(time)) |>
    dplyr::distinct(mz, time, .keep_all = TRUE) |>
    dplyr::arrange(mz, time)

  mat <- cbind(mz  = df$mz,  pos  = df$time,
               sd1 = df$sd,  area = df$mean)

  list(df = df, mat = mat)
}

# Run apLCMS retention-time correction + feature alignment for one
# platform. SALSA is index 1 (used by apLCMS as template), WHICAP is
# index 2; min.exp = 2 keeps only features present in BOTH cohorts.
# Tolerances: mz.tol is relative (1e-5 = 10 ppm); chr.tol is in the RT
# unit of the input feature tables (seconds here, so 30 = 30 s).
align_platform <- function(salsa_mat, whicap_mat, platform_tag,
                           mz_tol = 1e-5, chr_tol = 30) {

  features  <- list(salsa = salsa_mat, whicap = whicap_mat)
  features2 <- adjust.time(features, mz.tol = mz_tol, chr.tol = chr_tol)
  aligned   <- feature.align(features2, min.exp = 2,
                             mz.tol = mz_tol, chr.tol = chr_tol)

  comb_ftrs <- as.data.frame(aligned$aligned.ftrs)
  comb_rts  <- as.data.frame(aligned$pk.times)

  colnames(comb_ftrs)[colnames(comb_ftrs) == "exp 1"] <- "salsa_area"
  colnames(comb_ftrs)[colnames(comb_ftrs) == "exp 2"] <- "whicap_area"
  colnames(comb_rts)[colnames(comb_rts)   == "exp 1"] <- "salsa_rt"
  colnames(comb_rts)[colnames(comb_rts)   == "exp 2"] <- "whicap_rt"

  comb_ftrs$match <- rownames(comb_ftrs)
  comb_rts$match  <- rownames(comb_rts)

  comb <- merge(comb_ftrs, comb_rts,
                by = c("match", "mz", "chr", "min.mz", "max.mz")) |>
    dplyr::rename(mz.adj     = mz,
                  time.adj   = chr,
                  min.mz.adj = min.mz,
                  max.mz.adj = max.mz) |>
    dplyr::mutate(alg_match = paste0("mz_rt_",
                                     round(mz.adj, 3), "_",
                                     round(time.adj, 3)),
                  platform  = platform_tag)

  list(
    Comb_features = comb,
    features2     = features2,
    mz.tol        = aligned$mz.tol,
    chr.tol       = aligned$chr.tol,
    n_salsa_in    = nrow(salsa_mat),
    n_whicap_in   = nrow(whicap_mat),
    n_aligned     = nrow(comb)
  )
}

# Attach adjusted RT (col 2 of features2 slot) row-for-row onto a
# per-cohort data frame and merge to the alignment table by (rounded
# mz, adjusted RT). Row order in `cohort_df` must already match the
# adjust.time input matrix.
link_cohort <- function(cohort_df, mz_col, features2_slot,
                        comb_features, cohort_rt_col) {

  cohort_df <- cohort_df[order(cohort_df[[mz_col]], cohort_df$time), ]
  cohort_df$algRT  <- features2_slot[, 2]
  cohort_df$mz.rnd <- round(cohort_df[[mz_col]], 2)
  comb_features$mz.rnd <- round(comb_features$mz.adj, 2)

  merge(comb_features, cohort_df,
        by.x = c("mz.rnd", cohort_rt_col),
        by.y = c("mz.rnd", "algRT"))
}

# 2. Platform-level inputs --------------------------------------------

platform_inputs <- list(
  c18 = list(
    tag              = "c18neg",
    salsa_combat     = here::here("data", "metabolomics", "processed",
                            "c18_raw_combat.Rdata"),
    whicap_summary   = file.path(align_dir,
                                 "c18neg_feature_level_summary.txt"),
    comb_file        = "Comb_features_c18_salsa_whicap.RData",
    salsa_link_file  = "salsa_c18_link.RData",
    whicap_link_file = "whicap_c18_link.RData"
  ),
  hil = list(
    tag              = "hilicpos",
    salsa_combat     = here::here("data", "metabolomics", "processed",
                            "hil_raw_combat.Rdata"),
    whicap_summary   = file.path(align_dir,
                                 "hilpos_feature_level_summary.txt"),
    comb_file        = "Comb_features_hilic_salsa_whicap.RData",
    salsa_link_file  = "salsa_hil_link.RData",
    whicap_link_file = "whicap_hil_link.RData"
  )
)

# 3. Load SALSA + WHICAP feature tables per platform -------------------

salsa_loaded <- platform_inputs |>
  purrr::imap(function(cfg, platform){
    message(paste0("Loading SALSA ComBat matrix for ", platform, " ..."))
    load_salsa_combat(cfg$salsa_combat)
  })

whicap_loaded <- platform_inputs |>
  purrr::imap(function(cfg, platform){
    message(paste0("Loading WHICAP feature-level summary for ",
                   platform, " ..."))
    load_whicap_summary(cfg$whicap_summary)
  })

# 4. Run apLCMS alignment per platform --------------------------------

alignment_results <- list(
  platform_inputs, salsa_loaded, whicap_loaded, names(platform_inputs)
) |>
  purrr::pmap(function(cfg, salsa, whicap, platform){
    message(paste0("Running apLCMS alignment for ", platform, " ..."))
    aln <- align_platform(salsa$mat, whicap$mat, platform_tag = cfg$tag)

    message(sprintf(
      "[%s] SALSA features: %d | WHICAP features: %d | aligned: %d (mz.tol=%.2g, chr.tol=%.2f)",
      cfg$tag, aln$n_salsa_in, aln$n_whicap_in, aln$n_aligned,
      aln$mz.tol, aln$chr.tol))

    aln
  }) |>
  purrr::set_names(names(platform_inputs))

# Save the aligned feature table per platform

list(alignment_results, platform_inputs) |>
  purrr::pwalk(function(aln, cfg){
    Comb_features <- aln$Comb_features
    save(Comb_features, file = file.path(align_dir, cfg$comb_file))
  })

# 5. Link aligned features back to each cohort's records --------------

# SALSA side
list(salsa_loaded, alignment_results, names(platform_inputs)) |>
  purrr::pmap(function(salsa, aln, platform){
    message(paste0("Linking aligned features to SALSA records for ",
                   platform, " ..."))
    link_cohort(salsa$df, mz_col = "mz",
                features2_slot = aln$features2[[1]],
                comb_features  = aln$Comb_features,
                cohort_rt_col  = "salsa_rt")
  }) |>
  purrr::set_names("salsa_c18_link", "salsa_hil_link") |>
  list2env(envir = .GlobalEnv)

# WHICAP side
list(whicap_loaded, alignment_results, names(platform_inputs)) |>
  purrr::pmap(function(whicap, aln, platform){
    message(paste0("Linking aligned features to WHICAP records for ",
                   platform, " ..."))
    link_cohort(whicap$df, mz_col = "mz",
                features2_slot = aln$features2[[2]],
                comb_features  = aln$Comb_features,
                cohort_rt_col  = "whicap_rt")
  }) |>
  purrr::set_names("whicap_c18_link", "whicap_hil_link") |>
  list2env(envir = .GlobalEnv)

# Save link tables to disk
list(
  list("salsa_c18_link",  "whicap_c18_link",
       "salsa_hil_link",  "whicap_hil_link"),
  list(platform_inputs$c18$salsa_link_file,
       platform_inputs$c18$whicap_link_file,
       platform_inputs$hil$salsa_link_file,
       platform_inputs$hil$whicap_link_file)
) |>
  purrr::pwalk(function(obj_name, out_file){
    save(list = obj_name, envir = .GlobalEnv,
         file = file.path(align_dir, out_file))
  })

stopCluster(cl)

#--------------------------------End of the code--------------------------------
