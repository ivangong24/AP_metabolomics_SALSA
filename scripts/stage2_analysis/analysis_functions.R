## ---------------------------
##
## Script name: analysis_functions.R
## Purpose of script: Shared paths, configuration and helper functions for the
##                    revision analyses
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
## Notes: Sourced by every script in scripts/revision/. Defines
##        - the output root (rev_here(), rev_dir()) and table/figure savers;
##        - the covariate sets (covar = primary, covar_sen = sensitivity);
##        - the exposures analysed: the PC1 index (5-year, plus 3- and
##          10-year windows), the cross-fitted WQS index and the eight single
##          pollutants (each with 3- and 10-year window arms), and the
##          populations (all, all predx, demcind, no demcind);
##        - make_pca_index() for the PC1 index and crossfit_composite() for
##          the cross-fitted WQS index;
##        - labels, significance classes, annotation-confidence helpers and
##          Rubin-pooled table annotation shared by the figure and table
##          scripts.
##        WINDOW_POLLUTANTS is read from the window PCA loadings saved by
##        01-exposure_windows.R when that file exists.
##
## ---------------------------

REV_ROOT <- Sys.getenv("SALSA_OUTPUT_ROOT", unset = "revision_output")

rev_here <- function(...) here::here(REV_ROOT, ...)

rev_dir <- function(...) {
  path <- rev_here(...)
  dir.create(path, showWarnings = FALSE, recursive = TRUE)
  path
}

rev_announce <- function(script_name) {
  message(strrep("=", 78))
  message("  ", script_name)
  message("  output root: ", rev_here())
  message(strrep("=", 78))
}

# Shared configuration -------------------------------------------------------

covar_list <- list(
  covar = quote_all(age_at_blooddraw, gender, edu_year, mh62,
                    ruca_metro, nses,
                    wave, demcind),

  covar_sen = quote_all(age_at_blooddraw, gender, edu_year, mh62,
                        ruca_metro, nses,
                        alcohol_drinking, pa3_met_if_ca,
                        bmi_at_blooddraw, diab_at_blooddraw,
                        wave, demcind)
)

covars_list_new <- covar_list |>
  purrr::map(function(covars){
    covars |>
      purrr::discard(~ str_detect(.x, regex("demcind", ignore_case = TRUE)))
  })

covars_weight_list <- covar_list |>
  purrr::map(function(covars){
    covars |>
      purrr::discard(~ str_detect(.x, "demcind|dcst|wave|batch"))
  })

make_exp_groups <- function(data) {
  exp_vars <- data |>
    dplyr::select(dplyr::starts_with("exp_")) |>
    dplyr::select(-dplyr::matches("o3|zinc|_iqr$")) |>
    names()

  list(all = exp_vars)
}

## The eight pollutants of the mixture (5-year averages)
mixture_pollutants <- c("exp_benzene", "exp_butadiene", "exp_chromium",
                        "exp_lead", "exp_no2", "exp_nickel", "exp_pm2.5",
                        "exp_nox")

single_pollutant_exposures <- paste0(mixture_pollutants, "_iqr")

window_pca_exposures <- c("comp_pca_all_w3", "comp_pca_all_w10")

## Exposure-window sensitivity analyses: 3- and 10-year averages ("" = 5-year)
MWAS_WINDOWS <- c("w3", "w10")

ALL_MWAS_WINDOWS <- c("", MWAS_WINDOWS)

WINDOW_YEARS <- c(w3 = 3, w5 = 5, w10 = 10)

## Pollutants carried by each window (the 3-year window has no NOx)
window_pollutant_map <- function() {
  fallback <- list(w3  = setdiff(mixture_pollutants, "exp_nox"),
                   w10 = mixture_pollutants)[MWAS_WINDOWS]

  path <- rev_here("data", "processed", "exposure_windows_revision.RData")
  if (!file.exists(path)) return(fallback)

  env <- new.env()
  ok <- try(load(path, envir = env), silent = TRUE)
  if (inherits(ok, "try-error") || is.null(env$window_pca_loadings)) {
    return(fallback)
  }

  m <- env$window_pca_loadings |>
    dplyr::filter(window %in% MWAS_WINDOWS) |>
    dplyr::distinct(window, pollutant) |>
    (\(d) split(paste0("exp_", d$pollutant), d$window))()

  if (!all(MWAS_WINDOWS %in% names(m))) return(fallback)
  m[MWAS_WINDOWS] |> purrr::map(~ intersect(mixture_pollutants, .x))
}

WINDOW_POLLUTANTS <- window_pollutant_map()

## The raw pollutant columns of one window. window = "" is the 5-year primary.
pollutants_for_window <- function(window = "") {
  if (identical(window, "")) return(mixture_pollutants)
  paste0(WINDOW_POLLUTANTS[[window]], "_", window)
}

single_pollutant_exposures_for <- function(window = "") {
  paste0(pollutants_for_window(window), "_iqr")
}

crossfit_exposure_for <- function(prefix, window = "") {
  if (identical(window, "")) paste0(prefix, "all")
  else paste0(prefix, "all_", window)
}

## All window sets, flattened
all_single_pollutant_exposures <- ALL_MWAS_WINDOWS |>
  purrr::map(single_pollutant_exposures_for) |>
  unlist(use.names = FALSE)

all_raw_pollutants <- ALL_MWAS_WINDOWS |>
  purrr::map(pollutants_for_window) |>
  unlist(use.names = FALSE)

exposure_window <- function(exposure_var) {
  x <- as.character(exposure_var)
  pat <- paste0("_(", paste(MWAS_WINDOWS, collapse = "|"), ")(_iqr|_q)?$")
  tag <- stringr::str_match(x, pat)[, 2]
  ifelse(is.na(tag), "", tag)
}

exposure_window_years <- function(exposure_var) {
  tag <- stringr::str_match(as.character(exposure_var),
                            "_(w[0-9]+)(_iqr|_q)?$")[, 2]
  ifelse(is.na(tag), 5, unname(WINDOW_YEARS[tag]))
}

untagged_exposure <- function(exposure_var) {
  x <- as.character(exposure_var)
  w <- exposure_window(x)
  out <- purrr::map2_chr(x, w, function(nm, tag){
    if (identical(tag, "")) return(nm)
    stringr::str_remove(nm, paste0("_", tag, "(?=(_iqr|_q)?$)"))
  })
  out
}

## Window arms of the cross-fitted WQS index and the single pollutants
window_mwas_exposures <- MWAS_WINDOWS |>
  purrr::map(function(w){
    c(crossfit_exposure_for("comp_wqs_cf_", w),
      single_pollutant_exposures_for(w))
  }) |>
  unlist(use.names = FALSE)

## Exposures of the pooled repeated-measures MWAS. comp_pca_all must stay
## first: 03-mwas.R estimates the within-participant correlation on its design.
rev_exposure_vars_list <- list(
  total = c("comp_pca_all", "comp_wqs_cf_all",
            single_pollutant_exposures, window_pca_exposures,
            window_mwas_exposures)
)

## Full cohort and dementia/CIND strata carry every exposure; the
## pre-diagnosis population carries the 5-year exposures and the PC1 windows.
STRATA_POPULATIONS <- c("all", "no demcind", "demcind")

PREDX_POPULATION      <- "all predx"
PREDX_EXTRA_EXPOSURES <- single_pollutant_exposures

restricted_exposures <- c(single_pollutant_exposures, window_mwas_exposures)

is_restricted_exposure <- function(exposure_var) {
  as.character(exposure_var) %in% restricted_exposures
}

is_single_pollutant <- function(exposure_var) {
  as.character(exposure_var) %in% all_single_pollutant_exposures
}

exposures_for <- function(study, population, available = NULL) {
  exps <- if (exists("exposure_vars_list", inherits = TRUE)) {
    get("exposure_vars_list")[[study]]
  } else {
    rev_exposure_vars_list[[study]]
  }
  if (!is.null(available)) exps <- intersect(exps, available)
  if (!population %in% STRATA_POPULATIONS) {
    allowed <- if (identical(population, PREDX_POPULATION)) {
      PREDX_EXTRA_EXPOSURES
    } else {
      character(0)
    }
    exps <- exps[!is_restricted_exposure(exps) | exps %in% allowed]
  }
  exps
}

## Human-readable labels used in figures and tables
rev_exposure_labels <- c(
  comp_pca_all             = "PCA all toxicants (unsupervised)",
  comp_wqs_cf_all          = "WQS all toxicants (cross-fitted)",
  exp_benzene_iqr          = "Benzene",
  exp_butadiene_iqr        = "1,3-Butadiene",
  exp_chromium_iqr         = "Chromium",
  exp_lead_iqr             = "Lead",
  exp_no2_iqr              = "NO2",
  exp_nickel_iqr           = "Nickel",
  `exp_pm2.5_iqr`          = "PM2.5",
  exp_nox_iqr              = "NOx",
  comp_pca_all_w3          = "PCA, 3-year window (7 pollutants)",
  comp_pca_all_w10         = "PCA, 10-year window"
)

rev_exposure_labels <- c(
  rev_exposure_labels,
  MWAS_WINDOWS |>
    purrr::map(function(w){
      exps <- c(crossfit_exposure_for("comp_wqs_cf_", w),
                single_pollutant_exposures_for(w))
      base <- unname(rev_exposure_labels[untagged_exposure(exps)])
      n_p  <- length(WINDOW_POLLUTANTS[[w]])
      note <- ifelse(startsWith(exps, "comp_") & n_p < length(mixture_pollutants),
                     paste0(" (", n_p, " pollutants)"), "")
      stats::setNames(
        paste0(base, ", ", WINDOW_YEARS[[w]], "-year window", note),
        exps)
    }) |>
    unlist()
)

rev_label <- function(exp_name) {
  if (length(exp_name) == 0) return(character(0))
  as.character(ifelse(exp_name %in% names(rev_exposure_labels),
                      rev_exposure_labels[exp_name], exp_name))
}

## Population labels
rev_population_labels <- c(
  "all"        = "All",
  "no demcind" = "No dem/CIND",
  "demcind"    = "Dem/CIND",
  "all predx"  = "All, pre-diagnosis"
)

rev_population_label <- function(population) {
  if (length(population) == 0) return(character(0))
  as.character(ifelse(population %in% names(rev_population_labels),
                      rev_population_labels[population], population))
}

## Markdown variant, for the figure text ggtext renders --------------------
rev_exposure_labels_md <- (function(){
  keep <- stringr::str_detect(names(rev_exposure_labels),
                              "^exp_(no2|nox|pm2\\.5)(_w[0-9]+)?_iqr$")
  labs <- rev_exposure_labels[keep]
  stats::setNames(
    labs |>
      stringr::str_replace("^NOx",     "NO<sub>x</sub>") |>
      stringr::str_replace("^NO2",     "NO<sub>2</sub>") |>
      stringr::str_replace("^PM2\\.5", "PM<sub>2.5</sub>"),
    names(labs))
})()

rev_label_md <- function(exp_name) {
  if (length(exp_name) == 0) return(character(0))
  as.character(ifelse(exp_name %in% names(rev_exposure_labels_md),
                      rev_exposure_labels_md[exp_name], rev_label(exp_name)))
}

## Shared significance palette -------------------------------------------------
SIG_COLORS <- c("FDR < 0.05" = "#B73F42",
                "FDR < 0.10" = "#436C85",
                "P < 0.05"   = "#DE9960")

## Class order
SIG_LEVELS <- c(names(SIG_COLORS), "NS")

sig_class <- function(p_value, adj_p_value) {
  factor(
    dplyr::case_when(
      adj_p_value < 0.05 ~ "FDR < 0.05",
      adj_p_value < 0.10 ~ "FDR < 0.10",
      p_value     < 0.05 ~ "P < 0.05",
      TRUE               ~ "NS"),
    levels = SIG_LEVELS)
}

# Identification confidence --------------------------------------------------

STEREO_PREFIX <- "^(d|l|dl|r|s|rs|\\(r\\)|\\(s\\)|\\(rs\\)|\\(\\+\\)|\\(-\\)|cis|trans|allo)-"

candidate_list <- function(compound) {
  compound |>
    stringr::str_split(";") |>
    purrr::map(~ stringr::str_squish(.x)) |>
    purrr::map(~ .x[.x != "" & !is.na(.x)])
}

## Distinct compounds after folding away duplicates and stereodescriptors.
n_candidate_compounds <- function(compound) {
  candidate_list(compound) |>
    purrr::map_int(function(v){
      if (length(v) == 0) return(NA_integer_)
      length(unique(stringr::str_remove_all(
        stringr::str_remove(stringr::str_to_lower(v),
                            stringr::regex(STEREO_PREFIX)),
        "[[:space:]\\-]")))
    })
}

candidate_display_name <- function(compound) {
  candidate_list(compound) |>
    purrr::map_chr(function(v){
      if (length(v) == 0) return(NA_character_)
      short <- v[which.min(nchar(v))]
      out <- stringr::str_remove(short,
                                 stringr::regex(STEREO_PREFIX,
                                                ignore_case = TRUE))
      paste0(toupper(substr(out, 1, 1)), substr(out, 2, nchar(out)))
    })
}

annotation_confidence_level <- function(reference, compound) {
  n_cand <- n_candidate_compounds(compound)
  dplyr::case_when(
    is.na(reference)                              ~ NA_integer_,
    reference == "In House Library" & n_cand == 1 ~ 1L,
    reference == "In House Library"               ~ 3L,
    TRUE                                          ~ 3L
  )
}

# Small helpers --------------------------------------------------------------

as01 <- function(x) {
  if (is.numeric(x)) return(as.numeric(x))
  dplyr::case_when(
    as.character(x) == "Dementia/CIND"    ~ 1,
    as.character(x) == "No Dementia/CIND" ~ 0,
    TRUE ~ NA_real_
  )
}

quantile_score <- function(x, breaks) {
  breaks <- unique(breaks)
  if (length(breaks) < 2) return(rep(0L, length(x)))
  q <- as.integer(cut(x, breaks = breaks,
                      include.lowest = TRUE, labels = FALSE)) - 1L
  q[!is.na(x) & x <= min(breaks, na.rm = TRUE)] <- 0L
  q[!is.na(x) & x >= max(breaks, na.rm = TRUE)] <- length(breaks) - 2L
  q
}

## Quartile-score a whole exposure matrix on its own quantiles
quantile_score_matrix <- function(data, vars) {
  data |>
    dplyr::mutate(
      dplyr::across(dplyr::all_of(vars),
                    ~ quantile_score(.x, stats::quantile(.x, probs = 0:4 / 4,
                                                         na.rm = TRUE)))
    )
}

rev_save_table <- function(tbl, name, topic) {
  path <- file.path(rev_dir("tables", topic), paste0(name, ".xlsx"))
  writexl::write_xlsx(tbl, path)
  message("  table -> ", path)
  invisible(path)
}

REV_TEXT <- theme(
  plot.title    = element_text(face = "bold", size = 18, hjust = 0.5),
  plot.subtitle = element_text(size = 14),
  plot.caption  = element_text(size = 12),
  axis.title    = element_text(face = "bold", size = 16),
  axis.text     = element_text(size = 14),
  strip.text    = element_text(face = "bold", size = 16),
  legend.title  = element_text(face = "bold", size = 14),
  legend.text   = element_text(size = 13),
  plot.tag      = element_text(face = "bold", size = 26)
)

## Coefficient-agreement scatter, shared SI style ------------------------------
SI_SCATTER_COLS <- c("#B73F42", "#DE9960", "#436C85")

si_agreement_scatter <- function(dat, xlab, ylab, title, subtitle = NULL,
                                 legend_name = "Significance",
                                 shape_name = "Column",
                                 add_identity = TRUE,
                                 show_shape_legend = TRUE,
                                 corner_labels = NULL) {
  stopifnot(all(c("x", "y", "class", "column_type", "panel") %in% names(dat)))
  lev <- setdiff(levels(dat$class), "NS")
  cols <- stats::setNames(SI_SCATTER_COLS[seq_along(lev)], lev)

  p <- ggplot2::ggplot(dat, ggplot2::aes(x = .data$x, y = .data$y)) +
    ggplot2::geom_hline(yintercept = 0, linetype = "dotted", colour = "grey60") +
    ggplot2::geom_vline(xintercept = 0, linetype = "dotted", colour = "grey60")

  if (add_identity) {
    p <- p + ggplot2::geom_abline(slope = 1, intercept = 0, linetype = "22",
                                  linewidth = 0.5, colour = "grey45")
  }

  p +
    ggplot2::geom_point(
      data = ~ dplyr::filter(.x, .data$class == "NS"),
      ggplot2::aes(shape = .data$column_type),
      colour = "grey70", alpha = 0.5, size = 1.5) +
    ggplot2::geom_point(
      data = ~ dplyr::filter(.x, .data$class != "NS"),
      ggplot2::aes(colour = .data$class, shape = .data$column_type),
      alpha = 0.7, size = 2) +
    ggplot2::geom_smooth(method = "lm", formula = y ~ x, se = TRUE,
                         colour = "black", linewidth = 0.8, alpha = 0.2) +
    ggplot2::scale_colour_manual(values = cols, name = legend_name,
                                 drop = FALSE) +
    ggplot2::scale_shape_manual(
      values = c("C18/neg-" = 16, "HILIC/pos+" = 17), name = shape_name,
      guide = if (show_shape_legend) "legend" else "none") +
    ggpubr::stat_cor(method = "pearson", label.x.npc = "left",
                     label.y.npc = "top", size = 5.5, fontface = "italic") +
    (if (!is.null(corner_labels))
      ggplot2::geom_text(
        data = corner_labels,
        ggplot2::aes(x = Inf, y = -Inf, label = .data$label),
        hjust = 1.04, vjust = -0.35, size = 4, lineheight = 1.15,
        colour = "grey25", inherit.aes = FALSE)
     else NULL) +
    ggplot2::facet_wrap(~ panel, scales = "free") +
    ggplot2::labs(title = title, subtitle = subtitle, x = xlab, y = ylab) +
    ggplot2::theme_classic() +
    ggplot2::theme(
      plot.title    = ggplot2::element_text(face = "bold", size = 16,
                                            hjust = 0.5),
      plot.subtitle = ggplot2::element_text(size = 12, colour = "grey30",
                                            hjust = 0.5, lineheight = 1.2),
      axis.title    = ggplot2::element_text(face = "bold", size = 14),
      axis.text     = ggplot2::element_text(size = 13),
      strip.text    = ggplot2::element_text(face = "bold", size = 14),
      legend.position   = "bottom",
      legend.box        = "horizontal",
      legend.background = ggplot2::element_rect(colour = "grey80",
                                                fill = "white",
                                                linewidth = 0.5),
      legend.margin     = ggplot2::margin(4, 6, 4, 6),
      legend.title      = ggplot2::element_text(face = "bold", size = 13),
      legend.text       = ggplot2::element_text(size = 12))
}

si_scatter_class <- function(p_x, p_y, label_x, label_y, alpha = 0.05,
                             both_label = "Both P < 0.05") {
  factor(dplyr::case_when(
    p_x < alpha & p_y < alpha ~ both_label,
    p_x < alpha               ~ label_x,
    p_y < alpha               ~ label_y,
    TRUE                      ~ "NS"),
    levels = c(both_label, label_x, label_y, "NS"))
}

## Percent difference ---------------------------------------------------------
add_percent_difference <- function(df, conf = 0.95) {
  if (!all(c("logFC", "t") %in% names(df))) return(df)
  z  <- stats::qnorm(1 - (1 - conf) / 2)
  se <- ifelse(is.finite(df$t) & df$t != 0, df$logFC / df$t, NA_real_)
  df |>
    dplyr::mutate(
      pct_diff    = (2^.data$logFC - 1) * 100,
      pct_diff_lo = (2^(.data$logFC - z * se) - 1) * 100,
      pct_diff_hi = (2^(.data$logFC + z * se) - 1) * 100
    ) |>
    dplyr::relocate(pct_diff, pct_diff_lo, pct_diff_hi, .after = "logFC")
}

ANNOT_COLS <- c("compound", "n_candidates", "confidence_level", "chemical_id",
                "multiple_match", "reference", "confidence", "adduct",
                "delta_ppm", "formula", "isotope_group", "plausible_esi",
                "ms2_evidence")

pooled_annotation_lookup <- local({
  cache <- NULL
  function() {
    if (is.null(cache)) {
      env <- new.env()
      load(rev_here("data", "metabolomics", "results",
                    "mwas_annotation_revision.RData"), envir = env)
      cache <<- list(
        c18   = env$mwas_full_annotated_list_c18,
        hilic = env$mwas_full_annotated_list_hilic
      ) |>
        purrr::map(~ .x[["total"]][["all"]][["covar"]][["comp_pca_all"]] |>
                     dplyr::select(met, dplyr::all_of(ANNOT_COLS))) |>
        purrr::list_rbind(names_to = "platform")
    }
    cache
  }
})

annotate_pooled_table <- function(pooled, conf = 0.95) {
  pooled |>
    dplyr::mutate(
      mz = as.numeric(stringr::str_split_i(.data$met, "_", 3)),
      rt = as.numeric(stringr::str_split_i(.data$met, "_", 4)),
      tcrit       = stats::qt(1 - (1 - conf) / 2, df = .data$df_br),
      pct_diff    = (2^.data$qbar - 1) * 100,
      pct_diff_lo = (2^(.data$qbar - .data$tcrit * .data$se_pooled) - 1) * 100,
      pct_diff_hi = (2^(.data$qbar + .data$tcrit * .data$se_pooled) - 1) * 100,
      .after = "met"
    ) |>
    dplyr::select(-"tcrit") |>
    dplyr::left_join(pooled_annotation_lookup(), by = c("platform", "met")) |>
    dplyr::arrange(.data$platform, .data$p_pooled)
}

save_pooled_annotated <- function(pooled, name) {
  rev_save_table(annotate_pooled_table(pooled), paste0(name, "_annotated"),
                 "imputation")
}

REV_TEXT_PANEL <- theme(
  axis.title   = element_text(face = "bold", size = 19),
  axis.text    = element_text(size = 18),
  strip.text   = element_text(face = "bold", size = 19),
  legend.title = element_text(face = "bold", size = 17),
  legend.text  = element_text(size = 16)
)

rev_wrap_axis_titles <- function(p, width = 38) {
  wrap_one <- function(lab) {
    if (is.character(lab) && length(lab) == 1 && !is.na(lab)) {
      stringr::str_wrap(lab, width)
    } else {
      lab
    }
  }
  if (!is.null(p$labels$y)) p <- p + ggplot2::labs(y = wrap_one(p$labels$y))
  if (!is.null(p$labels$x)) p <- p + ggplot2::labs(x = wrap_one(p$labels$x))
  p
}

rev_save_plot <- function(plot, name, topic, width = 10, height = 7,
                          post = NULL) {
  path <- file.path(rev_dir("figures", topic), paste0(name, ".png"))
  p <- plot & REV_TEXT
  if (!is.null(post)) p <- p & post
  ggplot2::ggsave(path, p, width = width, height = height,
                  dpi = 300, bg = "white")
  message("  figure -> ", path)
  invisible(path)
}

# Parallel fits over the imputed datasets ------------------------------------

## Number of parallel workers (environment variable SALSA_WORKERS)
rev_workers <- function() {
  as.integer(Sys.getenv("SALSA_WORKERS",
                        unset = max(1, parallelly::availableCores() - 1)))
}

## Run fit_fun(imp, platform) for every imputation x platform in parallel and
## stack the results. The fits use no random numbers, so the results do not
## depend on the number of workers (seed = NULL leaves the RNG untouched).
fit_imputations <- function(fit_fun, m, platforms = c("c18", "hilic")) {
  jobs <- tidyr::expand_grid(imp = seq_len(m), platform = platforms)

  old_plan <- future::plan(future::multisession,
                           workers = min(rev_workers(), nrow(jobs)))
  on.exit(future::plan(old_plan), add = TRUE)
  old_opts <- options(future.globals.maxSize = 16 * 1024^3)
  on.exit(options(old_opts), add = TRUE)

  furrr::future_pmap(jobs, function(imp, platform) fit_fun(imp, platform),
                     .options = furrr::furrr_options(seed = NULL)) |>
    purrr::list_rbind()
}

# A. Unsupervised PCA exposure index -----------------------------------------

make_pca_index <- function(data, vars, name,
                           id_cols = c("rand_id", "blood_date")) {

  dat <- data |>
    dplyr::select(dplyr::all_of(c(id_cols, vars))) |>
    tidyr::drop_na()

  dat_q <- quantile_score_matrix(dat, vars)

  pca_fit <- stats::prcomp(dat_q[vars], center = TRUE, scale. = TRUE)

  loadings_pc1 <- pca_fit$rotation[, 1]
  scores_pc1   <- pca_fit$x[, 1]

  if (sum(loadings_pc1 < 0) > sum(loadings_pc1 > 0)) {
    loadings_pc1 <- -loadings_pc1
    scores_pc1   <- -scores_pc1
    message("    PC1 sign flipped so most loadings are positive")
  }

  pve <- summary(pca_fit)$importance[2, ]

  message("    ", name, ": PC1 explains ", round(100 * pve[1], 1),
          "% of the variance in ", length(vars), " quartile-scored pollutants")
  message("    PC1 loadings: ",
          paste(names(loadings_pc1), round(loadings_pc1, 3),
                sep = " = ", collapse = ", "))

  composites <- dat |>
    dplyr::select(dplyr::all_of(id_cols)) |>
    dplyr::mutate(!!name := as.numeric(scores_pc1))

  list(pca_fit = pca_fit, composites = composites,
       loadings = loadings_pc1, pve = pve, name = name, vars = vars)
}

# B. Cross-fitted WQS index ----------------------------------------------------

## Participant-level fold assignment. Re-seeded on every call, so every
## cross-fitted index built on the same participant set shares its folds.
make_participant_folds <- function(ids, k, seed = 42) {
  set.seed(seed)
  tibble::tibble(rand_id = ids,
                 fold = sample(rep_len(seq_len(k), length(ids))))
}

## One row per participant (first specimen), with dementia/CIND as the outcome
participant_frame <- function(data, vars, covars_weight) {
  data |>
    dplyr::arrange(rand_id, blood_date) |>
    dplyr::distinct(rand_id, .keep_all = TRUE) |>
    dplyr::mutate(event = as01(demcind)) |>
    dplyr::select(dplyr::any_of(c("rand_id", "blood_date", "event",
                                  vars, covars_weight))) |>
    tidyr::drop_na()
}

## Score held-out specimens on the training folds' quartile breakpoints
score_holdout <- function(train, test, vars, weights) {
  scored <- purrr::map(vars, function(v) {
    brks <- stats::quantile(train[[v]], probs = 0:4 / 4, na.rm = TRUE)
    quantile_score(test[[v]], brks) * unname(weights[v])
  })
  Reduce(`+`, scored)
}

## k-fold cross-fitting: WQS weights are estimated on k - 1 folds (40/60
## training/validation split, b bootstraps, rh repeated holdouts) and applied
## to every specimen of the held-out fold.
crossfit_composite <- function(data, vars, covars_weight,
                               k = 5, b_wqs = 200, rh_wqs = 5, seed = 42) {

  pdat  <- participant_frame(data, vars, covars_weight)
  folds <- make_participant_folds(unique(pdat$rand_id), k, seed = seed)

  pdat <- pdat |> dplyr::left_join(folds, by = "rand_id")
  sdat <- data |>
    dplyr::left_join(folds, by = "rand_id") |>
    dplyr::filter(!is.na(fold))

  fold_fits <- seq_len(k) |>
    purrr::map(function(f) {
      message("    WQS fold ", f, "/", k,
              " (train n = ", sum(pdat$fold != f), " participants)")

      train <- pdat |> dplyr::filter(fold != f)
      test  <- sdat |> dplyr::filter(fold == f)

      fit <- run_wqs(
        data = train |> dplyr::mutate(event = factor(event)),
        outcome = "event", mix_name = vars, covariates = covars_weight,
        id_cols = "rand_id", q = 4, validation = 0.6, b = b_wqs,
        b1_pos = TRUE, b_constr = FALSE, rh = rh_wqs,
        family = "binomial", seed = seed
      )
      w <- fit$model$final_weights
      weights <- stats::setNames(w$Estimate, as.character(w$mix_name))[vars]

      scores <- test |>
        dplyr::select(rand_id, blood_date) |>
        dplyr::mutate(score = score_holdout(train, test, vars, weights),
                      fold = f)

      weight_tbl <- tibble::tibble(
        fold      = f,
        pollutant = vars,
        weight    = unname(weights[vars])
      )

      list(scores = scores, weights = weight_tbl)
    })

  list(
    scores  = fold_fits |> purrr::map("scores") |> purrr::list_rbind(),
    weights = fold_fits |> purrr::map("weights") |> purrr::list_rbind()
  )
}

#--------------------------------End of the code--------------------------------
