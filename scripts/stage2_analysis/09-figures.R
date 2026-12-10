## ---------------------------
##
## Script name: 09-figures.R
## Purpose of script: To create the exposure, cohort, MWAS-agreement and
##                    pathway figures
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
## Notes:
##   Produces
##     - Figure 1: figures/cohort/participant_specimen_flow.png and .pdf
##     - Figure 2: figures/composites/composite_toxicant_network_covar.png,
##       with tables/composites/pca_loadings_pc1_pc2.xlsx (PC1 loadings) and
##       tables/composites/composite_toxicant_correlations.xlsx (correlation
##       of the PC1 index at each averaging window with each pollutant)
##     - Figure 4: figures/pathway/pathway_heatmap_mummichog_all.png
##     - Figure S4: figures/mwas/predx/wqs_cf_vs_pc1_all_features.png
##     - Figure S5: figures/mwas/predx/predx_vs_all_pc1.png
##     - Figure S8: figures/mwas/total/all/covar/comp_pca_all/
##       si_scatters_comp_pca_all.png
##     - Figure S9: figures/pathway/pathway_heatmap_metapone_all.png
##   Also defines the panel builders (create_combined_panel() and the functions
##   it calls) that 13-mwas_panel.R evaluates to draw Figure 3 from the
##   Rubin-pooled estimates.
##
##   Reads data/metabolomics/results/mwas_results_all_revision.RData
##   (03-mwas.R), data/processed/combined_data_list_revision.RData
##   (02-composites.R), data/processed/salsa_clean.RData,
##   tables/pathway/pathway_results_long.xlsx (05-pathway.R) and
##   tables/imputation/mwas_pooled.xlsx (06-imputation.R).
##
## ---------------------------

source(here::here("scripts", "stage1_data_preparation", "01-functions.R"))
source(here::here("scripts", "stage2_analysis", "analysis_functions.R"))

pacman::p_load("ggh4x", "ggtext")

rev_announce("09-figures.R")

# Load results ---------------------------------------------------------------

load(rev_here("data", "metabolomics", "results",
              "mwas_results_all_revision.RData"))

load(rev_here("data", "processed", "combined_data_list_revision.RData"))

## Populations fitted for a study (also called by 13-mwas_panel.R)
populations_for <- function(study) {
  names(mwas_results_list_c18[[study]])
}

## Identification confidence --------------------------------------------------
## Only Schymanski Level 1 identifications are labelled in Figure 3
VOLCANO_LABEL_MAX_LEVEL <- 1L

# =============================================================================
# Figure 3 panel builders
# =============================================================================
# 09-figures.R does not draw Figure 3 itself. 13-mwas_panel.R evaluates
# the top-level assignments of this file, substitutes the Rubin-pooled
# estimates, and calls create_combined_panel().

# Panel A: volcano plot, both columns overlaid --------------------------------

create_volcano_plot <- function(mwas_result_c18, mwas_result_hilic,
                                annotation_result_c18, annotation_result_hilic,
                                exposure_name,
                                fdr_threshold = 0.05,
                                n_labels = 10,
                                label_size = 4.5) {

  # Helper to prepare data for one column type
  prep_data <- function(mwas_result, annotation_result, column_type) {
    mwas_result |>
      tibble::rownames_to_column("met") |>
      dplyr::left_join(
        annotation_result |>
          dplyr::select(met, chemical_id, compound, multiple_match, reference,
                        dplyr::any_of("VIP_comp1")),
        by = "met"
      ) |>
      dplyr::group_by(met) |>
      dplyr::slice_head(n = 1) |>
      dplyr::ungroup() |>
      dplyr::mutate(column_type = column_type)
  }

  # Combine C18 and HILIC data
  plot_data <- dplyr::bind_rows(
    prep_data(mwas_result_c18, annotation_result_c18, "C18/neg-"),
    prep_data(mwas_result_hilic, annotation_result_hilic, "HILIC/pos+")
  ) |>
    dplyr::mutate(
      neg_log10_p = -log10(P.Value),
      significant = sig_class(P.Value, adj.P.Val)
    )

  plot_data <- plot_data |>
    dplyr::mutate(conf_level = annotation_confidence_level(reference, compound))

  labelable <- plot_data |>
    dplyr::filter(!is.na(compound), compound != "",
                  !is.na(conf_level), conf_level <= VOLCANO_LABEL_MAX_LEVEL)

  always_label <- labelable |>
    dplyr::filter(adj.P.Val < 0.10) |>
    dplyr::pull(met)

  top_mets <- labelable |>
    dplyr::filter(P.Value < 0.05) |>
    dplyr::arrange(P.Value) |>
    dplyr::slice_head(n = n_labels) |>
    dplyr::pull(met) |>
    union(x = always_label)

  plot_data <- plot_data |>
    dplyr::mutate(
      compound_display = candidate_display_name(compound),
      label = ifelse(met %in% top_mets, compound_display, "")
    )

  # Create volcano plot
  ggplot(plot_data, aes(x = logFC, y = neg_log10_p)) +
    geom_point(
      data = \(d) dplyr::filter(d, significant == "NS"),
      aes(shape = column_type),
      color = "grey70", alpha = 0.5, size = 1.5
    ) +
    geom_point(
      data = \(d) dplyr::filter(d, significant != "NS"),
      aes(color = significant, shape = column_type),
      alpha = 0.7, size = 2.5
    ) +
    scale_color_manual(values = SIG_COLORS, name = "Significance",
                       drop = FALSE) +
    scale_shape_manual(
      values = c("C18/neg-" = 16, "HILIC/pos+" = 17),
      name = "Column"
    ) +
    geom_label_repel(
      data = ~ dplyr::filter(.x, label != ""),
      aes(label = label),
      size = label_size, max.overlaps = Inf,
      box.padding = 1.1, point.padding = 0.4,
      label.padding = 0.18, label.size = 0.25,
      force = 12, force_pull = 0.4,
      max.iter = 50000, max.time = 2,
      min.segment.length = 0, segment.color = "grey50",
      segment.size = 0.3, seed = 42,
      show.legend = FALSE
    ) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.20))) +
    scale_x_continuous(expand = expansion(mult = 0.14)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey40") +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed",
               color = "grey40") +
    labs(
      title = rev_label(exposure_name),
      x = expression(bold(Delta*" "*log[2]*" abundance per 1-SD increase in index")),
      y = expression(bold(-log[10](P-value)))
    ) +
    theme_classic() +
    theme(
      plot.title = element_text(face = "bold", size = 16, hjust = 0.5),
      axis.title = element_text(face = "bold", size = 14),
      axis.text = element_text(size = 13),
      legend.position = "right",
      legend.title = element_text(face = "bold", size = 13),
      legend.text = element_text(size = 12)
    )
}

# Panel B: Manhattan plot against m/z, faceted by column ----------------------

create_manhattan <- function(mwas_result_c18, mwas_result_hilic,
                             exposure_name) {

  prep_platform <- function(mwas_result, platform_label) {
    if (!"met" %in% colnames(mwas_result)) {
      mwas_result <- mwas_result |> tibble::rownames_to_column("met")
    }

    mwas_result |>
      dplyr::mutate(
        # Parse m/z from feature name: mz_rt_[mz]_[rt]
        mz = as.numeric(stringr::str_extract(met, "(?<=mz_rt_)[0-9.]+")),
        neg_log10_p = -log10(P.Value),
        significant = sig_class(P.Value, adj.P.Val),
        platform = platform_label
      )
  }

  plot_data <- dplyr::bind_rows(
    prep_platform(mwas_result_c18, "C18/neg−"),
    prep_platform(mwas_result_hilic, "HILIC/pos+")
  )

  count_labels <- plot_data |>
    dplyr::group_by(platform) |>
    dplyr::summarize(
      n_fdr = sum(adj.P.Val < 0.05),
      n_fdr10 = sum(adj.P.Val < 0.10),
      n_nom = sum(P.Value < 0.05),
      .groups = "drop"
    ) |>
    dplyr::mutate(
      label = paste0("FDR < 0.05: ", n_fdr,
                     "\nFDR < 0.10: ", n_fdr10,
                     "\nP < 0.05: ", n_nom),
      mz = Inf,
      neg_log10_p = Inf
    )

  ggplot(plot_data, aes(x = mz, y = neg_log10_p)) +
    geom_point(
      data = \(d) dplyr::filter(d, significant == "NS"),
      color = "grey70", alpha = 0.4, size = 1.2
    ) +
    geom_point(
      data = \(d) dplyr::filter(d, significant != "NS"),
      aes(color = significant), alpha = 0.7, size = 1.8
    ) +
    scale_color_manual(values = SIG_COLORS, name = "Significance",
                       drop = FALSE) +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed",
               color = "grey40", linewidth = 0.4) +
    geom_text(
      data = count_labels,
      aes(x = mz, y = neg_log10_p, label = label),
      hjust = 1.05, vjust = 1.2, size = 3.5, fontface = "bold",
      inherit.aes = FALSE
    ) +
    facet_wrap(~ platform, scales = "free_x") +
    labs(
      title = rev_label(exposure_name),
      x = expression(bold("Mass-to-charge ratio (" * italic(m/z) * ")")),
      y = expression(bold(-log[10](P-value)))
    ) +
    theme_classic() +
    theme(
      plot.title = element_text(face = "bold", size = 14, hjust = 0.5),
      axis.title = element_text(face = "bold", size = 12),
      axis.text = element_text(size = 10),
      strip.text = element_text(face = "bold", size = 12),
      strip.background = element_rect(fill = "grey95", colour = NA),
      legend.position = "bottom",
      legend.box = "horizontal",
      legend.background = element_rect(colour = "grey80", fill = "white",
                                       linewidth = 0.5),
      legend.margin = margin(4, 6, 4, 6),
      legend.title = element_text(face = "bold", size = 12),
      legend.text = element_text(size = 11),
      legend.key.size = unit(0.5, "cm")
    )
}

# Panel settings --------------------------------------------------------------

PANEL_MAX_LEVEL     <- VOLCANO_LABEL_MAX_LEVEL
## Level 1 identifications in panel C
PANEL_N_FEATURES    <- 12
## Exposure-response scatter for the top metabolites (panel D)
PANEL_N_RESPONSE    <- 4
PANEL_MIN_N         <- 50

# Exposure-response extract (from 03-mwas.R, used by 13-mwas_panel.R) ----------

er_extract_path <- rev_here("data", "processed",
                            "exposure_response_extract_revision.RData")

ER_AVAILABLE <- file.exists(er_extract_path)

# Which pollutants a composite is built from ----------------------------------
## The 3-year index omits CALINE4 NOx; read each window index's components
## from the window extract written by 01-exposure_windows.R

window_extract_path <- rev_here("data", "processed",
                                "exposure_windows_revision.RData")

WINDOW_INDEX_COMPOSITION <- if (file.exists(window_extract_path)) {
  env <- new.env()
  load(window_extract_path, envir = env)
  env$window_pca_loadings |>
    dplyr::distinct(window, pollutant) |>
    dplyr::mutate(exposure = paste0("comp_pca_all_", window),
                  var      = paste0("exp_", pollutant, "_iqr")) |>
    dplyr::filter(exposure %in% window_pca_exposures) |>
    (\(d) split(d$var, d$exposure))()
} else {
  message("No exposure-window extract at ", window_extract_path,
          " - the single-pollutant half will show all eight pollutants ",
          "even for the seven-pollutant window indices.")
  list()
}

components_for_exposure <- function(exposure_name, available) {
  w <- exposure_window(exposure_name)

  if (!identical(w, "")) {
    matched <- intersect(available, single_pollutant_exposures_for(w))
    if (length(matched) > 0) {
      return(list(pollutants = matched, window = w, matched = TRUE))
    }
  }

  base <- intersect(available, single_pollutant_exposures)
  comp <- WINDOW_INDEX_COMPOSITION[[exposure_name]]
  if (!is.null(comp)) base <- intersect(base, comp)

  list(pollutants = base,
       window     = "",
       matched    = isTRUE(exposure_window_years(exposure_name) == 5))
}

# Identified-metabolite effect estimates --------------------------------------

PLATFORM_TAGS <- c(c18 = "C18", hilic = "HILIC")

unique_feature_labels <- function(df) {
  base <- paste0(df$compound_display, " (", df$platform_tag, ")")
  dup  <- base %in% base[duplicated(base)]
  mz   <- stringr::str_extract(df$met, "(?<=mz_rt_)[0-9.]+")
  ifelse(dup,
         paste0(df$compound_display, " (", df$platform_tag, " ",
                round(as.numeric(mz), 2), ")"),
         base)
}

identified_effects <- function(study, population, covar_set, exposure_name,
                               max_level = PANEL_MAX_LEVEL) {

  grab <- function(annot_list, platform) {
    tag <- unname(PLATFORM_TAGS[[platform]])
    df  <- annot_list[[study]][[population]][[covar_set]][[exposure_name]]
    if (is.null(df) || nrow(df) == 0) return(NULL)
    if (!"pct_diff" %in% names(df)) df <- add_percent_difference(df)
    df |>
      dplyr::filter(!is.na(confidence_level), confidence_level <= max_level,
                    !is.na(compound), compound != "") |>
      dplyr::group_by(met) |>
      dplyr::slice_head(n = 1) |>
      dplyr::ungroup() |>
      dplyr::mutate(platform = platform, platform_tag = tag)
  }

  out <- dplyr::bind_rows(grab(mwas_full_annotated_list_c18,   "c18"),
                          grab(mwas_full_annotated_list_hilic, "hilic"))

  if (nrow(out) == 0) return(out)

  out <- out |>
    dplyr::mutate(
      compound_display = candidate_display_name(compound),
      significant = sig_class(P.Value, adj.P.Val)
    )

  out$label <- unique_feature_labels(out)
  out
}

panel_feature_set <- function(study, population, covar_set, exposure_name,
                              n = PANEL_N_FEATURES) {
  eff <- identified_effects(study, population, covar_set, exposure_name)
  if (nrow(eff) == 0) return(eff)
  eff |>
    dplyr::arrange(P.Value) |>
    dplyr::slice_head(n = n) |>
    dplyr::mutate(label = forcats::fct_reorder(label, pct_diff))
}

# Panel C (right): single-pollutant effect comparison -------------------------

create_single_pollutant_panel <- function(study, population, covar_set,
                                          feature_set, exposure_name) {

  if (nrow(feature_set) == 0) return(NULL)

  pop_use <- population
  available <- exposures_for(study, pop_use) |> purrr::keep(is_single_pollutant)
  if (length(available) == 0) {
    pop_use   <- "all"
    available <- exposures_for(study, pop_use) |>
      purrr::keep(is_single_pollutant)
  }
  if (length(available) == 0) return(NULL)

  comp       <- components_for_exposure(exposure_name, available)
  pollutants <- comp$pollutants
  if (length(pollutants) == 0) return(NULL)

  plot_data <- pollutants |>
    purrr::set_names() |>
    purrr::map(function(pollutant){
      identified_effects(study, pop_use, covar_set, pollutant,
                         max_level = PANEL_MAX_LEVEL) |>
        dplyr::select(dplyr::any_of(c("met", "pct_diff", "P.Value",
                                      "adj.P.Val")))
    }) |>
    purrr::list_rbind(names_to = "pollutant") |>
    dplyr::inner_join(feature_set |> dplyr::select(met, label), by = "met")

  if (nrow(plot_data) == 0) return(NULL)

  pop_note <- if (identical(pop_use, population)) {
    unname(rev_population_label(pop_use))
  } else {
    paste0("full cohort (", unname(rev_population_label(population)),
           " not fitted)")
  }

  window_note <- if (identical(comp$window, "")) {
    if (comp$matched) {
      "5-year window"
    } else {
      paste0("5-year window (index is ",
             exposure_window_years(exposure_name), "-year)")
    }
  } else {
    paste0(WINDOW_YEARS[[comp$window]], "-year window")
  }

  plot_data <- plot_data |>
    dplyr::mutate(
      pollutant = factor(rev_label_md(untagged_exposure(pollutant)),
                         levels = rev_label_md(untagged_exposure(pollutants))),
      stars = dplyr::case_when(adj.P.Val < 0.05 ~ "***",
                               adj.P.Val < 0.10 ~ "**",
                               P.Value   < 0.05 ~ "*",
                               TRUE             ~ "")
    )

  fill_limit <- max(abs(plot_data$pct_diff), na.rm = TRUE)

  ggplot(plot_data, aes(x = pollutant, y = label, fill = pct_diff)) +
    geom_tile(colour = "white", linewidth = 0.4) +
    geom_text(aes(label = stars), size = 5, vjust = 0.78, colour = "grey15") +
    scale_fill_gradient2(
      low = SIG_COLORS[["FDR < 0.10"]], mid = "white",
      high = SIG_COLORS[["FDR < 0.05"]], midpoint = 0,
      limits = c(-fill_limit, fill_limit),
      n.breaks = 4,
      name = "% difference per IQR"
    ) +
    guides(fill = guide_colourbar(
      title.position = "left", title.vjust = 0.85,
      theme = theme(legend.key.width  = unit(4, "cm"),
                    legend.key.height = unit(0.5, "cm")))) +
    scale_x_discrete(expand = c(0, 0)) +
    scale_y_discrete(expand = c(0, 0)) +
    labs(
      title = "Single-pollutant models",
      subtitle = paste0(pop_note, ", ", window_note, "\n",
                        "* P < 0.05, ** FDR < 0.10, *** FDR < 0.05"),
      x = "% difference per IQR", y = NULL
    ) +
    theme_classic() +
    theme(
      plot.title    = element_text(face = "bold", size = 16, hjust = 0.5),
      plot.subtitle = element_text(size = 12, hjust = 0.5),
      axis.text.x   = element_text(angle = 45, hjust = 1),
      axis.line     = element_blank(),
      axis.ticks    = element_blank()
    ) +
    panel_legend_theme +
    theme(legend.background = element_blank())
}

# Panel C (left): effect estimates for the Level 1 identifications ------------

create_identified_forest <- function(feature_set, exposure_name) {

  if (nrow(feature_set) == 0) return(NULL)
  if (!all(c("pct_diff_lo", "pct_diff_hi") %in% names(feature_set))) return(NULL)

  unit <- if (is_single_pollutant(exposure_name)) "per IQR" else "per 1 SD"

  ggplot(feature_set, aes(x = pct_diff, y = label)) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey40") +
    geom_errorbar(aes(xmin = pct_diff_lo, xmax = pct_diff_hi,
                      colour = significant),
                  orientation = "y", width = 0, linewidth = 0.9,
                  na.rm = TRUE) +
    geom_point(aes(colour = significant), size = 3.2, na.rm = TRUE) +
    scale_colour_manual(values = SIG_COLORS, name = "Significance",
                        drop = FALSE) +
    labs(
      title = "Confirmed (Level 1) identifications",
      subtitle = glue::glue(
        "{rev_label_md(exposure_name)}<br>",
        "{nrow(feature_set)} lowest-P Level 1 features"),
      x = glue::glue("% difference {unit} (95% CI)"),
      y = NULL
    ) +
    theme_classic() +
    theme(
      plot.title = element_text(face = "bold", size = 16, hjust = 0.5),
      axis.title = element_text(face = "bold", size = 14),
      axis.text  = element_text(size = 13)
    )
}

# Panel D: exposure-response for the Level 1 metabolites ----------------------

partial_residual_data <- function(frame, abundance, met, exposure_name,
                                  covars) {

  if (!met %in% names(abundance)) return(NULL)
  if (!exposure_name %in% names(frame)) return(NULL)

  covars <- intersect(covars, names(frame))

  d <- frame |>
    dplyr::select(dplyr::all_of(c("file.name_new", exposure_name, covars))) |>
    dplyr::inner_join(
      abundance |> dplyr::select(dplyr::all_of(c("file.name_new", met))),
      by = "file.name_new")

  d$.x <- d[[exposure_name]]
  d$.y <- d[[met]]

  d <- d |>
    dplyr::select(dplyr::all_of(c(".x", ".y", covars))) |>
    tidyr::drop_na()

  if (nrow(d) < PANEL_MIN_N) return(NULL)

  keep <- covars |>
    purrr::keep(function(v) dplyr::n_distinct(d[[v]]) > 1)

  fit <- stats::lm(
    stats::as.formula(paste(".y ~ .x", paste(c("", keep), collapse = " + "))),
    data = d)

  beta <- stats::coef(fit)[[".x"]]
  if (!is.finite(beta)) return(NULL)

  tibble::tibble(x = d$.x, partial = stats::residuals(fit) + beta * d$.x)
}

create_exposure_response_panel <- function(study, population, covar_set,
                                           exposure_name, feature_set,
                                           n_features = PANEL_N_RESPONSE) {

  if (!ER_AVAILABLE || nrow(feature_set) == 0) return(NULL)

  frames <- list(c18   = er_data_list_c18[[study]][[population]][[covar_set]],
                 hilic = er_data_list_hilic[[study]][[population]][[covar_set]])
  abundances <- list(c18 = er_abundance_c18, hilic = er_abundance_hilic)
  covars <- er_covars_list[[covar_set]]

  top <- feature_set |>
    dplyr::arrange(P.Value) |>
    dplyr::slice_head(n = n_features) |>
    dplyr::mutate(facet_label = ifelse(duplicated(compound_display) |
                                         duplicated(compound_display,
                                                    fromLast = TRUE),
                                       as.character(label),
                                       compound_display))

  plot_data <- seq_len(nrow(top)) |>
    purrr::map(function(i){
      row <- top[i, ]
      pd <- partial_residual_data(frames[[row$platform]],
                                  abundances[[row$platform]],
                                  row$met, exposure_name, covars)
      if (is.null(pd)) return(NULL)
      pd |> dplyr::mutate(label = as.character(row$facet_label))
    }) |>
    purrr::compact() |>
    purrr::list_rbind()

  if (nrow(plot_data) == 0) return(NULL)

  ## Facets in rank order
  plot_data <- plot_data |>
    dplyr::mutate(label = factor(label, levels = intersect(
      as.character(top$facet_label), unique(label))))

  unit <- if (is_single_pollutant(exposure_name)) "IQR units" else "SD units"

  ggplot(plot_data, aes(x = x, y = partial)) +
    geom_point(colour = "grey55", alpha = 0.25, size = 1.1) +
    geom_smooth(method = "lm", formula = y ~ x, se = FALSE,
                colour = SIG_COLORS[["FDR < 0.05"]], linewidth = 0.9) +
    facet_wrap(~ label, scales = "free_y", nrow = 2,
               labeller = ggplot2::label_wrap_gen(16)) +
    labs(
      title = "Exposure-response",
      subtitle = glue::glue(
        "{n_features} lowest-P Level 1 features; partial residuals\n",
        "Red: linear fit"),
      x = glue::glue("{rev_label_md(exposure_name)}, {unit}"),
      y = expression(bold("Adjusted "*log[2]*" abundance"))
    ) +
    theme_classic() +
    theme(
      plot.title    = element_text(face = "bold", size = 16, hjust = 0.5),
      plot.subtitle = element_text(size = 12, hjust = 0.5),
      axis.title    = element_text(face = "bold", size = 14),
      strip.text    = element_text(face = "bold", size = 12),
      strip.background = element_rect(fill = "grey95", colour = NA)
    )
}

# Assemble the panels ---------------------------------------------------------

## Boxed legends under each panel
panel_legend_theme <- theme(
  legend.position = "bottom",
  legend.box = "horizontal",
  legend.background = element_rect(colour = "grey80", fill = "white",
                                   linewidth = 0.5),
  legend.margin = margin(4, 6, 4, 6),
  legend.title = element_text(face = "bold", size = 10),
  legend.text = element_text(size = 9)
)

build_main_panel_parts <- function(exposure_name, population, covar_set,
                                   study) {

  volcano <- create_volcano_plot(
    mwas_result_c18 = mwas_results_list_c18[[study]][[population]][[covar_set]][[exposure_name]],
    mwas_result_hilic = mwas_results_list_hilic[[study]][[population]][[covar_set]][[exposure_name]],
    annotation_result_c18 = mwas_full_annotated_list_c18[[study]][[population]][[covar_set]][[exposure_name]],
    annotation_result_hilic = mwas_full_annotated_list_hilic[[study]][[population]][[covar_set]][[exposure_name]],
    exposure_name = exposure_name,
    label_size = 6
  ) +
    labs(title = NULL) +
    guides(shape = guide_legend(order = 1), color = guide_legend(order = 2)) +
    panel_legend_theme

  man <- create_manhattan(
    combined_results_list_c18[[study]][[population]][[covar_set]][[exposure_name]],
    combined_results_list_hilic[[study]][[population]][[covar_set]][[exposure_name]],
    exposure_name = exposure_name
  ) +
    labs(title = NULL) + guides(colour = "none") + panel_legend_theme

  feature_set <- panel_feature_set(study, population, covar_set, exposure_name)

  forest <- create_identified_forest(feature_set, exposure_name)
  single <- if (is.null(forest)) NULL else
    create_single_pollutant_panel(study, population, covar_set, feature_set,
                                  exposure_name)
  er     <- create_exposure_response_panel(study, population, covar_set,
                                           exposure_name, feature_set)

  if (!is.null(forest)) forest <- forest + guides(colour = "none")

  parts <- purrr::compact(list(volcano           = volcano,
                               manhattan         = man,
                               identified        = forest,
                               single_pollutant  = single,
                               exposure_response = er)) |>
    purrr::map(rev_wrap_axis_titles) |>
    purrr::map(~ .x + REV_TEXT + REV_TEXT_PANEL)

  bio <- intersect(c("single_pollutant", "identified", "exposure_response"),
                   names(parts))
  parts[bio] <- parts[bio] |>
    purrr::map(~ .x + theme(plot.title = element_text(face = "bold",
                                                      size = 15, hjust = 0.5),
                            plot.subtitle = element_text(size = 12,
                                                         hjust = 0.5)))

  ## ggtext, applied element by element rather than globally ----------------
  if (!is.null(parts$single_pollutant)) {
    parts$single_pollutant <- parts$single_pollutant +
      theme(axis.text.x = ggtext::element_markdown(angle = 45, hjust = 1,
                                                   size = 18))
  }
  if (!is.null(parts$identified)) {
    parts$identified <- parts$identified +
      theme(plot.subtitle = ggtext::element_markdown(size = 12, hjust = 0.5))
  }
  if (!is.null(parts$exposure_response)) {
    parts$exposure_response <- parts$exposure_response +
      theme(axis.title.x = ggtext::element_markdown(face = "bold", size = 19))
  }

  if (!is.null(parts$exposure_response)) {
    xlab <- parts$exposure_response$labels$x
    parts$exposure_response <- parts$exposure_response +
      theme(strip.text = element_text(face = "bold", size = 13))
    if (is.character(xlab) && length(xlab) == 1) {
      parts$exposure_response <- parts$exposure_response +
        labs(x = stringr::str_replace_all(xlab, "\n", " "))
    }
  }

  ## Tags -------------------------------------------------------------------
  final_names <- setdiff(names(parts), "single_pollutant")
  tags <- purrr::set_names(LETTERS[seq_along(final_names)], final_names)

  parts[final_names] <- purrr::map2(
    parts[final_names], tags[final_names],
    ~ .x + labs(tag = .y) +
      theme(plot.tag = element_text(face = "bold", size = 30)))

  ## Merge the effect estimates and the single-pollutant tiles ---------------
  if (!is.null(parts$identified) && !is.null(parts$single_pollutant)) {
    parts$single_pollutant <- parts$single_pollutant +
      theme(axis.text.y = element_blank(),
            axis.ticks.y = element_blank(),
            plot.margin = margin(5.5, 5.5, 5.5, 0))

    parts$identified <- patchwork::wrap_plots(
      list(parts$identified, parts$single_pollutant), nrow = 1,
      widths = IDENTIFIED_SUBPANEL_WIDTHS)

    parts$single_pollutant <- NULL
  }

  list(plots   = parts,
       weights = panel_weights(names(parts),
                               merged = inherits(parts$identified, "patchwork")))
}

MAIN_PANEL_WEIGHTS <- c(volcano           = 5,
                        manhattan         = 8,
                        identified        = 5,
                        single_pollutant  = 4,
                        exposure_response = 5)

MAIN_PANEL_ROW <- c(volcano           = 1L,
                    manhattan         = 1L,
                    identified        = 2L,
                    exposure_response = 2L)

IDENTIFIED_SUBPANEL_WIDTHS <- c(5, 4)

panel_weights <- function(nms, merged) {
  w <- MAIN_PANEL_WEIGHTS[nms]
  if (merged && "identified" %in% nms) {
    w[["identified"]] <- w[["identified"]] +
      MAIN_PANEL_WEIGHTS[["single_pollutant"]]
  }
  w
}

create_combined_panel <- function(exposure_name, population, covar_set, study) {

  built   <- build_main_panel_parts(exposure_name, population, covar_set, study)
  panels  <- built$plots
  weights <- built$weights

  rows <- MAIN_PANEL_ROW[names(panels)]

  row_plots <- sort(unique(rows)) |>
    purrr::map(function(r){
      keep <- rows == r
      patchwork::wrap_plots(unname(panels[keep]), nrow = 1,
                            widths = unname(weights[names(panels)[keep]]))
    })

  if (length(row_plots) > 1) {
    row_plots[-1] <- row_plots[-1] |>
      purrr::map(~ patchwork::free(.x, type = "panel", side = "lr"))
  }

  layout <- purrr::reduce(row_plots, `/`) +
    patchwork::plot_layout(guides = "collect") &
    theme(legend.position = "bottom", legend.box = "horizontal",
          legend.justification = "center")

  list(panel = layout,
       n     = length(panels),
       nrow  = dplyr::n_distinct(rows))
}

# =============================================================================
# Figure S8: cognitive strata (A) and sensitivity covariate set (B)
# =============================================================================

create_population_scatter <- function(mwas_list_c18, mwas_list_hilic,
                                      covar_set, exposure_name) {

  # Helper to prep data for one column type
  prep_pop_data <- function(mwas_list, column_type) {
    df_all <- mwas_list[["all"]][[covar_set]][[exposure_name]] |>
      tibble::rownames_to_column("met") |>
      dplyr::select(met, logFC_all = logFC, P.Value_all = P.Value)

    df_demcind <- mwas_list[["demcind"]][[covar_set]][[exposure_name]] |>
      tibble::rownames_to_column("met") |>
      dplyr::select(met, logFC_demcind = logFC, P.Value_demcind = P.Value)

    df_no_demcind <- mwas_list[["no demcind"]][[covar_set]][[exposure_name]] |>
      tibble::rownames_to_column("met") |>
      dplyr::select(met, logFC_no_demcind = logFC, P.Value_no_demcind = P.Value)

    # Join all three populations
    df_all |>
      dplyr::inner_join(df_demcind, by = "met") |>
      dplyr::inner_join(df_no_demcind, by = "met") |>
      # Classify significance based on demcind and no demcind
      dplyr::mutate(
        significant = case_when(
          P.Value_demcind < 0.05 & P.Value_no_demcind < 0.05 ~ "Both P < 0.05",
          P.Value_demcind < 0.05 ~ "demcind P < 0.05",
          P.Value_no_demcind < 0.05 ~ "no demcind P < 0.05",
          TRUE ~ "NS"
        )
      ) |>
      # Pivot to long for faceting
      tidyr::pivot_longer(
        cols = c(logFC_demcind, logFC_no_demcind),
        names_to = "comparison",
        values_to = "logFC_sub",
        names_prefix = "logFC_"
      ) |>
      dplyr::mutate(
        comparison = dplyr::recode(comparison,
                                   "demcind" = "demcind vs all",
                                   "no_demcind" = "no demcind vs all"),
        column_type = column_type
      )
  }

  plot_data <- dplyr::bind_rows(
    prep_pop_data(mwas_list_c18, "C18/neg-"),
    prep_pop_data(mwas_list_hilic, "HILIC/pos+")
  ) |>
    # Only keep points where P < 0.05 in "all"
    dplyr::filter(P.Value_all < 0.05) |>
    dplyr::mutate(
      significant = factor(significant,
                           levels = c("Both P < 0.05",
                                      "demcind P < 0.05",
                                      "no demcind P < 0.05",
                                      "NS"))
    )

  p <- ggplot(plot_data, aes(x = logFC_all, y = logFC_sub)) +
    # NS points
    geom_point(
      data = \(d) dplyr::filter(d, significant == "NS"),
      aes(shape = column_type),
      color = "grey70", alpha = 0.5, size = 1.5
    ) +
    # Significant points
    geom_point(
      data = \(d) dplyr::filter(d, significant != "NS"),
      aes(color = significant, shape = column_type),
      alpha = 0.7, size = 2
    ) +
    # Fit line on all displayed points (all P < 0.05 in "all")
    geom_smooth(
      method = "lm", se = TRUE,
      color = "black", linewidth = 0.8, linetype = "solid",
      alpha = 0.2
    ) +
    scale_color_manual(
      values = c(
        "Both P < 0.05" = "#B73F42",
        "demcind P < 0.05" = "#DE9960",
        "no demcind P < 0.05" = "#436C85"
      ),
      name = "Significance"
    ) +
    scale_shape_manual(
      values = c("C18/neg-" = 16, "HILIC/pos+" = 17),
      name = "Column"
    ) +
    geom_hline(yintercept = 0, linetype = "dotted", color = "grey60") +
    geom_vline(xintercept = 0, linetype = "dotted", color = "grey60") +
    # Per-facet correlation labels
    ggpubr::stat_cor(
      method = "pearson",
      label.x.npc = "left", label.y.npc = "top",
      size = 5.5, fontface = "italic"
    ) +
    facet_wrap(~ comparison) +
    labs(
      title = gsub("exp_", "", exposure_name),
      x = "MWAS beta coefficients among all participants",
      y = "MWAS beta coefficients among the subgroup population"
    ) +
    theme_classic() +
    theme(
      plot.title = element_text(face = "bold", size = 16, hjust = 0.5),
      axis.title = element_text(face = "bold", size = 14),
      axis.text = element_text(size = 13),
      strip.text = element_text(face = "bold", size = 14),
      legend.position = "right",
      legend.title = element_text(face = "bold", size = 13),
      legend.text = element_text(size = 12)
    )

  return(p)
}

create_covariate_scatter <- function(mwas_list_c18, mwas_list_hilic,
                                     population, cov1, cov2,
                                     exposure_name) {

  # Helper to prep and join data for one column type
  prep_cov_data <- function(mwas_list, column_type) {
    df1 <- mwas_list[[population]][[cov1]][[exposure_name]] |>
      tibble::rownames_to_column("met") |>
      dplyr::select(met, logFC_cov1 = logFC, P.Value_cov1 = P.Value)

    df2 <- mwas_list[[population]][[cov2]][[exposure_name]] |>
      tibble::rownames_to_column("met") |>
      dplyr::select(met, logFC_cov2 = logFC, P.Value_cov2 = P.Value)

    dplyr::inner_join(df1, df2, by = "met") |>
      dplyr::mutate(column_type = column_type)
  }

  plot_data <- dplyr::bind_rows(
    prep_cov_data(mwas_list_c18, "C18/neg-"),
    prep_cov_data(mwas_list_hilic, "HILIC/pos+")
  ) |>
    dplyr::mutate(
      significant = case_when(
        P.Value_cov1 < 0.05 & P.Value_cov2 < 0.05 ~ "Both P < 0.05",
        P.Value_cov1 < 0.05 ~ "Primary – P < 0.05",
        P.Value_cov2 < 0.05 ~ "Sensitivity – P < 0.05",
        TRUE ~ "NS"
      ),
      significant = factor(significant,
                           levels = c("Both P < 0.05",
                                      "Primary – P < 0.05",
                                      "Sensitivity – P < 0.05",
                                      "NS"))
    )

  # Fit line on P < 0.05 points only
  sig_data <- plot_data |>
    dplyr::filter(significant != "NS")

  p <- ggplot(plot_data, aes(x = logFC_cov1, y = logFC_cov2)) +
    # NS points
    geom_point(
      data = \(d) dplyr::filter(d, significant == "NS"),
      aes(shape = column_type),
      color = "grey70", alpha = 0.4, size = 1.5
    ) +
    # Significant points
    geom_point(
      data = \(d) dplyr::filter(d, significant != "NS"),
      aes(color = significant, shape = column_type),
      alpha = 0.7, size = 2
    ) +
    # Fit line on P < 0.05 points only
    geom_smooth(
      data = sig_data,
      aes(x = logFC_cov1, y = logFC_cov2),
      method = "lm", se = TRUE,
      color = "black", linewidth = 0.8, linetype = "solid",
      alpha = 0.2, inherit.aes = FALSE
    ) +
    scale_color_manual(
      values = c(
        "Both P < 0.05" = "#B73F42",
        setNames("#DE9960", "Primary – P < 0.05"),
        setNames("#436C85", "Sensitivity – P < 0.05")
      ),
      name = "Significance"
    ) +
    scale_shape_manual(
      values = c("C18/neg-" = 16, "HILIC/pos+" = 17),
      name = "Column"
    ) +
    geom_hline(yintercept = 0, linetype = "dotted", color = "grey60") +
    geom_vline(xintercept = 0, linetype = "dotted", color = "grey60") +
    ggpubr::stat_cor(
      method = "pearson",
      label.x.npc = "left", label.y.npc = "top",
      size = 5.5, fontface = "italic"
    ) +
    labs(
      title = paste0(gsub("exp_", "", exposure_name), " (", population, ")"),
      x = "MWAS beta coefficients in the primary analysis",
      y = "MWAS beta coefficients in the sensitivity analysis (additional covariates)"
    ) +
    theme_classic() +
    theme(
      plot.title = element_text(face = "bold", size = 16, hjust = 0.5),
      axis.title = element_text(face = "bold", size = 14),
      axis.text = element_text(size = 13),
      legend.position = "right",
      legend.title = element_text(face = "bold", size = 13),
      legend.text = element_text(size = 12)
    )

  return(p)
}

build_panel_parts <- function(exposure_name, population, covar_set, study) {

  has_exposure <- function(pop, cov) {
    !is.null(mwas_results_list_c18[[study]][[pop]][[cov]][[exposure_name]]) &&
      !is.null(mwas_results_list_hilic[[study]][[pop]][[cov]][[exposure_name]])
  }

  p2 <- NULL
  if (all(c("demcind", "no demcind") %in% names(mwas_results_list_c18[[study]])) &&
      all(purrr::map_lgl(c("all", "demcind", "no demcind"),
                         has_exposure, cov = covar_set))) {
    p2 <- create_population_scatter(
      mwas_results_list_c18[[study]], mwas_results_list_hilic[[study]],
      covar_set = covar_set, exposure_name = exposure_name
    ) +
      labs(title = NULL) + panel_legend_theme
  }

  p3 <- NULL
  if (all(purrr::map_lgl(c("covar", "covar_sen"),
                         function(cs) has_exposure(population, cs)))) {
    p3 <- create_covariate_scatter(
      mwas_results_list_c18[[study]], mwas_results_list_hilic[[study]],
      population = population, cov1 = "covar", cov2 = "covar_sen",
      exposure_name = exposure_name
    ) +
      labs(title = NULL) +
      guides(shape = "none") + panel_legend_theme
  }

  purrr::compact(list(p2, p3)) |>
    purrr::map(rev_wrap_axis_titles) |>
    purrr::map(~ .x + REV_TEXT + REV_TEXT_PANEL +
                 theme(legend.title = element_text(face = "bold", size = 11),
                       legend.text  = element_text(size = 10)))
}

annotate_panel <- function(layout) {
  layout +
    patchwork::plot_annotation(
      tag_levels = "A",
      theme = theme(plot.tag = element_text(face = "bold", size = 30))
    )
}

create_si_scatter_panel <- function(exposure_name, population, covar_set,
                                    study) {
  panels <- build_panel_parts(exposure_name, population, covar_set, study)
  if (length(panels) == 0) return(NULL)
  layout <- patchwork::wrap_plots(panels, nrow = 1) +
    patchwork::plot_layout(guides = "collect") &
    theme(legend.position = "bottom", legend.box = "horizontal",
          legend.justification = "center")
  list(panel = annotate_panel(layout), n = length(panels))
}

## Primary exposure, full cohort, primary covariate set (single imputation)
message("Figure S8: total_all [covar] - comp_pca_all")

si <- create_si_scatter_panel("comp_pca_all", "all", "covar", "total")
if (!is.null(si)) {
  ggsave(
    filename = file.path(rev_dir("figures", "mwas", "total", "all", "covar",
                                 "comp_pca_all"),
                         "si_scatters_comp_pca_all.png"),
    plot = si$panel, width = 10 * si$n, height = 9,
    dpi = 300, bg = "white"
  )
}

# =============================================================================
# Figure 4 (mummichog) and Figure S9 (metapone): pathway enrichment
# =============================================================================

# Pathway classes -------------------------------------------------------------

amino_acid_metabolism <- c("Alanine", "Aspartate", "Asparagine",
                           "Arginine", "Histidine", "Lysine",
                           "Methionine", "Tryptophan", "Tyrosine",
                           "amino", "Dibasic", "Valine", "Glutamate",
                           "Glycine", "Serine", "Threonine", "Proline",
                           "Cysteine", "Phenylalanine", "Leucine",
                           "Glutathione")

carbohydrate_metabolism <- c("Fructose", "Galactose", "Starch", "Hexose",
                             "Blood", "Glycan", "Keratan", "Sialic",
                             "Hyaluronan", "Glucose", "Mannose", "Sucrose",
                             "Chondroitin", "Heparan")

lipid_metabolism <- c("Bile", "Fatty", "lipid", "Phytanic",
                      "Cholesterol", "neuroprostanes", "steroid",
                      "Sphingolipid", "Glycerophospholipid", "Phospholipid",
                      "Triglyceride", "Ceramide")

energy_metabolism <- c("Butanoate", "Carnitine", "Glycolysis",
                       "Pyruvate", "Pentose", "octadecatrienoate",
                       "TCA", "Citrate", "Oxidative", "Glyoxylate",
                       "Propanoate")

inflammation_metabolism <- c("Arachidonic", "Leukotriene", "Prostaglandin",
                             "linoleic", "Linoleate", "Eicosanoid")

vitamin_cofactor_metabolism <- c("Vitamin", "Biopterin", "Lipoate",
                                 "Porphyrin", "Catabolism",
                                 "Caffeine", "Folate", "Riboflavin",
                                 "Thiamine", "Biotin", "Pantothenate")

nucleotide_metabolism <- c("Purine", "Pyrimidine", "Nucleotide")

signaling_metabolism <- c("Dynorphin", "Dopamine", "Serotonin",
                          "Catecholamine", "Neurotransmitter")

secondary_metabolite_metabolism <- c("Alkaloid")

xenobiotic_metabolism <- c("Xenobiotic", "Drug", "Benzoate")

categorize_pathway <- function(pathway_name) {
  case_when(
    str_detect(pathway_name, regex(str_c(amino_acid_metabolism, collapse = "|"),
                                   ignore_case = TRUE)) ~ "amino acid",
    str_detect(pathway_name, regex(str_c(carbohydrate_metabolism, collapse = "|"),
                                   ignore_case = TRUE)) ~ "carbohydrate",
    str_detect(pathway_name, regex(str_c(lipid_metabolism, collapse = "|"),
                                   ignore_case = TRUE)) ~ "lipid",
    str_detect(pathway_name, regex(str_c(energy_metabolism, collapse = "|"),
                                   ignore_case = TRUE)) ~ "energy",
    str_detect(pathway_name, regex(str_c(inflammation_metabolism, collapse = "|"),
                                   ignore_case = TRUE)) ~ "inflammation",
    str_detect(pathway_name, regex(str_c(nucleotide_metabolism, collapse = "|"),
                                   ignore_case = TRUE)) ~ "nucleotide",
    str_detect(pathway_name, regex(str_c(vitamin_cofactor_metabolism, collapse = "|"),
                                   ignore_case = TRUE)) ~ "vitamin/cofactor",
    str_detect(pathway_name, regex(str_c(signaling_metabolism, collapse = "|"),
                                   ignore_case = TRUE)) ~ "signaling",
    str_detect(pathway_name, regex(str_c(secondary_metabolite_metabolism, collapse = "|"),
                                   ignore_case = TRUE)) ~ "secondary",
    str_detect(pathway_name, regex(str_c(xenobiotic_metabolism, collapse = "|"),
                                   ignore_case = TRUE)) ~ "xenobiotic",
    TRUE ~ "other"
  )
}

# Read the pathway summary written by 05-pathway.R -------------------

pathway_long_path <- rev_here("tables", "pathway", "pathway_results_long.xlsx")

if (file.exists(pathway_long_path)) {

  pathway_long <- readxl::read_xlsx(pathway_long_path) |>
    dplyr::mutate(category = categorize_pathway(pathway))

  ## Derive the floored p column if absent
  if (!"p_plot" %in% names(pathway_long)) {
    pathway_long <- pathway_long |>
      dplyr::group_by(algorithm, study, population, covar_set, exposure) |>
      dplyr::mutate(p_plot = pmax(p_value,
                                  min(c(p_value[p_value > 0], 1),
                                      na.rm = TRUE) / 2)) |>
      dplyr::ungroup()
  }

  # Heatmap settings ----------------------------------------------------------

  PATHWAY_MAX_ROWS <- 45L

  ## A pathway needs at least three significant matched metabolites, for both
  ## tools (mummichog enforces this itself; metapone does not)
  PATHWAY_MIN_HITS <- 3

  ## Columns: the three averaging windows of the PC1 index
  PATHWAY_WINDOW_COLUMNS_3 <- tibble::tribble(
    ~exposure,             ~window,
    "comp_pca_all_w3",     "3-year",
    "comp_pca_all",        "5-year",
    "comp_pca_all_w10",    "10-year")

  PATHWAY_POPULATION_LABELS <- c("all" = "All")

  PATHWAY_CATEGORY_LABELS <- c(
    "amino acid" = "Amino acid", "carbohydrate" = "Carbohydrate",
    "lipid" = "Lipid", "energy" = "Energy", "inflammation" = "Inflammation",
    "vitamin/cofactor" = "Vitamin/cofactor", "nucleotide" = "Nucleotide",
    "signaling" = "Signalling",
    "secondary" = "Secondary", "xenobiotic" = "Xenobiotic", "other" = "Other")

  rev_ramp <- function(n) {
    grDevices::colorRampPalette(
      c(SIG_COLORS[["FDR < 0.10"]], SIG_COLORS[["P < 0.05"]],
        SIG_COLORS[["FDR < 0.05"]]))(n)
  }

  rev_tints <- function(n, alpha = 0.22) scales::alpha(rev_ramp(n), alpha)

  rev_tint_text <- function(n, mix = 0.5) {
    grDevices::rgb(t(grDevices::col2rgb(rev_ramp(n)) * mix),
                   maxColorValue = 255)
  }

  ## Enrichment factor: a pathway's share of significant matched compounds
  ## divided by that share across the pathways in the same column
  add_enrichment <- function(df) {
    df |>
      dplyr::mutate(hit_rate = dplyr::if_else(n_total > 0, n_sig / n_total,
                                              NA_real_)) |>
      dplyr::group_by(exposure, population) |>
      dplyr::mutate(ef = hit_rate /
                      (sum(n_sig, na.rm = TRUE) / sum(n_total, na.rm = TRUE))) |>
      dplyr::ungroup()
  }

  ## Rows: pathways at p < 0.05 in the reference (5-year) window, grouped by
  ## pathway class and ordered by the reference-window p-value, ties broken
  ## by enrichment factor. Asterisks use the BH FDR from 05-pathway.R.
  create_pathway_heatmap <- function(data, algorithm_name,
                                     populations = names(PATHWAY_POPULATION_LABELS),
                                     max_rows = PATHWAY_MAX_ROWS,
                                     window_cols = PATHWAY_WINDOW_COLUMNS_3,
                                     ref_window = "5-year",
                                     pathway_whitelist = NULL,
                                     min_hits = PATHWAY_MIN_HITS) {

    base <- data |>
      dplyr::filter(algorithm == algorithm_name, study == "total",
                    covar_set == "covar",
                    !is.na(p_value), is.finite(p_plot), p_plot > 0) |>
      ## enrichment factor against all pathways tested in the window, before
      ## the display filters below (as in Tables S9-S10)
      add_enrichment()

    if (!is.na(min_hits) && "n_sig" %in% names(base)) {
      dropped <- dplyr::n_distinct(base$pathway)
      base <- dplyr::filter(base, !is.na(.data$n_sig), .data$n_sig >= min_hits)
      dropped <- dropped - dplyr::n_distinct(base$pathway)
      if (dropped > 0)
        message("    min_hits = ", min_hits, ": dropped ", dropped,
                " pathway(s) with fewer matched metabolites")
    }

    ## Restrict to a pathway library; names are matched after normalising
    ## case and whitespace
    if (!is.null(pathway_whitelist)) {
      norm_name <- function(x) tolower(trimws(gsub("\\s+", " ", x)))
      before <- dplyr::n_distinct(base$pathway)
      base <- dplyr::filter(base,
                            norm_name(.data$pathway) %in%
                              norm_name(pathway_whitelist))
      message("    library restriction: ", dplyr::n_distinct(base$pathway),
              " of ", before, " pathways retained")
    }
    if (nrow(base) == 0) return(NULL)

    heat_src <- base |>
      dplyr::filter(exposure %in% window_cols$exposure,
                    population %in% populations) |>
      dplyr::left_join(window_cols, by = "exposure") |>
      dplyr::mutate(
        neglogp = -log10(p_plot),
        stars = dplyr::case_when(!is.na(p_fdr) & p_fdr < 0.05 ~ "***",
                                 !is.na(p_fdr) & p_fdr < 0.10 ~ "**",
                                 p_value < 0.05               ~ "*",
                                 TRUE                         ~ ""),
        window = factor(window, levels = window_cols$window),
        pop = factor(unname(PATHWAY_POPULATION_LABELS[population]),
                     levels = unname(PATHWAY_POPULATION_LABELS[populations])),
        category = unname(PATHWAY_CATEGORY_LABELS[categorize_pathway(pathway)]))
    if (nrow(heat_src) == 0) return(NULL)

    keep <- heat_src |>
      dplyr::filter(p_value < 0.05, as.character(window) == ref_window) |>
      dplyr::count(pathway, name = "n_cols") |>
      dplyr::left_join(
        heat_src |>
          dplyr::group_by(pathway) |>
          dplyr::summarise(min_p = min(p_value, na.rm = TRUE), .groups = "drop"),
        by = "pathway") |>
      dplyr::arrange(min_p, dplyr::desc(n_cols))

    available <- nrow(keep)
    keep <- keep |> dplyr::slice_head(n = max_rows) |> dplyr::pull(pathway)

    if (length(keep) == 0) return(NULL)
    pd <- heat_src |> dplyr::filter(pathway %in% keep)

    rank_src <- dplyr::filter(pd, as.character(window) == ref_window)

    cat_ord <- rank_src |>
      dplyr::group_by(category) |>
      dplyr::summarise(m = min(p_value, na.rm = TRUE), .groups = "drop") |>
      dplyr::mutate(other = category == "Other") |>
      dplyr::arrange(other, m) |>
      dplyr::pull(category)

    path_ord <- rank_src |>
      dplyr::group_by(category, pathway) |>
      dplyr::summarise(m = min(p_value, na.rm = TRUE),
                       s = sum(neglogp, na.rm = TRUE),
                       e = max(ef, na.rm = TRUE), .groups = "drop") |>
      dplyr::mutate(category = factor(category, levels = cat_ord),
                    e = dplyr::if_else(is.finite(.data$e), .data$e, 0)) |>
      dplyr::arrange(category, dplyr::desc(m), s, e) |>
      dplyr::pull(pathway)

    lab_end  <- stringr::str_trunc(path_ord, 38)
    collides <- lab_end %in% lab_end[duplicated(lab_end)]
    path_lab <- purrr::set_names(
      make.unique(ifelse(collides,
                         stringr::str_trunc(path_ord, 38, side = "center"),
                         lab_end)),
      path_ord)
    short <- function(x) unname(path_lab[as.character(x)])

    pd <- pd |>
      dplyr::mutate(category = factor(category, levels = cat_ord),
                    pathway = factor(short(pathway), levels = unname(path_lab)))

    cat_fill <- purrr::set_names(rev_tints(length(cat_ord)), cat_ord)
    cat_text <- purrr::set_names(rev_tint_text(length(cat_ord)), cat_ord)
    pop_bg <- rev_tints(max(2, length(populations)), alpha = 0.30) |>
      utils::head(length(populations)) |>
      purrr::map(~ element_rect(fill = .x, colour = "grey80"))

    row_df <- pd |> dplyr::distinct(pathway, category)
    catlab <- row_df |>
      dplyr::arrange(category, pathway) |>
      dplyr::group_by(category) |>
      dplyr::summarise(ymid = pathway[ceiling(dplyr::n() / 2)], .groups = "drop")

    block_df <- row_df |> dplyr::distinct(category)

    ## LEFT: pathway labels on class-tinted blocks -----------------------------
    lab <- ggplot(row_df, aes(x = 1, y = pathway)) +
      geom_rect(data = block_df, inherit.aes = FALSE, aes(fill = category),
                xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf) +
      geom_text(aes(label = pathway), x = 0.985, hjust = 1, size = 3.3,
                colour = "grey15") +
      geom_text(data = catlab,
                aes(y = ymid, label = category, colour = category),
                x = 0.02, hjust = 0, fontface = "bold", size = 3.4) +
      ggh4x::facet_grid2(category ~ ., scales = "free_y", space = "free_y") +
      scale_fill_manual(values = cat_fill, guide = "none") +
      scale_colour_manual(values = cat_text, guide = "none") +
      scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) +
      labs(x = NULL, y = NULL) +
      theme_bw(base_size = 12) +
      theme(panel.grid = element_blank(),
            panel.border = element_rect(colour = "grey80", fill = NA),
            panel.spacing = unit(3, "pt"),
            axis.text = element_blank(), axis.ticks = element_blank(),
            plot.margin = margin(2, 0, 2, 2),
            strip.text = element_blank(), strip.background = element_blank())

    ## MIDDLE: the heatmap ---------------------------------------------------
    rng <- range(pd$neglogp, na.rm = TRUE)
    mid <- -log10(0.05)
    fill_stops <- sort(unique(c(min(rng[1], mid - 1e-6), mid, rng[2])))

    stripe <- pd |>
      dplyr::distinct(pathway, category) |>
      dplyr::arrange(category, dplyr::desc(pathway)) |>
      dplyr::mutate(band = dplyr::row_number() %% 2 == 0) |>
      tidyr::expand_grid(dplyr::distinct(pd, window, pop))

    heat <- ggplot(pd, aes(x = window, y = pathway)) +
      geom_tile(data = stripe, inherit.aes = FALSE,
                aes(x = window, y = pathway),
                width = 1, height = 1,
                fill = ifelse(stripe$band, "grey95", NA)) +
      geom_point(aes(size = ef, fill = neglogp), shape = 22,
                 colour = "grey75", stroke = 0.25) +
      geom_text(aes(label = stars), size = 3.2, vjust = 0.78,
                colour = "grey15", fontface = "bold") +
      ggh4x::facet_grid2(
        category ~ pop, scales = "free", space = "free",
        strip = ggh4x::strip_themed(
          background_x = pop_bg,
          background_y = rep(list(element_blank()), length(cat_ord)))) +
      scale_fill_gradientn(
        colours = c(SIG_COLORS[["FDR < 0.10"]], "white",
                    SIG_COLORS[["FDR < 0.05"]]),
        values = scales::rescale(fill_stops),
        limits = range(fill_stops),
        name = expression(bold(-log[10]~italic(p)))) +
      scale_size_area(max_size = 8, name = "Enrichment factor") +
      labs(x = NULL, y = NULL) +
      guides(
        fill = guide_colorbar(
          order = 1, title.position = "top", title.hjust = 0.5,
          theme = theme(legend.key.width = unit(3, "cm"),
                        legend.key.height = unit(0.5, "cm"))),
        size = guide_legend(order = 2, title.position = "top",
                            title.hjust = 0.5, nrow = 1,
                            override.aes = list(fill = "grey70",
                                                colour = "grey45"))) +
      theme_bw(base_size = 12) +
      theme(panel.grid = element_blank(),
            panel.spacing.x = unit(4, "pt"), panel.spacing.y = unit(3, "pt"),
            plot.margin = margin(2, 2, 2, 0),
            axis.text.x = if (nrow(window_cols) > 1)
              element_text(size = 11)
            else element_blank(),
            axis.ticks.x = if (nrow(window_cols) > 1)
              element_line() else element_blank(),
            axis.text.y = element_blank(), axis.ticks.y = element_blank(),
            strip.text.y = element_blank(),
            strip.text.x = if (length(populations) > 1)
              element_text(face = "bold", size = 11) else element_blank(),
            strip.background.x = if (length(populations) > 1)
              element_rect() else element_blank(),
            legend.position = "bottom", legend.box = "horizontal",
            legend.title = element_text(face = "bold", size = 11),
            legend.background = element_blank(), legend.key = element_blank())

    layout <- lab + heat +
      patchwork::plot_layout(widths = c(2.05, 2.1), guides = "collect")
    layout <- layout & theme(legend.position = "bottom")

    list(plot = layout, n = dplyr::n_distinct(pd$pathway),
         n_available = available)
  }

  # Draw and save -------------------------------------------------------------
  ## Figure 4: mummichog. Figure S9: metapone, restricted to the pathways that
  ## mummichog also tests so the two tools are compared on one library.

  purrr::walk(c("mummichog", "metapone"), function(alg){
    wl <- if (alg == "metapone")
      unique(pathway_long$pathway[pathway_long$algorithm == "mummichog"])
      else NULL
    res <- create_pathway_heatmap(
      pathway_long, alg, populations = "all",
      pathway_whitelist = wl,
      window_cols = PATHWAY_WINDOW_COLUMNS_3,
      ref_window  = "5-year")
    if (is.null(res)) {
      message("No pathway rows for the ", alg, " heatmap")
      return(invisible(NULL))
    }
    capped <- if (res$n < res$n_available)
      glue::glue(" (capped from {res$n_available})") else ""
    message("Pathway heatmap: ", alg, "_all - ", res$n, " pathways", capped)

    ggsave(
      filename = file.path(rev_dir("figures", "pathway"),
                           glue::glue("pathway_heatmap_{alg}_all.png")),
      plot = res$plot, width = 6.0 + 1.6, height = 0.30 * res$n + 3.2,
      dpi = 300, bg = "white", limitsize = FALSE)
  })

} else {
  message("Pathway summary not found at ", pathway_long_path,
          " - run 05-pathway.R first. Skipping Figures 4 and S9.")
}

# =============================================================================
# Figure 2: air toxicant exposure structure
# =============================================================================

message("\n=== Figure 2: exposure structure ===")

if (!requireNamespace("linkET", quietly = TRUE)) {
  if (!requireNamespace("remotes", quietly = TRUE)) install.packages("remotes")
  remotes::install_github("Hy4m/linkET", upgrade = "never")
}

tox_label_lookup <- c(exp_benzene_iqr   = "Benzene",
                      exp_butadiene_iqr = "1,3-Butadiene",
                      exp_chromium_iqr  = "Chromium",
                      exp_nickel_iqr    = "Nickel",
                      exp_lead_iqr      = "Lead",
                      exp_nox_iqr       = "NOx",
                      `exp_pm2.5_iqr`   = "PM2.5",
                      exp_no2_iqr       = "NO2")

window_label_lookup <- c(comp_pca_all_w3  = "3-year",
                         comp_pca_all     = "5-year",
                         comp_pca_all_w10 = "10-year")

cor_one <- function(x, y){
  tst <- suppressWarnings(stats::cor.test(x, y, method = "pearson"))
  tibble::tibble(r = unname(tst$estimate), p = tst$p.value)
}

# PC1 loadings (panel B and the order of panel A) -----------------------------

pca_fit_all <- pca_index_list[["all"]]$pca_fit
pca_pve_all <- pca_index_list[["all"]]$pve

## Orient PC1 so that most loadings are positive
pc1_sign <- if (sum(pca_fit_all$rotation[, 1] < 0) >
                sum(pca_fit_all$rotation[, 1] > 0)) -1 else 1

poll_label_md <- c(benzene   = "Benzene",
                   butadiene = "1,3-Butadiene",
                   chromium  = "Chromium",
                   nickel    = "Nickel",
                   lead      = "Lead",
                   nox       = "NO<sub>x</sub>",
                   `pm2.5`   = "PM<sub>2.5</sub>",
                   no2       = "NO<sub>2</sub>")

poll_label_pm <- c(benzene   = "\"Benzene\"",
                   butadiene = "\"1,3-Butadiene\"",
                   chromium  = "\"Chromium\"",
                   nickel    = "\"Nickel\"",
                   lead      = "\"Lead\"",
                   nox       = "NO[x]",
                   `pm2.5`   = "PM[2.5]",
                   no2       = "NO[2]")

pca_load_df <- tibble::tibble(
    pollutant = rownames(pca_fit_all$rotation) |> stringr::str_remove("^exp_"),
    PC1       = unname(pca_fit_all$rotation[, 1]) * pc1_sign,
    PC2       = unname(pca_fit_all$rotation[, 2])) |>
  dplyr::mutate(label    = unname(poll_label_md[pollutant]),
                label_pm = unname(poll_label_pm[pollutant]))

pca_facet_order <- pca_load_df |>
  dplyr::arrange(dplyr::desc(PC1)) |>
  dplyr::pull(pollutant)

rev_save_table(
  pca_load_df |>
    dplyr::transmute(pollutant, label_md = label,
                     pc1_loading = round(PC1, 4),
                     pc2_loading = round(PC2, 4)),
  "pca_loadings_pc1_pc2", "composites")

message("  PC1 explains ", round(100 * pca_pve_all[1], 1),
        "% and PC2 ", round(100 * pca_pve_all[2], 1), "% of the variance")

# Exposure data, primary covariate set ----------------------------------------

network_covar_set <- "covar"

network_df <- combined_data_list_revision[["total"]][["all"]][[network_covar_set]] |>
  dplyr::select(rand_id, blood_date,
                dplyr::any_of(names(tox_label_lookup)),
                dplyr::matches("^exp_.*_(w3|w10)$"),
                dplyr::any_of(names(window_label_lookup)))

tox_cols    <- network_df |>
  dplyr::select(dplyr::any_of(names(tox_label_lookup))) |> colnames()
tox_renamed <- network_df |>
  dplyr::select(dplyr::all_of(tox_cols)) |>
  dplyr::rename_with(~ unname(tox_label_lookup[.x]))

## Correlation of each anchor (PC1 index) with each pollutant
couple_data_for <- function(lookup, col_for = function(s, e) e){
  specs <- names(lookup) |> purrr::keep(~ .x %in% names(network_df))
  tidyr::expand_grid(spec_orig = specs, env_orig = tox_cols) |>
    dplyr::mutate(poll_col = purrr::map2_chr(spec_orig, env_orig, col_for)) |>
    dplyr::filter(poll_col %in% names(network_df)) |>
    dplyr::mutate(stats = purrr::map2(spec_orig, poll_col,
                                      ~ cor_one(network_df[[.x]],
                                                network_df[[.y]]))) |>
    tidyr::unnest(stats) |>
    dplyr::transmute(
      spec = factor(unname(lookup[spec_orig]),
                    levels = unname(lookup[specs])),
      env  = factor(unname(tox_label_lookup[env_orig]),
                    levels = unname(tox_label_lookup[tox_cols])),
      r, p,
      sign = factor(ifelse(r < 0, "negative", "positive"),
                    levels = c("positive", "negative")),
      rd = cut(abs(r), breaks = c(-Inf, 0.2, 0.4, 0.6, Inf),
               labels = c("< 0.2", "0.2 - 0.4", "0.4 - 0.6", "> 0.6")),
      pd = cut(p, breaks = c(-Inf, 0.001, 0.01, 0.05, Inf),
               labels = c("< 0.001", "0.001 - 0.01", "0.01 - 0.05",
                          "> 0.05")))
}

## Window-matched pollutant column for each PC1 index: the 3- and 10-year
## indices are compared with the 3- and 10-year pollutant averages
window_pollutant_col <- function(spec_orig, env_orig){
  species <- env_orig |> stringr::str_remove("^exp_") |>
    stringr::str_remove("_iqr$")
  suffix <- switch(spec_orig,
                   comp_pca_all_w3  = "_w3",
                   comp_pca_all_w10 = "_w10",
                   "_iqr")
  paste0("exp_", species, suffix)
}

win_tox_cor <- couple_data_for(window_label_lookup, window_pollutant_col)

# Panel C: correlation network ------------------------------------------------

make_network <- function(couple_data, anchor_cols, legend_name,
                         mark_size = 2.5, label_size = 3.88) {
  linkET::qcorrplot(linkET::correlate(tox_renamed),
                    type = "upper", diag = FALSE) +
    linkET::geom_square(colour = "grey85", size = 0.3) +
    linkET::geom_mark(size = mark_size, colour = "grey15",
                      digits = 2, nsmall = 2,
                      mark = c("", "", "")) +
    linkET::geom_couple(aes(colour = spec, size = rd, linetype = sign),
                        data = couple_data,
                        label.size = label_size,
                        curvature = linkET::nice_curvature(0.16,
                                                           by = "from"),
                        alpha = 0.8) +
    scale_linetype_manual(values = c(positive = "solid",
                                     negative = "22"),
                          name = "Sign of r") +
    scale_fill_gradient2(low = "#436C85", mid = "white", high = "#B73F42",
                         midpoint = 0, limits = c(-1, 1),
                         breaks = seq(-1, 1, 0.5),
                         name = "Pairwise r\n(toxicants)") +
    scale_size_manual(values = c("< 0.2" = 0.4, "0.2 - 0.4" = 1.2,
                                 "0.4 - 0.6" = 2.2, "> 0.6" = 3.5),
                      name = "|r| with pollutant\n(curve width)") +
    scale_colour_manual(values = anchor_cols, name = legend_name,
                        drop = FALSE) +
    ## All four guides in one stack on the right.
    guides(colour   = guide_legend(order = 1, ncol = 1,
                                   override.aes = list(linewidth = 2.5)),
           size     = guide_legend(order = 2, ncol = 1,
                                   override.aes = list(colour = "grey35")),
           linetype = guide_legend(order = 3, ncol = 1,
                                   override.aes = list(colour = "grey35",
                                                       linewidth = 1.2)),
           fill     = guide_colorbar(order = 4,
                                     barwidth  = unit(0.6, "cm"),
                                     barheight = unit(3.8, "cm"),
                                     frame.colour = "grey40",
                                     ticks.colour = "grey40")) +
    labs(x = NULL, y = NULL) +
    theme(axis.title      = element_blank(),
          legend.title    = element_text(face = "bold", size = 11),
          legend.text     = element_text(size = 10),
          legend.key.size = unit(0.55, "cm"),

          plot.margin     = margin(10, 10, 10, 62))
}

WINDOW_COLS <- stats::setNames(c("#DE9960", "#436C85", "#7C9A4E"),
                               unname(window_label_lookup))

p_network <- make_network(win_tox_cor, WINDOW_COLS,
                          "Averaging window\n(curve colour)",
                          mark_size = 3.6, label_size = 5.2)

# Panel A: pollutant distributions (5-year averages) --------------------------

dist_rescale <- c(butadiene = 1e-3)          # ppt -> ppb
dist_units <- c(benzene = "ppb", butadiene = "ppb",
                chromium = "&mu;g/m<sup>3</sup>",
                nickel   = "&mu;g/m<sup>3</sup>",
                lead     = "&mu;g/m<sup>3</sup>",
                nox      = "ppb",
                `pm2.5`  = "&mu;g/m<sup>3</sup>", no2 = "ppb")
dist_labs <- stats::setNames(
  paste0(poll_label_md, "<br>(", dist_units[names(poll_label_md)], ")"),
  names(poll_label_md))

dist_df <- combined_data_list_revision[["total"]][["all"]][[network_covar_set]] |>
  dplyr::select(dplyr::any_of(paste0("exp_", names(poll_label_md)))) |>
  tidyr::pivot_longer(dplyr::everything(), names_to = "pollutant",
                      values_to = "value") |>
  dplyr::mutate(
    pollutant = stringr::str_remove(pollutant, "^exp_"),
    value     = value * dplyr::coalesce(unname(dist_rescale[pollutant]), 1),
    pollutant = factor(pollutant, levels = pca_facet_order))

p_dist <- ggplot(dist_df, aes(x = value, y = "")) +
  geom_violin(fill = "#436C85", colour = NA, alpha = 0.45, width = 0.95) +
  geom_boxplot(width = 0.17, outlier.size = 0.25, outlier.alpha = 0.30,
               linewidth = 0.32, fill = "white", colour = "grey25") +
  facet_wrap(~ pollutant, scales = "free_x", nrow = 2,
             labeller = ggplot2::labeller(pollutant = dist_labs)) +
  scale_x_continuous(
    breaks = function(r) {
      n <- if (max(abs(r)) < 0.01) 2 else 3
      signif(seq(r[1] + 0.18 * diff(r), r[2] - 0.18 * diff(r),
                 length.out = n), 2)
    },
    labels = scales::label_number(drop0trailing = TRUE)) +
  labs(x = "Mean of the five calendar years preceding each blood draw",
       y = NULL) +
  theme_bw(base_size = 11) +
  theme(axis.text.x   = element_text(size = 7.5),
        strip.text    = element_text(size = 8.5, lineheight = 1.05),
        axis.title.x  = element_text(size = 12, face = "bold"),
        panel.spacing.x = unit(0.9, "lines"),
        axis.text.y   = element_blank(),
        axis.ticks.y  = element_blank(),
        panel.grid.major.y = element_blank(),
        panel.grid.minor   = element_blank())

# Panel B: published adjusted R2 of each exposure surface vs PC1 loading ------
## Adjusted R2 of the published land-use regression surfaces (reference 23 of
## the manuscript). CALINE4 NOx is a dispersion model and has none.

lur_r2 <- tibble::tribble(
  ~pollutant,   ~adj_r2,
  "benzene",    0.81,
  "butadiene",  0.62,
  "chromium",   0.76,
  "lead",       0.59,
  "nickel",     0.70,
  "no2",        0.84,
  "pm2.5",      0.65)

r2_df <- dplyr::inner_join(pca_load_df, lur_r2, by = "pollutant")

## Correlation reported in the Results
r2_test <- stats::cor.test(r2_df$adj_r2, r2_df$PC1)
message("  adjusted R2 vs PC1 loading (", nrow(r2_df), " pollutants): r = ",
        sprintf("%.2f", r2_test$estimate), " (95% CI ",
        sprintf("%.2f", r2_test$conf.int[1]), " to ",
        sprintf("%.2f", r2_test$conf.int[2]), "; p = ",
        sprintf("%.2f", r2_test$p.value), ")")

p_r2 <- ggplot(r2_df, aes(adj_r2, PC1)) +
  geom_point(shape = 21, size = 4, stroke = 0.5,
             fill = "#436C85", colour = "black") +
  ggrepel::geom_text_repel(aes(label = label_pm), parse = TRUE,
                           size = 5.4, colour = "grey20",
                           box.padding = 0.45, min.segment.length = 0,
                           segment.colour = "grey70", seed = 42) +
  annotate("text", x = Inf, y = -Inf, hjust = 1.03, vjust = -0.45,
           size = 4.8, colour = "grey45", lineheight = 1.05,
           label = paste0("NOx (CALINE4) is a dispersion model, not a\n",
                          "fitted surface, so it has no R²")) +
  scale_x_continuous(limits = c(0.5, 0.95), breaks = seq(0.5, 0.9, 0.1)) +
  expand_limits(y = 0) +
  labs(x = expression(bold("Adjusted"~R^2~"of the exposure surface (published)")),
       y = "Loading on PC1") +
  theme_bw(base_size = 11) +
  theme(axis.title.x = element_text(size = 12, face = "bold"),
        axis.title.y = element_text(size = 12, face = "bold"),
        axis.text.x  = element_text(size = 9),
        axis.text.y  = element_text(size = 9),
        panel.grid.minor = element_blank())

# Assemble and save -----------------------------------------------------------

pA <- p_dist + REV_TEXT +
  theme(## 14, not 15: panel B's larger y-axis numbers and title widen its
        strip.text      = ggtext::element_markdown(face = "bold",
                                                   size = 14),
        axis.text.x     = element_text(size = 15),
        axis.title.x    = element_text(size = 18, face = "bold"),
        panel.spacing.x = unit(1.1, "lines"),
        plot.margin     = margin(5, 5, 5, 14))

pB <- p_r2 + REV_TEXT +
  theme(axis.text.x  = element_text(size = 16),
        axis.text.y  = element_text(size = 16),
        axis.title.x = element_text(size = 18, face = "bold"),
        axis.title.y = element_text(size = 18, face = "bold"))

pC <- p_network + REV_TEXT

p_left <- (pA / pB) + patchwork::plot_layout(heights = c(1, 1))

p_main <- (p_left | pC) +
  patchwork::plot_layout(widths = c(1.4, 2.2)) +
  patchwork::plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(face = "bold", size = 32))

network_png <- file.path(rev_dir("figures", "composites"),
                         paste0("composite_toxicant_network_",
                                network_covar_set, ".png"))
ggplot2::ggsave(network_png, p_main, width = 21, height = 10.5,
                dpi = 300, bg = "white")
message("  figure -> ", network_png)

## Correlation of the PC1 index at each window with each pollutant (Results)
composite_toxicant_correlations <- win_tox_cor |>
  dplyr::transmute(covar_set = network_covar_set, window = spec,
                   pollutant = env, r = round(r, 3), p = signif(p, 3))

rev_save_table(composite_toxicant_correlations,
               "composite_toxicant_correlations", "composites")

# =============================================================================
# Figure 1: participant and specimen flow
# =============================================================================

load(here::here("data", "processed", "salsa_clean.RData"))

flow_total <- combined_data_list_revision[["total"]][["all"]][["covar"]]

## Date of dementia/CIND diagnosis for participants with an incident case
flow_dx <- salsa_clean_cox |>
  dplyr::distinct(rand_id, .keep_all = TRUE) |>
  dplyr::select(rand_id, bl_date, dcst, demcind_incident = demcind) |>
  dplyr::mutate(dx_date = dplyr::if_else(
    demcind_incident == "Dementia/CIND",
    as.Date(bl_date) + as.numeric(dcst) * 365.25, as.Date(NA)))

## Post-diagnosis specimens: all specimens of prevalent cases, and specimens
## of incident cases drawn after the diagnosis date
flow_flagged <- flow_total |>
  dplyr::left_join(dplyr::select(flow_dx, rand_id, dx_date, demcind_incident),
                   by = "rand_id") |>
  dplyr::mutate(
    prevalent = is.na(demcind_incident) & demcind == "Dementia/CIND",
    postdx    = prevalent |
      (!is.na(dx_date) & as.Date(blood_date) > dx_date))

flow_n <- list(
  enrolled      = 1789L,
  n_part_total  = dplyr::n_distinct(flow_total$rand_id),
  n_spec_total  = nrow(flow_total),
  n_events      = sum(salsa_clean_cox$demcind[!duplicated(salsa_clean_cox$rand_id)] ==
                        "Dementia/CIND"),
  n_spec_postdx = sum(flow_flagged$postdx),
  n_part_postdx = dplyr::n_distinct(flow_flagged$rand_id[flow_flagged$postdx]),
  n_spec_prev   = sum(flow_flagged$prevalent),
  n_part_prev   = dplyr::n_distinct(flow_flagged$rand_id[flow_flagged$prevalent])
)
flow_n$n_excluded    <- flow_n$enrolled - flow_n$n_part_total
flow_n$n_spec_predx  <- flow_n$n_spec_total - flow_n$n_spec_postdx
flow_n$n_part_predx  <- dplyr::n_distinct(flow_flagged$rand_id[!flow_flagged$postdx])
flow_n$n_spec_incpdx <- flow_n$n_spec_postdx - flow_n$n_spec_prev
flow_n$n_part_incpdx <- flow_n$n_part_postdx - flow_n$n_part_prev

flow_n$n_part_prevalent <- flow_n$n_part_prev
flow_n$n_part_incident  <- flow_n$n_events
flow_n$n_part_intact    <- flow_n$n_part_total - flow_n$n_part_prevalent -
  flow_n$n_part_incident
stopifnot(flow_n$n_part_prevalent + flow_n$n_part_incident +
            flow_n$n_part_intact == flow_n$n_part_total)

fmt_n <- function(x) formatC(x, format = "d", big.mark = ",")

draws_per_participant <- flow_total |>
  dplyr::count(rand_id, name = "n_draws") |>
  dplyr::count(n_draws, name = "n_participants")

spec_per_wave <- flow_total |>
  dplyr::mutate(year = lubridate::year(blood_date)) |>
  dplyr::group_by(wave) |>
  dplyr::summarise(n_specimens = dplyr::n(),
                   yr_min = min(year), yr_max = max(year), .groups = "drop")

## ---- palette -------------------------------------------------------------
FLOW_PAL <- list(
  cohort_fill = "#E9F0F7", cohort_line = "#40658B",
  drop_fill   = "#F4F1ED", drop_line   = "#9C8F82",
  note_fill   = "#F8F8F6", note_line   = "#C6C6C0",
  main_fill   = "#DFEBE2", main_line   = "#3C6B4D",
  ink         = "#1F2933", ink_soft    = "#4A5560",
  rule        = "#7A8794"
)

## ---- geometry ------------------------------------------------------------
SPINE_X <- 34; SPINE_W <- 50
SIDE_X  <- 79; SIDE_W  <- 36

flow_boxes <- tibble::tribble(
  ~id,       ~x,      ~y,   ~w,      ~h, ~kind, ~tag, ~head, ~body,

  "enrol",   SPINE_X, 95,   SPINE_W,  8, "cohort", NA,
  "SALSA cohort at enrolment",
  paste0(fmt_n(flow_n$enrolled), " participants\n",
         "Sacramento Valley, 1998-1999"),

  "excl1",   SIDE_X,  90.0, SIDE_W,   9, "drop", NA,
  "Excluded",
  paste0("No plasma specimen assayed\nby LC-HRMS\n",
         fmt_n(flow_n$n_excluded), " participants"),

  "metab",   SPINE_X, 80.5, SPINE_W, 12.6, "cohort", NA,
  "Plasma metabolomics analytic sample",
  paste0(fmt_n(flow_n$n_spec_total), " specimens from ",
         fmt_n(flow_n$n_part_total), " participants\n(dementia/CIND: ",
         fmt_n(flow_n$n_part_prevalent), " prevalent at baseline, ",
         fmt_n(flow_n$n_part_incident), " incident in follow-up;\n",
         fmt_n(flow_n$n_part_intact), " cognitively intact throughout)\n",
         "C18-negative and HILIC-positive run on every specimen"),

  "struct",  SPINE_X, 57,   SPINE_W, 28, "note", NA,
  NA, NA,

  "primary", SPINE_X, 34,   SPINE_W, 11, "main", "PRIMARY",
  "Pooled repeated-measures analysis",
  paste0(fmt_n(flow_n$n_spec_total), " specimens, ",
         fmt_n(flow_n$n_part_total), " participants\n",
         "Unsupervised PC1 air-toxicant index"),

  "excl2",   SIDE_X,  21,   SIDE_W,  13, "drop", NA,
  "Excluded",
  paste0(fmt_n(flow_n$n_spec_postdx), " post-diagnosis specimens\nfrom ",
         fmt_n(flow_n$n_part_postdx), " participants\n(",
         fmt_n(flow_n$n_spec_prev), " specimens from ",
         fmt_n(flow_n$n_part_prev), " prevalent cases\nand ",
         fmt_n(flow_n$n_spec_incpdx), " specimens from ",
         fmt_n(flow_n$n_part_incpdx), " incident cases)"),

  "sens",    SPINE_X, 9,    SPINE_W, 11, "main", "SENSITIVITY",
  "Pre-diagnosis specimens only",
  paste0(fmt_n(flow_n$n_spec_predx), " specimens, ",
         fmt_n(flow_n$n_part_predx), " participants\n",
         "Same exposure and model as the primary")
)

## ---- specimen-structure panel contents -----------------------------------
STRUCT_TOP <- 57 + 28 / 2           # box top edge
SUB_X <- SPINE_X - SPINE_W / 2 + 4  # subheads, outdented
LAB_X <- SPINE_X - SPINE_W / 2 + 8  # row labels, left aligned
VAL_X <- SPINE_X + SPINE_W / 2 - 9  # counts, right aligned
STRUCT_TITLE_Y <- STRUCT_TOP - 2.6

struct_rows <- dplyr::bind_rows(
  tibble::tibble(kind = "subhead", label = "Draws per participant",
                 value = NA, gap = 3.1),
  draws_per_participant |>
    dplyr::transmute(kind = "row",
                     label = paste0(n_draws, dplyr::if_else(n_draws > 1,
                                                            " draws", " draw")),
                     value = fmt_n(n_participants), gap = 1.9),
  tibble::tibble(kind = "subhead",
                 label = "Specimens by visit wave (waves overlap in time)",
                 value = NA, gap = 3.1),
  spec_per_wave |>
    dplyr::transmute(kind = "row",
                     label = paste0("Wave ", wave, " (", yr_min,
                                    dplyr::if_else(yr_max > yr_min,
                                                   paste0("-", yr_max), ""), ")"),
                     value = fmt_n(n_specimens), gap = 1.9)
) |>
  dplyr::mutate(y = (STRUCT_TITLE_Y - 1.2) - cumsum(.data$gap),
                lab_x = LAB_X, val_x = VAL_X, sub_x = SUB_X)

## ---- drawing -------------------------------------------------------------
box_grob <- function(fill, colour) {
  grid::roundrectGrob(
    r  = grid::unit(2.4, "pt"),
    gp = grid::gpar(fill = fill, col = colour, lwd = 1.1))
}

flow_box_layers <- flow_boxes |>
  purrr::pmap(function(x, y, w, h, kind, ...) {
    ggplot2::annotation_custom(
      box_grob(FLOW_PAL[[paste0(kind, "_fill")]],
               FLOW_PAL[[paste0(kind, "_line")]]),
      xmin = x - w / 2, xmax = x + w / 2,
      ymin = y - h / 2, ymax = y + h / 2)
  })

flow_arrows <- tibble::tribble(
  ~x,       ~y,   ~xend,             ~yend,
  SPINE_X,  91.0, SPINE_X,           86.9,   # enrol  -> metab
  SPINE_X,  74.1, SPINE_X,           71.6,   # metab  -> structure
  SPINE_X,  43.0, SPINE_X,           40.1,   # struct -> primary
  SPINE_X,  28.5, SPINE_X,           15.1    # primary-> sensitivity
)

flow_side <- tibble::tribble(
  ~x,      ~y,   ~xend,               ~yend,
  SPINE_X, 90.0, SIDE_X - SIDE_W / 2, 90.0,
  SPINE_X, 21.0, SIDE_X - SIDE_W / 2, 21.0
)

has_body <- flow_boxes |> dplyr::filter(!is.na(body))
has_tag  <- flow_boxes |> dplyr::filter(!is.na(tag))

flow_plot <- ggplot2::ggplot() +
  flow_box_layers +
  ggplot2::geom_segment(
    data = flow_arrows,
    ggplot2::aes(x = x, xend = xend, y = y, yend = yend),
    linewidth = 0.45, colour = FLOW_PAL$rule,
    arrow = grid::arrow(length = grid::unit(0.20, "cm"), type = "closed")) +
  ggplot2::geom_segment(
    data = flow_side,
    ggplot2::aes(x = x, xend = xend, y = y, yend = yend),
    linewidth = 0.45, colour = FLOW_PAL$rule,
    arrow = grid::arrow(length = grid::unit(0.20, "cm"), type = "closed")) +
  ## accent tag (PRIMARY / SENSITIVITY)
  ggplot2::geom_text(
    data = has_tag,
    ggplot2::aes(x = x, y = y + h / 2 - 2.2, label = tag),
    fontface = "bold", size = 2.75, colour = FLOW_PAL$main_line) +
  ## box heading
  ggplot2::geom_text(
    data = dplyr::filter(flow_boxes, !is.na(head)),
    ggplot2::aes(x = x,
                 y = dplyr::if_else(is.na(tag), y + h / 2 - 2.3,
                                    y + h / 2 - 5.0),
                 label = head),
    fontface = "bold", size = 3.5, colour = FLOW_PAL$ink) +
  ## box body
  ggplot2::geom_text(
    data = has_body,
    ggplot2::aes(x = x,
                 y = dplyr::if_else(is.na(tag), y + h / 2 - 4.1,
                                    y + h / 2 - 6.8),
                 label = body),
    vjust = 1, size = 3.0, colour = FLOW_PAL$ink_soft, lineheight = 1.25) +
  ggplot2::annotate("text", x = SPINE_X, y = STRUCT_TITLE_Y,
                    label = "Specimen structure", fontface = "bold",
                    size = 3.5, colour = FLOW_PAL$ink) +
  ggplot2::geom_text(
    data = dplyr::filter(struct_rows, kind == "subhead"),
    ggplot2::aes(x = sub_x, y = y, label = label),
    hjust = 0, fontface = "bold", size = 2.95, colour = FLOW_PAL$ink) +
  ggplot2::geom_text(
    data = dplyr::filter(struct_rows, kind == "row"),
    ggplot2::aes(x = lab_x, y = y, label = label),
    hjust = 0, size = 2.9, colour = FLOW_PAL$ink_soft) +
  ggplot2::geom_text(
    data = dplyr::filter(struct_rows, kind == "row"),
    ggplot2::aes(x = val_x, y = y, label = value),
    hjust = 1, fontface = "bold", size = 2.9, colour = FLOW_PAL$ink) +
  ggplot2::coord_cartesian(xlim = c(1, 99), ylim = c(2.2, 100),
                           expand = FALSE, clip = "off") +
  ggplot2::theme_void() +
  ggplot2::theme(
    plot.margin     = ggplot2::margin(8, 8, 8, 8),
    plot.background = ggplot2::element_rect(fill = "white", colour = NA))

rev_dir("figures", "cohort")
ggplot2::ggsave(rev_here("figures", "cohort", "participant_specimen_flow.png"),
                flow_plot, width = 7.5, height = 9.8, dpi = 400, bg = "white")
ggplot2::ggsave(rev_here("figures", "cohort", "participant_specimen_flow.pdf"),
                flow_plot, width = 7.5, height = 9.8, bg = "white")

message("Participant and specimen flow diagram written to ",
        rev_here("figures", "cohort"), "; mean specimens per participant = ",
        sprintf("%.2f", flow_n$n_spec_total / flow_n$n_part_total))

## Interval between first and last draw among participants with repeated draws
draw_span <- flow_total |>
  dplyr::group_by(rand_id) |>
  dplyr::filter(dplyr::n_distinct(blood_date) > 1) |>
  dplyr::summarise(years = as.numeric(max(as.Date(blood_date)) -
                                        min(as.Date(blood_date))) / 365.25) |>
  dplyr::pull(years)
message("First-to-last draw interval (", length(draw_span),
        " participants with repeated draws): median ",
        sprintf("%.2f", stats::median(draw_span)), " years (IQR ",
        paste(sprintf("%.2f", stats::quantile(draw_span, c(0.25, 0.75))),
              collapse = "-"), ")")

# =============================================================================
# Figures S4 and S5: feature-level coefficient agreement
# =============================================================================

rev_dir("figures", "mwas", "predx")

## Replace the full-sample primary cell (comp_pca_all, covar) with the
## Rubin-pooled estimates from 06-imputation.R
swap_pooled_primary <- function(results_list, platform_key,
                                covar_set = "covar",
                                exposure = "comp_pca_all") {
  pooled_path <- rev_here("tables", "imputation", "mwas_pooled.xlsx")
  if (!file.exists(pooled_path)) {
    warning("No pooled estimates at ", pooled_path,
            " -- predx figure falls back to single imputation.")
    return(results_list)
  }
  pooled <- readxl::read_xlsx(pooled_path) |>
    dplyr::filter(.data$platform == platform_key) |>
    dplyr::transmute(feature = .data$met, p_logFC = .data$qbar,
                     p_t = .data$t_pooled, p_P = .data$p_pooled,
                     p_fdr = .data$fdr_pooled)

  cell <- results_list[["total"]][["all"]][[covar_set]][[exposure]]
  if (is.null(cell) || nrow(cell) == 0) return(results_list)

  out <- tibble::rownames_to_column(cell, "feature") |>
    dplyr::left_join(pooled, by = "feature")
  matched <- sum(!is.na(out$p_P))
  if (matched == 0) stop("predx: no pooled estimates matched for ", platform_key)
  out <- out |>
    dplyr::mutate(logFC     = dplyr::coalesce(.data$p_logFC, .data$logFC),
                  t         = dplyr::coalesce(.data$p_t, .data$t),
                  P.Value   = dplyr::coalesce(.data$p_P, .data$P.Value),
                  adj.P.Val = dplyr::coalesce(.data$p_fdr, .data$adj.P.Val)) |>
    dplyr::select(-p_logFC, -p_t, -p_P, -p_fdr) |>
    as.data.frame()
  rownames(out) <- out$feature
  out$feature <- NULL
  message("  predx: ", platform_key, " full-sample arm pooled (",
          matched, " features, ", sum(out$adj.P.Val < 0.05),
          " at FDR < 0.05)")
  results_list[["total"]][["all"]][[covar_set]][[exposure]] <- out
  results_list
}

predx_platforms_pooled <- list(
  C18   = swap_pooled_primary(mwas_results_list_c18,   "c18"),
  HILIC = swap_pooled_primary(mwas_results_list_hilic, "hilic"))

# Figure S5: full sample versus pre-diagnosis specimens -----------------------

predx_si_data <- function(results_by_platform,
                          covar_set = "covar", exposure = "comp_pca_all") {
  plat_lab <- c("C18" = "C18/neg-", "HILIC" = "HILIC/pos+")
  results_by_platform |>
    purrr::imap(function(results_list, platform) {
      a <- results_list[["total"]][["all"]][[covar_set]][[exposure]]
      b <- results_list[["total"]][["all predx"]][[covar_set]][[exposure]]
      if (is.null(a) || is.null(b)) return(NULL)
      a$feature <- rownames(a); b$feature <- rownames(b)
      dplyr::inner_join(a, b, by = "feature", suffix = c("_all", "_pre")) |>
        dplyr::transmute(
          feature,
          x = .data$logFC_all, y = .data$logFC_pre,
          column_type = unname(plat_lab[platform]),
          panel = unname(plat_lab[platform]),
          class = si_scatter_class(.data$P.Value_all, .data$P.Value_pre,
                                   "Full sample P < 0.05",
                                   "Pre-diagnosis P < 0.05"),
          fdr_all = .data$adj.P.Val_all,
          sign_agree = sign(.data$logFC_all) == sign(.data$logFC_pre))
    }) |>
    purrr::compact() |>
    purrr::list_rbind()
}

predx_dat <- predx_si_data(predx_platforms_pooled)

predx_note <- predx_dat |>
  dplyr::filter(.data$fdr_all < 0.05) |>
  dplyr::group_by(.data$panel) |>
  dplyr::summarise(n = dplyr::n(), same = sum(.data$sign_agree),
                   .groups = "drop") |>
  dplyr::mutate(txt = paste0(.data$panel, ": ", .data$same, " of ", .data$n,
                             " FDR-significant features keep their sign")) |>
  dplyr::pull(.data$txt) |>
  paste(collapse = "  ·  ")

si_agreement_scatter(
  predx_dat,
  xlab = "Coefficient, full sample (1,546 specimens)",
  ylab = "Coefficient, pre-diagnosis only (1,408 specimens)",
  title = "Full-sample versus pre-diagnosis coefficients",
  subtitle = paste0(
    predx_note, "\n",
    "Full sample: Rubin-pooled over m = 10 imputations.",
    " Pre-diagnosis: single completed dataset.")) |>
  ggplot2::ggsave(filename = rev_here("figures", "mwas", "predx",
                                      "predx_vs_all_pc1.png"),
                  width = 13, height = 7, dpi = 400, bg = "white")

# Figure S4: PC1 index versus cross-fitted WQS index, all features ------------

wqs_si_data <- function(results_by_platform, covar_set = "covar") {
  plat_lab <- c("C18" = "C18/neg-", "HILIC" = "HILIC/pos+")
  results_by_platform |>
    purrr::imap(function(results_list, platform) {
      cell <- results_list[["total"]][["all"]][[covar_set]]
      a <- cell[["comp_pca_all"]]; b <- cell[["comp_wqs_cf_all"]]
      if (is.null(a) || is.null(b)) return(NULL)
      a$feature <- rownames(a); b$feature <- rownames(b)
      dplyr::inner_join(a, b, by = "feature", suffix = c("_pca", "_wqs")) |>
        dplyr::transmute(
          feature,
          x = .data$logFC_pca, y = .data$logFC_wqs,
          column_type = unname(plat_lab[platform]),
          panel = unname(plat_lab[platform]),
          class = si_scatter_class(.data$P.Value_pca, .data$P.Value_wqs,
                                   "PC1 P < 0.05", "WQS-CF P < 0.05"),
          fdr_pca = .data$adj.P.Val_pca,
          sign_agree = sign(.data$logFC_pca) == sign(.data$logFC_wqs))
    }) |>
    purrr::compact() |>
    purrr::list_rbind()
}

wqs_dat <- wqs_si_data(predx_platforms_pooled)

wqs_note <- wqs_dat |>
  dplyr::filter(.data$fdr_pca < 0.05) |>
  dplyr::group_by(.data$panel) |>
  dplyr::summarise(n = dplyr::n(), same = sum(.data$sign_agree),
                   .groups = "drop") |>
  dplyr::mutate(txt = paste0(.data$panel, ": ", .data$same, " of ", .data$n,
                             " FDR-significant features keep their sign")) |>
  dplyr::pull(.data$txt) |>
  paste(collapse = "  ·  ")

si_agreement_scatter(
  wqs_dat,
  xlab = "Coefficient, unsupervised PC1 index",
  ylab = "Coefficient, cross-fitted WQS index",
  title = "Unsupervised versus cross-fitted outcome-informed index",
  subtitle = paste0(
    wqs_note, "\n",
    "All features. PC1: Rubin-pooled over m = 10 imputations.",
    " WQS-CF: single completed dataset.")) |>
  ggplot2::ggsave(filename = rev_here("figures", "mwas", "predx",
                                      "wqs_cf_vs_pc1_all_features.png"),
                  width = 13, height = 7, dpi = 400, bg = "white")

message("\nVisualization completed!")
message("Figures saved to:")
message("  - ", rev_here("figures", "cohort"))
message("  - ", rev_here("figures", "composites"))
message("  - ", rev_here("figures", "pathway"))
message("  - ", rev_here("figures", "mwas"))

#--------------------------------End of the code--------------------------------
