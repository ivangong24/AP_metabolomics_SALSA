## ---------------------------
##
## Script name: 04-mwas_annotation.R
## Purpose of script: To attach compound annotations to the revision MWAS
##                    results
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
## Notes: Attaches the annotations from 04-annotation.R to every MWAS result
##        table from 03-mwas.R and assigns identification confidence:
##        - Schymanski Level 1: in-house library match (authenticated
##          standard, 10 ppm, 30 s) resolving to a single compound;
##        - Level 3: xMSannotator candidates, and in-house matches with more
##          than one candidate compound.
##        For each feature-candidate pair it records the adduct, theoretical
##        m/z, ppm mass error, formula and isotope group from the xMSannotator
##        Stage 5 output, flags candidates implausible for a singly charged
##        ESI ion (salt forms, Br, I, Cl x2+), and notes that no MS/MS was
##        acquired. Percent difference per unit exposure (with 95% CI) is
##        added to each table.
##
##        Reads: data/metabolomics/annotation/annotation_cleaned_{long,wide}
##        .RData (04-annotation.R), annotation/{c18,hilic}/*/Stage5.csv, and
##        mwas_results_all_revision.RData (03-mwas.R).
##
##        Saves: mwas_annotation_revision.RData with
##        mwas_full_annotated_list_{c18,hilic}, the source of the annotation,
##        confidence-level, adduct and mass-error columns in Table 2, Tables
##        S3-S8 and S3a-S8a, and the Level 1 labels in Figure 3 and Figure S3
##        (read by 09-figures.R, 11-whicap_meta.R, 13-mwas_panel.R,
##        14-table2_taurine.R, 21-supplement_tables.R and steps 17-20).
##
## ---------------------------

source(here::here("scripts", "stage1_data_preparation", "01-functions.R"))
source(here::here("scripts", "stage2_analysis", "analysis_functions.R"))

rev_announce("04-mwas_annotation.R")

# Load required datasets -----------------------------------------------------

load(here::here("data", "metabolomics",
                "annotation", "annotation_cleaned_long.RData"))

load(here::here("data", "metabolomics",
                "annotation", "annotation_cleaned_wide.RData"))

load(rev_here("data", "metabolomics", "results",
              "mwas_results_all_revision.RData"))

message("Annotated features available: c18 = ", nrow(annotation_c18_wide),
        ", hilic = ", nrow(annotation_hilic_wide))

# Identification confidence ---------------------------------------------------

add_confidence_columns <- function(annot_wide) {
  annot_wide |>
    dplyr::mutate(
      n_candidates     = n_candidate_compounds(compound),
      confidence_level = annotation_confidence_level(reference, compound),
      .after = "compound"
    )
}

annotation_c18_wide   <- add_confidence_columns(annotation_c18_wide)
annotation_hilic_wide <- add_confidence_columns(annotation_hilic_wide)

message("\nIdentification confidence assigned:")
dplyr::bind_rows(
  annotation_c18_wide   |> dplyr::mutate(platform = "c18"),
  annotation_hilic_wide |> dplyr::mutate(platform = "hilic")
) |>
  dplyr::count(platform, confidence_level, reference,
               resolves_to_one = n_candidates == 1) |>
  print(n = 40)

# Annotation evidence table ---------------------------------------------------

STAGE5_DIRS <- c(HMDB = "HMDB", KEGG = "KEGG", `LIPID MAPS` = "LipidMaps")

read_stage5 <- function(platform) {
  STAGE5_DIRS |>
    purrr::imap(function(dir_name, ref) {
      f <- here::here("annotation", platform, dir_name, "Stage5.csv")
      if (!file.exists(f)) {
        warning("No Stage5 output at ", f, call. = FALSE)
        return(NULL)
      }
      suppressWarnings(
        readr::read_csv(f, show_col_types = FALSE, progress = FALSE)
      ) |>
        dplyr::transmute(
          chemical_id    = chemical_ID,
          mz, rt = time,
          match_category = MatchCategory,
          theoretical_mz = theoretical.mz,
          delta_ppm,
          formula        = Formula,
          adduct         = Adduct,
          isotope_group  = ISgroup,
          xms_confidence = Confidence,
          reference      = ref
        )
    }) |>
    purrr::list_rbind()
}

formula_element_count <- function(formula, element) {
  m <- stringr::str_match(formula, paste0(element, "(\\d*)(?![a-z])"))
  dplyr::case_when(
    is.na(m[, 1]) ~ 0L,
    m[, 2] == ""  ~ 1L,
    TRUE          ~ suppressWarnings(as.integer(m[, 2]))
  )
}

SALT_ELEMENTS <- c("Na", "K", "Ca", "Mg", "Fe", "Zn", "Cu", "Mn",
                   "Al", "Ba", "Sr", "Li", "Ag", "Hg", "Pb", "Pt", "Co")

implausible_esi_reason <- function(formula) {
  n_br <- formula_element_count(formula, "Br")
  n_i  <- formula_element_count(formula, "I")
  n_cl <- formula_element_count(formula, "Cl")

  salt_hits <- SALT_ELEMENTS |>
    purrr::map(~ formula_element_count(formula, .x) > 0) |>
    purrr::set_names(SALT_ELEMENTS)
  salt_which <- purrr::pmap_chr(salt_hits, function(...){
    hit <- c(...)
    if (any(hit)) paste(SALT_ELEMENTS[hit], collapse = ", ") else NA_character_
  })

  dplyr::case_when(
    is.na(formula) ~ NA_character_,
    !is.na(salt_which) ~ paste0("salt form (contains ", salt_which,
                                "); the measured ion would be the counter-ion"),
    n_br > 0 ~ paste0("contains Br x", n_br,
                      "; no isotopic confirmation of bromine"),
    n_i  > 0 ~ paste0("contains I x", n_i,
                      "; iodinated species not expected here"),
    n_cl >= 2 ~ paste0("contains Cl x", n_cl,
                       "; no isotopic confirmation of chlorine"),
    TRUE ~ NA_character_
  )
}

MS2_EVIDENCE <- "Not acquired (MS1 full scan only)"

## Monoisotopic masses, for computing a theoretical m/z from a formula --------
MONOISOTOPIC <- c(
  C = 12.0000000000,  H = 1.0078250321,  N = 14.0030740052,
  O = 15.9949146221,  P = 30.9737615100, S = 31.9720707000,
  F = 18.9984032000,  Cl = 34.9688527100, Br = 78.9183376000,
  I = 126.9044680000, Na = 22.9897692800, K = 38.9637069000,
  Se = 79.9165218000, Si = 27.9769265327, Ca = 39.9625912000,
  Mg = 23.9850419000, Fe = 55.9349421000, Zn = 63.9291466000,
  Cu = 62.9296011000, Mn = 54.9380496000, Co = 58.9332002000,
  Li = 7.0160040000,  Al = 26.9815384000, B = 11.0093055000
)

PROTON_MASS <- 1.0072764669

formula_monoisotopic_mass <- function(formula) {
  purrr::map_dbl(formula, function(f) {
    if (is.na(f) || f == "") return(NA_real_)
    m <- stringr::str_match_all(f, "([A-Z][a-z]?)(\\d*)")[[1]]
    if (nrow(m) == 0) return(NA_real_)
    el <- m[, 2]
    n  <- ifelse(m[, 3] == "", 1L, suppressWarnings(as.integer(m[, 3])))
    if (any(!el %in% names(MONOISOTOPIC))) return(NA_real_)
    sum(MONOISOTOPIC[el] * n)
  })
}

## Only the two ion forms the in-house library uses.
adduct_mz <- function(neutral_mass, adduct) {
  dplyr::case_when(
    adduct == "M+H" ~ neutral_mass + PROTON_MASS,
    adduct == "M-H" ~ neutral_mass - PROTON_MASS,
    TRUE            ~ NA_real_
  )
}

stage5_by_platform <- list(c18 = read_stage5("c18"),
                           hilic = read_stage5("hilic"))

formula_lookup <- stage5_by_platform |>
  purrr::list_rbind() |>
  dplyr::distinct(chemical_id, formula) |>
  dplyr::filter(!is.na(formula))

observed_mz_by_platform <- list(c18 = xms_c18_long, hilic = xms_hilic_long) |>
  purrr::map(~ dplyr::distinct(.x, id, observed_mz = mz))

annotation_evidence <- list(
  list("c18", "hilic"),
  list(xms_c18_long, xms_hilic_long),
  list(inhouse_c18_matched, inhouse_hilic_matched)
) |>
  purrr::pmap(function(platform, xms_long, inhouse_matched) {

    xms_ev <- xms_long |>
      dplyr::left_join(stage5_by_platform[[platform]],
                       by = c("chemical_id", "reference"),
                       relationship = "many-to-many") |>
      dplyr::filter(abs(mz.x - mz.y) < 0.001, abs(rt.x - rt.y) < 1) |>
      dplyr::transmute(
        platform, id, mz = mz.x, rt = rt.x,
        candidate = match_chemical, chemical_id, database = reference,
        adduct, theoretical_mz, delta_ppm,
        delta_ppm_library = NA_real_,
        mass_reference = paste0("theoretical ", adduct),
        formula, match_category, isotope_group, xms_confidence
      )

    library_adduct <- if (platform == "hilic") "M+H" else "M-H"

    inhouse_ev <- inhouse_matched |>
      dplyr::filter(match_chemical != "") |>
      dplyr::rename(library_mz = mz) |>
      dplyr::left_join(observed_mz_by_platform[[platform]], by = "id") |>
      dplyr::left_join(formula_lookup, by = c("hmdbid" = "chemical_id")) |>
      dplyr::mutate(
        theo_mz = adduct_mz(formula_monoisotopic_mass(formula), library_adduct),
        mass_reference = dplyr::if_else(
          !is.na(theo_mz),
          paste0("theoretical ", library_adduct),
          "in-house library entry"),
        ref_mz = dplyr::coalesce(theo_mz, library_mz)
      ) |>
      dplyr::transmute(
        platform, id, mz = observed_mz, rt,
        candidate = match_chemical, chemical_id = hmdbid,
        database = "In House Library",
        adduct = library_adduct,
        theoretical_mz = ref_mz,
        delta_ppm = round(1e6 * (observed_mz - ref_mz) / ref_mz, 2),
        delta_ppm_library = round(1e6 * (library_mz - theo_mz) / theo_mz, 2),
        mass_reference,
        formula,
        match_category = NA_character_,
        isotope_group = NA_character_,
        xms_confidence = NA_real_
      )

    dplyr::bind_rows(inhouse_ev, xms_ev)
  }) |>
  purrr::list_rbind() |>
  dplyr::mutate(
    implausible_reason = implausible_esi_reason(formula),
    plausible_esi      = is.na(implausible_reason),
    ms2_evidence       = MS2_EVIDENCE
  )

message("\nAnnotation evidence assembled: ", nrow(annotation_evidence),
        " feature-candidate rows across ",
        dplyr::n_distinct(annotation_evidence$id), " features")
message("Candidates implausible for a singly charged ESI feature: ",
        sum(!annotation_evidence$plausible_esi), " (",
        round(100 * mean(!annotation_evidence$plausible_esi), 2), "%), on ",
        dplyr::n_distinct(annotation_evidence$id[!annotation_evidence$plausible_esi]),
        " features")

evidence_by_feature <- annotation_evidence |>
  dplyr::group_by(id, database) |>
  dplyr::summarize(
    adduct        = paste(sort(unique(stats::na.omit(adduct))), collapse = "; "),
    delta_ppm     = round(mean(delta_ppm, na.rm = TRUE), 2),
    formula       = paste(sort(unique(stats::na.omit(formula))), collapse = "; "),
    isotope_group = paste(sort(unique(stats::na.omit(isotope_group))),
                          collapse = "; "),
    n_implausible = sum(!plausible_esi),
    n_candidates_ev = dplyr::n(),
    .groups = "drop"
  ) |>
  dplyr::mutate(
    adduct        = dplyr::na_if(adduct, ""),
    formula       = dplyr::na_if(formula, ""),
    isotope_group = dplyr::na_if(isotope_group, ""),
    plausible_esi = n_implausible < n_candidates_ev,
    ms2_evidence  = MS2_EVIDENCE
  ) |>
  dplyr::select(-n_implausible, -n_candidates_ev)

attach_evidence <- function(annot_wide) {
  annot_wide |>
    dplyr::left_join(evidence_by_feature,
                     by = c("id" = "id", "reference" = "database"))
}

annotation_c18_wide   <- attach_evidence(annotation_c18_wide)
annotation_hilic_wide <- attach_evidence(annotation_hilic_wide)

# Link annotations to the full MWAS result tables --------------------------

list(
  list(annotation_c18_wide, annotation_hilic_wide),
  list(combined_results_list_c18, combined_results_list_hilic),
  list("c18", "hilic")
) |>
  purrr::pmap(function(annot_wide, mwas_df_list, mode) {
    mwas_df_list |>
      purrr::map(function(datalist) {
        datalist |>
          purrr::map(function(dflist) {
            dflist |>
              purrr::map(function(dfls){
                dfls |>
                  purrr::map(function(df){
                    df |>
                      add_percent_difference() |>
                      dplyr::left_join(annot_wide, by = c("met" = "id"))
                  })
              })
          })
      })
  }) |>
  purrr::set_names("mwas_full_annotated_list_c18",
                   "mwas_full_annotated_list_hilic") |>
  list2env(.GlobalEnv)

# Save R objects for downstream analysis -------------------------------------

save(mwas_full_annotated_list_c18, mwas_full_annotated_list_hilic,
     file = rev_here("data", "metabolomics", "results",
                     "mwas_annotation_revision.RData"))

message("\nAnnotation completed!")

#--------------------------------End of the code--------------------------------
