# Air Toxicant Exposures and the Plasma Metabolome in SALSA

Analysis code for a metabolome-wide association study (MWAS) of long-term residential air
toxicant exposure and the plasma metabolome among older Mexican Americans in the Sacramento
Area Latino Study on Aging (SALSA).

## Citation

Gong Y, Paul KC, Su J, Yu Y, Kalia V, Miller GW, Aiello A, Jones DP, Ritz BR. Air Toxicant
Exposures and Plasma Metabolomic Alterations in Older Mexican Americans: Findings from the
SALSA Cohort. *Environmental Health Perspectives*. 2026.
[doi:10.1021/EHP.6c01031](https://doi.org/10.1021/EHP.6c01031)

## Study design in brief

- **Cohort.**
  - 952 SALSA participants contributing 1,546 EDTA plasma specimens (one to four per
    participant).
  - Dementia/CIND: 42 prevalent, 99 incident.
  - 811 participants remained cognitively intact.
- **Exposure.**
  - Eight pollutants were assigned to residential address histories: benzene,
    1,3-butadiene, chromium, nickel, lead, CALINE4 traffic NOx, PM2.5 and NO2.
  - Each pollutant is averaged over the five calendar years before each blood draw.
  - The primary exposure is the first principal component (PC1) of the quartile-scored
    pollutant matrix, an unsupervised index.
  - A cross-fitted weighted quantile sum (WQS) index and the eight single pollutants are
    secondary exposures.
- **Metabolome.**
  - Untargeted LC-HRMS on C18 (negative ESI) and HILIC (positive ESI).
  - Retained 9,703 C18 and 10,422 HILIC features.
  - Intensities were log2-transformed, median-centered and ComBat batch-corrected.
- **Association testing.**
  - Pooled repeated-measures MWAS with `limma`, using `duplicateCorrelation` to block on
    participant.
  - Benjamini–Hochberg FDR < 0.05 within platform.
  - Covariates are multiply imputed (m = 10) and pooled with Rubin's rules.
- **Interpretation.**
  - Annotation with an in-house reference-standard library and xMSannotator, with
    Schymanski confidence levels.
  - Pathway enrichment with mummichog and metapone.
  - Fixed-effect meta-analysis with the WHICAP PM2.5 MWAS.

## Repository layout

```
scripts/
  00-run_all.R                    runs stage 1, then stage 2
  stage1_data_preparation/        load, clean and annotate the data (01-05)
  stage2_analysis/                analysis, figures and tables (01-22)
    00-run_analysis.R             runs steps 01-22 in order
    analysis_functions.R          shared configuration and helpers
    sensitivity_functions.R       helpers for steps 17-20
    wqs_modified.R, mummichog_pathway.R, metapone_pathway.R
```

## Running the analysis

Run from the project root (paths are resolved with `here::here()`):

```r
source("scripts/00-run_all.R")
```

**Stage 1: data preparation (`scripts/stage1_data_preparation/`).** Sourced in one R session,
in order (`04-annotation.R` uses objects created by `01` and `02`):

| Script | Purpose |
|---|---|
| `01-functions.R` | Loads packages (via `pacman`) and defines shared helpers |
| `02-load_data.R` | Reads exposure surfaces, CALINE4 NOx, SALSA cohort files, specimen links and metabolomic feature tables |
| `03-clean_data.R` | Cleans the cohort, winsorizes and averages exposures, builds quartile scores and the PC1 index |
| `04-annotation.R` | Runs the in-house library match and xMSannotator on the full feature tables |
| `05-salsa_whicap_alignment.R` | Aligns SALSA and WHICAP features with apLCMS (10 ppm, 30 s) |

**Stage 2: analysis, figures and tables (`scripts/stage2_analysis/`).** `00-run_analysis.R`
runs steps 01–22 in order, each in a fresh R session, with one log per step in
`revision_output/logs/`. All outputs are written under `revision_output/`. Steps can be
re-run on their own once their inputs exist:

```bash
Rscript scripts/stage2_analysis/00-run_analysis.R 09,13
```

The pooled MWAS fits (steps 06, 07 and 17–20) and the mummichog runs (step 05) run in
parallel, by default on all but one core; set the environment variable `SALSA_WORKERS` to
use fewer. Neither depends on the number of workers: the fits use no random numbers, and
MetaboAnalystR seeds each mummichog run itself.

## Where each result comes from

| Step (`scripts/stage2_analysis/`) | Produces |
|---|---|
| `01-exposure_windows.R` | 3- and 10-year exposure windows and their PC1 indices |
| `02-composites.R` | PC1 index and cross-fitted WQS index |
| `03-mwas.R` | MWAS (`limma` + `duplicateCorrelation`) and PLS-VIP for every exposure, population and covariate set |
| `04-mwas_annotation.R` | Annotation and Schymanski levels for the MWAS results |
| `05-pathway.R` | Mummichog and metapone pathway enrichment |
| `06-imputation.R` | Primary analysis: Rubin-pooled MWAS (m = 10) for the 5-, 3- and 10-year PC1 index; complete-case analysis |
| `07-imputation_covar_sen.R` | Rubin-pooled MWAS under the sensitivity covariates |
| `08-cohort_comparison.R` | Participants with vs. without metabolomics (Table S1) |
| `09-figures.R` | Figures 1, 2 and 4; Figures S4, S5, S8 and S9 |
| `10-dag_figure.R` | Figure S2 |
| `11-whicap_meta.R` | SALSA–WHICAP meta-analysis (Figures S10, S11; Table S13) |
| `12-complete_case_figure.R` | Figure S7 |
| `13-mwas_panel.R` | Figure 3 |
| `14-table2_taurine.R` | Table 2 and Figure S3 |
| `15-timeline_figure.R` | Figure S1 |
| `16-window_figure.R` | Figure S6 |
| `17-nox_1998.R` | Table S14 |
| `18-detection.R` | Tables S15 and S16 |
| `19-qc_cv.R` | Table S17 |
| `20-season.R` | Table S18 |
| `21-supplement_tables.R` | Supporting Information workbook (Tables S1–S18) |
| `22-table1.R` | Table 1 |

## Data

The data are not included in this repository.

- **Metabolomics.** Feature tables are deposited in the Metabolomics Workbench (study
  [ST005208](https://www.metabolomicsworkbench.org/data/DRCCMetadata.php?Mode=Study&StudyID=ST005208),
  DOI [10.21228/M87G31](http://dx.doi.org/10.21228/M87G31)).
- **SALSA cohort data.** Available from NACDA ([ICPSR 22760](https://www.icpsr.umich.edu/web/NACDA/studies/22760)).
- **Exposures.** Geocoded residential histories and the exposure surfaces linked to them
  cannot be shared because they identify participants.

The scripts expect the data under:
- `data/exposure/`
- `data/caline/`
- `data/salsa/`
- `data/links/`
- `data/metabolomics/`

## Software

Analyses were run in R 4.5.3. Packages are loaded with `pacman::p_load()` in
`scripts/stage1_data_preparation/01-functions.R`. Key packages:
- `limma`, `mice`, `mixOmics`, `gWQS`
- `sva`
- `xMSannotator`, `MetaboAnalystR`, `metapone`
- `apLCMS`
- `tidyverse`, `ggplot2`, `patchwork`, `gtsummary`

`04-annotation.R` notes a small patch required in `xMSannotator::multilevelannotation()` under
recent R versions.

## License

MIT; see `LICENSE`.
