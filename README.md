# Urinary F2-Isoprostanes and Colorectal Cancer Risk: Main Analysis Code

This repository contains the main R analysis code for the accepted manuscript **MS-IsoP CRC Risk, International Journal of Cancer**. The scripts reproduce the main conditional logistic regression analyses, external SCCS validation analyses when SCCS files are available, PCA index analyses, and publication-quality line-art figures.

## Repository Files

- `main.R`: main analysis run file. Source this file with `Rscript` to reproduce tables and figures.
- `tools.R`: helper functions for package checks, data loading, QC processing, model fitting, table extraction, and figure generation.
- `README.md`: this file.
- `.gitignore`: prevents restricted data and generated outputs from being committed.

## Data Availability

Participant-level analytic data are restricted and are **not included** in this repository. Do not upload `.RData`, `.csv`, `.xlsx`, `.docx`, `.pdf`, `.tiff`, or output folders containing participant-level data unless they have been explicitly approved for public sharing.

The scripts expect the restricted input files to be placed locally in a `data/` folder, or in a folder specified with the `ISOP_DATA_DIR` environment variable.

## Required Input Files

For the SWHS/SMHS main analyses:

- `SWMHS 1031.RData`: must contain object `df_pre1` or `df_pre`.
- `lsop in QCs.csv`: batch QC measurements used for assay CV filtering and batch-median centering.

Optional files for SCCS external validation:

- `1014.RData`: must contain object `df_pre`, or alternatively use `normalize_SCCS.csv`.
- `ID_batch.csv`: SCCS ID-to-batch mapping, required when using `1014.RData`.

## Required R Packages

The scripts require these R packages:

```r
rms
Hmisc
survival
ggplot2
dplyr
readr
patchwork
tibble
```

Install missing packages before running:

```r
install.packages(c("rms", "Hmisc", "survival", "ggplot2", "dplyr", "readr", "patchwork", "tibble"))
```

## Analysis Summary

The main SWHS/SMHS analyses use conditional logistic regression with restricted cubic splines for urinary isoprostane markers and stratification by matched set. The multivariable models adjust for age at baseline, education, alcohol use, smoking status, BMI, physical activity, vitamin use, NSAID use, baseline dietary score, total energy intake, and family history of colorectal cancer.

The SCCS analysis is optional and is run only when SCCS input files are available. The PCA index is derived in SWHS/SMHS and projected to SCCS for external validation.

## Notes For Reproducibility

- The final accepted figure labels use the accepted manuscript/table p-values by default.
- To force figure labels to use newly computed p-values, set `USE_ACCEPTED_MANUSCRIPT_P_LABELS <- FALSE` in `main.R`.
- Figure text uses Helvetica by default. To use another journal-approved font, set `ISOP_FIGURE_FONT`, for example:

```bash
ISOP_FIGURE_FONT=Arial Rscript main.R
```

## Recommended Citation

Please cite the accepted International Journal of Cancer manuscript when using or referencing this code.
