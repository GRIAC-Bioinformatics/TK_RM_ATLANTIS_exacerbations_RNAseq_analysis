# TK_RM_ATLANTIS_exacerbations_RNAseq_analysis

Analysis of RNA-seq data from the [ATLANTIS](https://www.thelancet.com/journals/lanres/article/PIIS2213-2600(19)30049-9/abstract) study, relating nasal gene expression to **future asthma exacerbations**. The pipeline runs differential gene expression, builds and cross-validates clinical + transcriptomic prediction models, and replicates the top findings in an independent cohort (ALLIANCE).

## Overview

The analysis proceeds through four stages:

1. **Differential expression (discovery, ATLANTIS)** — `edgeR` comparison of patients with vs. without a future exacerbation, adjusting for age, gender and smoking status.
2. **Gene-set scoring** — ssGSEA score computed from the differentially expressed genes for each patient.
3. **Prediction modelling** — logistic regression models (clinical variables alone vs. clinical + ssGSEA score) evaluated in-sample and via repeated 5-fold cross-validation (500 repeats), including incremental/stepwise addition of covariates and delta-AUC testing.
4. **Replication (ALLIANCE)** — the same modelling pipeline is re-run in the independent ALLIANCE cohort to check that the signal holds up.

Figures for the manuscript are assembled separately from the saved intermediate outputs.

## Repository structure

```
.
├── config_template.R           # Template for local paths — copy to config.R
├── R/
│   └── cv_functions.R          # Shared cross-validation / metric-summary helpers
├── discovery_ATL/              # Discovery cohort (ATLANTIS)
│   ├── Baseline_stat_exac.R            # Baseline characteristics table (tableone)
│   ├── ATLANTIS_exacerbations_cv.Rmd           # Main DE + ssGSEA + CV modelling pipeline
│   ├── ATLANTIS_exacerbations_cv_with_R520.Rmd # Same pipeline, with R520 (small-airways) parameter (sensitivity)
│   └── Genes_correlations.Rmd          # Correlations between genes of interest (explaratory)
├── replication_ALLIANCE/
│   └── Replication_exacerbations_in_alliance_one_datapoint.Rmd  # Replicates the modelling pipeline in ALLIANCE
├── Figures/
│   ├── Figure1_combined.R      # Volcano + violin plot panel
│   ├── Figure_3.R              # Sensitivity vs. cumulative predictor addition
│   └── Figure4_alliance_genes.R # Expression of replicated genes in ALLIANCE
└── Supplementary/
    └── supplement_ATLANTIS_exacerbations_gene_expr.pdf # Supplementary file for the manuscript
```

## Requirements

This is an R analysis (R ≥ 4.0 recommended). Install the required packages with:

```r
# CRAN packages
install.packages(c(
  "dplyr", "tidyr", "tibble", "stringr", "ggplot2", "ggrepel", "ggpubr",
  "patchwork", "here", "readxl", "caret", "pROC", "doParallel",
  "rstatix", "tableone", "colorBlindness"
))

# Bioconductor packages
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install(c("edgeR", "limma", "GSVA", "biomaRt"))
```

## Data

The raw data are patient-level clinical and RNA-seq data from ATLANTIS and ALLIANCE and are **not included** in this repository (see `.gitignore`). To run the pipeline you will need access to:

- ATLANTIS exacerbation metadata 
- ATLANTIS gene-level raw read counts (UMI-deduplicated)
- The equivalent ALLIANCE files for the replication step

## Setup

1. Clone the repository.
2. Copy the config template and fill in your local data paths:

   ```r
   file.copy("config_template.R", "config.R")
   ```

   Then edit `config.R` (which is git-ignored, so your local paths are never committed):

3. Open the project in RStudio (or set your working directory to the repo root) and run the `.Rmd`/`.R` scripts as described below. Each script uses the `here` package together with `config.R`, so paths resolve correctly regardless of where you launch R from, as long as it's within the project.

## Usage

Run the scripts in this order:

| Step | Script | Description |
|---|---|---|
| 1 | `discovery_ATL/Baseline_stat_exac.R` | Generates baseline characteristics table for the discovery cohort |
| 2 | `discovery_ATL/ATLANTIS_exacerbations_cv.Rmd` | Differential expression, ssGSEA scoring, in-sample and cross-validated logistic regression models, ROC/AUC comparisons |
| 3 | `discovery_ATL/ATLANTIS_exacerbations_cv_with_R520.Rmd` | Same as above, including the R520 (small airways resistance) covariate |
| 4 | `discovery_ATL/Genes_correlations.Rmd` | Correlation analysis between genes of interest |
| 5 | `replication_ALLIANCE/Replication_exacerbations_in_alliance_one_datapoint.Rmd` | Replicates the clinical + ssGSEA modelling pipeline in the ALLIANCE cohort |
| 6 | `Figures/*.R` | Assembles manuscript figures from `.rds` objects saved by the steps above |

Each `.Rmd` can be knit directly, or stepped through chunk-by-chunk in RStudio.

The shared cross-validation helpers in `R/cv_functions.R` (`run_cv_model()`, `run_all_cv_models()`, `run_incremental_cv_models()`, `build_incremental_cv_table()`) are sourced by both the discovery and replication `.Rmd` files.

## Output

Key outputs (paths configurable in `config.R`) include:
- Volcano plot of differentially expressed genes (`.rds` / `.png`)
- Cross-validated model performance table (AUC, sensitivity, specificity, balanced accuracy with 95% CIs) for incremental predictor sets
- Manuscript figures (`Figures/`)

## Authors

Tatiana Karp, Rui Mercalo — GRIAC Bioinformatics

## Citation

(citation to be added on publication).
