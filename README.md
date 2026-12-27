# PAH-E1S NHANES 2017-2018 Analysis Code

This repository contains reproducibility code for the manuscript:

`Urinary phenanthrene and pyrene biomarkers are associated with selective serum estrone sulfate phenotype in adult men`

Repository URL: <https://github.com/giapha/PAH-E1S-NHANES-2017-2018>

## N=529 submission candidate

This branch, `n529-submission-candidate-20261227`, contains the synchronized N=529 release under [`release_n529/`](release_n529/). The branch corresponds to the merged-figure Exposure & Health candidate. It includes aggregate source tables, ST1-ST4, Figure 3 q60 mapping, mechanism source maps, build scripts, public-code snapshot files and a SHA256 manifest.

The locked primary domain is N=529. The current primary estimates are +27.919% E1S per IQR for 1-hydroxypyrene and +21.714% for the combined 2/3-hydroxyphenanthrene assay. These values are association estimates in the locked WTSA2YR domain. The public mechanism layers remain contextual and hypothesis-generating.

The analysis uses public NHANES 2017-2018 files to evaluate urinary monohydroxylated polycyclic aromatic hydrocarbon biomarkers, serum estrone sulfate, active estrogen comparators, lipid context, and survey design variables in adult men. Public NHANES 2013-2016 files are used only for the independent active-hormone comparison because estrone sulfate was unavailable in those cycles.

## Data

No participant-level data are stored in this repository. The scripts download or read public NHANES 2017-2018 XPT files listed in `docs/data_manifest.csv`.

Place raw XPT files in `data/raw/`, or run:

```r
source("R/01_download_nhanes_files.R")
```

## Reproduce

From the repository root:

```r
source("run_all.R")
```

The scripts write generated aggregate outputs to `results/` and intermediate RDS files to `data/processed/`. Aggregate result tables are included in this repository for transparent review; raw NHANES XPT files and derived participant-level RDS files are intentionally not tracked.

## Main Scripts

| Script | Purpose |
|---|---|
| `R/00_setup.R` | Shared package loading, file paths, variables, and helper functions. |
| `R/01_download_nhanes_files.R` | Download public NHANES 2017-2018 source files. |
| `R/02_build_analysis_dataset.R` | Merge source files and derive analysis variables. |
| `R/03_journal_facing_models.R` | Design-based discovery, endocrine-selectivity, lipid, hepatic-comparator, sensitivity, replication, and spline analyses used in the manuscript. |
| `R/04_verify_manuscript_values.R` | Fail-fast checks for the submitted headline values and survey design degrees of freedom. |
| `R/06_session_info.R` | Save R session information. |

## Inference Policy

All journal-facing models use Taylor-linearized NHANES survey designs with the component-specific examination weight. Analytic domains are defined within all positive-weight records. Confidence intervals and two-sided P values use the survey design degrees of freedom (represented primary sampling units minus strata), and Benjamini-Hochberg correction is applied within the prespecified outcome families documented in the script. Dose-response shape is assessed with three-knot natural splines and a design-based F test of the nonlinear component.

Unweighted BKMR, WQS, and qgcomp analyses are included in `release_n529` as secondary component-ranking context. They do not replace the survey-weighted primary inference and do not establish causality.

## Locked Headline Check

The N=529 clean run reproduces the current manuscript estimates:

- 1-hydroxypyrene: +27.919% E1S per IQR in the locked WTSA2YR domain
- combined 2/3-hydroxyphenanthrene: +21.714% E1S per IQR in the locked WTSA2YR domain
- pyrene-associated estrone: +5.1%, nominal only

The source rows, confidence intervals and multiplicity fields are in `release_n529/source_tables/` and the source-data manifest.

## Interpretation Boundary

This code estimates cross-sectional associations. It does not establish temporal sequence, causal mediation, tissue-level mechanism, receptor activation, enzyme flux, or disease causality.

## License

Code is released under the MIT License. NHANES data remain governed by NCHS/CDC public data terms.
