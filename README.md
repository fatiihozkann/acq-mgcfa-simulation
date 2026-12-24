# When Acquiescence Masquerades as Poor Psychometrics: Replication Archive

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25548821.svg)](https://doi.org/10.5281/zenodo.25548821) [![Release](https://img.shields.io/github/v/release/fatiihozkann/acq-mgcfa-simulation?style=flat-square)](https://github.com/fatiihozkann/acq-mgcfa-simulation/releases) [![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg?style=flat-square)](LICENSE)

Replication scripts, cell-level simulation summaries, formatted tables, and vector figures accompanying:

> Ozkan, F. (2026). *When acquiescence masquerades as poor psychometrics: Unmodeled response style, misleading measurement decisions, and random-intercept MG-CFA in short multidimensional scales*. Manuscript submitted for publication.

- **Author:** Fatih Ozkan, Department of Behavioral and Social Sciences, Tilman J. Fertitta Family College of Medicine, University of Houston, Houston, TX, USA
- **ORCID:** [https://orcid.org/0000-0002-0762-1091](https://orcid.org/0000-0002-0762-1091)
- **Zenodo Concept DOI (all versions):** [https://doi.org/10.5281/zenodo.25548821](https://doi.org/10.5281/zenodo.25548821)
- **Contact:** fozkan@central.uh.edu
- **License:** MIT (code and documentation)

## Overview Figure

![RQ1 reliability and admissibility under unmodeled acquiescence](figures/Fig1_RQ1_Reliability_and_Admissibility.png)

## Repository Structure

```text
.
├── scripts/
│   ├── ACQ_sim_pilot.R          # Study 1: 256-cell x 500-rep main simulation (128,000 datasets)
│   ├── ACQ_sim_s4_followup.R    # Study 1 follow-up: 16-cell x 200-rep S3 vs. S4 keying-specific RI (3,200 datasets)
│   ├── ACQ_sim_sensitivity.R    # Study 2: 16-cell x 200-rep 5-pt MLR/WLSMV + variance-matched left-censored ARS
│   ├── ACQ_empirical_BIG5.R     # Study 3: OpenPsychometrics IPIP Big Five illustration (full N=11,747 + balanced N=4,494)
│   └── ACQ_analyze_and_plot.R   # Builds Tables 1–8d, APA 7 Word table pack, Markdown summary, and Figures 1–4
├── results/
│   ├── ACQ_main_summary.csv             # 256-cell summary from Study 1
│   ├── ACQ_s4_followup_summary.csv      # 16-cell S3 vs. S4 summary from Study 1 follow-up
│   ├── ACQ_sensitivity_summary.csv      # 16-cell summary from Study 2 (v2: variance-matched + nested WLSMV)
│   ├── BIG5_empirical_acq_index.csv     # Study 3 strictly external 24-item ACQ index (full + balanced)
│   ├── BIG5_empirical_reliability.csv   # Study 3 reliability and reverse-item item-total diagnostics
│   ├── BIG5_empirical_fit_and_means.csv # Study 3 full-sample S1–S4 fit, RI variances/means, and latent means
│   ├── BIG5_empirical_balanced.csv      # Study 3 balanced-subsample (US=1,500, GB=1,531, IN=1,463) sensitivity
│   └── ACQ_Results_Summary.md           # Combined Markdown tables (Tables 1–8d) and integrity checks
├── tables/
│   └── Table1_*.csv ... Table8d_*.csv   # Machine-readable summary tables (15 tables + Table 5d cell detail)
├── figures/
│   └── Fig1_*.{png,pdf} ... Fig5_*.{png,pdf} # Publication figures (300 dpi PNG + vector PDF)
├── docs/
│   └── ACQ_sim_design.md                # Initial ADEMP design specification
├── LICENSE
└── .gitignore
```

## Software Environment

All analyses were run under:

- **R** 4.5.3 (2026-03-11)
- **lavaan** 0.7.2
- **SimDesign** 2.25
- **MASS** 7.3.65
- Post-processing and figures: `dplyr`, `tidyr`, `ggplot2`, `patchwork`, `scales`, `flextable`, `officer`, `knitr`

## Reproducing the Results

1. **Regenerate all tables, figures (Figs 1–4), and summaries from cached outputs** (~15 s):
   ```bash
   # Place results/*.csv (and empirical/BIG5_empirical_*.csv) in the working directory
   Rscript scripts/ACQ_analyze_and_plot.R
   ```

2. **Re-run Study 1 (Main Simulation: 256 cells × 500 replications):**
   ```bash
   Rscript scripts/ACQ_sim_pilot.R smoke256   # Quick check: 256 cells x 5 reps
   Rscript scripts/ACQ_sim_pilot.R main 500   # Full run (~425 CPU-hours; resume-on-restart)
   ```

3. **Re-run Study 1 Follow-Up (S3 vs. S4 Keying-Specific RI: 16 cells × 200 replications):**
   ```bash
   Rscript scripts/ACQ_sim_s4_followup.R micro # Quick check: 4 cells x 2 reps
   Rscript scripts/ACQ_sim_s4_followup.R run   # Full run (~4.5 CPU-hours; resume-on-restart)
   ```

4. **Re-run Study 2 (5-Point Ordinal Sensitivity: 16 cells × 200 replications):**
   ```bash
   Rscript scripts/ACQ_sim_sensitivity.R micro # Quick check: 4 cells x 2 reps
   Rscript scripts/ACQ_sim_sensitivity.R run   # Full run (~127.5 min on 5 cores; resume-on-restart)
   ```

5. **Re-run Study 3 (Empirical Illustration: OpenPsychometrics IPIP Big Five):**
   Raw participant data are **not** redistributed in this repository. To reproduce Study 3:
   - Download `BIG5.zip` directly from OpenPsychometrics (`https://openpsychometrics.org/_rawdata/`).
   - Unzip it to `empirical/BIG5/` (containing `data.csv` and `codebook.txt`).
   - Run:
     ```bash
     Rscript scripts/ACQ_empirical_BIG5.R
     ```

## Notes on Reproducibility

- Fixed `L'Ecuyer-CMRG` per-cell/per-replication random seeds are built into all simulation scripts (`20260500L` main, `20260400L` S4 follow-up, `20260200L` sensitivity).
- Study 2 (`scripts/ACQ_sim_sensitivity.R`) scales the left-censored-at-zero (rectified normal) ARS variable by the exact half-normal standard deviation `sqrt(0.5 - 1/(2*pi))` (~0.5838), matching the symmetric normal group ARS SDs `(0.300, 0.424, 0.600)` while yielding `G3 − G1 = 0.205`. Under WLSMV (`parameterization = "delta"`, Wu & Estabrook, 2016), partial-scalar searches rank candidate items by summed threshold `lavTestScore` χ² and free `item~1` (strictly nested between metric and scalar models; 100% convergence).
- Study 3 uses a strictly non-overlapping 24-item external balanced ACQ index (12 domain-matched item pairs outside the 12-item CFA scale) and includes a balanced US subsample sensitivity check (`set.seed(2026)`, `US = 1,500`, `GB = 1,531`, `IN = 1,463`). No institutional review board approval was required because it analyzes a publicly available, anonymized archival dataset.
