# When Acquiescence Masquerades as Poor Psychometrics: Replication Archive

Replication scripts, cell-level simulation summaries, formatted tables, and vector figures accompanying:

> Ozkan, F. (2026). *When acquiescence masquerades as poor psychometrics: Unmodeled response style, misleading measurement decisions, and random-intercept MG-CFA in short multidimensional scales*. Manuscript submitted for publication.

- **Author:** Fatih Ozkan, Department of Behavioral and Social Sciences, Tilman J. Fertitta Family College of Medicine, University of Houston, Houston, TX, USA
- **ORCID:** [https://orcid.org/0000-0002-0762-1091](https://orcid.org/0000-0002-0762-1091)
- **Contact:** fozkan@central.uh.edu
- **License:** MIT (code and documentation)

## Repository Structure

```text
.
├── scripts/
│   ├── ACQ_sim_pilot.R          # Study 1: 256-cell x 500-rep main simulation (128,000 datasets)
│   ├── ACQ_sim_sensitivity.R    # Study 2: 16-cell x 200-rep 5-pt MLR/WLSMV + censored ARS study
│   ├── ACQ_empirical_BIG5.R     # Study 3: OpenPsychometrics IPIP Big Five illustration (N = 11,747)
│   └── ACQ_analyze_and_plot.R   # Builds Tables 1–8c, APA 7 Word table pack, Markdown summary, Fig 1–4
├── results/
│   ├── ACQ_main_summary.csv             # 256-cell summary from Study 1
│   ├── ACQ_sensitivity_summary.csv      # 16-cell summary from Study 2
│   ├── BIG5_empirical_reliability.csv   # Study 3 reliability and item-total diagnostics
│   ├── BIG5_empirical_fit_and_means.csv # Study 3 invariance fit, RI variances, and latent means
│   └── ACQ_Results_Summary.md           # Combined Markdown tables and integrity checks
├── tables/
│   └── Table1_*.csv ... Table8c_*.csv   # 13 machine-readable summary tables
├── figures/
│   └── Fig1_*.{png,pdf} ... Fig5_*.{png,pdf} # Publication figures (300 dpi PNG + vector PDF)
├── docs/
│   └── ACQ_sim_design.md                # Initial ADEMP design specification (v1)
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

1. **Regenerate all tables, figures, and summaries directly from cached simulation outputs** (fast, ~15 s):
   ```bash
   # Place ACQ_main_summary.csv, ACQ_sensitivity_summary.csv, and empirical/BIG5_empirical_*.csv
   # in the working directory (or run from a copy containing scripts/ + results/).
   Rscript scripts/ACQ_analyze_and_plot.R
   ```
   *(Note: `ACQ_analyze_and_plot.R` expects `ACQ_main_summary.csv`, `ACQ_sensitivity_summary.csv`, and `empirical/BIG5_empirical_*.csv` in the working directory.)*

2. **Re-run Study 1 (Main Monte Carlo Simulation: 256 cells × 500 replications):**
   ```bash
   Rscript scripts/ACQ_sim_pilot.R smoke256   # Quick check: 256 cells x 5 reps
   Rscript scripts/ACQ_sim_pilot.R main 500   # Full run (~425 CPU-hours; resume-on-restart)
   ```

3. **Re-run Study 2 (Sensitivity Study: 16 cells × 200 replications):**
   ```bash
   Rscript scripts/ACQ_sim_sensitivity.R micro # Quick check: 4 cells x 2 reps
   Rscript scripts/ACQ_sim_sensitivity.R run   # Full run (~12.5 CPU-hours; resume-on-restart)
   ```

4. **Re-run Study 3 (Empirical Illustration: OpenPsychometrics IPIP Big Five):**
   Raw participant data are **not** redistributed in this repository. To reproduce Study 3:
   - Download `BIG5.zip` directly from OpenPsychometrics (`https://openpsychometrics.org/_rawdata/`).
   - Unzip it to `empirical/BIG5/` (containing `data.csv` and `codebook.txt`).
   - Run:
     ```bash
     Rscript scripts/ACQ_empirical_BIG5.R
     ```

## Notes on Reproducibility

- Fixed `L'Ecuyer-CMRG` per-cell random seeds are built into both simulation scripts.
- In Study 2 (`scripts/ACQ_sim_sensitivity.R`), the right-censored normal ARS scaling constant `sqrt(1 - 1/(2*pi))` (~0.917) preserves the exact `1:2:4` variance ratio across groups while generating group ARS SDs of `(0.191, 0.270, 0.382)` and means of `(0.131, 0.185, 0.261)` (`G3 − G1 = 0.131`).
- No institutional review board approval was required for Study 3 because it analyzes a publicly available, anonymized archival dataset.
