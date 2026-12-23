# Simulation design (draft v1)
Working title: When acquiescence masquerades as poor psychometrics: Unmodeled response style
and misleading measurement decisions in short multidimensional scales across groups

## Research questions
RQ1. When groups differ in acquiescence (mean and/or variance), how often does a standard
     correlated-factors MG-CFA produce inadmissible solutions (latent r > 1, negative variances)
     and distorted subscale reliability (alpha) in short multidimensional scales?
RQ2. Does the standard partial-invariance search (score tests, Chen 2007 criteria) free the
     truly noninvariant intercepts, or does it free items that only carry acquiescence?
RQ3. How biased are latent mean differences (and Type I error) under three researcher
     strategies: (a) naive MG-CFA, (b) deleting the negatively worded items, (c) RI MG-CFA?

## Population model (3 groups, ordinal 7-point items)
y*_ijg = nu_jg + lambda_j * eta_i(f(j)) + A_i + e_ij ;  Var(e) = 1 - lambda_j^2
- Q = 3 correlated content factors, Phi: variances 1, correlations .50
- Positive loadings .70, negative loadings -.60 (negatively worded items)
- A = acquiescence (random intercept), loading 1 on every item
- 7 categories, thresholds (-1.6, -1.0, -0.4, 0.2, 0.8, 1.4), identical across groups
- True latent means: group 1 = 0, group 2 = 0 (Type I check), group 3 = 0.30 on factor 1
  (bias check); factors 2-3 means 0 in all groups

## Manipulated factors (full factorial = 2^6 = 64 cells)
| Factor | Levels | Rationale |
|---|---|---|
| J: items per factor | 3, 4 | short subscales |
| B: keying pattern | "each" = 1 NW item in every factor; "mixed" = NW items in factors 1-2 only, factor 3 all positive | partially balanced, heterogeneous across subscales |
| ACQ variance ratio (g1:g2:g3) | 1:1:1, 1:2:4 (base SD = .30) | Kaçak & Navarro-González (2026) studied variance only |
| ACQ mean (g1, g2, g3) | 0,0,0 vs 0,.15,.30 (latent response scale) | D'Urso et al. (2024) confounded mean and variance |
| True partial noninvariance | none vs +0.40 intercept shift on 2 positive items (factor 1 item 1, factor 2 item 1) in group 3 | separates true NI from ACQ (both papers' stated gap) |
| n per group | 150, 300 | realistic cross-cultural samples |

Replications: 500 per cell (32,000 data sets). Pilot: 20 per cell.

## Analysis strategies per data set (items analyzed as continuous, MLR; WLSMV in a sensitivity subset)
S1 Naive: correlated-factors MG-CFA, all items, no RI
S2 Delete NW: drop negatively worded items, correlated-factors MG-CFA (positive items only)
S3 RI: S1 + RI factor (loadings fixed 1, orthogonal, variance free per group, mean free in groups 2-3 under scalar)

For each strategy: configural -> metric -> scalar -> sequential partial scalar
(free the intercept with the largest score statistic, one at a time, max 5,
stop when dCFI >= -.010 and dRMSEA <= .015 relative to metric).

## Outcomes
- Admissibility (lavaan post.check), max latent correlation, rate of r > 1 (RQ1)
- Subscale alpha per group (keyed items), reverse items "flagged" (corrected item-total r < .20) (RQ1)
- Invariance decisions at each step (Chen 2007) (RQ2)
- Partial search: true positive rate (truly NI intercepts freed), false discovery rate,
  proportion of freed intercepts that are NW items (RQ2)
- Standardized latent mean difference for factor 1: bias (g3 vs g1, true .30),
  Type I error / coverage (g2 vs g1, true 0) (RQ3)

## Compute estimate
~12-15 lavaan fits per data set, ~0.2-0.5 s each -> ~5 s per data set
32,000 data sets -> ~45 CPU hours -> ~6 h on 8 cores (SimDesign, parallel = TRUE)

## Empirical illustration (to choose)
Public, anonymized data only: e.g., Open Psychometrics Rosenberg Self-Esteem Scale (multi-country)
or a short multidimensional scale with NW items from ESS / PISA student questionnaire.

## Key references
D'Urso, Tijmstra, Vermunt, & De Roover (2024), SEM 31(3)
Kaçak & Navarro-González (2026), PsyArXiv preprint
Maydeu-Olivares & Coffman (2006); Primi et al. (2019); Savalei & Falk (2014);
de la Fuente & Abad (2020); Aichholzer (2015); Chen (2007); Pokropek et al. (2019);
Martins et al. (2023); Cheung, Hu, & Zubielevitch (2026); Liu et al. (2017)
