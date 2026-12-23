# =====================================================================
# Acquiescence x MG-CFA Decisions: Publication Tables & Figures
# Reads:
#   ACQ_main_summary.csv (256 cells x 500 reps = 128,000 datasets)
#   ACQ_s4_followup_summary.csv (16 cells x 200 reps = 3,200 datasets)
#   ACQ_sensitivity_summary.csv (16 cells x 200 reps = 3,200 datasets)
#   empirical/BIG5_empirical_acq_index.csv
#   empirical/BIG5_empirical_reliability.csv
#   empirical/BIG5_empirical_fit_and_means.csv
#   empirical/BIG5_empirical_balanced.csv
# Writes:
#   tables/Table1_Overall_by_Phi_ARSLoad.csv
#   tables/Table2a_RQ1_Reliability_Flags.csv
#   tables/Table2b_RQ1_Phi80_Admissibility.csv
#   tables/Table3_RQ2_Invariance_PartialSearch.csv
#   tables/Table4_RQ2_Item_Selection_Rates.csv
#   tables/Table5a_RQ3_Latent_Mean_Recovery.csv
#   tables/Table5b_RQ3_S3_Boundary.csv
#   tables/Table5c_RQ3_S3_ARSLoad_Split.csv
#   tables/Table5d_Study1_S3_vs_S4_KeyingSpecific.csv
#   tables/Table5d_Study1_S3_vs_S4_Cells.csv
#   tables/Table6_Partial_Eta_Squared.csv
#   tables/Table7_Sensitivity_5cat_WLSMV_Censored.csv
#   tables/Table8a_Empirical_BIG5_Reliability.csv
#   tables/Table8b_Empirical_BIG5_Fit.csv
#   tables/Table8c_Empirical_BIG5_Latent_Means.csv
#   tables/Table8d_Empirical_BIG5_Balanced_Subsample.csv
#   ACQ_Results_Tables_APA7.docx
#   ACQ_Results_Summary.md
#   figures/Fig1_RQ1_Reliability_and_Admissibility.{png,pdf}
#   figures/Fig2_RQ2_Invariance_and_Item_Selection.{png,pdf}
#   figures/Fig3_RQ3_Latent_Mean_Bias_TypeI_Coverage.{png,pdf}
#   figures/Fig4_Sensitivity_arsload_and_S3_Boundary.{png,pdf}
# =====================================================================
suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
  library(scales)
  library(flextable)
  library(officer)
  library(knitr)
})

dir.create("tables",  showWarnings = FALSE, recursive = TRUE)
dir.create("figures", showWarnings = FALSE, recursive = TRUE)

d <- read.csv("ACQ_main_summary.csv", stringsAsFactors = FALSE)
stopifnot(nrow(d) == 256, all(d$REPLICATIONS == 500))

# Readable factor labels
d <- d %>%
  mutate(
    J_lab       = factor(paste0("J = ", J), levels = c("J = 3", "J = 4")),
    keying_lab  = factor(ifelse(keying == "each", "Each (1 NW/fac)", "Mixed (F1-F2 only)"),
                         levels = c("Each (1 NW/fac)", "Mixed (F1-F2 only)")),
    acqvar_lab  = factor(ifelse(acqvar == "equal", "Equal (1:1:1)", "Hetero (1:2:4)"),
                         levels = c("Equal (1:1:1)", "Hetero (1:2:4)")),
    acqmean_lab = factor(ifelse(acqmean == "none", "0, 0, 0", "0, .15, .30"),
                         levels = c("0, 0, 0", "0, .15, .30")),
    ni_lab      = factor(ifelse(ni == "none", "No true NI", "True NI (+0.40)"),
                         levels = c("No true NI", "True NI (+0.40)")),
    phi_lab     = factor(sprintf("%.2f", phi), levels = c("0.50", "0.80")),
    ars_lab     = factor(ifelse(arsload == "equal", "Equal", "Unequal"),
                         levels = c("Equal", "Unequal"))
  )

strat_labs <- c(S1 = "S1: Naive", S2 = "S2: Delete NW", S3 = "S3: RI-MG-CFA")
strat_cols <- c("S1: Naive" = "#D55E00", "S2: Delete NW" = "#0072B2", "S3: RI-MG-CFA" = "#009E73")
strat_shps <- c("S1: Naive" = 16, "S2: Delete NW" = 17, "S3: RI-MG-CFA" = 15)

fmt_num <- function(x, digits = 3) {
  ifelse(is.na(x), "\u2014", sprintf(paste0("%.", digits, "f"), x))
}

safe_mean <- function(x) {
  if (all(is.na(x))) NA_real_ else mean(x, na.rm = TRUE)
}

# Helper to reshape strategy metrics cleanly
stack_strategies <- function(df, group_vars, metric_cols) {
  bind_rows(lapply(c("S1", "S2", "S3"), function(s) {
    sel <- c(group_vars, paste0(s, "_", metric_cols))
    tmp <- df[, sel, drop = FALSE]
    names(tmp) <- c(group_vars, metric_cols)
    tmp$Strategy <- s
    tmp
  })) %>%
    mutate(Strategy = factor(strat_labs[Strategy], levels = strat_labs))
}

# =====================================================================
# TABLE 1: Overall & Split by phi x arsload
# =====================================================================
t1_metrics <- c("adm_conf", "adm_ps", "maxr_conf", "r_gt_1", "cfi_conf",
                "metric_ok", "scalar_ok", "n_freed", "tpr", "fdr", "nw_freed",
                "rej2", "bias3", "sd_m3", "mad_m3", "rmse3", "cover3")

t1_overall <- stack_strategies(d, character(0), t1_metrics) %>%
  group_by(Strategy) %>%
  summarise(across(all_of(t1_metrics), ~ mean(.x, na.rm = TRUE)), .groups = "drop") %>%
  mutate(Block = "Overall (256 cells)")

t1_split <- stack_strategies(d, c("phi_lab", "ars_lab"), t1_metrics) %>%
  group_by(phi_lab, ars_lab, Strategy) %>%
  summarise(across(all_of(t1_metrics), ~ mean(.x, na.rm = TRUE)), .groups = "drop") %>%
  mutate(Block = paste0("phi = ", phi_lab, ", ARS = ", ars_lab)) %>%
  select(-phi_lab, -ars_lab)

t1 <- bind_rows(t1_overall, t1_split) %>%
  select(Block, Strategy, all_of(t1_metrics))

t1_disp <- t1 %>%
  mutate(across(all_of(t1_metrics), ~ fmt_num(.x, 3))) %>%
  rename(
    `Adm (C)` = adm_conf, `Adm (PS)` = adm_ps, `Max r` = maxr_conf,
    `r > 1` = r_gt_1, CFI = cfi_conf, `Met OK` = metric_ok,
    `Sca OK` = scalar_ok, Freed = n_freed, TPR = tpr, FDR = fdr,
    `NW Freed` = nw_freed, `Type I` = rej2, Bias = bias3,
    SD = sd_m3, MAD = mad_m3, RMSE = rmse3, `95% Cov` = cover3
  )
write.csv(t1, "tables/Table1_Overall_by_Phi_ARSLoad.csv", row.names = FALSE)

# Average MCSEs for Table 1 note
mcse_note <- sapply(c("S1", "S2", "S3"), function(s) {
  sprintf("%s (bias=%.3f, Type I=%.3f, cov=%.3f)", s,
          mean(d[[paste0(s, "_mcse_bias3")]], na.rm = TRUE),
          mean(d[[paste0(s, "_mcse_rej2")]], na.rm = TRUE),
          mean(d[[paste0(s, "_mcse_cover3")]], na.rm = TRUE))
})

# =====================================================================
# TABLE 2a: RQ1 Reliability Distortion & Bad-Item Flagging
# =====================================================================
t2a <- d %>%
  group_by(J, keying_lab, acqvar_lab) %>%
  summarise(
    alpha_nw_g1  = mean(alpha_nw_g1, na.rm = TRUE),
    alpha_nw_g2  = mean(alpha_nw_g2, na.rm = TRUE),
    alpha_nw_g3  = mean(alpha_nw_g3, na.rm = TRUE),
    alpha_pos_g1 = mean(alpha_pos_g1, na.rm = TRUE),
    alpha_pos_g3 = mean(alpha_pos_g3, na.rm = TRUE),
    flag_nw_g1   = mean(flag_nw_g1, na.rm = TRUE),
    flag_nw_g3   = mean(flag_nw_g3, na.rm = TRUE),
    .groups = "drop"
  )
t2a_disp <- t2a %>%
  mutate(across(starts_with("alpha_") | starts_with("flag_"), ~ fmt_num(.x, 3))) %>%
  rename(
    Keying = keying_lab, `ARS Var` = acqvar_lab,
    `NW G1` = alpha_nw_g1, `NW G2` = alpha_nw_g2, `NW G3` = alpha_nw_g3,
    `Pos G1` = alpha_pos_g1, `Pos G3` = alpha_pos_g3,
    `Flag G1` = flag_nw_g1, `Flag G3` = flag_nw_g3
  )
write.csv(t2a, "tables/Table2a_RQ1_Reliability_Flags.csv", row.names = FALSE)

# =====================================================================
# TABLE 2b: RQ1 Admissibility & r > 1 at phi = .80
# =====================================================================
t2b <- d %>%
  filter(phi == 0.80) %>%
  group_by(J, acqvar_lab, ars_lab) %>%
  summarise(
    S1_adm_conf = mean(S1_adm_conf), S1_adm_ps = mean(S1_adm_ps),
    S1_r_gt_1   = mean(S1_r_gt_1),   S1_maxr   = mean(S1_maxr_conf),
    S2_adm_conf = mean(S2_adm_conf), S2_adm_ps = mean(S2_adm_ps),
    S2_r_gt_1   = mean(S2_r_gt_1),   S2_maxr   = mean(S2_maxr_conf),
    S3_adm_conf = mean(S3_adm_conf), S3_adm_ps = mean(S3_adm_ps),
    S3_r_gt_1   = mean(S3_r_gt_1),   S3_maxr   = mean(S3_maxr_conf),
    .groups = "drop"
  )
t2b_disp <- t2b %>%
  mutate(across(starts_with("S"), ~ fmt_num(.x, 3))) %>%
  rename(`ARS Var` = acqvar_lab, `ARS Load` = ars_lab,
         `S1 AC` = S1_adm_conf, `S1 AP` = S1_adm_ps, `S1 r>1` = S1_r_gt_1, `S1 MaxR` = S1_maxr,
         `S2 AC` = S2_adm_conf, `S2 AP` = S2_adm_ps, `S2 r>1` = S2_r_gt_1, `S2 MaxR` = S2_maxr,
         `S3 AC` = S3_adm_conf, `S3 AP` = S3_adm_ps, `S3 r>1` = S3_r_gt_1, `S3 MaxR` = S3_maxr)
write.csv(t2b, "tables/Table2b_RQ1_Phi80_Admissibility.csv", row.names = FALSE)

# =====================================================================
# TABLE 3: RQ2 Invariance Decisions & Partial-Search Diagnostics
# =====================================================================
t3_metrics <- c("cfi_conf", "metric_ok", "scalar_ok", "n_freed",
                "tpr", "tpr_y1_1", "tpr_y2_1", "fdr", "nw_freed")
t3 <- stack_strategies(d, c("acqvar_lab", "acqmean_lab", "ni_lab"), t3_metrics) %>%
  group_by(acqvar_lab, acqmean_lab, ni_lab, Strategy) %>%
  summarise(across(all_of(t3_metrics), ~ mean(.x, na.rm = TRUE)), .groups = "drop")
t3_disp <- t3 %>%
  mutate(across(all_of(t3_metrics), ~ fmt_num(.x, 3))) %>%
  rename(`ARS Var` = acqvar_lab, `ARS Mean` = acqmean_lab, `True NI` = ni_lab,
         CFI = cfi_conf, `Met OK` = metric_ok, `Sca OK` = scalar_ok,
         Freed = n_freed, TPR = tpr, `TPR y1_1` = tpr_y1_1, `TPR y2_1` = tpr_y2_1,
         FDR = fdr, `NW Freed` = nw_freed)
write.csv(t3, "tables/Table3_RQ2_Invariance_PartialSearch.csv", row.names = FALSE)

# =====================================================================
# TABLE 4: RQ2 Detail — Per-Item Intercept Selection Rates
# =====================================================================
all_items <- unlist(lapply(1:3, function(k) paste0("y", k, "_", 1:4)))
freed_cols <- paste0("freed_", all_items)
t4 <- stack_strategies(d, c("J", "ni_lab"), freed_cols) %>%
  group_by(J, ni_lab, Strategy) %>%
  summarise(across(all_of(freed_cols), ~ mean(.x, na.rm = TRUE)), .groups = "drop")
t4_disp <- t4 %>%
  mutate(across(all_of(freed_cols), ~ fmt_num(.x, 3))) %>%
  rename(`True NI` = ni_lab)
names(t4_disp) <- sub("^freed_", "", names(t4_disp))
write.csv(t4, "tables/Table4_RQ2_Item_Selection_Rates.csv", row.names = FALSE)

# =====================================================================
# TABLE 5a: RQ3 Latent Mean Recovery (by acqvar x acqmean x ni)
# =====================================================================
t5_metrics <- c("m2", "rej2", "mcse_rej2", "m3", "bias3", "sd_m3",
                "mad_m3", "rmse3", "mcse_bias3", "cover3", "mcse_cover3")
t5a <- stack_strategies(d, c("acqvar_lab", "acqmean_lab", "ni_lab"), t5_metrics) %>%
  group_by(acqvar_lab, acqmean_lab, ni_lab, Strategy) %>%
  summarise(across(all_of(t5_metrics), ~ mean(.x, na.rm = TRUE)), .groups = "drop")
t5a_disp <- t5a %>%
  mutate(across(all_of(t5_metrics), ~ fmt_num(.x, 3))) %>%
  rename(`ARS Var` = acqvar_lab, `ARS Mean` = acqmean_lab, `True NI` = ni_lab,
         `M (G2)` = m2, `Type I` = rej2, `MCSE I` = mcse_rej2,
         `M (G3)` = m3, Bias = bias3, SD = sd_m3, MAD = mad_m3,
         RMSE = rmse3, `MCSE B` = mcse_bias3, `95% Cov` = cover3, `MCSE C` = mcse_cover3)
write.csv(t5a, "tables/Table5a_RQ3_Latent_Mean_Recovery.csv", row.names = FALSE)

# Helper for crisp vector PDFs (native macOS Quartz preserves Unicode Greek glyphs)
save_pdf_clean <- function(plot_obj, path, width, height) {
  if (capabilities("aqua")) {
    quartz(type = "pdf", file = path, width = width, height = height)
    print(plot_obj)
    dev.off()
  } else {
    ggsave(path, plot_obj, width = width, height = height, bg = "white")
  }
}

# TABLE 5b: S3 Boundary Condition (acqvar=hetero, acqmean=diff, ni=yes)
t5b <- d %>%
  filter(acqvar == "hetero", acqmean == "diff", ni == "yes") %>%
  group_by(J, keying_lab, ars_lab) %>%
  summarise(
    S3_tpr      = mean(S3_tpr, na.rm = TRUE),
    S3_tpr_y1_1 = mean(S3_tpr_y1_1, na.rm = TRUE),
    S3_tpr_y2_1 = mean(S3_tpr_y2_1, na.rm = TRUE),
    S3_fdr      = mean(S3_fdr, na.rm = TRUE),
    S3_bias3    = mean(S3_bias3, na.rm = TRUE),
    S3_rmse3    = mean(S3_rmse3, na.rm = TRUE),
    S3_cover3   = mean(S3_cover3, na.rm = TRUE),
    .groups = "drop"
  )
t5b_disp <- t5b %>%
  mutate(across(starts_with("S3_"), ~ fmt_num(.x, 3))) %>%
  rename(Keying = keying_lab, `ARS Load` = ars_lab,
         TPR = S3_tpr, `TPR y1_1` = S3_tpr_y1_1, `TPR y2_1` = S3_tpr_y2_1,
         FDR = S3_fdr, Bias = S3_bias3, RMSE = S3_rmse3, `95% Cov` = S3_cover3)
write.csv(t5b, "tables/Table5b_RQ3_S3_Boundary.csv", row.names = FALSE)

# TABLE 5c: S3 Over-Correction Split (arsload x acqmean x ni)
t5c <- d %>%
  group_by(ars_lab, acqmean_lab, ni_lab) %>%
  summarise(
    S3_bias3  = mean(S3_bias3, na.rm = TRUE),
    S3_rmse3  = mean(S3_rmse3, na.rm = TRUE),
    S3_rej2   = mean(S3_rej2, na.rm = TRUE),
    S3_cover3 = mean(S3_cover3, na.rm = TRUE),
    .groups = "drop"
  )
t5c_disp <- t5c %>%
  mutate(across(starts_with("S3_"), ~ fmt_num(.x, 3))) %>%
  rename(`ARS Load` = ars_lab, `ARS Mean` = acqmean_lab, `True NI` = ni_lab,
         Bias = S3_bias3, RMSE = S3_rmse3, `Type I` = S3_rej2, `95% Cov` = S3_cover3)
write.csv(t5c, "tables/Table5c_RQ3_S3_ARSLoad_Split.csv", row.names = FALSE)

# TABLE 5d: Study 1 Follow-Up — S3 (Fixed RI) vs. S4 (Keying-Specific RI)
s4_raw <- read.csv("ACQ_s4_followup_summary.csv", stringsAsFactors = FALSE)
stopifnot(nrow(s4_raw) == 16, all(s4_raw$REPLICATIONS == 200))

s4_raw <- s4_raw %>%
  mutate(
    keying_lab = factor(ifelse(keying == "each", "Each (1 NW/fac)", "Mixed (F1-F2 only)"),
                        levels = c("Each (1 NW/fac)", "Mixed (F1-F2 only)")),
    ars_lab    = factor(ifelse(arsload == "equal", "Equal", "Unequal"),
                        levels = c("Equal", "Unequal")),
    ni_lab     = factor(ifelse(ni == "none", "No true NI", "True NI (+0.40)"),
                        levels = c("No true NI", "True NI (+0.40)")),
    S3_anw_mean = NA_real_,
    S3_anw_sd   = NA_real_
  )

s4_strat_labs <- c(S3 = "S3: RI-MG-CFA", S4 = "S4: Keying-Specific RI")
t5d_metrics <- c("adm_conf", "adm_ps", "cfi_conf", "scalar_ok", "tpr", "fdr",
                 "rej2", "bias3", "sd_m3", "rmse3", "cover3", "anw_mean", "anw_sd")
t5d_cell_metrics <- c("adm_conf", "adm_ps", "cfi_conf", "metric_ok", "scalar_ok",
                      "n_freed", "tpr", "fdr", "m2", "rej2", "m3", "bias3",
                      "sd_m3", "rmse3", "cover3", "anw_mean", "anw_sd",
                      "mcse_bias3", "mcse_rej2", "mcse_cover3")

stack_s3_s4 <- function(df, group_vars, metric_cols) {
  bind_rows(lapply(c("S3", "S4"), function(s) {
    sel <- c(group_vars, paste0(s, "_", metric_cols))
    tmp <- df[, sel, drop = FALSE]
    names(tmp) <- c(group_vars, metric_cols)
    tmp$Strategy <- s
    tmp
  })) %>%
    mutate(Strategy = factor(s4_strat_labs[Strategy], levels = s4_strat_labs))
}

t5d <- stack_s3_s4(s4_raw, c("ars_lab", "ni_lab"), t5d_metrics) %>%
  group_by(ars_lab, ni_lab, Strategy) %>%
  summarise(across(all_of(t5d_metrics), safe_mean), .groups = "drop")

t5d_disp <- t5d %>%
  mutate(across(all_of(t5d_metrics), ~ fmt_num(.x, 3))) %>%
  rename(
    `ARS Load` = ars_lab, `True NI` = ni_lab,
    `Adm (C)` = adm_conf, `Adm (PS)` = adm_ps, CFI = cfi_conf, `Sca OK` = scalar_ok,
    TPR = tpr, FDR = fdr, `Type I` = rej2, Bias = bias3, SD = sd_m3,
    RMSE = rmse3, `95% Cov` = cover3, `a_nw M` = anw_mean, `a_nw SD` = anw_sd
  )
write.csv(t5d, "tables/Table5d_Study1_S3_vs_S4_KeyingSpecific.csv", row.names = FALSE)

t5d_cells <- stack_s3_s4(s4_raw, c("J", "keying_lab", "ars_lab", "ni_lab", "true_anw"),
                         t5d_cell_metrics) %>%
  arrange(ni_lab, ars_lab, J, keying_lab, Strategy)
write.csv(t5d_cells, "tables/Table5d_Study1_S3_vs_S4_Cells.csv", row.names = FALSE)

s4_mcse_note <- sapply(c("S3", "S4"), function(s) {
  sprintf("%s (bias=%.3f, Type I=%.3f, cov=%.3f)", s,
          mean(s4_raw[[paste0(s, "_mcse_bias3")]], na.rm = TRUE),
          mean(s4_raw[[paste0(s, "_mcse_rej2")]], na.rm = TRUE),
          mean(s4_raw[[paste0(s, "_mcse_cover3")]], na.rm = TRUE))
})

# TABLE 7: Sensitivity Study (5-pt MLR vs WLSMV x normal vs left-censored ARS)
sens <- read.csv("ACQ_sensitivity_summary.csv", stringsAsFactors = FALSE)
stopifnot(nrow(sens) == 16, all(sens$REPLICATIONS == 200))
sens <- sens %>%
  mutate(
    est      = factor(est, levels = c("MLR_5cat", "WLSMV_5cat")),
    ars_dist = factor(ars_dist, levels = c("normal", "censored"))
  )

t7_metrics <- c("conv_ps", "adm_ps", "scalar_ok", "tpr", "fdr", "nw_freed",
                "bias3", "rmse3", "rej2", "cover3")
t7 <- stack_strategies(sens, c("est", "ars_dist"), t7_metrics) %>%
  group_by(est, ars_dist, Strategy) %>%
  summarise(across(all_of(t7_metrics), safe_mean), .groups = "drop")
t7_disp <- t7 %>%
  mutate(across(all_of(t7_metrics), ~ fmt_num(.x, 3))) %>%
  rename(Estimator = est, `ARS Dist` = ars_dist, `Conv (PS)` = conv_ps,
         `Adm (PS)` = adm_ps, `Sca OK` = scalar_ok, TPR = tpr, FDR = fdr,
         `NW Freed` = nw_freed, Bias = bias3, RMSE = rmse3, `Type I` = rej2,
         `95% Cov` = cover3)
write.csv(t7, "tables/Table7_Sensitivity_5cat_WLSMV_Censored.csv", row.names = FALSE)

sens_mcse_note <- sapply(c("S1", "S2", "S3"), function(s) {
  sprintf("%s (bias=%.3f, Type I=%.3f, cov=%.3f)", s,
          mean(sens[[paste0(s, "_mcse_bias3")]], na.rm = TRUE),
          mean(sens[[paste0(s, "_mcse_rej2")]], na.rm = TRUE),
          mean(sens[[paste0(s, "_mcse_cover3")]], na.rm = TRUE))
})

# TABLE 8a-8d: Empirical Illustration (OpenPsychometrics BIG5: US, GB, IN)
emp_strat_levels <- c("S1: Naive", "S2: Delete NW", "S3: RI-MG-CFA", "S4: Keying-Specific RI")

acq_idx <- read.csv("empirical/BIG5_empirical_acq_index.csv", stringsAsFactors = FALSE)
acq_us <- acq_idx %>% filter(country == "US")
acq_gb <- acq_idx %>% filter(country == "GB")
acq_in <- acq_idx %>% filter(country == "IN")
acq_p_str <- sub("e-", "e\u2212", sprintf("%.2e", acq_us$Welch_p[1]))

t8a <- read.csv("empirical/BIG5_empirical_reliability.csv", stringsAsFactors = FALSE)
t8a_disp <- t8a %>%
  mutate(across(c(alpha_4item, alpha_3pos, r_it_NW), ~ fmt_num(.x, 3)),
         flag_lt20 = ifelse(flag_lt20, "Yes", "No")) %>%
  rename(Country = country, `NW Item` = NW_Item, "\u03b1 (4-item)" = alpha_4item,
         "\u03b1 (3-pos)" = alpha_3pos, `r_it (NW)` = r_it_NW, `Flag (<.20)` = flag_lt20)
write.csv(t8a, "tables/Table8a_Empirical_BIG5_Reliability.csv", row.names = FALSE)

t8b_raw <- read.csv("empirical/BIG5_empirical_fit_and_means.csv", stringsAsFactors = FALSE) %>%
  mutate(
    Estimator = factor(Estimator, levels = c("MLR", "WLSMV")),
    Strategy  = factor(Strategy, levels = emp_strat_levels)
  )

t8b <- t8b_raw %>%
  filter(Factor == "F1") %>%
  arrange(Estimator, Strategy) %>%
  select(Estimator, Strategy, adm_conf, adm_ps, max_r, CFI_conf, RMSEA_conf,
         dCFI_met, dCFI_sca, n_freed, freed_items, CFI_ps,
         anw_est, anw_se, RI_var_US, RI_var_GB, RI_var_IN,
         RI_mean_GB_scalar, RI_mean_IN_scalar, RI_mean_GB, RI_mean_IN)

t8b_disp <- t8b %>%
  mutate(
    RI_var_trip = ifelse(
      is.na(RI_var_US), "\u2014",
      sprintf("%.3f/%.3f/%.3f", RI_var_US, RI_var_GB, RI_var_IN)
    ),
    across(c(max_r, CFI_conf, dCFI_met, dCFI_sca, CFI_ps, RI_mean_GB, RI_mean_IN), ~ fmt_num(.x, 3)),
    n_freed = as.character(n_freed)
  ) %>%
  select(Estimator, Strategy, max_r, CFI_conf, dCFI_met, dCFI_sca,
         n_freed, freed_items, CFI_ps, RI_var_trip, RI_mean_GB, RI_mean_IN) %>%
  rename(
    `Max r` = max_r, `CFI (C)` = CFI_conf,
    "\u0394CFI (M)" = dCFI_met, "\u0394CFI (S)" = dCFI_sca,
    Freed = n_freed, Items = freed_items, `CFI (PS)` = CFI_ps,
    `RI Var (US/GB/IN)` = RI_var_trip,
    `RI Mean GB` = RI_mean_GB, `RI Mean IN` = RI_mean_IN
  )
write.csv(t8b, "tables/Table8b_Empirical_BIG5_Fit.csv", row.names = FALSE)

# Extract exact empirical S3/S4 diagnostics for Table 8b note
t8b_s3_mlr   <- t8b %>% filter(Estimator == "MLR",   Strategy == "S3: RI-MG-CFA")
t8b_s3_wlsmv <- t8b %>% filter(Estimator == "WLSMV", Strategy == "S3: RI-MG-CFA")
t8b_s4_mlr   <- t8b %>% filter(Estimator == "MLR",   Strategy == "S4: Keying-Specific RI")
t8b_s4_wlsmv <- t8b %>% filter(Estimator == "WLSMV", Strategy == "S4: Keying-Specific RI")

t8c <- t8b_raw %>%
  arrange(Estimator, Strategy, Factor) %>%
  select(Estimator, Strategy, Factor_Name, GB_est, IN_est, IN_lo, IN_hi)
t8c_disp <- t8c %>%
  mutate(across(c(GB_est, IN_est, IN_lo, IN_hi), ~ fmt_num(.x, 3))) %>%
  rename(Factor = Factor_Name, "GB \u2212 US" = GB_est, "IN \u2212 US" = IN_est,
         `IN CI Lo` = IN_lo, `IN CI Hi` = IN_hi)
write.csv(t8c, "tables/Table8c_Empirical_BIG5_Latent_Means.csv", row.names = FALSE)

# TABLE 8d: Empirical BIG5 Balanced Subsample Sensitivity Check (N = 4,494)
t8d_raw <- read.csv("empirical/BIG5_empirical_balanced.csv", stringsAsFactors = FALSE) %>%
  mutate(
    Estimator = factor(Estimator, levels = c("MLR", "WLSMV")),
    Strategy  = factor(Strategy, levels = emp_strat_levels)
  )

t8d_fit <- t8d_raw %>%
  filter(Factor == "F1") %>%
  arrange(Estimator, Strategy) %>%
  select(Estimator, Strategy, adm_conf, adm_met, adm_sca, adm_ps,
         CFI_conf, dCFI_met, dCFI_sca, n_freed, freed_items, CFI_ps,
         RI_var_US, RI_var_GB, RI_var_IN, RI_mean_GB, RI_mean_IN, anw_est, anw_se)

t8d_means <- t8d_raw %>%
  select(Estimator, Strategy, Factor_Name, IN_est) %>%
  pivot_wider(names_from = Factor_Name, values_from = IN_est, names_prefix = "IN_")

t8d <- t8d_fit %>%
  left_join(t8d_means, by = c("Estimator", "Strategy")) %>%
  arrange(Estimator, Strategy)

t8d_disp <- t8d %>%
  mutate(
    adm_str = paste0(ifelse(adm_conf, "T", "F"), "/",
                     ifelse(adm_sca, "T", "F"), "/",
                     ifelse(adm_ps, "T", "F")),
    across(c(CFI_conf, dCFI_met, dCFI_sca, CFI_ps,
             IN_Extraversion, IN_Agreeableness, IN_Conscientiousness), ~ fmt_num(.x, 3)),
    n_freed = as.character(n_freed)
  ) %>%
  select(Estimator, Strategy, adm_str, CFI_conf, dCFI_met, dCFI_sca,
         n_freed, freed_items, CFI_ps,
         IN_Extraversion, IN_Agreeableness, IN_Conscientiousness) %>%
  rename(
    `Adm (C/S/PS)` = adm_str, `CFI (C)` = CFI_conf,
    "\u0394CFI (M)" = dCFI_met, "\u0394CFI (S)" = dCFI_sca,
    Freed = n_freed, Items = freed_items, `CFI (PS)` = CFI_ps,
    "IN \u2212 US Extraversion" = IN_Extraversion,
    "IN \u2212 US Agreeableness" = IN_Agreeableness,
    "IN \u2212 US Conscientiousness" = IN_Conscientiousness
  )
write.csv(t8d, "tables/Table8d_Empirical_BIG5_Balanced_Subsample.csv", row.names = FALSE)

t8d_s3_mlr   <- t8d %>% filter(Estimator == "MLR",   Strategy == "S3: RI-MG-CFA")
t8d_s3_wlsmv <- t8d %>% filter(Estimator == "WLSMV", Strategy == "S3: RI-MG-CFA")
t8d_s4_mlr   <- t8d %>% filter(Estimator == "MLR",   Strategy == "S4: Keying-Specific RI")
t8d_s4_wlsmv <- t8d %>% filter(Estimator == "WLSMV", Strategy == "S4: Keying-Specific RI")

# =====================================================================
# TABLE 6: Partial Eta-Squared Effect Sizes (Main Effects + 2-Way Interactions)
# =====================================================================
design_facs <- c("J", "keying", "acqvar", "acqmean", "ni", "n", "phi", "arsload")
d_aov <- d
for (f in design_facs) d_aov[[f]] <- as.factor(d_aov[[f]])

compute_peta2 <- function(outcome) {
  fml <- as.formula(paste0(outcome, " ~ (", paste(design_facs, collapse = " + "), ")^2"))
  tab <- summary(aov(fml, data = d_aov))[[1]]
  ss_err <- tab["Residuals", "Sum Sq"]
  terms <- trimws(rownames(tab))
  keep <- terms != "Residuals"
  out <- tab[keep, "Sum Sq"] / (tab[keep, "Sum Sq"] + ss_err)
  names(out) <- terms[keep]
  out
}

outcomes <- c("S1_metric_ok", "S1_fdr", "S1_bias3", "S1_r_gt_1",
              "S2_bias3", "S3_fdr", "S3_bias3", "S3_cover3")
peta_mat <- sapply(outcomes, compute_peta2)
peta_df <- data.frame(Term = rownames(peta_mat), round(peta_mat, 3), row.names = NULL, check.names = FALSE)
peta_df$Max <- apply(peta_mat, 1, max, na.rm = TRUE)
peta_df <- peta_df %>% arrange(desc(Max))
t6_top <- peta_df %>% filter(Max >= 0.05) %>% select(-Max)
t6_disp <- t6_top %>% mutate(across(-Term, ~ fmt_num(.x, 3)))
write.csv(peta_df, "tables/Table6_Partial_Eta_Squared.csv", row.names = FALSE)

# =====================================================================
# BUILD APA 7 WORD DOCUMENT (ACQ_Results_Tables_APA7.docx)
# =====================================================================
apa_ft <- function(df, font_size = 7.5, left_cols = 1) {
  right_cols <- setdiff(seq_len(ncol(df)), left_cols)
  ft <- flextable(df) %>%
    font(fontname = "Times New Roman", part = "all") %>%
    fontsize(size = font_size, part = "all") %>%
    bold(part = "header") %>%
    border_remove() %>%
    hline_top(part = "header", border = fp_border(color = "black", width = 1.2)) %>%
    hline_bottom(part = "header", border = fp_border(color = "black", width = 0.8)) %>%
    hline_bottom(part = "body", border = fp_border(color = "black", width = 1.2)) %>%
    align(j = left_cols, align = "left", part = "all")
  if (length(right_cols) > 0) {
    ft <- align(ft, j = right_cols, align = "right", part = "all")
  }
  ft %>%
    padding(padding.top = 2, padding.bottom = 2, padding.left = 3, padding.right = 3, part = "all") %>%
    autofit()
}

add_apa_table <- function(doc, num, title, df, note = NULL, font_size = 7.0,
                          left_cols = 1, add_break = TRUE) {
  doc <- doc %>%
    body_add_par(paste0("Table ", num), style = "Normal") %>%
    body_add_fpar(fpar(ftext(title, prop = fp_text(font.family = "Times New Roman", font.size = 10, italic = TRUE)))) %>%
    body_add_flextable(apa_ft(df, font_size = font_size, left_cols = left_cols))
  if (!is.null(note)) {
    doc <- doc %>%
      body_add_fpar(fpar(
        ftext("Note. ", prop = fp_text(font.family = "Times New Roman", font.size = 8.5, italic = TRUE)),
        ftext(note, prop = fp_text(font.family = "Times New Roman", font.size = 8.5))
      ))
  }
  if (add_break) doc <- doc %>% body_add_break()
  doc
}

doc <- read_docx()
ps_land <- prop_section(page_size = page_size(orient = "landscape"))
doc <- body_set_default_section(doc, ps_land)

doc <- add_apa_table(
  doc, "1",
  "Overall Strategy Performance and Breakdown by Factor Correlation (\u03c6) and ARS Loading Structure",
  t1_disp,
  note = paste0("N = 256 cells \u00d7 500 replications = 128,000 datasets (0 errors, 0% nonconvergence, 34 warnings). ",
                "Adm (C) / (PS) = admissibility of configural / partial scalar models; r > 1 = proportion of datasets with any latent correlation > 1; ",
                "Met OK / Sca OK = step-specific incremental invariance pass rates (Metric vs. Configural; Scalar vs. Metric); ",
                "NW Freed = proportion of freed intercepts that are negatively worded. Average within-cell MCSEs: ",
                paste(mcse_note, collapse = "; "), "."),
  font_size = 6.5, left_cols = 1:2
)
doc <- add_apa_table(
  doc, "2a",
  "RQ1: Subscale Cronbach's \u03b1 and Reverse-Worded Item Flagging Rates (Corrected Item-Total r < .20) by Group",
  t2a_disp,
  note = "NW = subscales containing a negatively worded (NW) item; Pos = all-positive subscale (F3, present only under mixed keying). Flag = proportion of NW items flagged in Group 1 vs. Group 3.",
  font_size = 8.0, left_cols = 1:3
)
doc <- add_apa_table(
  doc, "2b",
  "RQ1: Admissibility, Factor Correlations Above 1, and Maximum Latent Correlation at \u03c6 = .80",
  t2b_disp,
  note = "AC = configural admissibility; AP = partial scalar admissibility; r > 1 = rate of any estimated latent correlation exceeding 1.00; MaxR = mean maximum latent correlation. Across 64,000 datasets at \u03c6 = .80, r > 1 occurred in 2,100 (S1), 2,681 (S2), and 699 (S3) datasets.",
  font_size = 7.0, left_cols = 1:3
)
doc <- add_apa_table(
  doc, "3",
  "RQ2: Measurement Invariance Pass Rates and Sequential Partial Scalar Search Diagnostics",
  t3_disp,
  note = "Met OK / Sca OK = step-specific incremental pass rates (Metric vs. Configural; Scalar vs. Metric) using Chen (2007) cutoffs (\u0394CFI \u2265 \u2212.010, \u0394RMSEA \u2264 .015). True NI = +0.40 intercept shift on y1_1 and y2_1 in Group 3.",
  font_size = 6.8, left_cols = 1:4
)
doc <- add_apa_table(
  doc, "4",
  "RQ2: Per-Item Intercept Selection Rates During Partial Scalar Invariance Search",
  t4_disp,
  note = "Under true NI, shifted items are y1_1 and y2_1. Negatively worded items are y1_3, y2_3, y3_3 (J = 3) and y1_4, y2_4, y3_4 (J = 4); under mixed keying, y3_3 (J = 3) and y3_4 (J = 4) are positively worded so F3 contains no NW items. S2 omits NW items.",
  font_size = 6.5, left_cols = 1:3
)
doc <- add_apa_table(
  doc, "5a",
  "RQ3: Latent Mean Recovery (F1), Type I Error (G2 vs. G1), Bias, Dispersion, and 95% Coverage (G3 vs. G1)",
  t5a_disp,
  note = "True latent means for F1: G1 = 0, G2 = 0 (Type I check), G3 = 0.30 (bias/coverage check). MCSE I / B / C = average within-cell Monte Carlo SEs for Type I error, bias, and 95% coverage.",
  font_size = 6.5, left_cols = 1:4
)
doc <- add_apa_table(
  doc, "5b",
  "RQ3: S3 (RI-MG-CFA) Boundary Condition Under Heterogeneous ARS Variance, Mean Difference, and True NI",
  t5b_disp,
  note = "Subsetting to acqvar = hetero, acqmean = diff, ni = yes reveals sharp localization degradation exclusively for J = 3 with mixed keying (TPR = .321, FDR = .480\u2013.486 vs. J = 4 FDR = .013\u2013.015).",
  font_size = 8.0, left_cols = 1:3
)
doc <- add_apa_table(
  doc, "5c",
  "RQ3: S3 (RI-MG-CFA) Performance Split by ARS Loading Structure, Mean Difference, and True Noninvariance",
  t5c_disp,
  note = "Demonstrates that unequal ARS loadings (NW = 1.5\u00d7) affect S3 only when ARS means also differ across groups (bias = \u2212.141 vs. \u2212.013 under equal loadings; no effect when acqmean = 0, 0, 0).",
  font_size = 8.0, left_cols = 1:3
)
doc <- add_apa_table(
  doc, "5d",
  "Study 1 Follow-Up: S3 (Fixed-Unit RI-MG-CFA) vs. S4 (Keying-Specific RI-MG-CFA) Across ARS Loading Structure and True Noninvariance",
  t5d_disp,
  note = paste0("16 cells (J = 3, 4 \u00d7 keying = each, mixed \u00d7 arsload = equal, unequal \u00d7 ni = none, yes) \u00d7 200 replications = 3,200 datasets ",
                "(baseline: acqvar = hetero, acqmean = diff, n = 200/group, \u03c6 = .50, MLR; 0 errors, 0 warnings, 100% convergence across all stages, ",
                "and 100% configural/partial-scalar admissibility for S4). True keying-specific NW loading ratio a_nw = 1.000 (equal) and 1.667\u20132.000 (unequal). ",
                "Under unequal ARS loadings with no true NI, S4 eliminates S3's over-correction bias (\u2212.137 to \u2212.018) and restores 95% coverage (.785 to .944). ",
                "Under unequal ARS loadings with true NI, S4 rescues recovery at J = 4 (bias = +.015/+.028, 95% Cov = .910/.890), whereas in the J = 3, mixed, unequal, ni = yes cell ",
                "removing S3's downward over-correction unmasks Boundary Condition 1's upward wrong-anchor bias (S4 bias = +.194, FDR = .552, Cov = .660 vs. cancelling errors in S3: bias = +.014, FDR = .552). ",
                "Average within-cell MCSEs: ", paste(s4_mcse_note, collapse = "; "),
                ". Full 16-cell breakdown is saved in tables/Table5d_Study1_S3_vs_S4_Cells.csv."),
  font_size = 6.5, left_cols = 1:3
)
doc <- add_apa_table(
  doc, "6",
  "Design-Factor Effect Sizes (Partial \u03b7\u00b2 \u2265 .05) From Main-Effects and Two-Way-Interaction ANOVAs Across 256 Cells",
  t6_disp,
  note = "Only terms with maximum partial \u03b7\u00b2 \u2265 .05 across the eight outcomes are shown; full matrix is saved in tables/Table6_Partial_Eta_Squared.csv.",
  font_size = 7.5, left_cols = 1
)
doc <- add_apa_table(
  doc, "7",
  "Sensitivity Study: 5-Point Ordinal Items Under MLR vs. WLSMV and Symmetric Normal vs. Left-Censored ARS (16 Cells \u00d7 200 Reps)",
  t7_disp,
  note = paste0("Fixed baseline: Q = 3, keying = each (1 NW/factor), hetero ARS SDs (0.300, 0.424, 0.600), \u03c6 = .50, equal ARS loadings, n = 200/group; ",
                "16 cells \u00d7 200 replications = 3,200 datasets (0 errors, 32 post.check warnings, 100% convergence across all strategies and stages). ",
                "Left-censored-at-zero ARS is variance-matched via max(0, Z) / c with c = sqrt(1/2 \u2212 1/(2\u03c0)) \u2248 0.584, yielding exact target group SDs (0.300, 0.424, 0.600) and skewed means (0.205, 0.290, 0.410; G3 \u2212 G1 = 0.205). ",
                "WLSMV uses Wu & Estabrook (2016) delta-parameterization identification and strictly nested item~1 partial-scalar freeing (100% convergence, zero fallback). ",
                "Average within-cell MCSEs: ", paste(sens_mcse_note, collapse = "; "), "."),
  font_size = 7.2, left_cols = 1:3
)
doc <- add_apa_table(
  doc, "8a",
  "Empirical Illustration (OpenPsychometrics IPIP Big Five): Subscale Cronbach's \u03b1 and Reverse-Item Diagnostics (N = 11,747)",
  t8a_disp,
  note = sprintf("Strictly non-overlapping external 24-item balanced ACQ index (12 domain-matched pairs, 0 overlap with the 12 modeled items; midpoint = 3.00): US = %.3f (SD = %.3f), GB = %.3f (%.3f), IN = %.3f (%.3f); Welch F(%.1f, %.1f) = %.2f, p = %s.",
                 acq_us$ACQ_M, acq_us$ACQ_SD, acq_gb$ACQ_M, acq_gb$ACQ_SD, acq_in$ACQ_M, acq_in$ACQ_SD,
                 acq_us$Welch_df1, acq_us$Welch_df2, acq_us$Welch_F, acq_p_str),
  font_size = 8.0, left_cols = 1:4
)
doc <- add_apa_table(
  doc, "8b",
  "Empirical Illustration (OpenPsychometrics IPIP Big Five): Multi-Group Fit, Partial Search, RI Variances, and RI Means (Full Sample, N = 11,747)",
  t8b_disp,
  note = sprintf("Short 3-factor scale: E = (E1, E3, E5, E2\u2212), A = (A2, A4, A6, A1\u2212), C = (C1, C3, C5, C2\u2212). Partial-scalar search used strictly nested item~1 freeing under both MLR and WLSMV with 100%% convergence and zero fallback. RI Mean GB and RI Mean IN are from the partial-scalar model (full-scalar RI means GB/IN: MLR S3 = %.3f/%.3f, MLR S4 = %.3f/%.3f, WLSMV S3 = %.3f/%.3f, WLSMV S4 = %.3f/%.3f). Under fixed-unit S3, India RI variance is %.2f\u00d7 (MLR) and %.2f\u00d7 (WLSMV) larger than US with 100%% admissibility across all stages. Under S4, freeing a_nw on this 3:1 positively imbalanced scale yielded near-zero NW loading estimates (MLR: a_nw = %.3f, SE = %.3f; WLSMV: a_nw = %.3f, SE = %.3f, configural adm = FALSE, metric/scalar/partial-scalar adm = TRUE) and inflated RI variances 2\u20133\u00d7.",
                 t8b_s3_mlr$RI_mean_GB_scalar, t8b_s3_mlr$RI_mean_IN_scalar,
                 t8b_s4_mlr$RI_mean_GB_scalar, t8b_s4_mlr$RI_mean_IN_scalar,
                 t8b_s3_wlsmv$RI_mean_GB_scalar, t8b_s3_wlsmv$RI_mean_IN_scalar,
                 t8b_s4_wlsmv$RI_mean_GB_scalar, t8b_s4_wlsmv$RI_mean_IN_scalar,
                 t8b_s3_mlr$RI_var_IN / t8b_s3_mlr$RI_var_US,
                 t8b_s3_wlsmv$RI_var_IN / t8b_s3_wlsmv$RI_var_US,
                 t8b_s4_mlr$anw_est, t8b_s4_mlr$anw_se,
                 t8b_s4_wlsmv$anw_est, t8b_s4_wlsmv$anw_se),
  font_size = 6.8, left_cols = c(1, 2, 8)
)
doc <- add_apa_table(
  doc, "8c",
  "Empirical Illustration (OpenPsychometrics IPIP Big Five): Standardized Latent Mean Differences (Ref: US = 0, Partial Scalar, N = 11,747)",
  t8c_disp,
  note = "All 8 strategy \u00d7 estimator models (S1\u2013S4 under MLR and WLSMV) converged with 100% partial-scalar admissibility. Partial-scalar search used strictly nested item~1 freeing under both MLR and WLSMV (Wu & Estabrook, 2016, delta parameterization) with zero fallback.",
  font_size = 7.5, left_cols = 1:3
)
doc <- add_apa_table(
  doc, "8d",
  "Empirical Illustration (OpenPsychometrics IPIP Big Five): Balanced-Subsample Sensitivity Check (US = 1,500, GB = 1,531, IN = 1,463; N = 4,494)",
  t8d_disp,
  note = sprintf("Random balanced subsample (set.seed(2026); external 24-item ACQ index: US = 3.026 [SD = .252], GB = 3.034 [.254], IN = 3.067 [.318]; Welch F(2.0, 2949.9) = 8.08, p = 3.17e\u221204). Adm (C/S/PS) = admissibility (T = admissible, F = inadmissible post.check) of configural, full-scalar, and partial-scalar models (WLSMV S4 metric stage was also inadmissible, and full-scalar a_nw flipped to \u22120.800 causing collinear mean blow-up that resolved in partial scalar). Latent mean columns report partial-scalar standardized differences (IN \u2212 US, Ref: US = 0) under strictly nested item~1 freeing (100%% convergence, zero fallback). Fixed-unit S3 remained 100%% admissible with IN/US RI variance ratios of %.2f\u00d7 (MLR: %.3f/%.3f/%.3f) and %.2f\u00d7 (WLSMV: %.3f/%.3f/%.3f) and partial-scalar RI means GB/IN = %.3f/%.3f (MLR) and %.3f/%.3f (WLSMV); S4 partial-scalar a_nw = %.3f (SE = %.3f, MLR) and %.3f (SE = %.3f, WLSMV).",
                 t8d_s3_mlr$RI_var_IN / t8d_s3_mlr$RI_var_US,
                 t8d_s3_mlr$RI_var_US, t8d_s3_mlr$RI_var_GB, t8d_s3_mlr$RI_var_IN,
                 t8d_s3_wlsmv$RI_var_IN / t8d_s3_wlsmv$RI_var_US,
                 t8d_s3_wlsmv$RI_var_US, t8d_s3_wlsmv$RI_var_GB, t8d_s3_wlsmv$RI_var_IN,
                 t8d_s3_mlr$RI_mean_GB, t8d_s3_mlr$RI_mean_IN,
                 t8d_s3_wlsmv$RI_mean_GB, t8d_s3_wlsmv$RI_mean_IN,
                 t8d_s4_mlr$anw_est, t8d_s4_mlr$anw_se,
                 t8d_s4_wlsmv$anw_est, t8d_s4_wlsmv$anw_se),
  font_size = 6.5, left_cols = c(1, 2, 3, 8), add_break = FALSE
)

print(doc, target = "ACQ_Results_Tables_APA7.docx")

# =====================================================================
# MARKDOWN SUMMARY (ACQ_Results_Summary.md)
# =====================================================================
md_lines <- c(
  "# ACQ x MG-CFA Main Simulation, Follow-Up, Sensitivity, and Empirical Results",
  "",
  "## Integrity & Convergence",
  "### Main Study (256 Cells x 500 Reps = 128,000 Datasets)",
  sprintf("- Cells: **256 / 256** (500 replications each, fixed `L'Ecuyer-CMRG` seed `20260500L`)"),
  sprintf("- Total errors: **%d** | Total warnings: **%d** (across %d cells) | Nonconvergence: **0.000%%** across all strategies/stages",
          sum(d$n_errors), sum(d$n_warnings), sum(d$n_warnings > 0)),
  sprintf("- Total compute: **%.2f CPU-hours**", sum(d$SIM_TIME) / 3600),
  sprintf("- Average MCSEs: %s", paste(mcse_note, collapse = "; ")),
  "",
  "### Study 1 S3 vs. S4 Follow-Up (16 Cells x 200 Reps = 3,200 Datasets)",
  sprintf("- Cells: **16 / 16** (200 replications each) | Total errors: **%d** | Total warnings: **%d** | Convergence: **100.0%%** | S4 Admissibility: **100.0%%**",
          sum(s4_raw$n_errors), sum(s4_raw$n_warnings)),
  sprintf("- Average MCSEs: %s", paste(s4_mcse_note, collapse = "; ")),
  "",
  "### Study 2 Sensitivity (16 Cells x 200 Reps = 3,200 Datasets; 5-pt MLR vs. WLSMV x Normal vs. Left-Censored ARS)",
  sprintf("- Cells: **16 / 16** (200 replications each) | Total errors: **%d** | Total warnings: **%d** | Convergence: **100.0%%** (strictly nested WLSMV `item~1` freeing)",
          sum(sens$n_errors), sum(sens$n_warnings)),
  sprintf("- Variance-matched left-censored-at-zero ARS (`c = sqrt(1/2 - 1/(2*pi)) = 0.584`): exact target SDs `(0.300, 0.424, 0.600)`, induced means `(0.205, 0.290, 0.410; G3 - G1 = 0.205)`"),
  sprintf("- Average MCSEs: %s", paste(sens_mcse_note, collapse = "; ")),
  "",
  "## Table 1: Overall and Split by phi x ARS Loading Structure",
  knitr::kable(t1_disp, format = "markdown"),
  "",
  "## Table 2a: RQ1 Reliability Distortion & Bad-Item Flagging",
  knitr::kable(t2a_disp, format = "markdown"),
  "",
  "## Table 2b: RQ1 Admissibility & r > 1 at phi = .80",
  knitr::kable(t2b_disp, format = "markdown"),
  "",
  "## Table 3: RQ2 Invariance Decisions & Partial Scalar Search",
  knitr::kable(t3_disp, format = "markdown"),
  "",
  "## Table 4: RQ2 Per-Item Intercept Selection Rates",
  knitr::kable(t4_disp, format = "markdown"),
  "",
  "## Table 5a: RQ3 Latent Mean Recovery",
  knitr::kable(t5a_disp, format = "markdown"),
  "",
  "## Table 5b: S3 Boundary Condition (Hetero + Mean Diff + True NI)",
  knitr::kable(t5b_disp, format = "markdown"),
  "",
  "## Table 5c: S3 Performance Split by ARS Loading Structure x Mean Diff x True NI",
  knitr::kable(t5c_disp, format = "markdown"),
  "",
  "## Table 5d: Study 1 Follow-Up — S3 (Fixed RI) vs. S4 (Keying-Specific RI) (16 x 200 = 3,200 Datasets)",
  "*Note.* 0 errors, 0 warnings, 100% convergence, 100% S4 admissibility. Under `J = 3, mixed, unequal, ni = yes`, S4 removes BC2's downward over-correction and unmasks BC1's upward wrong-anchor bias (`+0.194`, `FDR = .552`) previously masked by cancelling errors in S3 (`+0.014`). Full 16-cell breakdown: `tables/Table5d_Study1_S3_vs_S4_Cells.csv`.",
  "",
  knitr::kable(t5d_disp, format = "markdown"),
  "",
  "## Table 6: Top Design-Factor Effect Sizes (Partial eta-squared >= .05)",
  knitr::kable(t6_disp, format = "markdown"),
  "",
  "## Table 7: Sensitivity Study (5-pt MLR vs. WLSMV x Normal vs. Left-Censored ARS; 16 x 200 = 3,200 Datasets)",
  knitr::kable(t7_disp, format = "markdown"),
  "",
  "## Table 8a: Empirical BIG5 Reliability & Reverse-Item Flagging (N = 11,747)",
  sprintf("*Note.* Strictly non-overlapping external 24-item balanced ACQ index (midpoint = 3.00): US = %.3f (SD = %.3f), GB = %.3f (%.3f), IN = %.3f (%.3f); Welch *F*(%.1f, %.1f) = %.2f, *p* = %.2e.",
          acq_us$ACQ_M, acq_us$ACQ_SD, acq_gb$ACQ_M, acq_gb$ACQ_SD, acq_in$ACQ_M, acq_in$ACQ_SD,
          acq_us$Welch_df1, acq_us$Welch_df2, acq_us$Welch_F, acq_us$Welch_p),
  "",
  knitr::kable(t8a_disp, format = "markdown"),
  "",
  "## Table 8b: Empirical BIG5 Invariance Fit, RI Variances, and RI Means (Full Sample, S1-S4)",
  sprintf("*Note.* Strictly nested `item~1` freeing under both MLR and WLSMV (100%% convergence, zero fallback). RI Means shown are partial-scalar (full-scalar GB/IN: MLR S3 = %.3f/%.3f, S4 = %.3f/%.3f; WLSMV S3 = %.3f/%.3f, S4 = %.3f/%.3f). S4 `a_nw`: MLR = %.3f (SE = %.3f), WLSMV = %.3f (SE = %.3f; configural adm = FALSE).",
          t8b_s3_mlr$RI_mean_GB_scalar, t8b_s3_mlr$RI_mean_IN_scalar,
          t8b_s4_mlr$RI_mean_GB_scalar, t8b_s4_mlr$RI_mean_IN_scalar,
          t8b_s3_wlsmv$RI_mean_GB_scalar, t8b_s3_wlsmv$RI_mean_IN_scalar,
          t8b_s4_wlsmv$RI_mean_GB_scalar, t8b_s4_wlsmv$RI_mean_IN_scalar,
          t8b_s4_mlr$anw_est, t8b_s4_mlr$anw_se,
          t8b_s4_wlsmv$anw_est, t8b_s4_wlsmv$anw_se),
  "",
  knitr::kable(t8b_disp, format = "markdown"),
  "",
  "## Table 8c: Empirical BIG5 Latent Mean Differences (Ref: US = 0, Partial Scalar, Full Sample)",
  knitr::kable(t8c_disp, format = "markdown"),
  "",
  "## Table 8d: Empirical BIG5 Balanced-Subsample Sensitivity Check (US = 1,500, GB = 1,531, IN = 1,463; N = 4,494)",
  knitr::kable(t8d_disp, format = "markdown")
)
writeLines(md_lines, "ACQ_Results_Summary.md")

# =====================================================================
# PUBLICATION FIGURES (300 dpi PNG + PDF)
# =====================================================================
base_theme <- theme_minimal(base_size = 10.5, base_family = "sans") +
  theme(
    panel.grid.minor = element_blank(),
    strip.text       = element_text(face = "bold", size = 9.8),
    plot.title       = element_text(face = "bold", size = 11.5),
    plot.subtitle    = element_text(size = 9.2, color = "grey30"),
    legend.position  = "bottom",
    legend.title     = element_text(face = "bold", size = 9.2),
    axis.title       = element_text(face = "bold", size = 9.5)
  )

pdf_dev <- if (capabilities("cairo")) cairo_pdf else "pdf"

# --- FIGURE 1: RQ1 Reliability Distortion & phi=.80 Admissibility ---
f1a_dat <- d %>%
  filter(J == 3, keying == "mixed") %>%
  group_by(acqvar_lab) %>%
  summarise(
    `NW subscales (F1-F2)_1` = mean(alpha_nw_g1),
    `NW subscales (F1-F2)_2` = mean(alpha_nw_g2),
    `NW subscales (F1-F2)_3` = mean(alpha_nw_g3),
    `All-positive (F3)_1`    = mean(alpha_pos_g1),
    `All-positive (F3)_2`    = mean(alpha_pos_g2),
    `All-positive (F3)_3`    = mean(alpha_pos_g3),
    flag_g3                  = mean(flag_nw_g3),
    .groups = "drop"
  ) %>%
  pivot_longer(cols = matches("_[123]$"), names_to = c("Subscale", "Group"),
               names_sep = "_", values_to = "Alpha") %>%
  mutate(Group = factor(paste0("G", Group), levels = c("G1", "G2", "G3")))

flag_lbl <- f1a_dat %>%
  filter(acqvar_lab == "Hetero (1:2:4)", Subscale == "NW subscales (F1-F2)", Group == "G3")

p1a <- ggplot(f1a_dat, aes(x = Group, y = Alpha, color = Subscale, linetype = acqvar_lab,
                           group = interaction(Subscale, acqvar_lab))) +
  geom_line(linewidth = 1.0) +
  geom_point(size = 2.6) +
  annotate("text", x = 2.95, y = 0.34,
           label = sprintf("%.1f%% of NW items\nflagged (r_it < .20)", flag_lbl$flag_g3 * 100),
           size = 2.8, hjust = 1, color = "#B2182B", fontface = "bold") +
  annotate("segment", x = 2.75, xend = 2.97, y = 0.37, yend = flag_lbl$Alpha + 0.003,
           arrow = arrow(length = unit(0.14, "cm")), color = "#B2182B", linewidth = 0.5) +
  scale_color_manual(values = c("NW subscales (F1-F2)" = "#D55E00", "All-positive (F3)" = "#0072B2")) +
  scale_y_continuous(limits = c(0.30, 0.86), breaks = seq(0.3, 0.85, 0.1)) +
  labs(title = "A. Divergent Reliability Across Groups (J = 3, Mixed Keying)",
       x = "Group (ARS variance ratio under Hetero = 1:2:4)",
       y = "Mean Cronbach's \u03b1", color = "Subscale", linetype = "ARS Variance") +
  base_theme +
  guides(color = guide_legend(order = 1, nrow = 2), linetype = guide_legend(order = 2, nrow = 2))

f1b_dat <- stack_strategies(d %>% filter(phi == 0.80), c("J_lab", "acqvar_lab"),
                            c("adm_conf", "r_gt_1")) %>%
  group_by(J_lab, acqvar_lab, Strategy) %>%
  summarise(Inadmissible = 1 - mean(adm_conf), r_gt_1 = mean(r_gt_1), .groups = "drop") %>%
  pivot_longer(c(Inadmissible, r_gt_1), names_to = "Metric", values_to = "Rate") %>%
  mutate(Metric = recode(Metric, Inadmissible = "Inadmissible (post.check)", r_gt_1 = "Latent r > 1"))

p1b <- ggplot(f1b_dat, aes(x = acqvar_lab, y = Rate * 100, fill = Strategy)) +
  geom_col(position = position_dodge(width = 0.78), width = 0.7) +
  facet_grid(Metric ~ J_lab, scales = "free_y") +
  scale_fill_manual(values = strat_cols) +
  labs(title = "B. Inadmissibility & Latent r > 1 at \u03c6 = .80",
       x = "ARS Variance Across Groups", y = "Rate (%)", fill = "Strategy") +
  base_theme +
  theme(strip.text.y = element_text(size = 8.4)) +
  guides(fill = guide_legend(nrow = 1))

fig1 <- (p1a | p1b) + plot_layout(widths = c(1.05, 1.15)) +
  plot_annotation(
    title = "Figure 1. RQ1: Reliability Distortion and Improper Solutions Caused by Unmodeled Acquiescence",
    theme = theme(plot.title = element_text(face = "bold", size = 12.5))
  )
ggsave("figures/Fig1_RQ1_Reliability_and_Admissibility.png", fig1, width = 12.0, height = 5.6, dpi = 300, bg = "white")
save_pdf_clean(fig1, "figures/Fig1_RQ1_Reliability_and_Admissibility.pdf", width = 12.0, height = 5.6)

# --- FIGURE 2: RQ2 Invariance Decisions & Per-Item Selection Heatmap ---
f2a_dat <- stack_strategies(d, c("acqvar", "acqmean", "ni"), c("scalar_ok", "fdr")) %>%
  mutate(
    Scenario = factor(paste0(
      ifelse(acqvar == "equal", "EqV", "HetV"), " | ",
      ifelse(acqmean == "none", "EqM", "DifM"), " | ",
      ifelse(ni == "none", "NoNI", "NI")
    ), levels = c(
      "EqV | EqM | NoNI", "HetV | EqM | NoNI", "EqV | DifM | NoNI", "HetV | DifM | NoNI",
      "EqV | EqM | NI",   "HetV | EqM | NI",   "EqV | DifM | NI",   "HetV | DifM | NI"
    ))
  ) %>%
  group_by(Scenario, Strategy) %>%
  summarise(`Step-Specific Scalar Pass Rate` = mean(scalar_ok),
            `False Discovery Rate` = mean(fdr), .groups = "drop") %>%
  pivot_longer(c(`Step-Specific Scalar Pass Rate`, `False Discovery Rate`),
               names_to = "Metric", values_to = "Rate") %>%
  mutate(Metric = factor(Metric, levels = c("Step-Specific Scalar Pass Rate", "False Discovery Rate")))

p2a <- ggplot(f2a_dat, aes(x = Scenario, y = Rate * 100, fill = Strategy)) +
  geom_col(position = position_dodge(width = 0.78), width = 0.70) +
  facet_wrap(~ Metric, ncol = 2) +
  scale_fill_manual(values = strat_cols) +
  labs(title = "A. Step-Specific Scalar Pass Rate vs. Partial-Search False Discovery Rate (FDR)",
       x = NULL, y = "Percentage (%)", fill = "Strategy") +
  base_theme +
  theme(axis.text.x = element_text(angle = 32, hjust = 1, size = 8.2))

j3_items <- c("y1_1", "y1_2", "y1_3", "y2_1", "y2_2", "y2_3", "y3_1", "y3_2", "y3_3")
j3_cols  <- paste0("freed_", j3_items)
item_lbls <- c(
  y1_1 = "y1_1 [NI+]", y1_2 = "y1_2 [+]", y1_3 = "y1_3 [NW]",
  y2_1 = "y2_1 [NI+]", y2_2 = "y2_2 [+]", y2_3 = "y2_3 [NW]",
  y3_1 = "y3_1 [+]",   y3_2 = "y3_2 [+]", y3_3 = "y3_3 [NW*]"
)

f2b_dat <- stack_strategies(d %>% filter(J == 3, acqmean == "diff"), "ni_lab", j3_cols) %>%
  group_by(ni_lab, Strategy) %>%
  summarise(across(all_of(j3_cols), ~ mean(.x, na.rm = TRUE)), .groups = "drop") %>%
  pivot_longer(all_of(j3_cols), names_to = "Item", values_to = "Rate") %>%
  mutate(
    Item = sub("^freed_", "", Item),
    Item_lab = factor(item_lbls[Item], levels = rev(unname(item_lbls))),
    Label = ifelse(is.na(Rate), "drop", sprintf("%.0f%%", Rate * 100))
  )

p2b <- ggplot(f2b_dat, aes(x = Strategy, y = Item_lab, fill = Rate * 100)) +
  geom_tile(color = "white", linewidth = 0.5) +
  geom_text(aes(label = Label, color = ifelse(!is.na(Rate) & Rate > 0.45, "white", "grey15")),
            size = 2.8, fontface = "bold") +
  facet_wrap(~ ni_lab, ncol = 2) +
  scale_fill_gradient(low = "#F7FBFF", high = "#084594", limits = c(0, 100), na.value = "grey90",
                      name = "Selection Rate (%)") +
  scale_color_identity() +
  labs(title = "B. Per-Item Intercept Selection Rates (J = 3, ARS Mean Diff = 0, .15, .30)",
       subtitle = "[NI+] = true noninvariant item (under True NI); [NW] = negatively worded (*positively worded in mixed keying); drop = omitted in S2",
       x = NULL, y = NULL) +
  base_theme +
  theme(panel.grid = element_blank(), axis.text.x = element_text(size = 8.8))

fig2 <- p2a / p2b + plot_layout(heights = c(1.0, 1.35)) +
  plot_annotation(
    title = "Figure 2. RQ2: Spurious Invariance Decisions and Intercept Mislocalization Without an RI Factor",
    theme = theme(plot.title = element_text(face = "bold", size = 12.5))
  )
ggsave("figures/Fig2_RQ2_Invariance_and_Item_Selection.png", fig2, width = 11.8, height = 8.6, dpi = 300, bg = "white")
save_pdf_clean(fig2, "figures/Fig2_RQ2_Invariance_and_Item_Selection.pdf", width = 11.8, height = 8.6)

# --- FIGURE 3: RQ3 Latent Mean Bias, Type I Error, 95% Coverage ---
f3_dat <- stack_strategies(d, c("acqvar", "acqmean", "ni"),
                           c("bias3", "rmse3", "rej2", "cover3")) %>%
  mutate(
    Scenario = factor(paste0(
      ifelse(acqvar == "equal", "EqV", "HetV"), " | ",
      ifelse(acqmean == "none", "EqM", "DifM"), " | ",
      ifelse(ni == "none", "NoNI", "NI")
    ), levels = c(
      "EqV | EqM | NoNI", "HetV | EqM | NoNI", "EqV | DifM | NoNI", "HetV | DifM | NoNI",
      "EqV | EqM | NI",   "HetV | EqM | NI",   "EqV | DifM | NI",   "HetV | DifM | NI"
    ))
  ) %>%
  group_by(Scenario, Strategy) %>%
  summarise(Bias = mean(bias3), RMSE = mean(rmse3), TypeI = mean(rej2), Cov = mean(cover3), .groups = "drop")

pd <- position_dodge(width = 0.55)
p3a <- ggplot(f3_dat, aes(x = Scenario, y = Bias, color = Strategy, shape = Strategy)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey40") +
  geom_point(position = pd, size = 2.6) +
  geom_line(aes(group = Strategy), position = pd, linewidth = 0.5, alpha = 0.5) +
  scale_color_manual(values = strat_cols) + scale_shape_manual(values = strat_shps) +
  labs(title = "A. Bias (G3 vs. G1; True = 0.30)", x = NULL, y = "Mean Bias") +
  base_theme + theme(axis.text.x = element_text(angle = 35, hjust = 1, size = 8.0))

p3b <- ggplot(f3_dat, aes(x = Scenario, y = TypeI, color = Strategy, shape = Strategy)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = 0.025, ymax = 0.075, alpha = 0.14, fill = "#009E73") +
  geom_hline(yintercept = 0.05, linetype = "dashed", color = "grey40") +
  geom_point(position = pd, size = 2.6) +
  geom_line(aes(group = Strategy), position = pd, linewidth = 0.5, alpha = 0.5) +
  scale_color_manual(values = strat_cols) + scale_shape_manual(values = strat_shps) +
  scale_y_continuous(limits = c(0, 0.42), labels = percent_format(accuracy = 1)) +
  labs(title = "B. Type I Error (G2 vs. G1; True = 0)", x = NULL, y = "Rejection Rate") +
  base_theme + theme(axis.text.x = element_text(angle = 35, hjust = 1, size = 8.0))

p3c <- ggplot(f3_dat, aes(x = Scenario, y = Cov, color = Strategy, shape = Strategy)) +
  geom_hline(yintercept = 0.95, linetype = "dashed", color = "grey40") +
  geom_point(position = pd, size = 2.6) +
  geom_line(aes(group = Strategy), position = pd, linewidth = 0.5, alpha = 0.5) +
  scale_color_manual(values = strat_cols) + scale_shape_manual(values = strat_shps) +
  scale_y_continuous(limits = c(0.10, 1.00), labels = percent_format(accuracy = 1)) +
  labs(title = "C. 95% CI Coverage (G3 vs. G1)", x = NULL, y = "Coverage") +
  base_theme + theme(axis.text.x = element_text(angle = 35, hjust = 1, size = 8.0))

fig3 <- (p3a | p3b | p3c) + plot_layout(guides = "collect") +
  plot_annotation(
    title = "Figure 3. RQ3: Latent Mean Recovery Across Acquiescence and Noninvariance Scenarios",
    subtitle = "Green band in Panel B indicates Bradley's liberal robustness interval (2.5%\u20137.5%). S2 displays the worst bias and coverage despite CFI \u2265 .996.",
    theme = theme(plot.title = element_text(face = "bold", size = 12.5),
                  plot.subtitle = element_text(size = 9.0, color = "grey30"))
  ) & theme(legend.position = "bottom")
ggsave("figures/Fig3_RQ3_Latent_Mean_Bias_TypeI_Coverage.png", fig3, width = 13.0, height = 5.4, dpi = 300, bg = "white")
save_pdf_clean(fig3, "figures/Fig3_RQ3_Latent_Mean_Bias_TypeI_Coverage.pdf", width = 13.0, height = 5.4)

# --- FIGURE 4: Sensitivity to ARS Loading Misspecification & S3 Boundary ---
f4a_dat <- stack_strategies(d, c("acqmean_lab", "ars_lab"), c("bias3", "rmse3", "rej2", "cover3")) %>%
  group_by(acqmean_lab, ars_lab, Strategy) %>%
  summarise(Bias = mean(bias3), RMSE = mean(rmse3), `Type I` = mean(rej2), Coverage = mean(cover3), .groups = "drop") %>%
  pivot_longer(c(Bias, RMSE, `Type I`, Coverage), names_to = "Metric", values_to = "Value") %>%
  mutate(Metric = factor(Metric, levels = c("Bias", "RMSE", "Type I", "Coverage")))

p4a <- ggplot(f4a_dat, aes(x = ars_lab, y = Value, color = Strategy, linetype = acqmean_lab,
                           group = interaction(Strategy, acqmean_lab))) +
  geom_line(linewidth = 0.85) +
  geom_point(size = 2.2) +
  facet_wrap(~ Metric, scales = "free_y", ncol = 2) +
  scale_color_manual(values = strat_cols) +
  labs(title = "A. Sensitivity to Unequal ARS Loadings by ARS Mean Shift",
       x = "True ARS Loading Pattern", y = "Value", color = "Strategy", linetype = "ARS Mean") +
  base_theme +
  guides(color = guide_legend(order = 1, nrow = 2), linetype = guide_legend(order = 2, nrow = 2))

f4b_dat <- d %>%
  filter(acqvar == "hetero", acqmean == "diff", ni == "yes") %>%
  group_by(J_lab, keying_lab, ars_lab) %>%
  summarise(TPR = mean(S3_tpr, na.rm = TRUE), FDR = mean(S3_fdr, na.rm = TRUE), .groups = "drop") %>%
  pivot_longer(c(TPR, FDR), names_to = "Metric", values_to = "Value")

p4b <- ggplot(f4b_dat, aes(x = interaction(J_lab, keying_lab, sep = "\n"), y = Value * 100,
                           fill = ars_lab)) +
  geom_col(position = position_dodge(width = 0.7), width = 0.62) +
  geom_text(aes(label = sprintf("%.0f%%", Value * 100)),
            position = position_dodge(width = 0.7), vjust = -0.35, size = 2.7, fontface = "bold") +
  facet_wrap(~ Metric, ncol = 1) +
  scale_fill_manual(values = c("Equal" = "#009E73", "Unequal" = "#56B4E9")) +
  scale_y_continuous(limits = c(0, 92)) +
  labs(title = "B. S3 Boundary Condition (Hetero + Mean Diff + True NI)",
       x = NULL, y = "Rate (%)", fill = "ARS Loadings") +
  base_theme +
  theme(axis.text.x = element_text(size = 8.2))

fig4 <- (p4a | p4b) + plot_layout(widths = c(1.25, 0.95)) +
  plot_annotation(
    title = "Figure 4. Robustness Under Deliberate RI Misspecification and S3 Localization Limits",
    theme = theme(plot.title = element_text(face = "bold", size = 12.5))
  )
ggsave("figures/Fig4_Sensitivity_arsload_and_S3_Boundary.png", fig4, width = 12.2, height = 5.9, dpi = 300, bg = "white")
save_pdf_clean(fig4, "figures/Fig4_Sensitivity_arsload_and_S3_Boundary.pdf", width = 12.2, height = 5.9)

cat("ALL TABLES & FIGURES GENERATED SUCCESSFULLY.\n")
cat("Top partial eta-squared drivers (max >= .05):\n")
print(t6_disp, row.names = FALSE)
