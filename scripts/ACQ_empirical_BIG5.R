# =====================================================================
# Empirical Illustration: OpenPsychometrics IPIP Big Five (BIG5.zip)
# Countries: US, GB, IN (public, anonymized, 5-point Likert, no IRB needed)
# Scale: 3 factors (E, A, C) x J=4 items (first 3 positive + first 1 NW
#        in official IPIP item order -> zero cherry-picking!)
#   E: E1(+), E3(+), E5(+), E2(-)
#   A: A2(+), A4(+), A6(+), A1(-)
#   C: C1(+), C3(+), C5(+), C2(-)
# Strategies: S1 (Naive MG-CFA), S2 (Delete NW), S3 (RI-MG-CFA)
# Estimators: MLR & WLSMV (Wu & Estabrook, 2016)
# =====================================================================
suppressPackageStartupMessages({
  library(lavaan)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
  library(knitr)
})

raw <- read.delim("empirical/BIG5/data.csv", stringsAsFactors = FALSE)

# Select 3 countries with large N & classic Western vs South Asian ARS contrast
countries <- c("US", "GB", "IN")
dat <- raw %>% filter(country %in% countries)

# Official 50-item keying (verified against empirical/BIG5/codebook.txt)
pos_all <- c("E1","E3","E5","E7","E9",
             "A2","A4","A6","A8","A10",
             "C1","C3","C5","C7","C9","C10",
             "N1","N3","N5","N6","N7","N8","N9","N10",
             "O1","O3","O5","O7","O8","O9","O10")
neg_all <- c("E2","E4","E6","E8","E10",
             "A1","A3","A5","A7",
             "C2","C4","C6","C8",
             "N2","N4",
             "O2","O4","O6")
all50 <- c(pos_all, neg_all)

# Balanced Primi et al. (2019) acquiescence pairs across full inventory (18 pairs = 36 items)
bal_pos <- c("E1","E3","E5","E7","E9", "A2","A4","A6","A8", "C1","C3","C5","C7", "N1","N3", "O1","O3","O5")
bal_neg <- c("E2","E4","E6","E8","E10","A1","A3","A5","A7", "C2","C4","C6","C8", "N2","N4", "O2","O4","O6")
bal_36  <- c(bal_pos, bal_neg)

# Short 3-factor, 12-item scale (first 3 positive + first 1 reverse per domain)
items_12 <- c("E1","E3","E5","E2",  "A2","A4","A6","A1",  "C1","C3","C5","C2")
fac_12   <- rep(1:3, each = 4)
nw_12    <- c("E2","A1","C2")
pos_9    <- setdiff(items_12, nw_12)
fac_9    <- rep(1:3, each = 3)

# Keep rows with valid 1..5 on all 50 items (listwise; removes 0=missed)
valid_mat <- dat[, all50]
keep <- apply(valid_mat, 1, function(r) all(r %in% 1:5))
dat <- dat[keep, ]
dat$country <- factor(dat$country, levels = countries)
cat("Cleaned N by country:\n"); print(table(dat$country))

# Balanced ACQ index (Primi et al., 2019): mean of 18 pos + 18 neg raw items (midpoint = 3.00)
dat$ACQ36 <- rowMeans(dat[, bal_36])
acq_tab <- dat %>% group_by(country) %>%
  summarise(N = n(), ACQ_M = mean(ACQ36), ACQ_SD = sd(ACQ36), .groups = "drop")
print(acq_tab)
w_acq <- oneway.test(ACQ36 ~ country, data = dat, var.equal = FALSE)
cat(sprintf("Welch ANOVA ACQ36: F(%.1f, %.1f) = %.2f, p = %.3g\n",
            w_acq$parameter[1], w_acq$parameter[2], w_acq$statistic, w_acq$p.value))

# Subscale Cronbach's alpha & corrected item-total r for NW items (keyed = 6 - raw)
cronbach <- function(X) {
  k <- ncol(X)
  (k / (k - 1)) * (1 - sum(apply(X, 2, var)) / var(rowSums(X)))
}
keyed <- dat[, items_12]
keyed[, nw_12] <- 6 - keyed[, nw_12]

fac_names <- c("Extraversion", "Agreeableness", "Conscientiousness")
rel_rows <- list()
for (g in countries) {
  sub <- keyed[dat$country == g, ]
  for (k in 1:3) {
    fi <- items_12[fac_12 == k]
    nw_it <- fi[4]
    a_full <- cronbach(sub[, fi])
    a_pos  <- cronbach(sub[, fi[1:3]])
    r_it   <- cor(sub[[nw_it]], rowSums(sub[, fi[1:3]]))
    rel_rows[[length(rel_rows) + 1]] <- data.frame(
      country = g, N = nrow(sub), Factor = fac_names[k],
      NW_Item = nw_it, alpha_4item = a_full, alpha_3pos = a_pos,
      r_it_NW = r_it, flag_lt20 = r_it < 0.20,
      stringsAsFactors = FALSE
    )
  }
}
rel_df <- bind_rows(rel_rows)
write.csv(rel_df, "empirical/BIG5_empirical_reliability.csv", row.names = FALSE)
cat("\n=== RELIABILITY & NW ITEM-TOTAL r BY COUNTRY ===\n")
print(rel_df, row.names = FALSE)

# Build lavaan syntax (raw un-reversed items!)
build_syn <- function(items, fac, ri = FALSE) {
  lines <- sapply(unique(fac), function(k) {
    fi <- items[fac == k]
    paste0("F", k, " =~ start(0.7)*", fi[1], " + ", paste(fi[-1], collapse = " + "))
  })
  syn <- paste(lines, collapse = "\n")
  if (ri) {
    syn <- paste0(syn, "\nRI =~ ", paste0("1*", items, collapse = " + "),
                  "\nRI ~~ NA*RI\n",
                  paste0("RI ~~ 0*F", unique(fac), collapse = "\n"))
  }
  syn
}

run_emp_strategy <- function(label, items, fac, ri, est, nw_items, max_free = 4) {
  is_ord <- est == "WLSMV"
  syn <- build_syn(items, fac, ri = ri)
  d_sub <- dat[, c("country", items)]
  fit_fn <- function(eq, gp = character(0)) {
    if (is_ord) {
      suppressWarnings(cfa(syn, data = d_sub, group = "country", group.label = countries,
                           ordered = items, estimator = "WLSMV", std.lv = TRUE,
                           group.equal = eq, group.partial = gp))
    } else {
      suppressWarnings(cfa(syn, data = d_sub, group = "country", group.label = countries,
                           estimator = "MLR", std.lv = TRUE,
                           group.equal = eq, group.partial = gp))
    }
  }
  fc  <- fit_fn(NULL)
  fmt <- fit_fn(if (is_ord) c("thresholds", "loadings") else "loadings")
  fs  <- fit_fn(if (is_ord) c("thresholds", "loadings", "intercepts") else c("loadings", "intercepts"))

  cat(sprintf("  [%s | %s] converged: c=%s m=%s s=%s\n", est, label,
              lavInspect(fc,"converged"), lavInspect(fmt,"converged"), lavInspect(fs,"converged")))

  fm_vec <- function(f) {
    if (is.null(f) || !lavInspect(f, "converged")) {
      return(c(chisq = NA_real_, df = NA_real_, cfi = NA_real_, rmsea = NA_real_, srmr = NA_real_))
    }
    v <- fitMeasures(f, c("chisq.scaled", "df.scaled", "cfi.scaled", "rmsea.scaled", "srmr"))
    c(chisq = unname(v[1]), df = unname(v[2]), cfi = unname(v[3]), rmsea = unname(v[4]), srmr = unname(v[5]))
  }
  c_ <- fm_vec(fc); m_ <- fm_vec(fmt); s_ <- fm_vec(fs)

  # Sequential partial scalar search (under WLSMV, frees item~1 if |t1..t4 fails to converge)
  freed <- character(0)
  f_ps <- fs
  eq_s <- if (is_ord) c("thresholds", "loadings", "intercepts") else c("loadings", "intercepts")
  if (!any(is.na(m_))) {
    repeat {
      if (length(freed) > 0) {
        if (is_ord) {
          gp_t <- unlist(lapply(freed, function(it) paste0(it, "|t", 1:4)))
          cand_fit <- fit_fn(eq_s, gp_t)
          if (is.null(cand_fit) || !lavInspect(cand_fit, "converged")) {
            cand_fit <- fit_fn(eq_s, paste0(freed, "~1"))
          }
          f_ps <- cand_fit
        } else {
          f_ps <- fit_fn(eq_s, paste0(freed, "~1"))
        }
      }
      if (is.null(f_ps) || !lavInspect(f_ps, "converged")) break
      v_ps <- fm_vec(f_ps)
      ok <- (v_ps["cfi"] - m_["cfi"]) >= -.010 && (v_ps["rmsea"] - m_["rmsea"]) <= .015
      if (isTRUE(ok) || length(freed) >= max_free) break
      st <- tryCatch(lavTestScore(f_ps)$uni, error = function(e) NULL)
      if (is.null(st) || nrow(st) == 0) break
      pt <- parTable(f_ps)
      st$par <- sapply(st$lhs, function(pl) { r <- pt[pt$plabel == pl, ][1, ]; paste0(r$lhs, r$op, r$rhs) })
      if (is_ord) {
        st <- st[grepl("[|]t[1-4]$", st$par), , drop = FALSE]
        st$item <- sub("[|]t[1-4]$", "", st$par)
      } else {
        st <- st[grepl("~1$", st$par) & !grepl("^(F|RI)", st$par), , drop = FALSE]
        st$item <- sub("~1$", "", st$par)
      }
      if (nrow(st) == 0) break
      agg <- aggregate(X2 ~ item, data = st, FUN = sum)
      agg <- agg[!(agg$item %in% freed), , drop = FALSE]
      rem_per_fac <- sapply(unique(fac), function(k) sum(!(items[fac == k] %in% freed)))
      names(rem_per_fac) <- as.character(unique(fac))
      agg <- agg[rem_per_fac[as.character(fac[match(agg$item, items)])] >= 2, , drop = FALSE]
      if (nrow(agg) == 0) break
      freed <- c(freed, agg$item[which.max(agg$X2)])
    }
  }
  ps_ <- fm_vec(f_ps)
  if (is.null(f_ps) || !lavInspect(f_ps, "converged")) f_ps <- fs

  # Latent means (G2 = GB, G3 = IN; G1 = US fixed to 0) & RI stats
  pe <- if (!is.null(f_ps) && lavInspect(f_ps, "converged")) parameterEstimates(f_ps) else data.frame()
  get_m <- function(lat, g) {
    if (nrow(pe) == 0) return(c(est = NA_real_, se = NA_real_, lo = NA_real_, hi = NA_real_, p = NA_real_))
    r <- pe[pe$lhs == lat & pe$op == "~1" & pe$group == g, ]
    if (nrow(r) == 0) c(est = NA_real_, se = NA_real_, lo = NA_real_, hi = NA_real_, p = NA_real_)
    else c(est = r$est[1], se = r$se[1], lo = r$ci.lower[1], hi = r$ci.upper[1], p = r$pvalue[1])
  }
  get_ri_var <- function(g) {
    if (nrow(pe) == 0) return(NA_real_)
    r <- pe[pe$lhs == "RI" & pe$op == "~~" & pe$rhs == "RI" & pe$group == g, ]
    if (nrow(r) == 0) NA_real_ else r$est[1]
  }
  max_r <- if (!is.null(fc) && lavInspect(fc, "converged")) {
    cl <- lavInspect(fc, "cor.lv")
    max(sapply(cl, function(m) {
      m <- m[grepl("^F", rownames(m)), grepl("^F", colnames(m)), drop = FALSE]
      max(abs(m[upper.tri(m)]))
    }))
  } else NA_real_

  # Also extract full-scalar latent means for clean comparison
  pe_s <- if (!is.null(fs) && lavInspect(fs, "converged")) parameterEstimates(fs) else data.frame()
  get_ms <- function(lat, g) {
    if (nrow(pe_s) == 0) return(NA_real_)
    r <- pe_s[pe_s$lhs == lat & pe_s$op == "~1" & pe_s$group == g, ]
    if (nrow(r) == 0) NA_real_ else r$est[1]
  }

  out_rows <- lapply(c("F1","F2","F3"), function(fn) {
    m_gb <- get_m(fn, 2); m_in <- get_m(fn, 3)
    data.frame(
      Estimator = est, Strategy = label, Factor = fn,
      Factor_Name = fac_names[as.integer(sub("F", "", fn))],
      adm_conf = isTRUE(suppressWarnings(lavInspect(fc, "post.check"))),
      max_r = max_r,
      CFI_conf = c_["cfi"], RMSEA_conf = c_["rmsea"], SRMR_conf = c_["srmr"],
      CFI_met = m_["cfi"], RMSEA_met = m_["rmsea"],
      dCFI_met = m_["cfi"] - c_["cfi"], dRMSEA_met = m_["rmsea"] - c_["rmsea"],
      CFI_sca = s_["cfi"], RMSEA_sca = s_["rmsea"],
      dCFI_sca = s_["cfi"] - m_["cfi"], dRMSEA_sca = s_["rmsea"] - m_["rmsea"],
      n_freed = length(freed),
      freed_items = if (length(freed)) paste(freed, collapse = ", ") else "none",
      n_nw_freed = sum(freed %in% nw_items),
      CFI_ps = ps_["cfi"], RMSEA_ps = ps_["rmsea"],
      dCFI_ps = ps_["cfi"] - m_["cfi"], dRMSEA_ps = ps_["rmsea"] - m_["rmsea"],
      GB_scalar = get_ms(fn, 2), IN_scalar = get_ms(fn, 3),
      GB_est = m_gb["est"], GB_lo = m_gb["lo"], GB_hi = m_gb["hi"], GB_p = m_gb["p"],
      IN_est = m_in["est"], IN_lo = m_in["lo"], IN_hi = m_in["hi"], IN_p = m_in["p"],
      RI_var_US = if (ri) get_ri_var(1) else NA_real_,
      RI_var_GB = if (ri) get_ri_var(2) else NA_real_,
      RI_var_IN = if (ri) get_ri_var(3) else NA_real_,
      RI_mean_GB = if (ri) get_m("RI", 2)["est"] else NA_real_,
      RI_mean_IN = if (ri) get_m("RI", 3)["est"] else NA_real_,
      stringsAsFactors = FALSE
    )
  })
  bind_rows(out_rows)
}

res_list <- list()
for (est in c("MLR", "WLSMV")) {
  res_list[[length(res_list)+1]] <- run_emp_strategy("S1: Naive",     items_12, fac_12, FALSE, est, nw_12)
  res_list[[length(res_list)+1]] <- run_emp_strategy("S2: Delete NW", pos_9,    fac_9,  FALSE, est, character(0))
  res_list[[length(res_list)+1]] <- run_emp_strategy("S3: RI-MG-CFA", items_12, fac_12, TRUE,  est, nw_12)
}
emp_df <- bind_rows(res_list)
write.csv(emp_df, "empirical/BIG5_empirical_fit_and_means.csv", row.names = FALSE)

cat("\n=== FIT SUMMARY (1 ROW PER ESTIMATOR x STRATEGY) ===\n")
fit_sum <- emp_df %>% filter(Factor == "F1") %>%
  select(Estimator, Strategy, max_r, CFI_conf, RMSEA_conf, dCFI_met, dCFI_sca,
         n_freed, freed_items, n_nw_freed, CFI_ps, RI_var_US, RI_var_GB, RI_var_IN, RI_mean_GB, RI_mean_IN)
print(fit_sum, row.names = FALSE)

cat("\n=== LATENT MEAN DIFFERENCES (vs. US = 0) ===\n")
print(emp_df %>% select(Estimator, Strategy, Factor_Name, GB_est, IN_est, IN_lo, IN_hi), row.names = FALSE)

# Save concise markdown summary
md <- c(
  "# Empirical Illustration: OpenPsychometrics IPIP Big Five (US, GB, India)",
  "",
  sprintf("- Scale: 3 factors (Extraversion, Agreeableness, Conscientiousness), 4 items/factor (first 3 positive + first 1 reverse in official IPIP order): `%s`", paste(items_12, collapse = ", ")),
  sprintf("- Sample (listwise valid 1..5 across all 50 items): US = %d, GB = %d, IN = %d (total *N* = %d)",
          acq_tab$N[1], acq_tab$N[2], acq_tab$N[3], sum(acq_tab$N)),
  sprintf("- Balanced 36-item ACQ index (midpoint = 3.00): US = %.3f (SD = %.3f), GB = %.3f (SD = %.3f), IN = %.3f (SD = %.3f); Welch *F*(%.1f, %.1f) = %.2f, *p* = %.3g",
          acq_tab$ACQ_M[1], acq_tab$ACQ_SD[1], acq_tab$ACQ_M[2], acq_tab$ACQ_SD[2],
          acq_tab$ACQ_M[3], acq_tab$ACQ_SD[3], w_acq$parameter[1], w_acq$parameter[2],
          w_acq$statistic, w_acq$p.value),
  "",
  "## Reliability & Reverse-Item Corrected Item-Total Correlations",
  knitr::kable(rel_df %>% mutate(across(c(alpha_4item, alpha_3pos, r_it_NW), ~ sprintf("%.3f", .x))), format = "markdown"),
  "",
  "## Invariance Fit, Partial Scalar Search, and RI Estimates",
  knitr::kable(fit_sum %>% mutate(across(where(is.numeric), ~ sprintf("%.3f", .x))), format = "markdown"),
  "",
  "## Latent Mean Differences (Ref: US = 0, Partial Scalar Model)",
  knitr::kable(emp_df %>% select(Estimator, Strategy, Factor_Name, GB_est, IN_est, IN_lo, IN_hi) %>%
                 mutate(across(where(is.numeric), ~ sprintf("%.3f", .x))), format = "markdown")
)
writeLines(md, "empirical/BIG5_empirical_summary.md")

# =====================================================================
# FIGURE 5: Empirical Big Five Illustration (MLR, with WLSMV noted)
# =====================================================================
strat_cols <- c("S1: Naive" = "#D55E00", "S2: Delete NW" = "#0072B2", "S3: RI-MG-CFA" = "#009E73")
base_theme <- theme_minimal(base_size = 10.2) +
  theme(panel.grid.minor = element_blank(),
        strip.text = element_text(face = "bold", size = 9.5),
        plot.title = element_text(face = "bold", size = 11.2),
        plot.subtitle = element_text(size = 8.8, color = "grey30"),
        legend.position = "bottom",
        axis.title = element_text(face = "bold", size = 9.2))

# Panel A: Balanced ACQ index & RI variance by country
p5a_dat <- acq_tab %>%
  left_join(data.frame(
    country = factor(countries, levels = countries),
    RI_var = as.numeric(emp_df %>% filter(Estimator == "MLR", Strategy == "S3: RI-MG-CFA", Factor == "F1") %>%
                          select(RI_var_US, RI_var_GB, RI_var_IN))
  ), by = "country") %>%
  pivot_longer(c(ACQ_M, RI_var), names_to = "Metric", values_to = "Value") %>%
  mutate(Metric = recode(Metric,
                         ACQ_M = "Balanced ACQ Index (1\u20135)",
                         RI_var = "RI Factor Variance (MLR)"))

p5a <- ggplot(p5a_dat, aes(x = country, y = Value, fill = country)) +
  geom_col(width = 0.62, show.legend = FALSE) +
  geom_text(aes(label = sprintf("%.3f", Value)), vjust = -0.35, size = 3.0, fontface = "bold") +
  facet_wrap(~ Metric, scales = "free_y", ncol = 1) +
  scale_fill_manual(values = c(US = "#56B4E9", GB = "#0072B2", IN = "#D55E00")) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.18))) +
  labs(title = "A. Country Acquiescence", x = NULL, y = NULL) +
  base_theme

# Panel B: Configural CFI & delta-CFI (Scalar - Metric) across strategies & estimators
p5b_dat <- emp_df %>% filter(Factor == "F1") %>%
  select(Estimator, Strategy, CFI_conf, dCFI_sca) %>%
  pivot_longer(c(CFI_conf, dCFI_sca), names_to = "Metric", values_to = "Value") %>%
  mutate(Metric = recode(Metric,
                         CFI_conf = "Configural CFI",
                         dCFI_sca = "\u0394CFI (Scalar \u2212 Metric)"))

p5b <- ggplot(p5b_dat, aes(x = Strategy, y = Value, fill = Strategy)) +
  geom_col(width = 0.68, show.legend = FALSE) +
  geom_text(aes(label = sprintf("%.3f", Value), vjust = ifelse(Value >= 0, -0.3, 1.25)),
            size = 2.6, fontface = "bold") +
  facet_grid(Metric ~ Estimator, scales = "free_y") +
  scale_fill_manual(values = strat_cols) +
  scale_y_continuous(expand = expansion(mult = c(0.18, 0.22))) +
  labs(title = "B. Invariance Fit (MLR vs. WLSMV)", x = NULL, y = NULL, fill = "Strategy") +
  base_theme +
  theme(axis.text.x = element_text(angle = 20, hjust = 1, size = 8.2))

# Panel C: Latent mean differences (IN vs US) across strategies (MLR & WLSMV)
p5c_dat <- emp_df %>%
  mutate(Factor_Name = factor(Factor_Name, levels = fac_names))

pd <- position_dodge(width = 0.55)
p5c <- ggplot(p5c_dat, aes(x = Factor_Name, y = IN_est, ymin = IN_lo, ymax = IN_hi,
                           color = Strategy, shape = Strategy)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey45") +
  geom_pointrange(position = pd, size = 0.55, linewidth = 0.65) +
  facet_wrap(~ Estimator, ncol = 1) +
  scale_color_manual(values = strat_cols) +
  labs(title = "C. India \u2212 US Latent Mean (95% CI)", x = NULL, y = "Standardized Difference") +
  base_theme +
  theme(axis.text.x = element_text(angle = 15, hjust = 1, size = 8.5))

fig5 <- (p5a | p5b | p5c) + plot_layout(widths = c(0.8, 1.2, 1.1), guides = "collect") +
  plot_annotation(
    title = "Figure 5. Empirical Illustration: IPIP Big Five Short 3-Factor Scale (US, GB, and India)",
    subtitle = sprintf("N = %s (US = %d, GB = %d, IN = %d); first 3 positive + first 1 reverse-worded item per factor (E, A, C).",
                       format(sum(acq_tab$N), big.mark = ","), acq_tab$N[1], acq_tab$N[2], acq_tab$N[3]),
    theme = theme(plot.title = element_text(face = "bold", size = 12.2),
                  plot.subtitle = element_text(size = 9.0, color = "grey30"))
  ) & theme(legend.position = "bottom")

ggsave("figures/Fig5_Empirical_BIG5_Illustration.png", fig5, width = 13.0, height = 5.9, dpi = 300, bg = "white")
if (capabilities("aqua")) {
  quartz(type = "pdf", file = "figures/Fig5_Empirical_BIG5_Illustration.pdf", width = 13.0, height = 5.9)
  print(fig5)
  dev.off()
} else {
  ggsave("figures/Fig5_Empirical_BIG5_Illustration.pdf", fig5, width = 13.0, height = 5.9, bg = "white")
}
cat("\nSaved BIG5 empirical CSVs, summary MD, and Fig5.\n")
