# =====================================================================
# Empirical Illustration: OpenPsychometrics IPIP Big Five (BIG5.zip)
# Countries: US, GB, IN (public, anonymized, 5-point Likert, no IRB needed)
# Scale: 3 factors (E, A, C) x J=4 items (first 3 positive + first 1 NW
#        in official IPIP item order -> zero cherry-picking!)
#   E: E1(+), E3(+), E5(+), E2(-)
#   A: A2(+), A4(+), A6(+), A1(-)
#   C: C1(+), C3(+), C5(+), C2(-)
# External ACQ Index: 24 strictly non-overlapping items (12 domain-matched pairs)
# Strategies: S1 (Naive MG-CFA), S2 (Delete NW), S3 (RI-MG-CFA, fixed unit),
#             S4 (Keying-Specific RI-MG-CFA, free a_nw equal across groups)
# Estimators: MLR & WLSMV (Wu & Estabrook, 2016 delta parameterization;
#             strictly nested item~1 partial-scalar search)
# Samples: Full sample (N = 11,747) + Balanced US subsample (N = 4,494)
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

# Short 3-factor, 12-item scale (first 3 positive + first 1 reverse per domain)
items_12 <- c("E1","E3","E5","E2",  "A2","A4","A6","A1",  "C1","C3","C5","C2")
fac_12   <- rep(1:3, each = 4)
nw_12    <- c("E2","A1","C2")
pos_9    <- setdiff(items_12, nw_12)
fac_9    <- rep(1:3, each = 3)

# Strictly non-overlapping 24-item external balanced ACQ index (12 domain-matched pairs)
ext_pos24 <- c("E7","E9", "A8","A10", "C7","C9","C10", "N1","N3", "O1","O3","O5")
ext_neg24 <- c("E4","E6", "A3","A5",  "C4","C6","C8",  "N2","N4", "O2","O4","O6")
ext_24    <- c(ext_pos24, ext_neg24)

stopifnot(
  length(ext_pos24) == 12L,
  length(ext_neg24) == 12L,
  all(ext_pos24 %in% pos_all),
  all(ext_neg24 %in% neg_all),
  length(intersect(ext_pos24, ext_neg24)) == 0L,
  length(intersect(ext_24, items_12)) == 0L
)

# Keep rows with valid 1..5 on all 50 items (listwise; removes 0=missed)
valid_mat <- dat[, all50]
keep <- apply(valid_mat, 1, function(r) all(r %in% 1:5))
dat <- dat[keep, ]
dat$country <- factor(dat$country, levels = countries)
cat("Cleaned N by country:\n"); print(table(dat$country))

# Strictly external 24-item balanced ACQ index (12 pos + 12 neg raw items; midpoint = 3.00)
dat$ACQ24 <- rowMeans(dat[, ext_24])
w_acq <- oneway.test(ACQ24 ~ country, data = dat, var.equal = FALSE)
acq_tab <- dat %>%
  group_by(country) %>%
  summarise(
    N      = n(),
    ACQ_M  = mean(ACQ24),
    ACQ_SD = sd(ACQ24),
    .groups = "drop"
  ) %>%
  mutate(
    Welch_F   = unname(w_acq$statistic),
    Welch_df1 = unname(w_acq$parameter[1]),
    Welch_df2 = unname(w_acq$parameter[2]),
    Welch_p   = w_acq$p.value
  )
write.csv(acq_tab, "empirical/BIG5_empirical_acq_index.csv", row.names = FALSE)
cat("\n=== STRICTLY EXTERNAL 24-ITEM BALANCED ACQ INDEX ===\n")
print(as.data.frame(acq_tab), row.names = FALSE)
cat(sprintf("Welch ANOVA ACQ24 (0 overlap with items_12): F(%.1f, %.1f) = %.2f, p = %.3g\n",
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
build_syn <- function(items, fac, ri_mode = c("none", "fixed", "keying"), nw_items = character(0)) {
  ri_mode <- match.arg(ri_mode)
  lines <- sapply(unique(fac), function(k) {
    fi <- items[fac == k]
    paste0("F", k, " =~ start(0.7)*", fi[1], " + ", paste(fi[-1], collapse = " + "))
  })
  syn <- paste(lines, collapse = "\n")
  if (ri_mode == "fixed") {
    syn <- paste0(syn, "\nRI =~ ", paste0("1*", items, collapse = " + "),
                  "\nRI ~~ NA*RI\n",
                  paste0("RI ~~ 0*F", unique(fac), collapse = "\n"))
  } else if (ri_mode == "keying") {
    pos_it <- setdiff(items, nw_items)
    syn <- paste0(syn, "\nRI =~ ",
                  paste0("1*", pos_it, collapse = " + "), " + ",
                  paste0("c(anw,anw,anw)*", nw_items, collapse = " + "),
                  "\nRI ~~ NA*RI\n",
                  paste0("RI ~~ 0*F", unique(fac), collapse = "\n"))
  }
  syn
}

run_emp_strategy <- function(data_df, label, items, fac, ri_mode, est, nw_items, max_free = 4) {
  is_ord <- est == "WLSMV"
  has_ri <- ri_mode != "none"
  syn <- build_syn(items, fac, ri_mode = ri_mode, nw_items = nw_items)
  d_sub <- data_df[, c("country", items)]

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

  eq_m <- if (is_ord) c("thresholds", "loadings") else "loadings"
  eq_s <- if (is_ord) c("thresholds", "loadings", "intercepts") else c("loadings", "intercepts")

  fc  <- fit_fn(NULL)
  fmt <- fit_fn(eq_m)
  fs  <- fit_fn(eq_s)

  conv_c <- isTRUE(!is.null(fc)  && lavInspect(fc,  "converged"))
  conv_m <- isTRUE(!is.null(fmt) && lavInspect(fmt, "converged"))
  conv_s <- isTRUE(!is.null(fs)  && lavInspect(fs,  "converged"))

  fm_vec <- function(f) {
    if (is.null(f) || !lavInspect(f, "converged")) {
      return(c(chisq = NA_real_, df = NA_real_, cfi = NA_real_, rmsea = NA_real_, srmr = NA_real_))
    }
    v <- fitMeasures(f, c("chisq.scaled", "df.scaled", "cfi.scaled", "rmsea.scaled", "srmr"))
    c(chisq = unname(v[1]), df = unname(v[2]), cfi = unname(v[3]), rmsea = unname(v[4]), srmr = unname(v[5]))
  }
  c_ <- fm_vec(fc); m_ <- fm_vec(fmt); s_ <- fm_vec(fs)

  # Strictly nested sequential partial-scalar search:
  # - Under MLR: ranks candidate items by item~1 lavTestScore X2, frees item~1.
  # - Under WLSMV (Wu & Estabrook, 2016 delta parameterization): ranks candidate
  #   items by summed threshold lavTestScore X2 (y|t1..t4) and directly frees
  #   paste0(freed, "~1"), strictly nested between metric and scalar (df = df_sca - 2*k).
  freed <- character(0)
  f_ps <- fs
  if (!any(is.na(m_)) && conv_s) {
    repeat {
      if (length(freed) > 0) {
        f_ps <- fit_fn(eq_s, paste0(freed, "~1"))
      }
      if (is.null(f_ps) || !lavInspect(f_ps, "converged")) break
      v_ps <- fm_vec(f_ps)
      if (length(freed) > 0) {
        stopifnot(round(v_ps["df"]) == round(s_["df"]) - 2L * length(freed))
      }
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
  conv_ps <- isTRUE(!is.null(f_ps) && lavInspect(f_ps, "converged"))
  ps_ <- fm_vec(f_ps)

  cat(sprintf("  [%s | %-22s] conv: c=%s m=%s s=%s ps=%s | df: %d/%d/%d/%d | freed=%s\n",
              est, label, conv_c, conv_m, conv_s, conv_ps,
              round(c_["df"]), round(m_["df"]), round(s_["df"]), round(ps_["df"]),
              if (length(freed)) paste(freed, collapse = ",") else "none"))

  # Parameter extraction from partial-scalar (f_ps) and full-scalar (fs)
  pe   <- if (conv_ps) parameterEstimates(f_ps) else data.frame()
  pe_s <- if (conv_s)  parameterEstimates(fs)   else data.frame()

  get_m <- function(pe_tab, lat, g) {
    if (nrow(pe_tab) == 0) return(c(est = NA_real_, se = NA_real_, lo = NA_real_, hi = NA_real_, p = NA_real_))
    r <- pe_tab[pe_tab$lhs == lat & pe_tab$op == "~1" & pe_tab$group == g, ]
    if (nrow(r) == 0) c(est = NA_real_, se = NA_real_, lo = NA_real_, hi = NA_real_, p = NA_real_)
    else c(est = r$est[1], se = r$se[1], lo = r$ci.lower[1], hi = r$ci.upper[1], p = r$pvalue[1])
  }
  get_ri_var <- function(pe_tab, g) {
    if (nrow(pe_tab) == 0) return(NA_real_)
    r <- pe_tab[pe_tab$lhs == "RI" & pe_tab$op == "~~" & pe_tab$rhs == "RI" & pe_tab$group == g, ]
    if (nrow(r) == 0) NA_real_ else r$est[1]
  }
  get_anw <- function(pe_tab) {
    if (ri_mode != "keying" || nrow(pe_tab) == 0) return(c(est = NA_real_, se = NA_real_, p = NA_real_))
    r <- pe_tab[pe_tab$label == "anw", ]
    if (nrow(r) == 0) c(est = NA_real_, se = NA_real_, p = NA_real_)
    else c(est = r$est[1], se = r$se[1], p = r$pvalue[1])
  }

  max_r <- if (conv_c) {
    cl <- lavInspect(fc, "cor.lv")
    max(sapply(cl, function(m) {
      m <- m[grepl("^F", rownames(m)), grepl("^F", colnames(m)), drop = FALSE]
      max(abs(m[upper.tri(m)]))
    }))
  } else NA_real_

  anw_ps <- get_anw(pe)
  anw_sc <- get_anw(pe_s)
  ri_m_gb_sc <- if (has_ri) unname(get_m(pe_s, "RI", 2)["est"]) else NA_real_
  ri_m_in_sc <- if (has_ri) unname(get_m(pe_s, "RI", 3)["est"]) else NA_real_
  ri_m_gb_ps <- if (has_ri) unname(get_m(pe,   "RI", 2)["est"]) else NA_real_
  ri_m_in_ps <- if (has_ri) unname(get_m(pe,   "RI", 3)["est"]) else NA_real_

  out_rows <- lapply(c("F1","F2","F3"), function(fn) {
    m_gb <- get_m(pe, fn, 2)
    m_in <- get_m(pe, fn, 3)
    ms_gb <- get_m(pe_s, fn, 2)
    ms_in <- get_m(pe_s, fn, 3)
    data.frame(
      Estimator = est,
      Strategy  = label,
      Factor    = fn,
      Factor_Name = fac_names[as.integer(sub("F", "", fn))],
      conv_conf = conv_c, conv_met = conv_m, conv_sca = conv_s, conv_ps = conv_ps,
      adm_conf  = isTRUE(suppressWarnings(lavInspect(fc,   "post.check"))),
      adm_met   = isTRUE(suppressWarnings(lavInspect(fmt,  "post.check"))),
      adm_sca   = isTRUE(suppressWarnings(lavInspect(fs,   "post.check"))),
      adm_ps    = isTRUE(suppressWarnings(lavInspect(f_ps, "post.check"))),
      max_r     = unname(max_r),
      df_conf   = unname(c_["df"]),
      df_met    = unname(m_["df"]),
      df_sca    = unname(s_["df"]),
      df_ps     = unname(ps_["df"]),
      CFI_conf   = unname(c_["cfi"]),   RMSEA_conf = unname(c_["rmsea"]), SRMR_conf = unname(c_["srmr"]),
      CFI_met    = unname(m_["cfi"]),   RMSEA_met  = unname(m_["rmsea"]),
      dCFI_met   = unname(m_["cfi"] - c_["cfi"]),
      dRMSEA_met = unname(m_["rmsea"] - c_["rmsea"]),
      CFI_sca    = unname(s_["cfi"]),   RMSEA_sca  = unname(s_["rmsea"]),
      dCFI_sca   = unname(s_["cfi"] - m_["cfi"]),
      dRMSEA_sca = unname(s_["rmsea"] - m_["rmsea"]),
      n_freed     = length(freed),
      freed_items = if (length(freed)) paste(freed, collapse = ", ") else "none",
      n_nw_freed  = sum(freed %in% nw_items),
      CFI_ps     = unname(ps_["cfi"]),  RMSEA_ps   = unname(ps_["rmsea"]),
      dCFI_ps    = unname(ps_["cfi"] - m_["cfi"]),
      dRMSEA_ps  = unname(ps_["rmsea"] - m_["rmsea"]),
      GB_scalar  = unname(ms_gb["est"]), IN_scalar = unname(ms_in["est"]),
      GB_est     = unname(m_gb["est"]),  GB_lo = unname(m_gb["lo"]), GB_hi = unname(m_gb["hi"]), GB_p = unname(m_gb["p"]),
      IN_est     = unname(m_in["est"]),  IN_lo = unname(m_in["lo"]), IN_hi = unname(m_in["hi"]), IN_p = unname(m_in["p"]),
      anw_scalar = unname(anw_sc["est"]),
      anw_est    = unname(anw_ps["est"]),
      anw_se     = unname(anw_ps["se"]),
      anw_p      = unname(anw_ps["p"]),
      RI_var_US  = if (has_ri) unname(get_ri_var(pe, 1)) else NA_real_,
      RI_var_GB  = if (has_ri) unname(get_ri_var(pe, 2)) else NA_real_,
      RI_var_IN  = if (has_ri) unname(get_ri_var(pe, 3)) else NA_real_,
      RI_mean_GB_scalar = ri_m_gb_sc,
      RI_mean_IN_scalar = ri_m_in_sc,
      RI_mean_GB        = ri_m_gb_ps,
      RI_mean_IN        = ri_m_in_ps,
      stringsAsFactors  = FALSE
    )
  })
  bind_rows(out_rows)
}

run_all_strategies <- function(data_df, tag) {
  cat(sprintf("\n=== RUNNING S1-S4 (MLR & WLSMV): %s (N = %d) ===\n", tag, nrow(data_df)))
  res_list <- list()
  for (est in c("MLR", "WLSMV")) {
    res_list[[length(res_list)+1]] <- run_emp_strategy(data_df, "S1: Naive",              items_12, fac_12, "none",   est, nw_12)
    res_list[[length(res_list)+1]] <- run_emp_strategy(data_df, "S2: Delete NW",          pos_9,    fac_9,  "none",   est, character(0))
    res_list[[length(res_list)+1]] <- run_emp_strategy(data_df, "S3: RI-MG-CFA",          items_12, fac_12, "fixed",  est, nw_12)
    res_list[[length(res_list)+1]] <- run_emp_strategy(data_df, "S4: Keying-Specific RI", items_12, fac_12, "keying", est, nw_12)
  }
  out <- bind_rows(res_list)
  rownames(out) <- NULL
  # Verify 100% convergence across all stages and exact df(S4) == df(S3) - 1
  stopifnot(all(out$conv_conf), all(out$conv_met), all(out$conv_sca), all(out$conv_ps))
  for (est in c("MLR", "WLSMV")) {
    r3 <- out %>% filter(Estimator == est, Strategy == "S3: RI-MG-CFA", Factor == "F1")
    r4 <- out %>% filter(Estimator == est, Strategy == "S4: Keying-Specific RI", Factor == "F1")
    stopifnot(r4$df_conf == r3$df_conf - 1, r4$df_met == r3$df_met - 1, r4$df_sca == r3$df_sca - 1)
  }
  out
}

# 1. Full Sample (N = 11,747)
emp_df <- run_all_strategies(dat, "FULL SAMPLE")
write.csv(emp_df, "empirical/BIG5_empirical_fit_and_means.csv", row.names = FALSE)

# 2. Balanced-Subsample Sensitivity Check (US = 1,500, GB = 1,531, IN = 1,463; N = 4,494)
set.seed(2026)
us_sub_idx <- sample(which(dat$country == "US"), 1500)
dat_bal <- dat[sort(c(us_sub_idx, which(dat$country %in% c("GB", "IN")))), ]
dat_bal$country <- factor(dat_bal$country, levels = countries)
stopifnot(
  nrow(dat_bal) == 4494L,
  sum(dat_bal$country == "US") == 1500L,
  sum(dat_bal$country == "GB") == 1531L,
  sum(dat_bal$country == "IN") == 1463L
)
w_acq_bal <- oneway.test(ACQ24 ~ country, data = dat_bal, var.equal = FALSE)
acq_bal_tab <- dat_bal %>%
  group_by(country) %>%
  summarise(N = n(), ACQ_M = mean(ACQ24), ACQ_SD = sd(ACQ24), .groups = "drop")
cat("\n=== BALANCED SUBSAMPLE EXTERNAL 24-ITEM ACQ INDEX ===\n")
print(as.data.frame(acq_bal_tab), row.names = FALSE)
cat(sprintf("Balanced Welch ANOVA ACQ24: F(%.1f, %.1f) = %.2f, p = %.3g\n",
            w_acq_bal$parameter[1], w_acq_bal$parameter[2], w_acq_bal$statistic, w_acq_bal$p.value))

bal_df <- run_all_strategies(dat_bal, "BALANCED SUBSAMPLE")
write.csv(bal_df, "empirical/BIG5_empirical_balanced.csv", row.names = FALSE)

# Console summaries
fit_sum <- emp_df %>%
  filter(Factor == "F1") %>%
  select(Estimator, Strategy, adm_conf, adm_met, adm_sca, adm_ps, max_r, CFI_conf, RMSEA_conf,
         dCFI_met, dCFI_sca, n_freed, freed_items, n_nw_freed, CFI_ps,
         anw_est, anw_se, RI_var_US, RI_var_GB, RI_var_IN,
         RI_mean_GB_scalar, RI_mean_IN_scalar, RI_mean_GB, RI_mean_IN)
rownames(fit_sum) <- NULL

bal_fit_sum <- bal_df %>%
  filter(Factor == "F1") %>%
  select(Estimator, Strategy, adm_conf, adm_met, adm_sca, adm_ps, max_r, CFI_conf, RMSEA_conf,
         dCFI_met, dCFI_sca, n_freed, freed_items, n_nw_freed, CFI_ps,
         anw_est, anw_se, RI_var_US, RI_var_GB, RI_var_IN,
         RI_mean_GB_scalar, RI_mean_IN_scalar, RI_mean_GB, RI_mean_IN)
rownames(bal_fit_sum) <- NULL

cat("\n=== FULL SAMPLE FIT, PARTIAL SEARCH & RI ESTIMATES ===\n")
print(fit_sum, row.names = FALSE)
cat("\n=== FULL SAMPLE LATENT MEAN DIFFERENCES (vs. US = 0) ===\n")
print(emp_df %>% select(Estimator, Strategy, Factor_Name, GB_scalar, IN_scalar, GB_est, IN_est, IN_lo, IN_hi, IN_p), row.names = FALSE)

cat("\n=== BALANCED SUBSAMPLE FIT, PARTIAL SEARCH & RI ESTIMATES ===\n")
print(bal_fit_sum, row.names = FALSE)
cat("\n=== BALANCED SUBSAMPLE LATENT MEAN DIFFERENCES (vs. US = 0) ===\n")
print(bal_df %>% select(Estimator, Strategy, Factor_Name, GB_scalar, IN_scalar, GB_est, IN_est, IN_lo, IN_hi, IN_p), row.names = FALSE)

# Save clean markdown summary
fmt3 <- function(x) ifelse(is.na(x), "NA", sprintf("%.3f", x))
md <- c(
  "# Empirical Illustration: OpenPsychometrics IPIP Big Five (US, GB, India)",
  "",
  sprintf("- Scale: 3 factors (Extraversion, Agreeableness, Conscientiousness), 4 items/factor (first 3 positive + first 1 reverse in official IPIP order): `%s`", paste(items_12, collapse = ", ")),
  sprintf("- Full sample (listwise valid 1..5 across all 50 items): US = %d, GB = %d, IN = %d (total *N* = %d)",
          acq_tab$N[1], acq_tab$N[2], acq_tab$N[3], sum(acq_tab$N)),
  sprintf("- Strictly external 24-item balanced ACQ index (12 domain-matched pairs, 0 overlap with modeled `items_12`, midpoint = 3.00): US = %.3f (SD = %.3f), GB = %.3f (SD = %.3f), IN = %.3f (SD = %.3f); Welch *F*(%.1f, %.1f) = %.2f, *p* = %.3g",
          acq_tab$ACQ_M[1], acq_tab$ACQ_SD[1], acq_tab$ACQ_M[2], acq_tab$ACQ_SD[2],
          acq_tab$ACQ_M[3], acq_tab$ACQ_SD[3], w_acq$parameter[1], w_acq$parameter[2],
          w_acq$statistic, w_acq$p.value),
  sprintf("- Balanced subsample sensitivity check (`set.seed(2026)`, US = %d, GB = %d, IN = %d, *N* = %d): ACQ24 US = %.3f (SD = %.3f), GB = %.3f (SD = %.3f), IN = %.3f (SD = %.3f); Welch *F*(%.1f, %.1f) = %.2f, *p* = %.3g",
          acq_bal_tab$N[1], acq_bal_tab$N[2], acq_bal_tab$N[3], sum(acq_bal_tab$N),
          acq_bal_tab$ACQ_M[1], acq_bal_tab$ACQ_SD[1], acq_bal_tab$ACQ_M[2], acq_bal_tab$ACQ_SD[2],
          acq_bal_tab$ACQ_M[3], acq_bal_tab$ACQ_SD[3], w_acq_bal$parameter[1], w_acq_bal$parameter[2],
          w_acq_bal$statistic, w_acq_bal$p.value),
  "- Partial-scalar search: strictly nested `item~1` freeing under BOTH MLR and WLSMV (Wu & Estabrook, 2016 delta parameterization; 100% convergence across all 8 full-sample and 8 balanced models, zero fallback).",
  "",
  "## Reliability & Reverse-Item Corrected Item-Total Correlations (Full Sample)",
  knitr::kable(rel_df %>% mutate(across(c(alpha_4item, alpha_3pos, r_it_NW), fmt3)), format = "markdown", row.names = FALSE),
  "",
  "## Full Sample: Invariance Fit, Partial Scalar Search, and RI Estimates (S1-S4)",
  knitr::kable(fit_sum %>% mutate(across(where(is.numeric) & !any_of(c("n_freed", "n_nw_freed")), fmt3)), format = "markdown", row.names = FALSE),
  "",
  "## Full Sample: Latent Mean Differences (Ref: US = 0, Full-Scalar & Partial-Scalar)",
  knitr::kable(emp_df %>%
                 select(Estimator, Strategy, Factor_Name, GB_scalar, IN_scalar, GB_est, IN_est, IN_lo, IN_hi, IN_p) %>%
                 mutate(across(c(GB_scalar, IN_scalar, GB_est, IN_est, IN_lo, IN_hi), fmt3),
                        IN_p = sprintf("%.3g", IN_p)),
               format = "markdown", row.names = FALSE),
  "",
  "## Balanced Subsample (N = 4,494): Invariance Fit, Partial Scalar Search, and RI Estimates (S1-S4)",
  knitr::kable(bal_fit_sum %>% mutate(across(where(is.numeric) & !any_of(c("n_freed", "n_nw_freed")), fmt3)), format = "markdown", row.names = FALSE),
  "",
  "## Balanced Subsample (N = 4,494): Latent Mean Differences (Ref: US = 0, Full-Scalar & Partial-Scalar)",
  knitr::kable(bal_df %>%
                 select(Estimator, Strategy, Factor_Name, GB_scalar, IN_scalar, GB_est, IN_est, IN_lo, IN_hi, IN_p) %>%
                 mutate(across(c(GB_scalar, IN_scalar, GB_est, IN_est, IN_lo, IN_hi), fmt3),
                        IN_p = sprintf("%.3g", IN_p)),
               format = "markdown", row.names = FALSE)
)
writeLines(md, "empirical/BIG5_empirical_summary.md")

# =====================================================================
# FIGURE 5: Empirical Big Five Illustration (S1-S4, MLR & WLSMV)
# =====================================================================
strat_levels <- c("S1: Naive", "S2: Delete NW", "S3: RI-MG-CFA", "S4: Keying-Specific RI")
strat_short  <- c("S1: Naive" = "S1", "S2: Delete NW" = "S2",
                  "S3: RI-MG-CFA" = "S3", "S4: Keying-Specific RI" = "S4")
strat_cols <- c(
  "S1: Naive"              = "#D55E00",
  "S2: Delete NW"          = "#0072B2",
  "S3: RI-MG-CFA"          = "#009E73",
  "S4: Keying-Specific RI" = "#CC79A7"
)
strat_shps <- c(
  "S1: Naive"              = 16,
  "S2: Delete NW"          = 17,
  "S3: RI-MG-CFA"          = 15,
  "S4: Keying-Specific RI" = 18
)

base_theme <- theme_minimal(base_size = 10.2, base_family = "sans") +
  theme(
    panel.grid.minor = element_blank(),
    strip.text       = element_text(face = "bold", size = 9.2),
    plot.title       = element_text(face = "bold", size = 11.0),
    plot.subtitle    = element_text(size = 8.8, color = "grey30"),
    legend.position  = "bottom",
    legend.title     = element_text(face = "bold", size = 9.4),
    legend.text      = element_text(size = 9.2),
    axis.title       = element_text(face = "bold", size = 9.2)
  )

# Panel A: Strictly external 24-item ACQ index & RI variance (MLR S3) by country
ri_s3 <- emp_df %>%
  filter(Estimator == "MLR", Strategy == "S3: RI-MG-CFA", Factor == "F1")

p5a_dat <- acq_tab %>%
  select(country, ACQ_M) %>%
  left_join(data.frame(
    country = factor(countries, levels = countries),
    RI_var  = c(ri_s3$RI_var_US[1], ri_s3$RI_var_GB[1], ri_s3$RI_var_IN[1])
  ), by = "country") %>%
  pivot_longer(c(ACQ_M, RI_var), names_to = "Metric", values_to = "Value") %>%
  mutate(Metric = factor(
    recode(Metric,
           ACQ_M  = "External 24-Item ACQ Index (1\u20135)",
           RI_var = "RI Factor Variance (MLR S3)"),
    levels = c("External 24-Item ACQ Index (1\u20135)", "RI Factor Variance (MLR S3)")
  ))

p5a <- ggplot(p5a_dat, aes(x = country, y = Value, fill = country)) +
  geom_col(width = 0.60, show.legend = FALSE) +
  geom_text(aes(label = sprintf("%.3f", Value)), vjust = -0.35, size = 2.9, fontface = "bold") +
  facet_wrap(~ Metric, scales = "free_y", ncol = 1) +
  scale_fill_manual(values = c(US = "#56B4E9", GB = "#0072B2", IN = "#D55E00")) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.20))) +
  labs(title = "A. Country Acquiescence", x = NULL, y = NULL) +
  base_theme

# Panel B: Configural CFI & delta-CFI (Scalar - Metric) across S1-S4 & estimators
p5b_dat <- emp_df %>%
  filter(Factor == "F1") %>%
  mutate(
    Strategy  = factor(Strategy, levels = strat_levels),
    Estimator = factor(Estimator, levels = c("MLR", "WLSMV"))
  ) %>%
  select(Estimator, Strategy, CFI_conf, dCFI_sca) %>%
  pivot_longer(c(CFI_conf, dCFI_sca), names_to = "Metric", values_to = "Value") %>%
  mutate(Metric = factor(
    recode(Metric,
           CFI_conf = "Configural CFI",
           dCFI_sca = "\u0394CFI (Scalar \u2212 Metric)"),
    levels = c("Configural CFI", "\u0394CFI (Scalar \u2212 Metric)")
  ))

dcfi_ref <- data.frame(
  Metric = factor("\u0394CFI (Scalar \u2212 Metric)",
                  levels = c("Configural CFI", "\u0394CFI (Scalar \u2212 Metric)")),
  yint = -0.010
)

p5b <- ggplot(p5b_dat, aes(x = Strategy, y = Value, fill = Strategy)) +
  geom_hline(data = dcfi_ref, aes(yintercept = yint),
             linetype = "dashed", color = "grey45", linewidth = 0.45) +
  geom_col(width = 0.66, show.legend = FALSE) +
  geom_label(aes(label = sprintf("%.3f", Value),
                 vjust = ifelse(Value >= 0, -0.20, 1.20)),
             size = 2.35, fontface = "bold",
             fill = scales::alpha("white", 0.88),
             label.size = 0, label.padding = unit(0.06, "lines"),
             show.legend = FALSE) +
  facet_grid(Metric ~ Estimator, scales = "free_y") +
  scale_fill_manual(values = strat_cols) +
  scale_x_discrete(labels = strat_short) +
  scale_y_continuous(expand = expansion(mult = c(0.24, 0.22))) +
  labs(title = "B. Invariance Fit (MLR vs. WLSMV)", x = NULL, y = NULL) +
  base_theme +
  theme(
    axis.text.x  = element_text(size = 8.8, face = "bold"),
    strip.text.y = element_text(face = "bold", size = 8.8)
  )

# Panel C: India - US partial-scalar standardized latent mean differences (95% CI)
p5c_dat <- emp_df %>%
  mutate(
    Strategy    = factor(Strategy, levels = strat_levels),
    Estimator   = factor(Estimator, levels = c("MLR", "WLSMV")),
    Factor_Name = factor(Factor_Name, levels = fac_names)
  )

pd <- position_dodge(width = 0.64)
p5c <- ggplot(p5c_dat, aes(x = Factor_Name, y = IN_est, ymin = IN_lo, ymax = IN_hi,
                           color = Strategy, shape = Strategy)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey45", linewidth = 0.45) +
  geom_pointrange(position = pd, size = 0.50, linewidth = 0.60) +
  facet_wrap(~ Estimator, ncol = 1) +
  scale_color_manual(values = strat_cols, drop = FALSE) +
  scale_shape_manual(values = strat_shps, drop = FALSE) +
  scale_y_continuous(expand = expansion(mult = c(0.08, 0.08))) +
  labs(title = "C. India \u2212 US Latent Mean (95% CI)", x = NULL, y = "Standardized Difference",
       color = "Strategy", shape = "Strategy") +
  guides(color = guide_legend(nrow = 1, override.aes = list(size = 0.65, linewidth = 0.7)),
         shape = guide_legend(nrow = 1)) +
  base_theme +
  theme(axis.text.x = element_text(angle = 12, hjust = 1, size = 8.6))

fig5 <- (p5a | p5b | p5c) +
  plot_layout(widths = c(0.82, 1.38, 1.18), guides = "collect") +
  plot_annotation(
    title = "Figure 5. Empirical Illustration: IPIP Big Five Short 3-Factor Scale (US, GB, and India)",
    subtitle = sprintf("N = %s (US = %s, GB = %s, IN = %s); 3 factors (E, A, C) \u00d7 4 items (3 positive + 1 reverse). Panel A ACQ uses 24 strictly external items; Panel B dashed line = \u2212.010 cutoff.",
                       format(sum(acq_tab$N), big.mark = ","),
                       format(acq_tab$N[1], big.mark = ","),
                       format(acq_tab$N[2], big.mark = ","),
                       format(acq_tab$N[3], big.mark = ",")),
    theme = theme(
      plot.title    = element_text(face = "bold", size = 12.0),
      plot.subtitle = element_text(size = 8.6, color = "grey30"),
      plot.margin   = margin(8, 10, 6, 8)
    )
  ) & theme(legend.position = "bottom")

ggsave("figures/Fig5_Empirical_BIG5_Illustration.png", fig5, width = 13.6, height = 6.1, dpi = 300, bg = "white")
if (capabilities("aqua")) {
  quartz(type = "pdf", file = "figures/Fig5_Empirical_BIG5_Illustration.pdf", width = 13.6, height = 6.1)
  print(fig5)
  dev.off()
} else {
  ggsave("figures/Fig5_Empirical_BIG5_Illustration.pdf", fig5, width = 13.6, height = 6.1, bg = "white")
}
cat("\nSaved BIG5 empirical CSVs (acq_index, reliability, fit_and_means, balanced), summary MD, and Fig5.\n")
