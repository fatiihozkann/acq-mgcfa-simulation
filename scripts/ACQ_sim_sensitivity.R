# =====================================================================
# ACQ x MG-CFA SENSITIVITY STUDY (16 cells x 200 reps = 3,200 datasets)
# Tests robustness to:
#   1) 5-point ordinal estimation: MLR vs. ordered-categorical WLSMV
#      (Wu & Estabrook, 2016 thresholds -> loadings -> intercepts)
#   2) ARS distribution: symmetric normal vs. D'Urso et al. (2024)
#      right-censored normal (agreeing-only, A >= 0)
# Usage:
#   Rscript ACQ_sim_sensitivity.R micro   # 4 cells x 2 reps (2 cores)
#   Rscript ACQ_sim_sensitivity.R run     # 16 cells x 200 reps (9 cores, resume)
# =====================================================================
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", VECLIB_MAXIMUM_THREADS = "1")
suppressPackageStartupMessages({
  library(lavaan)
  library(SimDesign)
  library(MASS)
})

# ---------------------------------------------------------------------
# Design (2^4 = 16 cells)
# ---------------------------------------------------------------------
Design <- createDesign(
  est      = c("MLR_5cat", "WLSMV_5cat"),
  ars_dist = c("normal", "censored"),
  J        = c(3, 4),
  ni       = c("none", "yes")
)

Q        <- 3
LAM_P    <- .70
LAM_N    <- -.60
PHI_R    <- .50
SD_A     <- .30
THR5     <- c(-1.2, -0.4, 0.4, 1.2)          # 5-point ordinal thresholds
KAPPA3   <- .30
NI_SHIFT <- .40
TRUE_NI  <- c("y1_1", "y2_1")
N_GRP    <- 200L
RC_SD    <- sqrt(1 - 1 / (2 * pi))           # SD of max(0, Z) ~ 0.5838

layout_items <- function(J) {
  items <- unlist(lapply(1:Q, function(k) paste0("y", k, "_", 1:J)))
  fac   <- rep(1:Q, each = J)
  nw    <- rep(1:J, Q) == J                  # keying = "each" (1 NW/factor)
  list(items = items, fac = fac, nw = nw)
}

# ---------------------------------------------------------------------
# Data generation (resamples if any item category is empty in any group)
# ---------------------------------------------------------------------
Generate <- function(condition, fixed_objects = NULL) {
  L   <- layout_items(condition$J)
  p   <- length(L$items)
  lam <- ifelse(L$nw, LAM_N, LAM_P)
  Phi <- matrix(PHI_R, Q, Q); diag(Phi) <- 1
  sds <- SD_A * sqrt(c(1, 2, 4))             # hetero 1:2:4 variance ratio
  mus <- c(0, .15, .30)                      # mean diff for symmetric normal

  repeat {
    out <- vector("list", 3)
    all_cats_ok <- TRUE
    for (g in 1:3) {
      kappa <- c(if (g == 3) KAPPA3 else 0, 0, 0)
      eta   <- MASS::mvrnorm(N_GRP, mu = kappa, Sigma = Phi)
      if (condition$ars_dist == "normal") {
        A <- rnorm(N_GRP, mus[g], sds[g])
      } else {
        # D'Urso et al. (2024) right-censored normal (A >= 0), scaled to exact hetero SDs
        # (also induces positive ARS mean shifts: mean = sds / sqrt(2*pi) / RC_SD)
        A <- (sds[g] / RC_SD) * pmax(0, rnorm(N_GRP))
      }
      nu <- rep(0, p)
      if (condition$ni == "yes" && g == 3) nu[L$items %in% TRUE_NI] <- NI_SHIFT
      E     <- matrix(rnorm(N_GRP * p), N_GRP, p) %*% diag(sqrt(1 - lam^2))
      ystar <- eta[, L$fac] %*% diag(lam) + A + E + matrix(nu, N_GRP, p, byrow = TRUE)
      y <- apply(ystar, 2, function(v) findInterval(v, THR5) + 1L)
      if (any(apply(y, 2, function(v) length(unique(v)) < 5L))) {
        all_cats_ok <- FALSE; break
      }
      colnames(y) <- L$items
      out[[g]] <- data.frame(group = g, y)
    }
    if (all_cats_ok) return(do.call(rbind, out))
  }
}

# ---------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------
build_syntax <- function(items, fac, ri = FALSE) {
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

safe_cfa <- function(...) {
  tryCatch(suppressWarnings(cfa(...)), error = function(e) NULL)
}

fm <- function(f) {
  if (is.null(f) || !lavInspect(f, "converged")) return(c(cfi = NA_real_, rmsea = NA_real_))
  v <- fitMeasures(f, c("cfi.scaled", "rmsea.scaled"))
  c(cfi = unname(v[1]), rmsea = unname(v[2]))
}

admissible <- function(f) {
  if (is.null(f) || !lavInspect(f, "converged")) return(NA_real_)
  as.numeric(isTRUE(suppressWarnings(lavInspect(f, "post.check"))))
}

max_lat_r <- function(f) {
  if (is.null(f) || !lavInspect(f, "converged")) return(NA_real_)
  cl <- lavInspect(f, "cor.lv"); if (!is.list(cl)) cl <- list(cl)
  vals <- sapply(cl, function(m) {
    m <- m[grepl("^F", rownames(m)), grepl("^F", colnames(m)), drop = FALSE]
    if (nrow(m) < 2) return(NA_real_)
    max(abs(m[upper.tri(m)]))
  })
  if (all(is.na(vals))) NA_real_ else max(vals, na.rm = TRUE)
}

# Sequential partial scalar search:
#   MLR:   frees item intercepts (y*~1) by max univariate score X2
#   WLSMV: frees all 4 item thresholds (y*|t1..t4) under Wu & Estabrook (2016)
#          ranking candidate items by summed threshold score X2
partial_search_sens <- function(syn, dat, f_metric, f_scalar, items, fac, is_ord, max_free = 5) {
  freed_items <- character(0)
  m0 <- fm(f_metric)
  if (any(is.na(m0))) return(list(freed = freed_items, fit = f_scalar, ok = FALSE))
  f <- f_scalar
  eq_vec <- if (is_ord) c("thresholds", "loadings", "intercepts") else c("loadings", "intercepts")
  repeat {
    if (length(freed_items) > 0) {
      gp <- if (is_ord) {
        unlist(lapply(freed_items, function(it) paste0(it, "|t", 1:4)))
      } else {
        paste0(freed_items, "~1")
      }
      if (is_ord) {
        f <- safe_cfa(syn, data = dat, group = "group", ordered = items,
                      estimator = "WLSMV", std.lv = TRUE,
                      group.equal = eq_vec, group.partial = gp)
      } else {
        f <- safe_cfa(syn, data = dat, group = "group",
                      estimator = "MLR", std.lv = TRUE,
                      group.equal = eq_vec, group.partial = gp)
      }
    }
    if (is.null(f) || !lavInspect(f, "converged")) {
      return(list(freed = freed_items, fit = NULL, ok = FALSE))
    }
    v <- fm(f)
    if (any(is.na(v))) return(list(freed = freed_items, fit = f, ok = FALSE))
    ok <- (v["cfi"] - m0["cfi"]) >= -.010 && (v["rmsea"] - m0["rmsea"]) <= .015
    if (isTRUE(ok) || length(freed_items) >= max_free) {
      return(list(freed = freed_items, fit = f, ok = isTRUE(ok)))
    }
    st <- tryCatch(lavTestScore(f)$uni, error = function(e) NULL)
    if (is.null(st) || nrow(st) == 0) return(list(freed = freed_items, fit = f, ok = FALSE))
    pt <- parTable(f)
    st$par <- sapply(st$lhs, function(pl) {
      r <- pt[pt$plabel == pl, ][1, ]; paste0(r$lhs, r$op, r$rhs)
    })
    if (is_ord) {
      st <- st[grepl("[|]t[1-4]$", st$par), , drop = FALSE]
      if (nrow(st) == 0) return(list(freed = freed_items, fit = f, ok = FALSE))
      st$item <- sub("[|]t[1-4]$", "", st$par)
      agg <- aggregate(X2 ~ item, data = st, FUN = sum)
    } else {
      st <- st[grepl("^y.*~1$", st$par), , drop = FALSE]
      if (nrow(st) == 0) return(list(freed = freed_items, fit = f, ok = FALSE))
      st$item <- sub("~1$", "", st$par)
      agg <- aggregate(X2 ~ item, data = st, FUN = sum)
    }
    agg <- agg[!(agg$item %in% freed_items), , drop = FALSE]
    rem_per_fac <- sapply(unique(fac), function(k) sum(!(items[fac == k] %in% freed_items)))
    names(rem_per_fac) <- as.character(unique(fac))
    cand_fac <- as.character(fac[match(agg$item, items)])
    agg <- agg[rem_per_fac[cand_fac] >= 2, , drop = FALSE]
    if (nrow(agg) == 0) return(list(freed = freed_items, fit = f, ok = FALSE))
    freed_items <- c(freed_items, agg$item[which.max(agg$X2)])
  }
}

lat_means <- function(f) {
  if (is.null(f) || !lavInspect(f, "converged")) {
    return(c(m2 = NA_real_, p2 = NA_real_, m3 = NA_real_, cover3 = NA_real_))
  }
  pe <- parameterEstimates(f)
  l1 <- pe[pe$lhs == "F1" & pe$op == "=~" & pe$group == 1, ]
  sgn <- if (nrow(l1) > 0 && !is.na(l1$est[1]) && l1$est[1] < 0) -1 else 1
  g2 <- pe[pe$lhs == "F1" & pe$op == "~1" & pe$group == 2, ]
  g3 <- pe[pe$lhs == "F1" & pe$op == "~1" & pe$group == 3, ]
  if (nrow(g2) == 0 || nrow(g3) == 0) {
    return(c(m2 = NA_real_, p2 = NA_real_, m3 = NA_real_, cover3 = NA_real_))
  }
  m2 <- sgn * g2$est[1]; m3 <- sgn * g3$est[1]
  lo <- if (sgn == 1) g3$ci.lower[1] else -g3$ci.upper[1]
  hi <- if (sgn == 1) g3$ci.upper[1] else -g3$ci.lower[1]
  cov3 <- if (is.na(lo) || is.na(hi)) NA_real_ else as.numeric(lo <= KAPPA3 & KAPPA3 <= hi)
  c(m2 = m2, p2 = g2$pvalue[1], m3 = m3, cover3 = cov3)
}

run_strat_sens <- function(items, fac, dat, ri, nw_items, true_ni, is_ord) {
  syn <- build_syntax(items, fac, ri = ri)
  d   <- dat[, c("group", items)]
  if (is_ord) {
    fc  <- safe_cfa(syn, data = d, group = "group", ordered = items, estimator = "WLSMV", std.lv = TRUE)
    fmt <- safe_cfa(syn, data = d, group = "group", ordered = items, estimator = "WLSMV", std.lv = TRUE,
                    group.equal = c("thresholds", "loadings"))
    fs  <- safe_cfa(syn, data = d, group = "group", ordered = items, estimator = "WLSMV", std.lv = TRUE,
                    group.equal = c("thresholds", "loadings", "intercepts"))
  } else {
    fc  <- safe_cfa(syn, data = d, group = "group", estimator = "MLR", std.lv = TRUE)
    fmt <- safe_cfa(syn, data = d, group = "group", estimator = "MLR", std.lv = TRUE,
                    group.equal = "loadings")
    fs  <- safe_cfa(syn, data = d, group = "group", estimator = "MLR", std.lv = TRUE,
                    group.equal = c("loadings", "intercepts"))
  }
  c_ <- fm(fc); m_ <- fm(fmt); s_ <- fm(fs)
  metric_ok <- if (any(is.na(c_)) || any(is.na(m_))) NA_real_ else
    as.numeric((m_["cfi"] - c_["cfi"]) >= -.010 && (m_["rmsea"] - c_["rmsea"]) <= .015)
  scalar_ok <- if (any(is.na(m_)) || any(is.na(s_))) NA_real_ else
    as.numeric((s_["cfi"] - m_["cfi"]) >= -.010 && (s_["rmsea"] - m_["rmsea"]) <= .015)
  ps  <- partial_search_sens(syn, d, fmt, fs, items, fac, is_ord = is_ord)
  fr  <- ps$freed
  tpr <- if (length(true_ni)) mean(true_ni %in% fr) else NA_real_
  fdr <- if (length(fr)) mean(!(fr %in% true_ni)) else 0
  nwf <- if (length(fr)) mean(fr %in% nw_items) else 0
  lm  <- lat_means(ps$fit)
  maxr <- max_lat_r(fc)
  c(conv_conf = as.numeric(!is.null(fc) && lavInspect(fc, "converged")),
    conv_ps   = as.numeric(!is.null(ps$fit) && lavInspect(ps$fit, "converged")),
    adm_conf  = admissible(fc), adm_ps = admissible(ps$fit),
    maxr_conf = maxr, cfi_conf = unname(c_["cfi"]), rmsea_conf = unname(c_["rmsea"]),
    metric_ok = metric_ok, scalar_ok = scalar_ok,
    n_freed = length(fr), ps_ok = as.numeric(isTRUE(ps$ok)),
    tpr = tpr, fdr = fdr, nw_freed = nwf,
    m2 = unname(lm["m2"]), rej2 = if (is.na(lm["p2"])) NA_real_ else as.numeric(lm["p2"] < .05),
    m3 = unname(lm["m3"]), cover3 = unname(lm["cover3"]))
}

Analyse <- function(condition, dat, fixed_objects = NULL) {
  L <- layout_items(condition$J)
  true_ni <- if (condition$ni == "yes") TRUE_NI else character(0)
  is_ord  <- condition$est == "WLSMV_5cat"
  nw_items <- L$items[L$nw]
  pos <- !L$nw
  s1 <- run_strat_sens(L$items, L$fac, dat, ri = FALSE, nw_items, true_ni, is_ord)
  s2 <- run_strat_sens(L$items[pos], L$fac[pos], dat, ri = FALSE, character(0), true_ni, is_ord)
  s3 <- run_strat_sens(L$items, L$fac, dat, ri = TRUE, nw_items, true_ni, is_ord)
  names(s1) <- paste0("S1_", names(s1))
  names(s2) <- paste0("S2_", names(s2))
  names(s3) <- paste0("S3_", names(s3))
  c(s1, s2, s3)
}

Summarise <- function(condition, results, fixed_objects = NULL) {
  r <- as.data.frame(results)
  out <- colMeans(r, na.rm = TRUE)
  for (s in c("S1", "S2", "S3")) {
    m3 <- r[[paste0(s, "_m3")]]; m3 <- m3[!is.na(m3)]
    out[paste0(s, "_bias3")] <- if (length(m3) > 0) mean(m3) - KAPPA3 else NA_real_
    out[paste0(s, "_rmse3")] <- if (length(m3) > 0) sqrt(mean((m3 - KAPPA3)^2)) else NA_real_
  }
  out
}

normalize_cell_df <- function(res) {
  n_err <- if ("ERRORS" %in% names(res)) as.integer(res$ERRORS[1]) else 0L
  n_wrn <- if ("WARNINGS" %in% names(res)) as.integer(res$WARNINGS[1]) else 0L
  drop_cols <- grep("^(ERRORS|WARNINGS|ERROR:|WARNING:)", names(res), value = TRUE)
  if (length(drop_cols) > 0) res <- res[, setdiff(names(res), drop_cols), drop = FALSE]
  res$n_errors <- n_err; res$n_warnings <- n_wrn
  res
}

run_cells <- function(target_design, replications, ncores, save_dir = NULL, seed = 20260200L) {
  if (!is.null(save_dir)) dir.create(save_dir, showWarnings = FALSE, recursive = TRUE)
  RNGkind("L'Ecuyer-CMRG"); set.seed(seed)
  cell_seeds <- sample.int(.Machine$integer.max, nrow(target_design))
  n_tot <- nrow(target_design)
  run_one <- function(i) {
    cp <- if (!is.null(save_dir)) file.path(save_dir, sprintf("cell_%02d.rds", i)) else NULL
    if (!is.null(cp) && file.exists(cp)) {
      prev <- tryCatch(readRDS(cp), error = function(e) NULL)
      if (is.data.frame(prev) && identical(as.integer(prev$REPLICATIONS[1]), as.integer(replications))) {
        cat(sprintf("[%s] Resumed cell %02d/%d\n", format(Sys.time(), "%H:%M:%S"), i, n_tot))
        flush.console(); return(prev)
      }
    }
    res <- runSimulation(
      target_design[i, , drop = FALSE], replications = replications,
      generate = Generate, analyse = Analyse, summarise = Summarise,
      parallel = FALSE, packages = c("lavaan", "MASS"),
      save = FALSE, save_results = FALSE, store_results = FALSE,
      progress = FALSE, verbose = FALSE, seed = cell_seeds[i],
      control = list(allow_na = TRUE, allow_nan = TRUE)
    )
    res <- normalize_cell_df(res)
    if (!is.null(cp)) {
      saveRDS(res, cp)
      cat(sprintf("[%s] Finished cell %02d/%d (%.1fs, err=%d, wrn=%d)\n",
                  format(Sys.time(), "%H:%M:%S"), i, n_tot,
                  as.numeric(res$SIM_TIME[1]), res$n_errors[1], res$n_warnings[1]))
      flush.console()
    }
    res
  }
  out <- if (ncores > 1L) parallel::mclapply(seq_len(n_tot), run_one, mc.cores = ncores, mc.preschedule = FALSE)
         else lapply(seq_len(n_tot), run_one)
  bad <- sapply(out, function(x) !is.data.frame(x))
  if (any(bad)) stop("Failed cells: ", paste(which(bad), collapse = ", "))
  do.call(rbind, out)
}

args <- commandArgs(trailingOnly = TRUE)
mode <- if (length(args) > 0) args[1] else "micro"

if (mode == "micro") {
  cat("Running SENSITIVITY micro check (4 cells x 2 reps, 2 cores)...\n")
  idx <- which(Design$J == 3 & Design$ni == "yes")
  t0 <- proc.time()[3]
  res <- run_cells(Design[idx, , drop = FALSE], replications = 2L, ncores = 2L)
  cat(sprintf("Micro done in %.1fs (err=%d, wrn=%d)\n",
              proc.time()[3] - t0, sum(res$n_errors), sum(res$n_warnings)))
  print(res[, c("est", "ars_dist", "S1_conv_conf", "S3_conv_conf", "S1_fdr", "S3_fdr",
                "S1_bias3", "S2_bias3", "S3_bias3", "S3_cover3", "SIM_TIME")])
} else if (mode == "run") {
  nc <- min(9L, parallel::detectCores() - 1L)
  cat(sprintf("Running SENSITIVITY study (16 cells x 200 reps = 3,200 datasets, %d cores)...\n", nc))
  t0 <- proc.time()[3]
  res <- run_cells(Design, replications = 200L, ncores = nc, save_dir = "ACQ_sens_cells")
  el <- proc.time()[3] - t0
  write.csv(res, "ACQ_sensitivity_summary.csv", row.names = FALSE)
  saveRDS(res, "ACQ_sensitivity_summary.rds")
  cat(sprintf("Saved ACQ_sensitivity_summary.csv (%d rows x %d cols) in %.1fs (%.2f min)\n",
              nrow(res), ncol(res), el, el / 60))
} else {
  stop("Unknown mode: ", mode)
}
