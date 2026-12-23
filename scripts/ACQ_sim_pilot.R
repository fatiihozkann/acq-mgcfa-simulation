# =====================================================================
# Acquiescence x MG-CFA decisions: PILOT simulation (v2, debugged)
# Design: see ACQ_sim_design.md (64 cells).
# Strategies: S1 naive MG-CFA, S2 delete negatively worded (NW) items,
#             S3 random intercept (RI) MG-CFA
# Usage:
#   Rscript ACQ_sim_pilot.R micro       # 4 cells x 2 reps (parallel, 2 cores)
#   Rscript ACQ_sim_pilot.R smoke256    # 256 cells x 5 reps (parallel, up to 9 cores)
#   Rscript ACQ_sim_pilot.R main [reps] # 256 cells x reps (default 500, resume-on-restart)
# =====================================================================
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", VECLIB_MAXIMUM_THREADS = "1")
pkgs <- c("lavaan", "SimDesign", "MASS")
for (p in pkgs) if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
library(lavaan); library(SimDesign)

# ---------------------------------------------------------------------
# Design (2^8 = 256 cells)
# ---------------------------------------------------------------------
Design <- createDesign(
  J       = c(3, 4),                  # items per factor
  keying  = c("each", "mixed"),       # NW item in every factor vs factors 1-2 only
  acqvar  = c("equal", "hetero"),     # RI variance ratio 1:1:1 vs 1:2:4
  acqmean = c("none", "diff"),        # RI means 0,0,0 vs 0,.15,.30
  ni      = c("none", "yes"),         # true intercept NI on 2 positive items in g3
  n       = c(150, 300),              # per group
  phi     = c(.50, .80),              # off-diagonal factor correlations in Phi
  arsload = c("equal", "unequal")     # equal A-loadings (1) vs NW=1.5, pos balanced to mean 1
)

Q         <- 3
LAM_P     <- .70
LAM_N     <- -.60
SD_A      <- .30
THR       <- c(-1.6, -1.0, -0.4, 0.2, 0.8, 1.4)   # 7 categories
KAPPA3    <- .30                                   # true mean of F1 in group 3
NI_SHIFT  <- .40
TRUE_NI   <- c("y1_1", "y2_1")
ALL_ITEMS <- unlist(lapply(1:Q, function(k) paste0("y", k, "_", 1:4)))

# item layout helper
layout_items <- function(J, keying) {
  items <- unlist(lapply(1:Q, function(k) paste0("y", k, "_", 1:J)))
  fac   <- rep(1:Q, each = J)
  pos_in_fac <- rep(1:J, Q)
  nw <- pos_in_fac == J                       # last item of each factor is NW
  if (keying == "mixed") nw[fac == 3] <- FALSE
  list(items = items, fac = fac, nw = nw)
}

# ---------------------------------------------------------------------
# Data generation
# ---------------------------------------------------------------------
Generate <- function(condition, fixed_objects = NULL) {
  L   <- layout_items(condition$J, condition$keying)
  p   <- length(L$items)
  lam <- ifelse(L$nw, LAM_N, LAM_P)
  Phi <- matrix(condition$phi, Q, Q); diag(Phi) <- 1
  n_nw <- sum(L$nw)
  if (condition$arsload == "unequal") {
    lp <- (p - 1.5 * n_nw) / (p - n_nw)
    stopifnot(lp > 0)
    a_load <- ifelse(L$nw, 1.5, lp)
  } else {
    a_load <- rep(1, p)
  }
  out <- vector("list", 3)
  for (g in 1:3) {
    n     <- condition$n
    kappa <- c(if (g == 3) KAPPA3 else 0, 0, 0)
    eta   <- MASS::mvrnorm(n, mu = kappa, Sigma = Phi)
    sdA   <- if (condition$acqvar == "hetero") SD_A * sqrt(c(1, 2, 4)[g]) else SD_A
    muA   <- if (condition$acqmean == "diff") c(0, .15, .30)[g] else 0
    A     <- rnorm(n, muA, sdA)
    nu    <- rep(0, p)
    if (condition$ni == "yes" && g == 3) nu[L$items %in% TRUE_NI] <- NI_SHIFT
    E     <- matrix(rnorm(n * p), n, p) %*% diag(sqrt(1 - lam^2))
    ystar <- eta[, L$fac] %*% diag(lam) + outer(A, a_load) + E +
             matrix(nu, n, p, byrow = TRUE)
    y <- apply(ystar, 2, function(v) findInterval(v, THR) + 1)
    colnames(y) <- L$items
    out[[g]] <- data.frame(group = g, y)
  }
  do.call(rbind, out)
}

# ---------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------
cronbach <- function(X) {
  k <- ncol(X); if (k < 2) return(NA_real_)
  (k / (k - 1)) * (1 - sum(apply(X, 2, var)) / var(rowSums(X)))
}

# Anchor starting value on first indicator (always positively keyed) to prevent sign flips
build_syntax <- function(items, fac, ri = FALSE) {
  lines <- sapply(unique(fac), function(k) {
    f_items <- items[fac == k]
    paste0("F", k, " =~ start(0.7)*", f_items[1], " + ", paste(f_items[-1], collapse = " + "))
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

min_inv_count <- function(fr, items, fac) {
  freed_items <- sub("~1$", "", fr)
  min(sapply(unique(fac), function(k) sum(!(items[fac == k] %in% freed_items))))
}

# Sequential partial scalar search with score tests:
# - Reuses already-fitted f_scalar on iteration 0
# - Guards against NA metric fit indices
# - Preserves >= 1 invariant intercept per factor (identification guard for 2-item S2 factors)
partial_search <- function(syn, dat, f_metric, f_scalar, items, fac, max_free = 5) {
  fr <- character(0)
  m0 <- fm(f_metric)
  if (any(is.na(m0))) {
    return(list(freed = fr, fit = f_scalar, ok = FALSE, min_inv = NA_real_))
  }
  f <- f_scalar
  repeat {
    if (length(fr) > 0) {
      f <- safe_cfa(syn, data = dat, group = "group", estimator = "MLR", std.lv = TRUE,
                    group.equal = c("loadings", "intercepts"), group.partial = fr)
    }
    if (is.null(f) || !lavInspect(f, "converged")) {
      return(list(freed = fr, fit = NULL, ok = FALSE, min_inv = min_inv_count(fr, items, fac)))
    }
    v <- fm(f)
    if (any(is.na(v))) {
      return(list(freed = fr, fit = f, ok = FALSE, min_inv = min_inv_count(fr, items, fac)))
    }
    ok <- (v["cfi"] - m0["cfi"]) >= -.010 && (v["rmsea"] - m0["rmsea"]) <= .015
    if (isTRUE(ok) || length(fr) >= max_free) {
      return(list(freed = fr, fit = f, ok = isTRUE(ok), min_inv = min_inv_count(fr, items, fac)))
    }
    st <- tryCatch(lavTestScore(f)$uni, error = function(e) NULL)
    if (is.null(st) || nrow(st) == 0) {
      return(list(freed = fr, fit = f, ok = FALSE, min_inv = min_inv_count(fr, items, fac)))
    }
    pt <- parTable(f)
    st$par <- sapply(st$lhs, function(pl) {
      r <- pt[pt$plabel == pl, ][1, ]; paste0(r$lhs, r$op, r$rhs)
    })
    st <- st[grepl("^y.*~1$", st$par) & !(st$par %in% fr), , drop = FALSE]
    if (nrow(st) == 0) {
      return(list(freed = fr, fit = f, ok = FALSE, min_inv = min_inv_count(fr, items, fac)))
    }
    # Identification guard: only allow freeing an intercept if its factor currently has >= 2 invariant intercepts
    freed_items <- sub("~1$", "", fr)
    rem_per_fac <- sapply(unique(fac), function(k) sum(!(items[fac == k] %in% freed_items)))
    names(rem_per_fac) <- as.character(unique(fac))
    cand_items <- sub("~1$", "", st$par)
    cand_fac   <- as.character(fac[match(cand_items, items)])
    st <- st[rem_per_fac[cand_fac] >= 2, , drop = FALSE]
    if (nrow(st) == 0) {
      return(list(freed = fr, fit = f, ok = FALSE, min_inv = min_inv_count(fr, items, fac)))
    }
    fr <- c(fr, st$par[which.max(st$X2)])
  }
}

# Extract F1 latent means with sign-flip alignment based on F1's first indicator in group 1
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
  m2 <- sgn * g2$est[1]
  m3 <- sgn * g3$est[1]
  if (sgn == 1) {
    lo <- g3$ci.lower[1]; hi <- g3$ci.upper[1]
  } else {
    lo <- -g3$ci.upper[1]; hi <- -g3$ci.lower[1]
  }
  cover3 <- if (is.na(lo) || is.na(hi)) NA_real_ else as.numeric(lo <= KAPPA3 & KAPPA3 <= hi)
  c(m2 = m2, p2 = g2$pvalue[1], m3 = m3, cover3 = cover3)
}

run_strategy <- function(items, fac, dat, ri, nw_items, true_ni) {
  syn <- build_syntax(items, fac, ri = ri)
  d   <- dat[, c("group", items)]
  fc  <- safe_cfa(syn, data = d, group = "group", estimator = "MLR", std.lv = TRUE)
  fmt <- safe_cfa(syn, data = d, group = "group", estimator = "MLR", std.lv = TRUE,
                  group.equal = "loadings")
  fs  <- safe_cfa(syn, data = d, group = "group", estimator = "MLR", std.lv = TRUE,
                  group.equal = c("loadings", "intercepts"))
  c_ <- fm(fc); m_ <- fm(fmt); s_ <- fm(fs)
  metric_ok <- if (any(is.na(c_)) || any(is.na(m_))) NA_real_ else
    as.numeric((m_["cfi"] - c_["cfi"]) >= -.010 && (m_["rmsea"] - c_["rmsea"]) <= .015)
  scalar_ok <- if (any(is.na(m_)) || any(is.na(s_))) NA_real_ else
    as.numeric((s_["cfi"] - m_["cfi"]) >= -.010 && (s_["rmsea"] - m_["rmsea"]) <= .015)
  ps  <- partial_search(syn, d, fmt, fs, items, fac)
  fr  <- sub("~1$", "", ps$freed)
  tpr <- if (length(true_ni)) mean(true_ni %in% fr) else NA_real_
  fdr <- if (length(fr)) mean(!(fr %in% true_ni)) else 0
  nwfreed <- if (length(fr)) mean(fr %in% nw_items) else 0
  lm <- lat_means(ps$fit)
  maxr <- max_lat_r(fc)
  r_gt_1 <- if (is.na(maxr)) NA_real_ else as.numeric(maxr > 1)
  conv_conf <- as.numeric(!is.null(fc) && lavInspect(fc, "converged"))
  conv_met  <- as.numeric(!is.null(fmt) && lavInspect(fmt, "converged"))
  conv_sca  <- as.numeric(!is.null(fs) && lavInspect(fs, "converged"))
  conv_ps   <- as.numeric(!is.null(ps$fit) && lavInspect(ps$fit, "converged"))
  freed_vec <- sapply(ALL_ITEMS, function(it) {
    if (it %in% items) as.numeric(it %in% fr) else NA_real_
  })
  names(freed_vec) <- paste0("freed_", ALL_ITEMS)
  tpr_y1_1 <- if ("y1_1" %in% true_ni) as.numeric("y1_1" %in% fr) else NA_real_
  tpr_y2_1 <- if ("y2_1" %in% true_ni) as.numeric("y2_1" %in% fr) else NA_real_
  c(adm_conf = admissible(fc), maxr_conf = maxr, r_gt_1 = r_gt_1,
    conv_conf = conv_conf, conv_met = conv_met, conv_sca = conv_sca, conv_ps = conv_ps,
    cfi_conf = unname(c_["cfi"]), rmsea_conf = unname(c_["rmsea"]),
    metric_ok = metric_ok, scalar_ok = scalar_ok,
    n_freed = length(fr), min_inv = unname(ps$min_inv), ps_ok = as.numeric(isTRUE(ps$ok)),
    tpr = tpr, tpr_y1_1 = tpr_y1_1, tpr_y2_1 = tpr_y2_1,
    fdr = fdr, nw_freed = nwfreed,
    adm_ps = admissible(ps$fit),
    m2 = unname(lm["m2"]), rej2 = if (is.na(lm["p2"])) NA_real_ else as.numeric(lm["p2"] < .05),
    m3 = unname(lm["m3"]), cover3 = unname(lm["cover3"]),
    freed_vec)
}

# ---------------------------------------------------------------------
# Analyse
# ---------------------------------------------------------------------
Analyse <- function(condition, dat, fixed_objects = NULL) {
  L <- layout_items(condition$J, condition$keying)
  true_ni <- if (condition$ni == "yes") TRUE_NI else character(0)

  # Reliability and item flags (keyed items), both pooled and by group / subscale type
  keyed <- dat[, L$items]
  keyed[, L$nw] <- 8 - keyed[, L$nw]
  nw_facs  <- which(tapply(L$nw, L$fac, any))
  pos_facs <- which(!tapply(L$nw, L$fac, any))

  alpha_nw_g <- sapply(1:3, function(g) {
    mean(sapply(nw_facs, function(k)
      cronbach(keyed[dat$group == g, L$fac == k, drop = FALSE])))
  })
  alpha_pos_g <- if (length(pos_facs) > 0) {
    sapply(1:3, function(g) {
      mean(sapply(pos_facs, function(k)
        cronbach(keyed[dat$group == g, L$fac == k, drop = FALSE])))
    })
  } else {
    c(NA_real_, NA_real_, NA_real_)
  }
  alpha_nwfac <- mean(alpha_nw_g)

  flag_by_g <- function(g) {
    mean(sapply(which(L$nw), function(j) {
      k <- L$fac[j]
      others <- setdiff(which(L$fac == k), j)
      x <- keyed[dat$group == g, j]
      r <- rowSums(keyed[dat$group == g, others, drop = FALSE])
      as.numeric(cor(x, r) < .20)
    }))
  }
  flag_nw <- if (any(L$nw)) {
    mean(sapply(which(L$nw), function(j) {
      k <- L$fac[j]
      others <- setdiff(which(L$fac == k), j)
      any(sapply(1:3, function(g) {
        x <- keyed[dat$group == g, j]
        r <- rowSums(keyed[dat$group == g, others, drop = FALSE])
        cor(x, r) < .20
      }))
    }))
  } else NA_real_
  flag_nw_g1 <- if (any(L$nw)) flag_by_g(1) else NA_real_
  flag_nw_g3 <- if (any(L$nw)) flag_by_g(3) else NA_real_

  nw_items <- L$items[L$nw]
  s1 <- run_strategy(L$items, L$fac, dat, ri = FALSE, nw_items, true_ni)
  pos <- !L$nw
  s2 <- run_strategy(L$items[pos], L$fac[pos], dat, ri = FALSE, character(0), true_ni)
  s3 <- run_strategy(L$items, L$fac, dat, ri = TRUE, nw_items, true_ni)
  names(s1) <- paste0("S1_", names(s1))
  names(s2) <- paste0("S2_", names(s2))
  names(s3) <- paste0("S3_", names(s3))
  c(alpha_nwfac = alpha_nwfac,
    alpha_nw_g1 = alpha_nw_g[1], alpha_nw_g2 = alpha_nw_g[2], alpha_nw_g3 = alpha_nw_g[3],
    alpha_pos_g1 = alpha_pos_g[1], alpha_pos_g2 = alpha_pos_g[2], alpha_pos_g3 = alpha_pos_g[3],
    flag_nw = flag_nw, flag_nw_g1 = flag_nw_g1, flag_nw_g3 = flag_nw_g3,
    s1, s2, s3)
}

# ---------------------------------------------------------------------
# Summarise: means across replications; bias, SD, MAD, RMSE & MCSEs
# ---------------------------------------------------------------------
Summarise <- function(condition, results, fixed_objects = NULL) {
  r <- as.data.frame(results)
  out <- colMeans(r, na.rm = TRUE)
  for (s in c("S1", "S2", "S3")) {
    m3_v <- r[[paste0(s, "_m3")]]; m3_v <- m3_v[!is.na(m3_v)]
    out[paste0(s, "_bias3")]      <- if (length(m3_v) > 0) mean(m3_v) - KAPPA3 else NA_real_
    out[paste0(s, "_sd_m3")]      <- if (length(m3_v) > 1) sd(m3_v) else NA_real_
    out[paste0(s, "_mad_m3")]     <- if (length(m3_v) > 0) mad(m3_v) else NA_real_
    out[paste0(s, "_rmse3")]      <- if (length(m3_v) > 0) sqrt(mean((m3_v - KAPPA3)^2)) else NA_real_
    out[paste0(s, "_mcse_bias3")] <- if (length(m3_v) > 1) sd(m3_v) / sqrt(length(m3_v)) else NA_real_

    rej2_v <- r[[paste0(s, "_rej2")]]; rej2_v <- rej2_v[!is.na(rej2_v)]
    p2 <- if (length(rej2_v) > 0) mean(rej2_v) else NA_real_
    out[paste0(s, "_mcse_rej2")]  <- if (length(rej2_v) > 0) sqrt(p2 * (1 - p2) / length(rej2_v)) else NA_real_

    cov3_v <- r[[paste0(s, "_cover3")]]; cov3_v <- cov3_v[!is.na(cov3_v)]
    pc <- if (length(cov3_v) > 0) mean(cov3_v) else NA_real_
    out[paste0(s, "_mcse_cover3")] <- if (length(cov3_v) > 0) sqrt(pc * (1 - pc) / length(cov3_v)) else NA_real_
  }
  out
}

# ---------------------------------------------------------------------
# Execution modes: "micro", "smoke256" (or "smoke"), "main [reps]"
# ---------------------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
mode <- if (length(args) > 0) args[1] else "smoke256"

normalize_cell_df <- function(res, i, save_dir) {
  n_err <- if ("ERRORS" %in% names(res)) as.integer(res$ERRORS[1]) else 0L
  n_wrn <- if ("WARNINGS" %in% names(res)) as.integer(res$WARNINGS[1]) else 0L
  drop_cols <- grep("^(ERRORS|WARNINGS|ERROR:|WARNING:)", names(res), value = TRUE)
  if (length(drop_cols) > 0 && !is.null(save_dir)) {
    ew_cols <- grep("^(ERROR:|WARNING:)", names(res), value = TRUE)
    if (length(ew_cols) > 0 && (isTRUE(n_err > 0L) || isTRUE(n_wrn > 0L))) {
      log_lines <- sapply(ew_cols, function(cn) paste0(cn, " => ", as.character(res[[cn]][1])))
      writeLines(log_lines, file.path(save_dir, sprintf("log_cell_%03d.txt", i)))
    }
    res <- res[, setdiff(names(res), drop_cols), drop = FALSE]
  }
  res$n_errors   <- n_err
  res$n_warnings <- n_wrn
  res
}

run_cells <- function(target_design, replications, ncores, save_dir = NULL, seed = 2026) {
  if (!is.null(save_dir)) dir.create(save_dir, showWarnings = FALSE, recursive = TRUE)
  RNGkind("L'Ecuyer-CMRG")
  set.seed(seed)
  cell_seeds <- sample.int(.Machine$integer.max, nrow(target_design))
  n_tot <- nrow(target_design)
  run_one <- function(i) {
    cell_path <- if (!is.null(save_dir)) file.path(save_dir, sprintf("cell_%03d.rds", i)) else NULL
    if (!is.null(cell_path) && file.exists(cell_path)) {
      prev <- tryCatch(readRDS(cell_path), error = function(e) NULL)
      if (is.data.frame(prev) && identical(as.integer(prev$REPLICATIONS[1]), as.integer(replications))) {
        cat(sprintf("[%s] Resumed cell %03d/%d (cached)\n",
                    format(Sys.time(), "%H:%M:%S"), i, n_tot))
        flush.console()
        return(prev)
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
    res <- normalize_cell_df(res, i, save_dir)
    if (!is.null(cell_path)) {
      saveRDS(res, cell_path)
      cat(sprintf("[%s] Finished cell %03d/%d (%.1fs, err=%d, wrn=%d)\n",
                  format(Sys.time(), "%H:%M:%S"), i, n_tot,
                  as.numeric(res$SIM_TIME[1]), res$n_errors[1], res$n_warnings[1]))
      flush.console()
    }
    res
  }
  if (ncores > 1L) {
    out_list <- parallel::mclapply(seq_len(n_tot), run_one,
                                   mc.cores = ncores, mc.preschedule = FALSE)
  } else {
    out_list <- lapply(seq_len(n_tot), run_one)
  }
  bad <- sapply(out_list, function(x) !is.data.frame(x))
  if (any(bad)) stop("Failed cells: ", paste(which(bad), collapse = ", "))
  do.call(rbind, out_list)
}

if (mode == "micro") {
  cat("Running MICRO check (4 cells x 2 reps, mclapply fork, 2 cores)...\n")
  idx <- which(Design$J == 3 & Design$keying == "mixed" &
               Design$acqvar == "hetero" & Design$acqmean == "diff" &
               Design$ni == "yes" & Design$n == 150)
  stopifnot(length(idx) == 4)
  t0 <- proc.time()[3]
  test <- run_cells(Design[idx, , drop = FALSE], replications = 2, ncores = 2, seed = 2026)
  elapsed <- proc.time()[3] - t0
  cat(sprintf("MICRO done: %d rows x %d cols in %.1fs (err=%d, wrn=%d)\n",
              nrow(test), ncol(test), elapsed, sum(test$n_errors), sum(test$n_warnings)))
  print(test[, c("phi", "arsload", "S1_adm_conf", "S1_maxr_conf", "S1_r_gt_1", "S1_tpr_y1_1", "S1_tpr_y2_1",
                 "S1_bias3", "S1_sd_m3", "S1_mad_m3", "S1_rmse3", "S1_mcse_bias3", "S1_mcse_rej2", "S1_mcse_cover3",
                 "S3_adm_conf", "S3_maxr_conf", "S3_bias3", "S3_rmse3")])
} else if (mode %in% c("smoke", "smoke256")) {
  nc <- min(9L, parallel::detectCores() - 1L)
  cat(sprintf("Running SMOKE256 (%d cells x 5 reps = %d datasets, mclapply fork, %d cores)...\n",
              nrow(Design), nrow(Design) * 5L, nc))
  t0 <- proc.time()[3]
  smoke_res <- run_cells(Design, replications = 5L, ncores = nc,
                         save_dir = "ACQ_smoke256_cells", seed = 2026)
  elapsed <- proc.time()[3] - t0
  write.csv(smoke_res, "ACQ_smoke256_summary.csv", row.names = FALSE)
  saveRDS(smoke_res, "ACQ_smoke256_summary.rds")
  cat(sprintf("Saved ACQ_smoke256_summary.csv (%d rows x %d cols) in %.1fs (%.2f min)\n",
              nrow(smoke_res), ncol(smoke_res), elapsed, elapsed / 60))
} else if (mode == "main") {
  main_reps <- if (length(args) >= 2) as.integer(args[2]) else 500L
  stopifnot(!is.na(main_reps), main_reps >= 1L)
  nc <- min(9L, parallel::detectCores() - 1L)
  cat(sprintf("Running MAIN (%d cells x %d reps = %d datasets, mclapply fork, %d cores, resume enabled)...\n",
              nrow(Design), main_reps, nrow(Design) * main_reps, nc))
  t0 <- proc.time()[3]
  main_res <- run_cells(Design, replications = main_reps, ncores = nc,
                        save_dir = "ACQ_main_cells", seed = 20260500L)
  elapsed <- proc.time()[3] - t0
  write.csv(main_res, "ACQ_main_summary.csv", row.names = FALSE)
  saveRDS(main_res, "ACQ_main_summary.rds")
  cat(sprintf("Saved ACQ_main_summary.csv (%d rows x %d cols) in %.1fs (%.2f h)\n",
              nrow(main_res), ncol(main_res), elapsed, elapsed / 3600))
} else {
  stop("Unknown mode: ", mode, " (expected 'micro', 'smoke256', or 'main')")
}
