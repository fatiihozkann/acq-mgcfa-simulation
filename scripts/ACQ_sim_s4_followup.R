# =====================================================================
# Study 1 Follow-up Simulation: Fixed-Unit (S3) vs. Keying-Specific (S4)
# RI-MG-CFA under Equal vs. Unequal ARS Loadings
#
# Design: 2^4 = 16 cells x 200 replications = 3,200 datasets
#   J       = c(3, 4)
#   keying  = c("each", "mixed")
#   arsload = c("equal", "unequal")
#   ni      = c("none", "yes")
# Fixed baseline (demanding unequal-mean profile from Study 1):
#   Q = 3, LAM_P = .70, LAM_N = -.60, acqvar = "hetero" (SDs .30, .424, .60),
#   acqmean = "diff" (0, .15, .30), phi = .50, n = 200/group,
#   7-point thresholds c(-1.6, -1.0, -0.4, 0.2, 0.8, 1.4), KAPPA3 = .30
#
# Usage:
#   Rscript ACQ_sim_s4_followup.R micro       # 4 cells x 2 reps (2 cores)
#   Rscript ACQ_sim_s4_followup.R run [reps]  # 16 cells x 200 reps (4 cores, resume)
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
  J       = c(3L, 4L),                # items per factor
  keying  = c("each", "mixed"),       # NW item in every factor vs. F1-F2 only
  arsload = c("equal", "unequal"),    # equal (1) vs. NW=1.5, pos balanced to mean 1
  ni      = c("none", "yes")          # true intercept NI (+0.40) on y1_1, y2_1 in G3
)

Q        <- 3L
LAM_P    <- .70
LAM_N    <- -.60
PHI_R    <- .50
SD_A     <- .30
MU_A     <- c(0, .15, .30)
N_GRP    <- 200L
THR      <- c(-1.6, -1.0, -0.4, 0.2, 0.8, 1.4)    # 7 categories
KAPPA3   <- .30                                    # true mean of F1 in group 3
NI_SHIFT <- .40
TRUE_NI  <- c("y1_1", "y2_1")

# Item layout helper (exact mirror of ACQ_sim_pilot.R)
layout_items <- function(J, keying) {
  items <- unlist(lapply(1:Q, function(k) paste0("y", k, "_", 1:J)))
  fac   <- rep(1:Q, each = J)
  pos_in_fac <- rep(1:J, Q)
  nw <- pos_in_fac == J                            # last item of each factor is NW
  if (keying == "mixed") nw[fac == 3] <- FALSE
  list(items = items, fac = fac, nw = nw)
}

# ---------------------------------------------------------------------
# Data generation (exact mirror of ACQ_sim_pilot.R)
# ---------------------------------------------------------------------
Generate <- function(condition, fixed_objects = NULL) {
  L    <- layout_items(condition$J, condition$keying)
  p    <- length(L$items)
  lam  <- ifelse(L$nw, LAM_N, LAM_P)
  Phi  <- matrix(PHI_R, Q, Q); diag(Phi) <- 1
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
    kappa <- c(if (g == 3) KAPPA3 else 0, 0, 0)
    eta   <- MASS::mvrnorm(N_GRP, mu = kappa, Sigma = Phi)
    sdA   <- SD_A * sqrt(c(1, 2, 4)[g])            # hetero 1:2:4 variance ratio
    muA   <- MU_A[g]                               # acqmean = "diff"
    A     <- rnorm(N_GRP, muA, sdA)
    nu    <- rep(0, p)
    if (condition$ni == "yes" && g == 3) nu[L$items %in% TRUE_NI] <- NI_SHIFT
    E     <- matrix(rnorm(N_GRP * p), N_GRP, p) %*% diag(sqrt(1 - lam^2))
    ystar <- eta[, L$fac] %*% diag(lam) + outer(A, a_load) + E +
             matrix(nu, N_GRP, p, byrow = TRUE)
    y <- apply(ystar, 2, function(v) findInterval(v, THR) + 1)
    colnames(y) <- L$items
    out[[g]] <- data.frame(group = g, y)
  }
  do.call(rbind, out)
}

# ---------------------------------------------------------------------
# Model syntax & helpers (mirroring ACQ_sim_pilot.R + S4 extension)
# ---------------------------------------------------------------------
# strategy = "S3": fixed-unit RI loadings (1* on all items)
# strategy = "S4": keying-specific RI loadings (1* on pos items;
#                  single invariant c(anw,anw,anw)* + start(1)* on NW items)
build_syntax <- function(items, fac, nw, strategy = c("S3", "S4")) {
  strategy <- match.arg(strategy)
  lines <- sapply(unique(fac), function(k) {
    f_items <- items[fac == k]
    paste0("F", k, " =~ start(0.7)*", f_items[1], " + ", paste(f_items[-1], collapse = " + "))
  })
  syn <- paste(lines, collapse = "\n")
  if (strategy == "S3") {
    ri_line <- paste0("RI =~ ", paste0("1*", items, collapse = " + "))
  } else {
    terms <- ifelse(
      nw,
      paste0("c(anw,anw,anw)*", items, " + start(1)*", items),
      paste0("1*", items)
    )
    ri_line <- paste0("RI =~ ", paste(terms, collapse = " + "))
  }
  paste0(
    syn, "\n", ri_line,
    "\nRI ~~ NA*RI\n",
    paste0("RI ~~ 0*F", unique(fac), collapse = "\n")
  )
}

safe_cfa <- function(...) {
  tryCatch(suppressWarnings(cfa(...)), error = function(e) NULL)
}

fm <- function(f) {
  if (is.null(f) || !lavInspect(f, "converged")) return(c(cfi = NA_real_, rmsea = NA_real_))
  v <- fitMeasures(f, c("cfi.scaled", "rmsea.scaled"))
  c(cfi = unname(v[1]), rmsea = unname(v[2]))
}

df_of <- function(f) {
  if (is.null(f) || !lavInspect(f, "converged")) return(NA_real_)
  unname(as.numeric(fitMeasures(f, "df")))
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

extract_anw <- function(f) {
  if (is.null(f) || !lavInspect(f, "converged")) return(NA_real_)
  pt <- parTable(f)
  idx <- which(pt$label == "anw")
  if (length(idx) == 0L) return(NA_real_)
  as.numeric(pt$est[idx[1]])
}

# Sequential partial scalar search with score tests (exact Study 1 logic)
partial_search <- function(syn, dat, f_metric, f_scalar, items, fac, max_free = 5) {
  fr <- character(0)
  m0 <- fm(f_metric)
  if (any(is.na(m0))) {
    return(list(freed = fr, fit = NULL, ok = FALSE, min_inv = NA_real_))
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
      return(list(freed = fr, fit = NULL, ok = FALSE, min_inv = min_inv_count(fr, items, fac)))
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
      idx <- which(pt$plabel == pl)
      if (length(idx) == 0L) return(NA_character_)
      r <- pt[idx[1], ]
      paste0(r$lhs, r$op, r$rhs)
    })
    st <- st[!is.na(st$par) & grepl("^y.*~1$", st$par) & !(st$par %in% fr), , drop = FALSE]
    if (nrow(st) == 0) {
      return(list(freed = fr, fit = f, ok = FALSE, min_inv = min_inv_count(fr, items, fac)))
    }
    # Identification guard: preserve >= 1 invariant intercept per factor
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

run_strategy <- function(items, fac, nw, dat, strategy, nw_items, true_ni) {
  syn <- build_syntax(items, fac, nw, strategy = strategy)
  d   <- dat[, c("group", items)]
  fc  <- safe_cfa(syn, data = d, group = "group", estimator = "MLR", std.lv = TRUE)
  fmt <- safe_cfa(syn, data = d, group = "group", estimator = "MLR", std.lv = TRUE,
                  group.equal = "loadings")
  fs  <- safe_cfa(syn, data = d, group = "group", estimator = "MLR", std.lv = TRUE,
                  group.equal = c("loadings", "intercepts"))

  conv_conf <- as.numeric(!is.null(fc) && lavInspect(fc, "converged"))
  conv_met  <- as.numeric(!is.null(fmt) && lavInspect(fmt, "converged"))
  conv_sca  <- as.numeric(!is.null(fs) && lavInspect(fs, "converged"))

  c_ <- fm(fc); m_ <- fm(fmt); s_ <- fm(fs)
  metric_ok <- if (any(is.na(c_)) || any(is.na(m_))) NA_real_ else
    as.numeric((m_["cfi"] - c_["cfi"]) >= -.010 && (m_["rmsea"] - c_["rmsea"]) <= .015)
  scalar_ok <- if (any(is.na(m_)) || any(is.na(s_))) NA_real_ else
    as.numeric((s_["cfi"] - m_["cfi"]) >= -.010 && (s_["rmsea"] - m_["rmsea"]) <= .015)

  ps      <- partial_search(syn, d, fmt, fs, items, fac)
  conv_ps <- as.numeric(!is.null(ps$fit) && lavInspect(ps$fit, "converged"))

  if (conv_ps == 1) {
    fr       <- sub("~1$", "", ps$freed)
    n_freed  <- length(fr)
    min_inv  <- unname(ps$min_inv)
    ps_ok    <- as.numeric(isTRUE(ps$ok))
    tpr      <- if (length(true_ni)) mean(true_ni %in% fr) else NA_real_
    tpr_y1_1 <- if ("y1_1" %in% true_ni) as.numeric("y1_1" %in% fr) else NA_real_
    tpr_y2_1 <- if ("y2_1" %in% true_ni) as.numeric("y2_1" %in% fr) else NA_real_
    fdr      <- if (length(fr)) mean(!(fr %in% true_ni)) else 0
    nwfreed  <- if (length(fr)) mean(fr %in% nw_items) else 0
    lm       <- lat_means(ps$fit)
  } else {
    n_freed  <- NA_real_
    min_inv  <- NA_real_
    ps_ok    <- NA_real_
    tpr      <- NA_real_
    tpr_y1_1 <- NA_real_
    tpr_y2_1 <- NA_real_
    fdr      <- NA_real_
    nwfreed  <- NA_real_
    lm       <- c(m2 = NA_real_, p2 = NA_real_, m3 = NA_real_, cover3 = NA_real_)
  }

  maxr   <- max_lat_r(fc)
  r_gt_1 <- if (is.na(maxr)) NA_real_ else as.numeric(maxr > 1)

  out <- c(
    conv_conf = conv_conf, conv_met = conv_met, conv_sca = conv_sca, conv_ps = conv_ps,
    adm_conf = admissible(fc), adm_ps = admissible(ps$fit),
    maxr_conf = maxr, r_gt_1 = r_gt_1,
    df_conf = df_of(fc), df_met = df_of(fmt), df_sca = df_of(fs),
    cfi_conf = unname(c_["cfi"]), rmsea_conf = unname(c_["rmsea"]),
    metric_ok = metric_ok, scalar_ok = scalar_ok,
    n_freed = n_freed, min_inv = min_inv, ps_ok = ps_ok,
    tpr = tpr, tpr_y1_1 = tpr_y1_1, tpr_y2_1 = tpr_y2_1,
    fdr = fdr, nw_freed = nwfreed,
    m2 = unname(lm["m2"]),
    rej2 = if (is.na(lm["p2"])) NA_real_ else as.numeric(lm["p2"] < .05),
    m3 = unname(lm["m3"]),
    cover3 = unname(lm["cover3"])
  )

  if (strategy == "S4") {
    out <- c(
      out,
      anw      = extract_anw(ps$fit),
      anw_conf = extract_anw(fc),
      anw_sca  = extract_anw(fs)
    )
  }
  out
}

# ---------------------------------------------------------------------
# Analyse
# ---------------------------------------------------------------------
Analyse <- function(condition, dat, fixed_objects = NULL) {
  L        <- layout_items(condition$J, condition$keying)
  true_ni  <- if (condition$ni == "yes") TRUE_NI else character(0)
  nw_items <- L$items[L$nw]

  s3 <- run_strategy(L$items, L$fac, L$nw, dat, "S3", nw_items, true_ni)
  s4 <- run_strategy(L$items, L$fac, L$nw, dat, "S4", nw_items, true_ni)

  names(s3) <- paste0("S3_", names(s3))
  names(s4) <- paste0("S4_", names(s4))
  c(s3, s4)
}

# ---------------------------------------------------------------------
# Summarise: means across converged reps; bias, SD, MAD, RMSE, MCSEs, a_nw
# ---------------------------------------------------------------------
Summarise <- function(condition, results, fixed_objects = NULL) {
  r <- as.data.frame(results)
  out <- colMeans(r, na.rm = TRUE)
  out[is.nan(out)] <- NA_real_

  L    <- layout_items(condition$J, condition$keying)
  p    <- length(L$items)
  n_nw <- sum(L$nw)
  true_anw <- if (condition$arsload == "unequal") {
    lp <- (p - 1.5 * n_nw) / (p - n_nw)
    1.5 / lp
  } else {
    1.0
  }
  out["true_anw"] <- true_anw

  for (s in c("S3", "S4")) {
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

  anw_v <- r[["S4_anw"]]; anw_v <- anw_v[!is.na(anw_v)]
  out["S4_anw_mean"] <- if (length(anw_v) > 0) mean(anw_v) else NA_real_
  out["S4_anw_sd"]   <- if (length(anw_v) > 1) sd(anw_v) else NA_real_

  # Drop intermediate raw per-rep anw column name? Keep S4_anw_mean & S4_anw_sd explicitly
  out <- out[setdiff(names(out), "S4_anw")]
  out
}

# ---------------------------------------------------------------------
# Execution harness with per-cell caching, LPT scheduling & exact seeds
# ---------------------------------------------------------------------
normalize_cell_df <- function(res, i, save_dir) {
  n_err <- if ("ERRORS" %in% names(res)) as.integer(res$ERRORS[1]) else 0L
  n_wrn <- if ("WARNINGS" %in% names(res)) as.integer(res$WARNINGS[1]) else 0L
  drop_cols <- grep("^(ERRORS|WARNINGS|ERROR:|WARNING:)", names(res), value = TRUE)
  if (length(drop_cols) > 0) {
    if (!is.null(save_dir)) {
      ew_cols <- grep("^(ERROR:|WARNING:)", names(res), value = TRUE)
      if (length(ew_cols) > 0 && (isTRUE(n_err > 0L) || isTRUE(n_wrn > 0L))) {
        log_lines <- sapply(ew_cols, function(cn) paste0(cn, " => ", as.character(res[[cn]][1])))
        writeLines(log_lines, file.path(save_dir, sprintf("log_cell_%02d.txt", i)))
      }
    }
    res <- res[, setdiff(names(res), drop_cols), drop = FALSE]
  }
  res$n_errors   <- n_err
  res$n_warnings <- n_wrn
  res
}

run_cells <- function(target_design, replications, ncores, save_dir = NULL, seed = 20260400L) {
  if (!is.null(save_dir)) dir.create(save_dir, showWarnings = FALSE, recursive = TRUE)
  RNGkind("L'Ecuyer-CMRG")
  set.seed(seed)
  cell_seeds <- sample.int(.Machine$integer.max, nrow(target_design))
  n_tot <- nrow(target_design)

  run_one <- function(i) {
    cell_path <- if (!is.null(save_dir)) file.path(save_dir, sprintf("cell_%02d.rds", i)) else NULL
    if (!is.null(cell_path) && file.exists(cell_path)) {
      prev <- tryCatch(readRDS(cell_path), error = function(e) NULL)
      if (is.data.frame(prev) && identical(as.integer(prev$REPLICATIONS[1]), as.integer(replications))) {
        cat(sprintf("[%s] Resumed cell %02d/%d (cached)\n",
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
      cat(sprintf("[%s] Finished cell %02d/%d (J=%d, %-5s, %-7s, ni=%-4s | %.1fs, err=%d, wrn=%d)\n",
                  format(Sys.time(), "%H:%M:%S"), i, n_tot,
                  target_design$J[i], target_design$keying[i],
                  target_design$arsload[i], target_design$ni[i],
                  as.numeric(res$SIM_TIME[1]), res$n_errors[1], res$n_warnings[1]))
      flush.console()
    }
    res
  }

  # Longest-Processing-Time-first schedule (J=4 & ni="yes" first) for better 4-core balance;
  # cell seeds and output row order remain strictly canonical (1..n_tot).
  exec_order <- order(target_design$J, target_design$ni == "yes", decreasing = TRUE)

  if (ncores > 1L) {
    out_exec <- parallel::mclapply(exec_order, run_one,
                                   mc.cores = ncores, mc.preschedule = FALSE)
  } else {
    out_exec <- lapply(exec_order, run_one)
  }
  bad <- sapply(out_exec, function(x) !is.data.frame(x))
  if (any(bad)) stop("Failed cells: ", paste(exec_order[bad], collapse = ", "))

  out_list <- vector("list", n_tot)
  for (k in seq_along(exec_order)) out_list[[exec_order[k]]] <- out_exec[[k]]
  do.call(rbind, out_list)
}

# ---------------------------------------------------------------------
# CLI Entry Point: "micro" | "run [reps]"
# ---------------------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
mode <- if (length(args) > 0) args[1] else "micro"

if (mode == "micro") {
  cat("Running S4 FOLLOW-UP micro check (4 cells x 2 reps, 2 cores)...\n")
  idx <- c(
    which(Design$J == 3 & Design$keying == "each"  & Design$arsload == "equal"   & Design$ni == "none"),
    which(Design$J == 3 & Design$keying == "mixed" & Design$arsload == "unequal" & Design$ni == "yes"),
    which(Design$J == 4 & Design$keying == "each"  & Design$arsload == "unequal" & Design$ni == "yes"),
    which(Design$J == 4 & Design$keying == "mixed" & Design$arsload == "equal"   & Design$ni == "none")
  )
  stopifnot(length(idx) == 4L)
  t0 <- proc.time()[3]
  res <- run_cells(Design[idx, , drop = FALSE], replications = 2L, ncores = 2L, seed = 20260400L)
  el <- proc.time()[3] - t0
  df_diff_c <- res$S3_df_conf - res$S4_df_conf
  df_diff_m <- res$S3_df_met  - res$S4_df_met
  df_diff_s <- res$S3_df_sca  - res$S4_df_sca
  cat(sprintf("MICRO done: %d rows x %d cols in %.1fs (err=%d, wrn=%d)\n",
              nrow(res), ncol(res), el, sum(res$n_errors), sum(res$n_warnings)))
  cat(sprintf("df(S3) - df(S4): conf=[%s], met=[%s], sca=[%s]\n",
              paste(df_diff_c, collapse = ","),
              paste(df_diff_m, collapse = ","),
              paste(df_diff_s, collapse = ",")))
  stopifnot(sum(res$n_errors) == 0L)
  stopifnot(all(df_diff_c == 1), all(df_diff_m == 1), all(df_diff_s == 1))
  print(res[, c("J", "keying", "arsload", "ni", "true_anw", "S4_anw_mean", "S4_anw_sd",
                "S3_conv_ps", "S4_conv_ps", "S3_adm_conf", "S4_adm_conf",
                "S3_bias3", "S4_bias3", "S3_rmse3", "S4_rmse3", "SIM_TIME")])
} else if (mode == "run") {
  reps <- if (length(args) >= 2) as.integer(args[2]) else 200L
  stopifnot(!is.na(reps), reps >= 1L)
  nc <- 4L   # strict CPU budget (4 cores; sens-sim runs concurrently on 5 cores)
  cat(sprintf("Running S4 FOLLOW-UP (%d cells x %d reps = %d datasets, %d cores, seed=20260400L, resume enabled)...\n",
              nrow(Design), reps, nrow(Design) * reps, nc))
  t0 <- proc.time()[3]
  res <- run_cells(Design, replications = reps, ncores = nc,
                   save_dir = "ACQ_s4_cells", seed = 20260400L)
  el <- proc.time()[3] - t0
  write.csv(res, "ACQ_s4_followup_summary.csv", row.names = FALSE)
  saveRDS(res, "ACQ_s4_followup_summary.rds")
  cat(sprintf("Saved ACQ_s4_followup_summary.csv (%d rows x %d cols) in %.1fs (%.2f min) | total err=%d, wrn=%d\n",
              nrow(res), ncol(res), el, el / 60, sum(res$n_errors), sum(res$n_warnings)))
  stopifnot(all(abs((res$S3_df_conf - res$S4_df_conf) - 1) < 1e-8))
  stopifnot(all(abs((res$S3_df_met  - res$S4_df_met)  - 1) < 1e-8))
  stopifnot(all(abs((res$S3_df_sca  - res$S4_df_sca)  - 1) < 1e-8))
  cat("Verified df(S4) == df(S3) - 1 across all 16 cells (configural, metric, scalar).\n")
} else {
  stop("Unknown mode: ", mode, " (expected 'micro' or 'run')")
}
