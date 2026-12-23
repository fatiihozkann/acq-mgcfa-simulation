# =====================================================================
# ACQ x MG-CFA SENSITIVITY STUDY (16 cells x 200 reps = 3,200 datasets)
# Tests robustness to:
#   1) 5-point ordinal estimation: MLR vs. ordered-categorical WLSMV
#      (Wu & Estabrook, 2016 delta parameterization:
#       thresholds + loadings -> + intercepts; strictly nested item~1 partial search)
#   2) ARS distribution: symmetric normal vs. D'Urso et al. (2024)
#      left-censored-at-zero normal (agreeing-only, A >= 0), variance-matched
# Usage:
#   Rscript ACQ_sim_sensitivity.R micro   # 4 cells x 2 reps + nesting/SD checks
#   Rscript ACQ_sim_sensitivity.R run     # 16 cells x 200 reps (5 cores/cell, resume)
# =====================================================================
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", VECLIB_MAXIMUM_THREADS = "1")
suppressPackageStartupMessages({
  library(lavaan)
  library(SimDesign)
  library(MASS)
  library(parallel)
})

# ---------------------------------------------------------------------
# Design (2^4 = 16 cells)
# ---------------------------------------------------------------------
Design <- as.data.frame(createDesign(
  est      = c("MLR_5cat", "WLSMV_5cat"),
  ars_dist = c("normal", "censored"),
  J        = c(3, 4),
  ni       = c("none", "yes")
), stringsAsFactors = FALSE)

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
RC_SD    <- sqrt(0.5 - 1 / (2 * pi))         # Exact SD of max(0, Z) ~ 0.5838194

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
  sds <- SD_A * sqrt(c(1, 2, 4))             # hetero 1:2:4 variance ratio (SDs: 0.300, 0.424, 0.600)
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
        # D'Urso et al. (2024) left-censored-at-zero normal (A >= 0), variance-matched to exact hetero SDs:
        # SD(A) = (0.300, 0.4243, 0.600); E(A) = sds / (sqrt(2*pi) * RC_SD) = (0.2050, 0.2899, 0.4100)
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

# Sequential partial scalar search (strictly nested between metric and scalar):
#   MLR:   ranks by item intercept score X2 (y*~1), frees item intercepts (y*~1)
#   WLSMV: Wu & Estabrook (2016) delta parameterization — ranks candidate items by
#          summed threshold score X2 (y*|t1..t4) and frees item intercepts (y*~1,
#          2 parameters per item across 3 groups, strictly nested between fmt and fs)
partial_search_sens <- function(syn, dat, f_metric, f_scalar, items, fac, is_ord, max_free = 5) {
  freed_items <- character(0)
  m0 <- fm(f_metric)
  if (any(is.na(m0))) return(list(freed = freed_items, fit = NULL, ok = FALSE))
  f <- f_scalar
  eq_vec <- if (is_ord) c("thresholds", "loadings", "intercepts") else c("loadings", "intercepts")
  repeat {
    if (length(freed_items) > 0) {
      gp <- paste0(freed_items, "~1")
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
    if (any(is.na(v))) return(list(freed = freed_items, fit = NULL, ok = FALSE))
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
      st <- st[grepl("[|]t[1-4]$", st$par) & !is.na(st$X2), , drop = FALSE]
      if (nrow(st) == 0) return(list(freed = freed_items, fit = f, ok = FALSE))
      st$item <- sub("[|]t[1-4]$", "", st$par)
      agg <- aggregate(X2 ~ item, data = st, FUN = sum)
    } else {
      st <- st[grepl("^y.*~1$", st$par) & !is.na(st$X2), , drop = FALSE]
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
  conv_conf <- as.numeric(!is.null(fc)  && lavInspect(fc,  "converged"))
  conv_met  <- as.numeric(!is.null(fmt) && lavInspect(fmt, "converged"))
  conv_sca  <- as.numeric(!is.null(fs)  && lavInspect(fs,  "converged"))

  c_ <- fm(fc); m_ <- fm(fmt); s_ <- fm(fs)
  metric_ok <- if (any(is.na(c_)) || any(is.na(m_))) NA_real_ else
    as.numeric((m_["cfi"] - c_["cfi"]) >= -.010 && (m_["rmsea"] - c_["rmsea"]) <= .015)
  scalar_ok <- if (any(is.na(m_)) || any(is.na(s_))) NA_real_ else
    as.numeric((s_["cfi"] - m_["cfi"]) >= -.010 && (s_["rmsea"] - m_["rmsea"]) <= .015)

  ps      <- partial_search_sens(syn, d, fmt, fs, items, fac, is_ord = is_ord)
  ps_conv <- !is.null(ps$fit) && lavInspect(ps$fit, "converged")
  conv_ps <- as.numeric(ps_conv)

  if (ps_conv) {
    fr      <- ps$freed
    n_freed <- as.numeric(length(fr))
    tpr     <- if (length(true_ni)) mean(true_ni %in% fr) else NA_real_
    fdr     <- if (length(fr)) mean(!(fr %in% true_ni)) else 0
    nwf     <- if (length(fr)) mean(fr %in% nw_items) else 0
    lm      <- lat_means(ps$fit)
  } else {
    n_freed <- NA_real_
    tpr     <- NA_real_
    fdr     <- NA_real_
    nwf     <- NA_real_
    lm      <- c(m2 = NA_real_, p2 = NA_real_, m3 = NA_real_, cover3 = NA_real_)
  }
  maxr <- max_lat_r(fc)
  c(conv_conf = conv_conf, conv_met = conv_met, conv_sca = conv_sca, conv_ps = conv_ps,
    adm_conf  = admissible(fc), adm_ps = admissible(ps$fit),
    maxr_conf = maxr, cfi_conf = unname(c_["cfi"]), rmsea_conf = unname(c_["rmsea"]),
    metric_ok = metric_ok, scalar_ok = scalar_ok,
    n_freed = n_freed, ps_ok = as.numeric(isTRUE(ps$ok)),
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
    m3_v <- r[[paste0(s, "_m3")]]; m3_v <- m3_v[!is.na(m3_v)]
    out[paste0(s, "_bias3")]      <- if (length(m3_v) > 0) mean(m3_v) - KAPPA3 else NA_real_
    out[paste0(s, "_sd_m3")]      <- if (length(m3_v) > 1) sd(m3_v) else NA_real_
    out[paste0(s, "_rmse3")]      <- if (length(m3_v) > 0) sqrt(mean((m3_v - KAPPA3)^2)) else NA_real_
    out[paste0(s, "_mcse_bias3")] <- if (length(m3_v) > 1) sd(m3_v) / sqrt(length(m3_v)) else NA_real_

    rej2_v <- r[[paste0(s, "_rej2")]]; rej2_v <- rej2_v[!is.na(rej2_v)]
    p2 <- if (length(rej2_v) > 0) mean(rej2_v) else NA_real_
    out[paste0(s, "_mcse_rej2")]  <- if (length(rej2_v) > 0) sqrt(p2 * (1 - p2) / length(rej2_v)) else NA_real_

    cov3_v <- r[[paste0(s, "_cover3")]]; cov3_v <- cov3_v[!is.na(cov3_v)]
    pc <- if (length(cov3_v) > 0) mean(cov3_v) else NA_real_
    out[paste0(s, "_mcse_cover3")] <- if (length(cov3_v) > 0) sqrt(pc * (1 - pc) / length(cov3_v)) else NA_real_
  }
  out[is.nan(out)] <- NA_real_
  out
}

# ---------------------------------------------------------------------
# Within-cell parallel execution with deterministic L'Ecuyer-CMRG streams
# ---------------------------------------------------------------------
run_cell_parallel <- function(cond, replications, ncores, cell_seed, cell_idx, save_dir = NULL) {
  t_cell <- proc.time()[3]
  RNGkind("L'Ecuyer-CMRG")
  set.seed(cell_seed)
  rep_seeds <- vector("list", replications)
  rep_seeds[[1L]] <- .Random.seed
  if (replications > 1L) {
    for (r in 2L:replications) {
      rep_seeds[[r]] <- parallel::nextRNGStream(rep_seeds[[r - 1L]])
    }
  }

  run_one_rep <- function(r) {
    RNGkind("L'Ecuyer-CMRG")
    assign(".Random.seed", rep_seeds[[r]], envir = .GlobalEnv)
    n_wrn <- 0L
    n_err <- 0L
    wrn_msgs <- character(0)
    err_msgs <- character(0)
    val <- tryCatch(
      withCallingHandlers(
        {
          dat <- Generate(cond)
          Analyse(cond, dat)
        },
        warning = function(w) {
          n_wrn <<- n_wrn + 1L
          wrn_msgs <<- c(wrn_msgs, conditionMessage(w))
          invokeRestart("muffleWarning")
        }
      ),
      error = function(e) {
        n_err <<- n_err + 1L
        err_msgs <<- c(err_msgs, conditionMessage(e))
        NULL
      }
    )
    list(val = val, n_err = n_err, n_wrn = n_wrn,
         wrn_msgs = wrn_msgs, err_msgs = err_msgs)
  }

  run_chunk <- function(idx_vec) {
    lapply(idx_vec, run_one_rep)
  }

  if (ncores > 1L && replications > 1L) {
    # Dynamic chunking (~40 chunks of 5 reps for 200 reps) for low fork overhead + tight load balance
    n_chunks <- min(replications, max(ncores * 8L, ncores))
    chunks <- split(seq_len(replications), cut(seq_len(replications), n_chunks, labels = FALSE))
    chunk_out <- parallel::mclapply(chunks, run_chunk, mc.cores = ncores, mc.preschedule = FALSE)
    bad_chunk <- sapply(chunk_out, function(x) !is.list(x) || inherits(x, "try-error"))
    if (any(bad_chunk)) stop(sprintf("Cell %02d worker failure in chunks: %s",
                                     cell_idx, paste(which(bad_chunk), collapse = ", ")))
    rep_out <- unlist(chunk_out, recursive = FALSE)
  } else {
    rep_out <- lapply(seq_len(replications), run_one_rep)
  }

  n_err <- sum(vapply(rep_out, function(x) x$n_err, integer(1)))
  n_wrn <- sum(vapply(rep_out, function(x) x$n_wrn, integer(1)))
  if (!is.null(save_dir) && (n_err > 0L || n_wrn > 0L)) {
    all_errs <- unlist(lapply(rep_out, `[[`, "err_msgs"))
    all_wrns <- unlist(lapply(rep_out, `[[`, "wrn_msgs"))
    log_lines <- c(
      sprintf("cell=%02d est=%s ars_dist=%s J=%d ni=%s err=%d wrn=%d",
              cell_idx, cond$est[1], cond$ars_dist[1], cond$J[1], cond$ni[1], n_err, n_wrn),
      if (length(all_errs) > 0) c("ERRORS:", paste0("  ", names(table(all_errs)), " [n=", as.integer(table(all_errs)), "]")),
      if (length(all_wrns) > 0) c("WARNINGS:", paste0("  ", names(table(all_wrns)), " [n=", as.integer(table(all_wrns)), "]"))
    )
    writeLines(log_lines, file.path(save_dir, sprintf("log_cell_%02d.txt", cell_idx)))
  }

  vals <- lapply(rep_out, `[[`, "val")
  ok_vals <- !vapply(vals, is.null, logical(1))
  if (!any(ok_vals)) stop(sprintf("All replications failed in cell %02d", cell_idx))
  res_mat <- do.call(rbind, vals[ok_vals])
  summ <- Summarise(cond, res_mat)

  sim_time <- unname(proc.time()[3] - t_cell)
  res <- cbind(
    as.data.frame(cond, stringsAsFactors = FALSE),
    as.data.frame(as.list(summ), check.names = FALSE)
  )
  res$REPLICATIONS <- as.integer(replications)
  res$SIM_TIME     <- sim_time
  res$SEED         <- as.integer(cell_seed)
  res$COMPLETED    <- format(Sys.time(), "%a %b %d %H:%M:%S %Y")
  res$n_errors     <- as.integer(n_err)
  res$n_warnings   <- as.integer(n_wrn)
  rownames(res)    <- NULL
  res
}

run_cells <- function(target_design, replications, ncores, save_dir = NULL, seed = 20260200L) {
  if (!is.null(save_dir)) dir.create(save_dir, showWarnings = FALSE, recursive = TRUE)
  RNGkind("L'Ecuyer-CMRG"); set.seed(seed)
  cell_seeds <- sample.int(.Machine$integer.max, nrow(target_design))
  n_tot <- nrow(target_design)
  out <- vector("list", n_tot)

  for (i in seq_len(n_tot)) {
    cp <- if (!is.null(save_dir)) file.path(save_dir, sprintf("cell_%02d.rds", i)) else NULL
    if (!is.null(cp) && file.exists(cp)) {
      prev <- tryCatch(readRDS(cp), error = function(e) NULL)
      if (is.data.frame(prev) && identical(as.integer(prev$REPLICATIONS[1]), as.integer(replications))) {
        cat(sprintf("[%s] Resumed cell %02d/%d (%s, %s, J=%d, ni=%s)\n",
                    format(Sys.time(), "%H:%M:%S"), i, n_tot,
                    target_design$est[i], target_design$ars_dist[i],
                    target_design$J[i], target_design$ni[i]))
        flush.console()
        out[[i]] <- prev
        next
      }
    }
    res <- run_cell_parallel(
      cond = target_design[i, , drop = FALSE],
      replications = replications,
      ncores = ncores,
      cell_seed = cell_seeds[i],
      cell_idx = i,
      save_dir = save_dir
    )
    if (!is.null(cp)) saveRDS(res, cp)
    cat(sprintf("[%s] Finished cell %02d/%d (%s, %s, J=%d, ni=%s | %.1fs, err=%d, wrn=%d, S1_conv_ps=%.3f, S3_conv_ps=%.3f)\n",
                format(Sys.time(), "%H:%M:%S"), i, n_tot,
                res$est[1], res$ars_dist[1], res$J[1], res$ni[1],
                as.numeric(res$SIM_TIME[1]), res$n_errors[1], res$n_warnings[1],
                res$S1_conv_ps[1], res$S3_conv_ps[1]))
    flush.console()
    out[[i]] <- res
  }
  do.call(rbind, out)
}

# ---------------------------------------------------------------------
# Entry point
# ---------------------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
mode <- if (length(args) > 0) args[1] else "micro"

if (mode == "micro") {
  cat("=== Check 1: Variance-matched left-censored-at-zero ARS scaling ===\n")
  sds <- SD_A * sqrt(c(1, 2, 4))
  theo_means <- sds / (sqrt(2 * pi) * RC_SD)
  cat(sprintf("RC_SD = %.7f\n", RC_SD))
  cat(sprintf("Theoretical SDs   = (%.4f, %.4f, %.4f)\n", sds[1], sds[2], sds[3]))
  cat(sprintf("Theoretical Means = (%.4f, %.4f, %.4f), G3-G1 = %.4f\n",
              theo_means[1], theo_means[2], theo_means[3], theo_means[3] - theo_means[1]))
  set.seed(2026)
  for (g in 1:3) {
    A <- (sds[g] / RC_SD) * pmax(0, rnorm(500000L))
    cat(sprintf("  Group %d (N=500k): emp_sd = %.4f, emp_mean = %.4f\n", g, sd(A), mean(A)))
    stopifnot(abs(sd(A) - sds[g]) < 0.005, abs(mean(A) - theo_means[g]) < 0.005)
  }

  cat("\n=== Check 2: Strictly nested WLSMV partial-scalar df check ===\n")
  set.seed(42)
  cond_chk <- data.frame(est = "WLSMV_5cat", ars_dist = "censored", J = 3, ni = "yes", stringsAsFactors = FALSE)
  dat_chk <- Generate(cond_chk)
  L_chk <- layout_items(3)
  for (st_nm in c("S1", "S2", "S3")) {
    it <- if (st_nm == "S2") L_chk$items[!L_chk$nw] else L_chk$items
    fc_vec <- if (st_nm == "S2") L_chk$fac[!L_chk$nw] else L_chk$fac
    syn <- build_syntax(it, fc_vec, ri = (st_nm == "S3"))
    d <- dat_chk[, c("group", it)]
    fmt <- safe_cfa(syn, data = d, group = "group", ordered = it, estimator = "WLSMV", std.lv = TRUE,
                    group.equal = c("thresholds", "loadings"))
    fs  <- safe_cfa(syn, data = d, group = "group", ordered = it, estimator = "WLSMV", std.lv = TRUE,
                    group.equal = c("thresholds", "loadings", "intercepts"))
    fp1 <- safe_cfa(syn, data = d, group = "group", ordered = it, estimator = "WLSMV", std.lv = TRUE,
                    group.equal = c("thresholds", "loadings", "intercepts"), group.partial = "y1_1~1")
    fp2 <- safe_cfa(syn, data = d, group = "group", ordered = it, estimator = "WLSMV", std.lv = TRUE,
                    group.equal = c("thresholds", "loadings", "intercepts"), group.partial = c("y1_1~1", "y2_1~1"))
    df_m <- as.integer(fitMeasures(fmt, "df"))
    df_s <- as.integer(fitMeasures(fs,  "df"))
    df_1 <- as.integer(fitMeasures(fp1, "df"))
    df_2 <- as.integer(fitMeasures(fp2, "df"))
    cat(sprintf("  %s: df(fmt)=%d < df(fp2)=%d < df(fp1)=%d < df(fs)=%d | fs-fp1=%d, fs-fp2=%d | conv=%s\n",
                st_nm, df_m, df_2, df_1, df_s, df_s - df_1, df_s - df_2,
                all(sapply(list(fmt, fs, fp1, fp2), lavInspect, what = "converged"))))
    stopifnot(df_1 == df_s - 2L, df_2 == df_s - 4L, df_m < df_2)
  }

  cat("\n=== Check 3: SENSITIVITY micro run (4 cells x 2 reps, 2 cores/cell) ===\n")
  idx <- which(Design$J == 3 & Design$ni == "yes")
  t0 <- proc.time()[3]
  res <- run_cells(Design[idx, , drop = FALSE], replications = 2L, ncores = 2L)
  cat(sprintf("Micro done in %.1fs (err=%d, wrn=%d)\n",
              proc.time()[3] - t0, sum(res$n_errors), sum(res$n_warnings)))
  print(res[, c("est", "ars_dist", "S1_conv_conf", "S1_conv_met", "S1_conv_sca", "S1_conv_ps",
                "S3_conv_ps", "S1_fdr", "S3_fdr", "S1_bias3", "S2_bias3", "S3_bias3",
                "S3_cover3", "S3_mcse_bias3", "SIM_TIME")])
  stopifnot(sum(res$n_errors) == 0L)
} else if (mode == "run") {
  nc <- min(5L, parallel::detectCores() - 1L)
  cat(sprintf("Running SENSITIVITY study v2 (16 cells x 200 reps = 3,200 datasets, %d cores/cell)...\n", nc))
  t0 <- proc.time()[3]
  res <- run_cells(Design, replications = 200L, ncores = nc, save_dir = "ACQ_sens_cells_v2")
  el <- proc.time()[3] - t0
  write.csv(res, "ACQ_sensitivity_summary.csv", row.names = FALSE)
  saveRDS(res, "ACQ_sensitivity_summary.rds")
  cat(sprintf("Saved ACQ_sensitivity_summary.csv (%d rows x %d cols) in %.1fs (%.2f min), total err=%d, wrn=%d\n",
              nrow(res), ncol(res), el, el / 60, sum(res$n_errors), sum(res$n_warnings)))
} else {
  stop("Unknown mode: ", mode)
}
