###############################################################################
# helper/public_cf_engine.R
# =========================
# Dataset-agnostic cash-flow pricing engine for applying the econometric
# framework of "Cash-Flow Pricing of Non-Traded Assets" to any panel of
# cohort-grouped non-traded cash flows (insurance claim pools, consumer/SME
# loans, residential/commercial mortgages, offshore energy fields, etc.).
#
# Built directly on top of the repository's production helpers:
#   - helper/objective.R             (monthly grid padding, fast.unit.errors, U)
#   - helper/admissible.R            (compact domain Theta, fit.admissible)
#   - helper/fixedb.R                (Kiefer-Vogelsang fixed-b p-values/crits)
#   - helper/inference.R             (calendar-distance Bartlett HAC)
#   - helper/pool_vintage.R          (constant-composition EW/FW VYPs)
#   - helper/jive_pathiv_extensions.R (U-norm, direct c_v test, H_0^*, Path-IV,
#                                     log-linear deflator)
#
# Canonical Cash-Flow Schema (unit-level EW):
#   Required columns:
#     Fund.ID : character unique unit identifier
#     Date    : Date (month-end YYYY-MM-DD)
#     CON     : numeric <= 0 (capital outflows / inception outlay per unit)
#     DIS     : numeric >= 0 (cash inflows / distributions + terminal value)
#     CF      : numeric (= CON + DIS; per unit of outlay for EW, or multiplied
#               by Size for FW following helper/pool_vintage.R & objective.R)
#     NAV     : numeric residual valuation stock (0 after terminal booking)
#     Vintage : numeric calendar cohort index (integer year for annual cohorts,
#               e.g. 1988..2007; or year + (q-1)/4 for quarterly cohorts)
#     type    : character sub-class / strategy / line / credit-grade label
#     Size    : numeric > 0 strictly F_{t_v^0}-measurable unit size (for FW)
#
# See empirical/public/ADDING_A_DATASET.md for the full onboarding recipe.
###############################################################################

suppressPackageStartupMessages({
  library(data.table)
})

if (!exists("pool.all.vintages"))       source("helper/pool_vintage.R")
if (!exists("MC.SETTINGS"))             source("simulation/mc_driver.R")
if (!exists("direct.cv.diagnostics"))   source("helper/jive_pathiv_extensions.R")

# =============================================================================
# 1. Schema Validation, Factor Loading, and EW -> (EW, FW, VYP) Builder
# =============================================================================

#' Load a monthly benchmark factor file (must contain Date, RF, MKT).
load_benchmark_factors <- function(path, date_col = "Date") {
  df <- read.csv(path, stringsAsFactors = FALSE)
  df$Date <- as.Date(df[[date_col]])
  if (!all(c("RF", "MKT") %in% names(df))) {
    stop("Factor file must contain columns RF and MKT: ", path)
  }
  df$Alpha <- 1.0
  df <- df[order(df$Date), ]
  rownames(df) <- NULL
  df
}

#' Validate a unit-level EW cash-flow panel against the canonical schema.
validate_cf_panel <- function(df, factors = NULL, label = "panel") {
  req <- c("Fund.ID", "Date", "CF", "NAV", "CON", "DIS", "Vintage", "type", "Size")
  miss <- setdiff(req, names(df))
  if (length(miss)) stop("[", label, "] Missing required columns: ", paste(miss, collapse = ", "))

  d <- as.Date(df$Date)
  if (anyNA(d)) stop("[", label, "] Non-parseable Date entries found")
  non_me <- format(d + 1L, "%d") != "01"
  if (any(non_me)) {
    stop("[", label, "] Found ", sum(non_me), " non-month-end dates (first: ", d[which(non_me)[1]], ")")
  }
  if (any(!is.finite(df$CF) | !is.finite(df$Size) | !is.finite(df$Vintage))) {
    stop("[", label, "] Non-finite values in CF, Size, or Vintage")
  }
  if (any(df$Size <= 0)) stop("[", label, "] Size must be strictly positive (ex-ante measurable)")
  cf_diff <- max(abs(df$CF - (df$CON + df$DIS)))
  if (cf_diff > 1e-6) {
    stop("[", label, "] CF != CON + DIS (max abs diff = ", signif(cf_diff, 3), ")")
  }

  if (!is.null(factors)) {
    f_min <- min(factors$Date); f_max <- max(factors$Date)
    if (min(d) < f_min || max(d) > f_max) {
      stop(sprintf("[%s] Cash-flow dates [%s, %s] exceed factor calendar [%s, %s]",
                   label, min(d), max(d), f_min, f_max))
    }
  }

  # Compact diagnostic summary by type
  dt <- as.data.table(df)
  units <- dt[, .(Vintage = Vintage[1], Size = Size[1], n_rows = .N), by = .(type, Fund.ID)]
  by_v  <- units[, .N, by = .(type, Vintage)]
  summ  <- by_v[, .(
    V_total = .N,
    V_elig  = sum(N >= 2L),
    n_units = sum(N),
    n_min   = min(N),
    n_med   = as.integer(median(N)),
    n_max   = max(N)
  ), by = type]
  invisible(as.data.frame(summ))
}

#' Given a validated EW unit-level cash-flow panel (one or multiple types),
#' construct the repo-standard quadruple: EW unit, FW unit (Size-scaled),
#' constant-composition EW VYP, and constant-composition FW VYP.
build_cf_panel_quad <- function(ew_df) {
  ew <- as.data.table(copy(ew_df))
  ew[, Date := as.Date(Date)]
  setorder(ew, type, Vintage, Fund.ID, Date)

  fw <- copy(ew)
  fw[, `:=`(CF = CF * Size, CON = CON * Size, DIS = DIS * Size, NAV = NAV * Size)]

  types <- unique(ew$type)
  vyp_ew <- rbindlist(lapply(types, function(tp) {
    pool.all.vintages(as.data.frame(ew[type == tp]), fund.size.weighting = FALSE)
  }))
  vyp_fw <- rbindlist(lapply(types, function(tp) {
    pool.all.vintages(as.data.frame(fw[type == tp]), fund.size.weighting = TRUE)
  }))

  list(
    ew     = as.data.frame(ew),
    fw     = as.data.frame(fw),
    vyp_ew = as.data.frame(vyp_ew),
    vyp_fw = as.data.frame(vyp_fw)
  )
}

#' Prepare contiguous-grid fast.units objects (unit-level and VYP) for one type.
prepare_benchmark_fast <- function(df_units, df_vyp, factors, type_code,
                                   drop_vintages = numeric(0),
                                   outlay_scale = 1.0,
                                   origin_convention = "first.cf") {
  du <- df_units[df_units$type == type_code & !(df_units$Vintage %in% drop_vintages), ]
  dv <- df_vyp[df_vyp$type == type_code & !(df_vyp$Vintage %in% drop_vintages), ]
  if (nrow(du) == 0L || nrow(dv) == 0L) stop("No rows left for type=", type_code)
  du$Date <- as.Date(du$Date)
  dv$Date <- as.Date(dv$Date)

  # Optional inception outlay scaling (e.g. 1 - e for net-of-expense insurance premiums)
  if (outlay_scale != 1.0) {
    du$CON <- du$CON * outlay_scale
    du$CF  <- du$CON + du$DIS
    dv$CON <- dv$CON * outlay_scale
    dv$CF  <- dv$CON + dv$DIS
  }

  t_max <- max(du$Date)
  du_pad <- pad.all.units(du, origin.convention = origin_convention, t.max = t_max, fast = TRUE)
  dv_pad <- pad.all.units(dv, origin.convention = origin_convention, t.max = t_max, fast = TRUE)

  m_u <- merge(du_pad, factors[, c("Date", "RF", "MKT", "Alpha")], by = "Date")
  m_v <- merge(dv_pad, factors[, c("Date", "RF", "MKT", "Alpha")], by = "Date")
  m_u <- m_u[order(m_u$Fund.ID, m_u$Date), ]
  m_v <- m_v[order(m_v$Fund.ID, m_v$Date), ]

  list(
    fp_u = prepare.fast(m_u, c("RF", "MKT", "Alpha")),
    fp_v = prepare.fast(m_v, c("RF", "MKT", "Alpha"))
  )
}

# =============================================================================
# 2. Domain, Path-IV Builder, and 1D / 2D Estimators
# =============================================================================

make_benchmark_domain <- function(fp, par_names, fixed = NULL,
                                  mkt_bounds = c(-2.0, 4.0),
                                  alpha_bounds = c(-0.025, 0.025),
                                  gross_floor = 0.08) {
  rows <- min(fp$grids$k0):nrow(fp$X)
  months <- data.frame(Date = rows, fp$X[rows, , drop = FALSE])
  if (length(fixed)) {
    for (nm in names(fixed)) months$RF <- months$RF + fixed[[nm]] * months[[nm]]
  }
  admissible.constraints(months, par_names, floor = gross_floor,
                         mkt.bounds = mkt_bounds, alpha.bounds = alpha_bounds)
}

#' Default purely F^pub-measurable Path-IV instrument using a deterministic
#' decaying payout profile calibrated only to the approximate asset-class
#' duration. Pass a fixed decay_rate to keep realized payoffs out of the instrument; the
#' run_cf_benchmark() default ties it to T_eff, which is estimated from realized payoffs.
#' This profile is not the paper's J-curve proxy and does not reproduce its Path-IV on Preqin.
build_default_path_iv <- function(fp_v, ref_alpha = 0.0, ref_beta = 0.0,
                                  decay_rate = 0.5, max_lags = 9L,
                                  lag_step_months = 12L, first_lag_months = 6L) {
  X <- fp_v$X
  Tlen <- nrow(X)
  G <- 1 + X[, "RF"] + ref_alpha + ref_beta * X[, "MKT"]
  s_beta <- c(0, cumsum(X[, "MKT"] / G))
  lags <- seq_len(max_lags)
  w <- exp(-decay_rate * (lags - 1))
  w <- w / sum(w)
  h_off <- as.integer(first_lag_months + lag_step_months * (lags - 1L))
  n_g <- nrow(fp_v$grids)
  z_g <- numeric(n_g)
  for (g in seq_len(n_g)) {
    k0 <- fp_v$grids$k0[g]
    r_pay <- pmin(k0 + h_off, Tlen)
    z_g[g] <- -sum(w * (s_beta[r_pay + 1L] - s_beta[k0 + 1L]))
  }
  z_g[fp_v$unit.grid]
}

#' Calendar-distance Bartlett bandwidth & weight matrix supporting both
#' annual cohorts (vintage_step = 1) and quarterly cohorts (vintage_step = 0.25).
cohort_bartlett_kernel <- function(vintages, vintage_step = 1.0, bw = "llsw") {
  V <- length(vintages)
  S_steps <- if (identical(bw, "llsw")) hac.bandwidth.llsw(V) else as.numeric(bw)
  # Convert vintage distance to lattice steps so S = ceil(1.3*sqrt(V)) is in cohort units
  dist_steps <- abs(outer(vintages, vintages, "-")) / vintage_step
  K <- pmax(1 - dist_steps / S_steps, 0)
  list(K = K, S = S_steps, V = V, b = S_steps / V)
}

fit_benchmark_l2_1d <- function(fp_v, alpha_fixed, max_month = 0L, loglin = FALSE,
                                mkt_bounds = c(-2.0, 4.0), gross_floor = 0.08) {
  con <- make_benchmark_domain(fp_v, "MKT", fixed = c(Alpha = alpha_fixed),
                               mkt_bounds = mkt_bounds, gross_floor = gross_floor)
  br <- if (loglin) mkt_bounds else feasible.interval(con)
  obj <- function(b) {
    th <- c(MKT = b, Alpha = alpha_fixed)
    e <- if (loglin) fast.unit.errors.loglin(th, fp_v, max_month) else fast.unit.errors(th, fp_v, max_month)
    if (any(!is.finite(e))) return(1e10)
    mean(e^2)
  }
  o <- stats::optimize(obj, br, tol = 1e-9)
  list(beta = o$minimum, val = o$objective,
       at_bound = (o$minimum <= br[1] + 1e-5 || o$minimum >= br[2] - 1e-5), br = br)
}

fit_benchmark_u_1d <- function(fp_u, sizes, alpha_fixed, max_month = 0L, A_ref = NULL,
                               loglin = FALSE, mkt_bounds = c(-2.0, 4.0), gross_floor = 0.08) {
  con <- make_benchmark_domain(fp_u, "MKT", fixed = c(Alpha = alpha_fixed),
                               mkt_bounds = mkt_bounds, gross_floor = gross_floor)
  br <- if (loglin) mkt_bounds else feasible.interval(con)
  obj <- function(b) {
    th <- c(MKT = b, Alpha = alpha_fixed)
    fast.u.norm.criterion(th, fp_u, max_month, sizes = sizes, A.ref = A_ref, loglin = loglin)
  }
  grid <- seq(br[1], br[2], length.out = 81L)
  gv <- vapply(grid, obj, 0)
  k <- which.min(gv)
  o <- stats::optimize(obj, c(grid[max(1L, k - 1L)], grid[min(length(grid), k + 1L)]), tol = 1e-9)
  list(beta = o$minimum, val = o$objective,
       at_bound = (o$minimum <= br[1] + 1e-5 || o$minimum >= br[2] - 1e-5), br = br)
}

fit_benchmark_joint_2d <- function(fp_u, fp_v, sizes, max_month = 0L, A_ref = NULL,
                                   mode = c("U", "L2"), loglin = FALSE,
                                   mkt_bounds = c(-2.0, 4.0), alpha_bounds = c(-0.025, 0.025),
                                   gross_floor = 0.08) {
  mode <- match.arg(mode)
  fp_dom <- if (mode == "U") fp_u else fp_v
  con <- make_benchmark_domain(fp_dom, c("MKT", "Alpha"),
                               mkt_bounds = mkt_bounds, alpha_bounds = alpha_bounds,
                               gross_floor = gross_floor)
  f <- if (mode == "U") {
    function(p) fast.u.norm.criterion(p, fp_u, max_month, sizes = sizes, A.ref = A_ref, loglin = loglin)
  } else {
    function(p) {
      e <- if (loglin) fast.unit.errors.loglin(p, fp_v, max_month) else fast.unit.errors(p, fp_v, max_month)
      if (any(!is.finite(e))) return(1e10)
      mean(e^2)
    }
  }
  a_grid <- seq(max(alpha_bounds[1] + 0.002, -0.018), min(alpha_bounds[2] - 0.002, 0.012), by = 0.003)
  b_grid <- seq(max(mkt_bounds[1] + 0.5, -1.0), min(mkt_bounds[2] - 0.5, 2.0), by = 0.5)
  best_v <- Inf; best_p <- c(MKT = 0.0, Alpha = 0.0)
  for (a in a_grid) for (b in b_grid) {
    p <- c(MKT = b, Alpha = a)
    if (!loglin && !in.domain(p, con)) next
    v <- f(p)
    if (is.finite(v) && v < best_v) { best_v <- v; best_p <- p }
  }
  ps <- c(MKT = 1.0, Alpha = 0.001)
  if (loglin) {
    o <- stats::optim(best_p, f, method = "L-BFGS-B",
                      lower = c(mkt_bounds[1], alpha_bounds[1]),
                      upper = c(mkt_bounds[2], alpha_bounds[2]),
                      control = list(parscale = ps, factr = 1e7))
    list(par = o$par, val = o$value,
         at_bound = any(o$par <= c(mkt_bounds[1], alpha_bounds[1]) + 1e-5 |
                        o$par >= c(mkt_bounds[2], alpha_bounds[2]) - 1e-5))
  } else {
    starts <- c(list(best_p), admissible.starts(c(MKT = 0, Alpha = 0), con, ps, frac = 0.7))
    fit <- fit.admissible(f, starts, con, ps, smooth = TRUE)
    list(par = fit$par, val = fit$value, at_bound = length(active.constraints(fit$par, con)) > 0)
  }
}

# =============================================================================
# 3. Inference, Identification Geometry, Trade-Off Curve, Fixed-Beta & Sweep
# =============================================================================

gh_beta_at_alpha <- function(beta, alpha, fp_u, sizes, max_month, A_ref = NULL,
                             delta = 1e-4, loglin = FALSE) {
  fn <- function(b) fast.u.vintage.vec(c(MKT = b, Alpha = alpha), fp_u, max_month,
                                       sizes = sizes, A.ref = A_ref, loglin = loglin)
  u0 <- fn(beta); up <- fn(beta + delta); um <- fn(beta - delta)
  if (is.null(u0) || is.null(up) || is.null(um)) return(NULL)
  list(g = (up$u - um$u) / (2 * delta),
       h = (up$u + um$u - 2 * u0$u) / (delta^2),
       u = u0$u, vint = u0$vint, V = length(u0$u))
}

#' First-step-corrected Bartlett fixed-b Wald SE and null-score test for
#' two-step scale-normalized \breve{U}_{v,H} (Paper Eq. 14).
eval_twostep_beta_inference <- function(fp_u, sizes, alpha_anchor, b0_hat, H_months,
                                        beta_eval, alpha_eval, vintage_step = 1.0,
                                        loglin = FALSE, db = 1e-3) {
  g0 <- gh_beta_at_alpha(b0_hat, alpha_anchor, fp_u, sizes, 0L, NULL, loglin = loglin)
  H0 <- mean(g0$h)
  bk <- cohort_bartlett_kernel(g0$vint, vintage_step = vintage_step)
  V  <- bk$V; b_rat <- bk$b; K <- bk$K
  hac_var <- function(x) { xc <- x - mean(x); max(1e-18, as.numeric(crossprod(xc, K %*% xc)) / V) }

  A0 <- compute.A.ref(fp_u, H_months, ref = c(MKT = b0_hat,      Alpha = alpha_anchor), loglin = loglin)
  Ap <- compute.A.ref(fp_u, H_months, ref = c(MKT = b0_hat + db, Alpha = alpha_anchor), loglin = loglin)
  Am <- compute.A.ref(fp_u, H_months, ref = c(MKT = b0_hat - db, Alpha = alpha_anchor), loglin = loglin)

  gN <- gh_beta_at_alpha(beta_eval, alpha_eval, fp_u, sizes, H_months, A0, loglin = loglin)
  gp <- gh_beta_at_alpha(beta_eval, alpha_eval, fp_u, sizes, H_months, Ap, loglin = loglin)
  gm <- gh_beta_at_alpha(beta_eval, alpha_eval, fp_u, sizes, H_months, Am, loglin = loglin)
  if (is.null(gN) || is.null(gp) || is.null(gm) || !is.finite(H0) || abs(H0) < 1e-12) {
    return(list(se_wald = NA_real_, t_score = NA_real_, p_score = NA_real_,
                b_rat = b_rat, crit = fixedb.crit.t(0.05, b_rat)))
  }
  Gb <- (mean(gp$g) - mean(gm$g)) / (2 * db)
  cv <- if (H_months == 0L) gN$g else (gN$g - (Gb / H0) * g0$g)
  lam <- hac_var(cv)
  H_eval <- mean(gN$h)
  se_wald <- if (is.finite(H_eval) && H_eval > 1e-10) sqrt(lam / (V * H_eval^2)) else NA_real_
  t_score <- mean(cv) / sqrt(lam / V)
  p_score <- fixedb.q1.pvalue(t_score^2, b_rat)
  list(se_wald = se_wald, t_score = t_score, p_score = p_score,
       b_rat = b_rat, crit = fixedb.crit.t(0.05, b_rat))
}

#' Proposition 3 identification geometry (m_F, s_F, CV, Fbar*, local trade-off slope).
compute_id_geometry <- function(fp_v, theta_eval, H_months, theta_ref, loglin = FALSE) {
  efn <- function(a, b) {
    th <- c(MKT = b, Alpha = a)
    if (loglin) fast.unit.errors.loglin(th, fp_v, 0L) else fast.unit.errors(th, fp_v, 0L)
  }
  a0 <- theta_eval[["Alpha"]]; b0 <- theta_eval[["MKT"]]; dd <- 1e-5
  Ja <- (efn(a0 + dd, b0) - efn(a0 - dd, b0)) / (2 * dd)
  Jb <- (efn(a0, b0 + dd) - efn(a0, b0 - dd)) / (2 * dd)
  Fb <- Jb / Ja
  geo <- function(wv) {
    om <- wv * Ja^2 / sum(wv * Ja^2)
    mF <- sum(om * Fb); m2 <- sum(om * Fb^2); sF <- sqrt(max(0, m2 - mF^2))
    Fstar <- m2 / mF
    c(mF = mF, sF = sF, CV = sF / abs(mF), Fstar = Fstar, slope_per_1pct_yr = -(0.01 / 12) / Fstar)
  }
  sc_fn <- if (loglin) fast.horizon.scale.loglin else fast.horizon.scale
  sc_eval <- sc_fn(theta_eval, fp_v, H_months)
  sc_ref  <- sc_fn(theta_ref,  fp_v, H_months)
  list(u0 = geo(rep(1, fp_v$n.units)), unorm = geo((sc_eval / sc_ref)^2), raw = geo(sc_eval^2))
}

#' Trade-off curve beta_hat(alpha) & break-even alpha_be(beta = beta_null) with
#' first-step-corrected Wald bands and null-evaluated fixed-b score confidence set.
compute_tradeoff_curve <- function(fp_u, sizes, alpha_anchor, b0_hat, H_months,
                                   beta_null = 0.0, a_grid = seq(-0.016, 0.006, by = 0.0005),
                                   vintage_step = 1.0, loglin = FALSE,
                                   mkt_bounds = c(-2.0, 4.0), gross_floor = 0.08) {
  A_ref <- compute.A.ref(fp_u, H_months, ref = c(MKT = b0_hat, Alpha = alpha_anchor), loglin = loglin)
  n_a <- length(a_grid)
  beta_hat <- numeric(n_a); se_wald <- numeric(n_a); p_bnull <- numeric(n_a)
  for (i in seq_len(n_a)) {
    a <- a_grid[i]
    f1 <- fit_benchmark_u_1d(fp_u, sizes, a, H_months, A_ref, loglin, mkt_bounds, gross_floor)
    beta_hat[i] <- f1$beta
    inf_h <- eval_twostep_beta_inference(fp_u, sizes, alpha_anchor, b0_hat, H_months,
                                         f1$beta, a, vintage_step, loglin)
    inf_0 <- eval_twostep_beta_inference(fp_u, sizes, alpha_anchor, b0_hat, H_months,
                                         beta_null, a, vintage_step, loglin)
    se_wald[i] <- inf_h$se_wald
    p_bnull[i] <- inf_0$p_score
  }
  hh <- beta_hat - beta_null
  chg <- which(is.finite(hh[-1]) & is.finite(hh[-n_a]) & hh[-1] * hh[-n_a] <= 0)
  a_be <- NA_real_
  if (length(chg)) {
    roots <- vapply(chg, function(j) {
      tryCatch(stats::uniroot(function(a) fit_benchmark_u_1d(fp_u, sizes, a, H_months, A_ref,
                                                             loglin, mkt_bounds, gross_floor)$beta - beta_null,
                              c(a_grid[j], a_grid[j + 1L]), tol = 1e-7)$root, error = function(e) NA_real_)
    }, 0)
    roots <- roots[is.finite(roots)]
    if (length(roots)) a_be <- roots[which.min(abs(roots - alpha_anchor))]
  }
  acc <- is.finite(p_bnull) & p_bnull >= 0.05
  a_sl <- if (is.finite(a_be)) a_be else alpha_anchor
  da <- 5e-4
  bp <- fit_benchmark_u_1d(fp_u, sizes, a_sl + da, H_months, A_ref, loglin, mkt_bounds, gross_floor)$beta
  bm <- fit_benchmark_u_1d(fp_u, sizes, a_sl - da, H_months, A_ref, loglin, mkt_bounds, gross_floor)$beta
  list(
    a_be_pct_yr       = 1200 * a_be,
    ci_lo_pct_yr      = if (any(acc)) 1200 * min(a_grid[acc]) else NA_real_,
    ci_hi_pct_yr      = if (any(acc)) 1200 * max(a_grid[acc]) else NA_real_,
    ci_bounded        = any(acc) && !acc[1] && !acc[n_a],
    slope_per_1pct_yr = ((bp - bm) / (2 * da)) * (0.01 / 12),
    curve = data.frame(
      alpha_mo = a_grid, alpha_pct_yr = 1200 * a_grid,
      beta_hat = beta_hat, se_wald = se_wald, p_score_bnull = p_bnull,
      stringsAsFactors = FALSE
    )
  )
}

#' Online Supplement Remark B.8: Fixed-beta abnormal-return estimator
#'   hat_alpha|_{beta = beta_null} = argmin_alpha \breve{U}_{v,H*}(alpha, beta_null)
#' with first-step-corrected Wald SE and null-evaluated fixed-b score 95% CI.
compute_fixed_beta_alpha <- function(fp_u, sizes, H_months, beta_null = 0.0,
                                     alpha_tests = c(0.0), alpha_bounds = c(-0.025, 0.020),
                                     vintage_step = 1.0, loglin = FALSE) {
  f_u0 <- function(a) fast.u.norm.criterion(c(MKT = beta_null, Alpha = a), fp_u, 0L, sizes = sizes, loglin = loglin)
  a0_hat <- stats::optimize(f_u0, alpha_bounds, tol = 1e-9)$minimum
  A_ref  <- compute.A.ref(fp_u, H_months, ref = c(MKT = beta_null, Alpha = a0_hat), loglin = loglin)
  f_un   <- function(a) fast.u.norm.criterion(c(MKT = beta_null, Alpha = a), fp_u, H_months,
                                              sizes = sizes, A.ref = A_ref, loglin = loglin)
  a_un   <- stats::optimize(f_un, alpha_bounds, tol = 1e-9)$minimum

  da <- 1e-5; dr <- 1e-4
  Ap <- compute.A.ref(fp_u, H_months, ref = c(MKT = beta_null, Alpha = a0_hat + dr), loglin = loglin)
  Am <- compute.A.ref(fp_u, H_months, ref = c(MKT = beta_null, Alpha = a0_hat - dr), loglin = loglin)
  gha <- function(a, m, Ar) {
    u0 <- fast.u.vintage.vec(c(MKT = beta_null, Alpha = a),      fp_u, m, sizes = sizes, A.ref = Ar, loglin = loglin)
    up <- fast.u.vintage.vec(c(MKT = beta_null, Alpha = a + da), fp_u, m, sizes = sizes, A.ref = Ar, loglin = loglin)
    um <- fast.u.vintage.vec(c(MKT = beta_null, Alpha = a - da), fp_u, m, sizes = sizes, A.ref = Ar, loglin = loglin)
    list(g = (up$u - um$u) / (2 * da), h = (up$u + um$u - 2 * u0$u) / (da^2), vint = u0$vint, V = length(u0$u))
  }
  g0 <- gha(a0_hat, 0L, NULL); H0 <- mean(g0$h)
  bk <- cohort_bartlett_kernel(g0$vint, vintage_step = vintage_step)
  V <- bk$V; b_rat <- bk$b; K <- bk$K
  hac <- function(x) { xc <- x - mean(x); max(1e-18, as.numeric(crossprod(xc, K %*% xc)) / V) }
  p_score <- function(a) {
    gN <- gha(a, H_months, A_ref); gp <- gha(a, H_months, Ap); gm <- gha(a, H_months, Am)
    Ga <- (mean(gp$g) - mean(gm$g)) / (2 * dr)
    cv <- if (H_months == 0L) gN$g else (gN$g - (Ga / H0) * g0$g)
    fixedb.q1.pvalue((mean(cv) / sqrt(hac(cv) / V))^2, b_rat)
  }
  gN_h <- gha(a_un, H_months, A_ref); gp_h <- gha(a_un, H_months, Ap); gm_h <- gha(a_un, H_months, Am)
  cv_h <- if (H_months == 0L) gN_h$g else (gN_h$g - ((mean(gp_h$g) - mean(gm_h$g)) / (2 * dr) / H0) * g0$g)
  se_yr <- 1200 * sqrt(hac(cv_h) / (V * mean(gN_h$h)^2))

  ag <- seq(max(alpha_bounds[1], -0.020), min(alpha_bounds[2], 0.010), by = 0.00025)
  pv <- vapply(ag, p_score, 0)
  acc <- is.finite(pv) & pv >= 0.05
  p_tests <- vapply(alpha_tests, p_score, 0)
  names(p_tests) <- names(alpha_tests)

  list(
    alpha_u0_yr    = 1200 * a0_hat,
    alpha_un_yr    = 1200 * a_un,
    se_wald_yr     = se_yr,
    score_ci_lo_yr = if (any(acc)) 1200 * min(ag[acc]) else NA_real_,
    score_ci_hi_yr = if (any(acc)) 1200 * max(ag[acc]) else NA_real_,
    p_tests        = p_tests
  )
}

#' Multi-horizon sweep comparing L2 VYP, raw U_{v,H}, and scale-normalized \breve{U}_{v,H}.
compute_horizon_sweep <- function(fp_u, fp_v, sizes, alpha_anchor, b0_hat,
                                  H_grid_yr = c(0, 2, 4, 6, 8, 10, 12.5),
                                  loglin = FALSE, mkt_bounds = c(-2.0, 4.0), gross_floor = 0.08) {
  rows <- lapply(H_grid_yr, function(H) {
    m <- as.integer(round(12 * H))
    A_ref <- if (m > 0L) compute.A.ref(fp_u, m, ref = c(MKT = b0_hat, Alpha = alpha_anchor), loglin = loglin) else NULL
    f_l2  <- fit_benchmark_l2_1d(fp_v, alpha_anchor, m, loglin, mkt_bounds, gross_floor)
    f_un  <- fit_benchmark_u_1d(fp_u, sizes, alpha_anchor, m, A_ref, loglin, mkt_bounds, gross_floor)
    f_raw <- fit_benchmark_u_1d(fp_u, sizes, alpha_anchor, m, NULL,  loglin, mkt_bounds, gross_floor)
    data.frame(H_yr = H, b_l2 = f_l2$beta, b_unorm = f_un$beta, b_raw = f_raw$beta)
  })
  do.call(rbind, rows)
}

# =============================================================================
# 4. Master Entry Point: run_cf_benchmark()
# =============================================================================

#' Run the complete cash-flow pricing battery for a single (dataset, type, weighting) cell.
#'
#' @param df_u           Unit-level data frame (EW or Size-scaled FW)
#' @param df_v           Constant-composition VYP data frame
#' @param factors        Monthly factor table (Date, RF, MKT, Alpha)
#' @param type_code      Sub-class identifier matching df_u$type
#' @param label          Human-readable label for tables and plots
#' @param dataset_id     Short tag for the dataset/specification (e.g. "CAS_RES")
#' @param weighting      "EW" or "FW"
#' @param beta_null      Economic benchmark loading (0 for insurance/debt; 1 for PE/equity)
#' @param alpha_anchor   Pre-specified monthly alpha anchor (e.g. -mean(RF) or 0)
#' @param outlay_scale   Optional inception CON multiplier (default 1.0; e.g. 1 - e)
#' @param drop_vintages  Optional vector of cohort values to exclude
#' @param vintage_step   Cohort lattice spacing in years (1.0 annual, 0.25 quarterly)
#' @param H_override_yr  Optional fixed horizon in years (NULL = rounded plug-in H_0^*)
#' @param H_bounds_yr    Clipping range for plug-in horizon (default c(1.5, 12.0))
#' @param loglin         Logical: use log-linear benchmark deflator instead of arithmetic
#' @param do_curve       Logical: compute full beta(alpha) trade-off curve & break-even CI
#' @param a_grid         Monthly alpha grid for trade-off curve
#' @param do_fixed_beta  Logical: compute Remark B.8 fixed-beta_null alpha estimator & CI
#' @param alpha_tests    Named monthly alpha nulls for fixed-beta score tests
#' @param do_sweep       Logical: compute multi-horizon sweep
#' @param H_sweep_yr     Horizons (years) for horizon sweep
#' @param path_iv_fn     Optional custom function(fp_v, alpha_anchor, beta_null, T_eff_yr)
run_cf_benchmark <- function(df_u, df_v, factors, type_code, label = type_code,
                             dataset_id = "BENCH", weighting = c("FW", "EW"),
                             beta_null = 0.0, alpha_anchor = 0.0,
                             outlay_scale = 1.0, drop_vintages = numeric(0),
                             vintage_step = 1.0, H_override_yr = NULL,
                             H_bounds_yr = c(1.5, 12.0), H_search_max_yr = 16.0,
                             mkt_bounds = c(-2.0, 4.0), alpha_bounds = c(-0.025, 0.025),
                             gross_floor = 0.08, loglin = FALSE,
                             do_curve = TRUE, a_grid = seq(-0.016, 0.006, by = 0.0005),
                             do_fixed_beta = FALSE, alpha_tests = c(zero = 0.0),
                             do_sweep = FALSE, H_sweep_yr = c(0, 2, 4, 6, 8, 10, 12.5),
                             path_iv_fn = NULL) {
  weighting <- match.arg(weighting)
  prep <- prepare_benchmark_fast(df_u, df_v, factors, type_code,
                                 drop_vintages = drop_vintages, outlay_scale = outlay_scale)
  fp_u <- prep$fp_u; fp_v <- prep$fp_v
  # Rescale fractional cohort coordinates (e.g. quarterly vintage_step = 0.25) to unit
  # lattice steps so downstream Bartlett HAC calls in direct.cv.diagnostics / fit.path.iv.1d
  # / eval.linear.ar match cohort_bartlett_kernel's S = ceil(1.3*sqrt(V)) in cohort units.
  if (vintage_step != 1.0) {
    fp_u$vintage <- fp_u$vintage / vintage_step
    fp_v$vintage <- fp_v$vintage / vintage_step
    vintage_step <- 1.0
  }
  sizes <- if (weighting == "FW") fp_u$size else rep(1, fp_u$n.units)
  V <- fp_v$n.units

  # 1. Joint 2D (alpha, beta) at inception
  j_l2 <- fit_benchmark_joint_2d(fp_u, fp_v, sizes, 0L, NULL, "L2", loglin, mkt_bounds, alpha_bounds, gross_floor)
  j_u0 <- fit_benchmark_joint_2d(fp_u, fp_v, sizes, 0L, NULL, "U",  loglin, mkt_bounds, alpha_bounds, gross_floor)

  # 2. Direct shared-shock test (Theorem 2(b)) at the joint (alpha, beta) inception fit. The paper's
  #    tables evaluate it at the one-parameter fit with alpha fixed: use the *_1d columns for that test.
  cv_2d <- direct.cv.diagnostics(fp_u, j_u0$par, sizes = sizes, loglin = loglin)

  # 3. Plug-in duration-matching horizon H_0^* (Proposition 2) at pre-specified benchmark
  theta_bench <- c(MKT = beta_null, Alpha = alpha_anchor)
  h_mkt <- tryCatch(empirical.H0.star(fp_u, theta_bench, sizes = sizes, param = "MKT",
                                      H.grid.yr = seq(0.5, H_search_max_yr, by = 0.25), loglin = loglin),
                    error = function(e) list(H.star = NA_real_, S.eff.mean = NA_real_))
  h_alp <- tryCatch(empirical.H0.star(fp_u, theta_bench, sizes = sizes, param = "Alpha",
                                      H.grid.yr = seq(0.5, H_search_max_yr, by = 0.25), loglin = loglin),
                    error = function(e) list(H.star = NA_real_, S.eff.mean = NA_real_))
  T_eff_yr <- h_alp$S.eff.mean / 12.0
  H_raw <- if (is.finite(h_mkt$H.star)) h_mkt$H.star else h_alp$H.star
  H_use_yr <- if (!is.null(H_override_yr)) H_override_yr else {
    if (is.finite(H_raw)) min(H_bounds_yr[2], max(H_bounds_yr[1], round(H_raw * 2) / 2))
    else min(H_bounds_yr[2], max(H_bounds_yr[1], round(2 * T_eff_yr * 2) / 2))
  }
  H_months <- as.integer(round(12 * H_use_yr))

  # 4. 2D two-step scale-normalized \breve{U}_{v,H*}
  A_ref_2d <- compute.A.ref(fp_u, H_months, ref = j_u0$par, loglin = loglin)
  j_un <- fit_benchmark_joint_2d(fp_u, fp_v, sizes, H_months, A_ref_2d, "U", loglin, mkt_bounds, alpha_bounds, gross_floor)

  # 5. 1D estimator horse race at anchored alpha = alpha_anchor
  f_l2 <- fit_benchmark_l2_1d(fp_v, alpha_anchor, 0L, loglin, mkt_bounds, gross_floor)
  f_u0 <- fit_benchmark_u_1d(fp_u, sizes, alpha_anchor, 0L, NULL, loglin, mkt_bounds, gross_floor)
  A_ref_1d <- compute.A.ref(fp_u, H_months, ref = c(MKT = f_u0$beta, Alpha = alpha_anchor), loglin = loglin)
  f_un <- fit_benchmark_u_1d(fp_u, sizes, alpha_anchor, H_months, A_ref_1d, loglin, mkt_bounds, gross_floor)
  cv_1d <- direct.cv.diagnostics(fp_u, c(MKT = f_u0$beta, Alpha = alpha_anchor), sizes = sizes, loglin = loglin)

  inf_h <- eval_twostep_beta_inference(fp_u, sizes, alpha_anchor, f_u0$beta, H_months,
                                       f_un$beta, alpha_anchor, vintage_step, loglin)
  inf_0 <- eval_twostep_beta_inference(fp_u, sizes, alpha_anchor, f_u0$beta, H_months,
                                       beta_null, alpha_anchor, vintage_step, loglin)
  inf_1 <- eval_twostep_beta_inference(fp_u, sizes, alpha_anchor, f_u0$beta, H_months,
                                       1.0, alpha_anchor, vintage_step, loglin)

  # Path-IV & Condition-(P) inception moment at alpha_anchor
  fp_v_sh <- fp_v
  fp_v_sh$X[, "RF"] <- fp_v_sh$X[, "RF"] + alpha_anchor
  z_path <- if (!is.null(path_iv_fn)) {
    path_iv_fn(fp_v, alpha_anchor, beta_null, T_eff_yr)
  } else {
    build_default_path_iv(fp_v, ref_alpha = alpha_anchor, ref_beta = beta_null,
                          decay_rate = max(0.25, 1.0 / max(T_eff_yr, 1.0)),
                          max_lags = max(3L, as.integer(round(3 * T_eff_yr))))
  }
  piv <- fit.path.iv.1d(fp_v_sh, z_path, f_u0$br, max.month = 0L, loglin = loglin)
  cp0 <- eval.linear.ar(c(MKT = beta_null), fp_v_sh, matrix(1, nrow = V, ncol = 1), max.month = 0L, loglin = loglin)

  # 6. Identification geometry (Proposition 3)
  geo <- compute_id_geometry(fp_v, theta_bench, H_months, c(MKT = f_u0$beta, Alpha = alpha_anchor), loglin)

  # 7. Optional trade-off curve, fixed-beta alpha (Remark B.8), and horizon sweep
  be <- if (do_curve) {
    compute_tradeoff_curve(fp_u, sizes, alpha_anchor, f_u0$beta, H_months,
                           beta_null, a_grid, vintage_step, loglin, mkt_bounds, gross_floor)
  } else NULL

  fba <- if (do_fixed_beta) {
    compute_fixed_beta_alpha(fp_u, sizes, H_months, beta_null, alpha_tests, alpha_bounds, vintage_step, loglin)
  } else NULL

  sw <- if (do_sweep) {
    s <- compute_horizon_sweep(fp_u, fp_v, sizes, alpha_anchor, f_u0$beta, H_sweep_yr, loglin, mkt_bounds, gross_floor)
    s$dataset_id <- dataset_id; s$type <- type_code; s$label <- label; s$weighting <- weighting
    s
  } else NULL

  summary_row <- data.frame(
    dataset_id = dataset_id, type = type_code, label = label, weighting = weighting,
    outlay_scale = outlay_scale, beta_null = beta_null, loglin = loglin,
    V = V, n_units = fp_u$n.units,
    alpha_anchor_pct_yr = 1200 * alpha_anchor,
    T_eff_yr = T_eff_yr, H_star_mkt_yr = h_mkt$H.star, H_star_alp_yr = h_alp$H.star, H_used_yr = H_use_yr,
    mF_pct_yr = 1200 * geo$u0[["mF"]], CV_u0 = geo$u0[["CV"]], CV_unorm = geo$unorm[["CV"]], CV_raw = geo$raw[["CV"]],
    slope_pred_1pct_yr = geo$unorm[["slope_per_1pct_yr"]],
    U0_mean_2d = cv_2d$mean.U, U0_sqrt_2d = cv_2d$sqrt.U, U0_share_pos_2d = cv_2d$share.pos,
    U0_p_hac_1s_2d = cv_2d$p.hac.1s, acf_pv1_2d = cv_2d$acf.pv1, U0_p_hac_1s_1d = cv_1d$p.hac.1s, U0_sqrt_1d = cv_1d$sqrt.U,
    j2d_l2_alpha_yr = 1200 * j_l2$par[["Alpha"]], j2d_l2_beta = j_l2$par[["MKT"]],
    j2d_u0_alpha_yr = 1200 * j_u0$par[["Alpha"]], j2d_u0_beta = j_u0$par[["MKT"]],
    j2d_un_alpha_yr = 1200 * j_un$par[["Alpha"]], j2d_un_beta = j_un$par[["MKT"]],
    j2d_un_bound = j_un$at_bound,
    b1d_l2 = f_l2$beta, b1d_u0 = f_u0$beta, b1d_unorm = f_un$beta,
    b1d_unorm_se = inf_h$se_wald, b1d_unorm_crit = inf_h$crit,
    b1d_p_score_bnull = inf_0$p_score, b1d_p_score_b1 = inf_1$p_score,
    b1d_pathiv = piv$beta, b1d_pathiv_se = piv$se, b1d_condP_p_bnull = cp0$p,
    alpha_be_pct_yr   = if (!is.null(be)) be$a_be_pct_yr else NA_real_,
    alpha_be_ci_lo    = if (!is.null(be)) be$ci_lo_pct_yr else NA_real_,
    alpha_be_ci_hi    = if (!is.null(be)) be$ci_hi_pct_yr else NA_real_,
    alpha_be_bounded  = if (!is.null(be)) be$ci_bounded else NA,
    slope_emp_1pct_yr = if (!is.null(be)) be$slope_per_1pct_yr else NA_real_,
    fb_alpha_u0_yr    = if (!is.null(fba)) fba$alpha_u0_yr else NA_real_,
    fb_alpha_un_yr    = if (!is.null(fba)) fba$alpha_un_yr else NA_real_,
    fb_se_wald_yr     = if (!is.null(fba)) fba$se_wald_yr else NA_real_,
    fb_ci_lo_yr       = if (!is.null(fba)) fba$score_ci_lo_yr else NA_real_,
    fb_ci_hi_yr       = if (!is.null(fba)) fba$score_ci_hi_yr else NA_real_,
    fb_p_anchor       = if (!is.null(fba) && "anchor" %in% names(fba$p_tests)) fba$p_tests[["anchor"]] else NA_real_,
    fb_p_zero         = if (!is.null(fba) && "zero" %in% names(fba$p_tests)) fba$p_tests[["zero"]] else NA_real_,
    stringsAsFactors = FALSE
  )

  curve_df <- if (!is.null(be)) {
    c_df <- be$curve
    c_df$dataset_id <- dataset_id; c_df$type <- type_code; c_df$label <- label
    c_df$weighting <- weighting; c_df$H_used_yr <- H_use_yr; c_df$crit_fb <- inf_h$crit
    c_df
  } else NULL

  list(summary = summary_row, curve = curve_df, fixed_beta = fba, sweep = sw)
}
