###############################################################################
# empirical/public/bondora/run_bondora_benchmark.R
# =================================
# Exploratory benchmark driver for Bondora European P2P consumer loans
# (2009-2019, EUR) reusing helper/public_cf_engine.R.
#
# Evaluates:
#   1. Main quarterly-cohort estimates (NC0 cash-only, EUR factors, beta_null=0,
#      alpha_anchor=0) for ALL & EE (2009Q1-2018Q4 V=40 and 2009Q1-2019Q4 V=44),
#      countries EE/FI/ES (2014Q1-2018Q4 V=20), and ex-ante credit tiers
#      PRIME/NEAR/SUBPRIME (2013Q1-2018Q4 V=24), both EW and FW.
#   2. Robustness on ALL & EE (2009Q1-2018Q4): NAV100 (performing Current bal),
#      WIN60 (equal 60-month window per loan), Log-linear deflator, USD factors.
#   3. Individual-loan small-n pairing experiment (n = 2, 5, 20 raw loans per
#      quarter, 1,000 draws at alpha = 0 and 500 draws at alpha = hat_alpha_2D)
#      matching CAS Table S.29 Panel B.
#   4. 2D (alpha, beta) U_{v,0} Bartlett fixed-b SEs, cohort time-trend
#      diagnostics (cor(r,F), cor(r,t), cor(F,t)), and horizon sweeps with
#      alpha fixed at hat_alpha_2D.
#
# Full findings and caveats are documented in empirical/public/bondora/BONDORA_NOTES.md.
#
# Run from r_project/:
#   1. Rscript empirical/public/bondora/prep_bondora.R
#   2. Rscript empirical/public/bondora/run_bondora_benchmark.R
###############################################################################

if (sys.nframe() == 0L) rm(list = ls())

suppressPackageStartupMessages({
  library(data.table)
  source("helper/public_cf_engine.R")
})

PREP_DIR <- "empirical/data_in/public_datasets/bondora_repayments/prepared"
OUT_DIR  <- "results/figures_public_bondora"
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

fac_eur <- load_benchmark_factors(file.path(PREP_DIR, "europe_eur_factors.csv"))
fac_usd <- fac_eur
fac_usd$RF  <- fac_eur$RF_USD
fac_usd$MKT <- fac_eur$MKT_USD

rf_mean_eur <- mean(fac_eur$RF[fac_eur$Date >= as.Date("2009-01-01") & fac_eur$Date <= as.Date("2024-08-31")])
cat(sprintf("Bondora EUR pilot | 2009-2024 mean RF_EUR = %.2f%%/yr, MKT_EUR = %.2f%%/yr\n",
            1200 * rf_mean_eur,
            1200 * mean(fac_eur$MKT[fac_eur$Date >= as.Date("2009-01-01") & fac_eur$Date <= as.Date("2024-08-31")])))

read_pan <- function(wt, tag, vyp = FALSE) {
  fread(file.path(PREP_DIR, sprintf("bondora_%s%s_%s.csv", wt, if (vyp) "_VYP" else "", tag)),
        data.table = FALSE)
}

# Strictly F^pub-measurable fixed-profile Path-IV (monthly/quarterly payout profile
# over 5 years, decay_rate = 0.8/yr matching ~1.5-2.0y consumer loan duration; no payoff peeking)
bondora_path_iv <- function(fp_v, alpha_anchor, beta_null, T_eff_yr) {
  build_default_path_iv(fp_v, ref_alpha = alpha_anchor, ref_beta = beta_null,
                        decay_rate = 0.20, max_lags = 20L,
                        lag_step_months = 3L, first_lag_months = 3L)
}

# =============================================================================
# 1. Main Quarterly-Cohort Battery (NC0, EUR Factors)
# =============================================================================
cat("\n--- 1. Main Quarterly-Cohort Estimates (NC0, EUR factors, alpha=0) ---\n")
ew_nc0  <- read_pan("EW", "NC0", FALSE); vew_nc0 <- read_pan("EW", "NC0", TRUE)
fw_nc0  <- read_pan("FW", "NC0", FALSE); vfw_nc0 <- read_pan("FW", "NC0", TRUE)

# Specifications: (code, label, sample_tag, v_min, v_max)
specs <- list(
  list(tp = "ALL",      lbl = "All (09-18)",      stag = "09-18", vmin = 2009.00, vmax = 2018.75),
  list(tp = "EE",       lbl = "Estonia (09-18)",  stag = "09-18", vmin = 2009.00, vmax = 2018.75),
  list(tp = "ALL",      lbl = "All (09-19)",      stag = "09-19", vmin = 2009.00, vmax = 2019.75),
  list(tp = "EE",       lbl = "Estonia (09-19)",  stag = "09-19", vmin = 2009.00, vmax = 2019.75),
  list(tp = "EE",       lbl = "Estonia (14-18)",  stag = "14-18", vmin = 2014.00, vmax = 2018.75),
  list(tp = "FI",       lbl = "Finland (14-18)",  stag = "14-18", vmin = 2014.00, vmax = 2018.75),
  list(tp = "ES",       lbl = "Spain (14-18)",    stag = "14-18", vmin = 2014.00, vmax = 2018.75),
  list(tp = "PRIME",    lbl = "Prime AA-B (13-18)",   stag = "13-18", vmin = 2013.00, vmax = 2018.75),
  list(tp = "NEAR",     lbl = "Near C-D (13-18)",     stag = "13-18", vmin = 2013.00, vmax = 2018.75),
  list(tp = "SUBPRIME", lbl = "Subprime E-HR (13-18)",stag = "13-18", vmin = 2013.00, vmax = 2018.75)
)

H_SWEEP <- c(0, 1, 2, 3, 4, 6, 8)
main_rows <- list(); sweep_rows <- list()

for (sp in specs) {
  for (wt in c("EW", "FW")) {
    du0 <- if (wt == "EW") ew_nc0  else fw_nc0
    dv0 <- if (wt == "EW") vew_nc0 else vfw_nc0
    du <- du0[du0$type == sp$tp & du0$Vintage >= sp$vmin - 1e-6 & du0$Vintage <= sp$vmax + 1e-6, ]
    dv <- dv0[dv0$type == sp$tp & dv0$Vintage >= sp$vmin - 1e-6 & dv0$Vintage <= sp$vmax + 1e-6, ]
    do_sw <- (wt == "EW" && sp$stag %in% c("09-18", "13-18"))
    out <- run_cf_benchmark(
      df_u = du, df_v = dv, factors = fac_eur,
      type_code = sp$tp, label = sp$lbl,
      dataset_id = paste0("BOND_NC0_", sp$stag), weighting = wt,
      beta_null = 0.0, alpha_anchor = 0.0,
      vintage_step = 0.25, H_bounds_yr = c(1.0, 10.0), H_search_max_yr = 12.0,
      alpha_bounds = c(-0.030, 0.030),
      do_curve = FALSE,
      do_fixed_beta = TRUE, alpha_tests = c(zero = 0.0),
      do_sweep = do_sw, H_sweep_yr = H_SWEEP,
      path_iv_fn = bondora_path_iv
    )
    r <- out$summary
    r$sample_tag <- sp$stag
    main_rows[[length(main_rows) + 1L]] <- r
    if (!is.null(out$sweep)) {
      sw <- out$sweep; sw$sample_tag <- sp$stag
      sweep_rows[[length(sweep_rows) + 1L]] <- sw
    }
    cat(sprintf("  [%-21s %-2s V=%2d] T=%.2fy H*=%.1fy CV=%.2f | L2=%+.2f U0=%+.2f Un=%+.2f (SE %.2f) p0=%.3f p1=%.3f | PIV=%+.2f | 2D=(%+.1f%%,%+.2f) | a|_{b=0}=%+.2f%% [%+.1f,%+.1f] | p_cv(1d)=%.3f (2d)=%.3f\n",
                sp$lbl, wt, r$V, r$T_eff_yr, r$H_used_yr, r$CV_u0,
                r$b1d_l2, r$b1d_u0, r$b1d_unorm, r$b1d_unorm_se,
                r$b1d_p_score_bnull, r$b1d_p_score_b1, r$b1d_pathiv,
                r$j2d_un_alpha_yr, r$j2d_un_beta,
                r$fb_alpha_un_yr, r$fb_ci_lo_yr, r$fb_ci_hi_yr,
                r$U0_p_hac_1s_1d, r$U0_p_hac_1s_2d))
  }
}
df_main  <- do.call(rbind, main_rows)
df_sweep <- do.call(rbind, sweep_rows)

# =============================================================================
# 2. Robustness on ALL & EE (2009Q1-2018Q4, EW & FW): NAV100, WIN60, LogLin, USD
# =============================================================================
cat("\n--- 2. Robustness (ALL & EE, 2009Q1-2018Q4) ---\n")
ew_nav <- read_pan("EW", "NAV100", FALSE); vew_nav <- read_pan("EW", "NAV100", TRUE)
fw_nav <- read_pan("FW", "NAV100", FALSE); vfw_nav <- read_pan("FW", "NAV100", TRUE)
ew_w60 <- read_pan("EW", "WIN60",  FALSE); vew_w60 <- read_pan("EW", "WIN60",  TRUE)
fw_w60 <- read_pan("FW", "WIN60",  FALSE); vfw_w60 <- read_pan("FW", "WIN60",  TRUE)

rob_defs <- list(
  list(tag = "NAV100_curr", du_ew = ew_nav, dv_ew = vew_nav, du_fw = fw_nav, dv_fw = vfw_nav, fac = fac_eur, ll = FALSE),
  list(tag = "WIN60_eq5yr", du_ew = ew_w60, dv_ew = vew_w60, du_fw = fw_w60, dv_fw = vfw_w60, fac = fac_eur, ll = FALSE),
  list(tag = "LogLinear",   du_ew = ew_nc0, dv_ew = vew_nc0, du_fw = fw_nc0, dv_fw = vfw_nc0, fac = fac_eur, ll = TRUE),
  list(tag = "USD_factors", du_ew = ew_nc0, dv_ew = vew_nc0, du_fw = fw_nc0, dv_fw = vfw_nc0, fac = fac_usd, ll = FALSE)
)

rob_rows <- list()
for (tp in c("ALL", "EE")) {
  for (wt in c("EW", "FW")) {
    for (rd in rob_defs) {
      du0 <- if (wt == "EW") rd$du_ew else rd$du_fw
      dv0 <- if (wt == "EW") rd$dv_ew else rd$dv_fw
      du <- du0[du0$type == tp & du0$Vintage >= 2009.00 - 1e-6 & du0$Vintage <= 2018.75 + 1e-6, ]
      dv <- dv0[dv0$type == tp & dv0$Vintage >= 2009.00 - 1e-6 & dv0$Vintage <= 2018.75 + 1e-6, ]
      out <- run_cf_benchmark(
        df_u = du, df_v = dv, factors = rd$fac,
        type_code = tp, label = paste(tp, rd$tag),
        dataset_id = paste0("BOND_ROB_", rd$tag), weighting = wt,
        beta_null = 0.0, alpha_anchor = 0.0,
        vintage_step = 0.25, H_bounds_yr = c(1.0, 10.0), H_search_max_yr = 12.0,
        alpha_bounds = c(-0.030, 0.030), loglin = rd$ll,
        do_curve = FALSE, do_fixed_beta = TRUE, alpha_tests = c(zero = 0.0),
        do_sweep = FALSE, path_iv_fn = bondora_path_iv
      )
      r <- out$summary; r$robustness <- rd$tag
      rob_rows[[length(rob_rows) + 1L]] <- r
      cat(sprintf("  [ROB %-3s %-2s %-11s] L2=%+.2f U0=%+.2f Un=%+.2f (SE %.2f) p0=%.3f p1=%.3f | 2D=(%+.1f%%,%+.2f) | a|_{b=0}=%+.2f%% [%+.1f,%+.1f]\n",
                  tp, wt, rd$tag, r$b1d_l2, r$b1d_u0, r$b1d_unorm, r$b1d_unorm_se,
                  r$b1d_p_score_bnull, r$b1d_p_score_b1,
                  r$j2d_un_alpha_yr, r$j2d_un_beta, r$fb_alpha_un_yr, r$fb_ci_lo_yr, r$fb_ci_hi_yr))
    }
  }
}
df_rob <- do.call(rbind, rob_rows)

# =============================================================================
# 3. Individual-Loan Small-n Pairing Check (n = 2, 5, 20 raw loans/quarter)
#    Exact analogue of CAS Table S.29 Panel B (1,000 paired random draws)
# =============================================================================
cat("\n--- 3. Individual-Loan Pairing Experiment (n = 2, 5, 20 raw loans/quarter, 1000 draws) ---\n")
arch <- readRDS(file.path(PREP_DIR, "bondora_loan_level.rds"))
loans_all <- arch$loans[orig_yr >= 2009L & orig_yr <= 2018L]
cf_loan   <- arch$cf_nc0[LoanId %chin% loans_all$LoanId]

fac_dates <- as.Date(fac_eur$Date)
RF_v <- fac_eur$RF; MKT_v <- fac_eur$MKT

run_loan_pairing <- function(l_sub, label, n_vec = c(2L, 5L, 20L), draws = 1000L, alpha_yr = 0.0) {
  a_m <- alpha_yr / 1200
  ls <- copy(l_sub)[order(Vintage, LoanId)]
  ls[, uid := .I]
  ls[, idx0 := match(orig_me, fac_dates)]
  inf <- merge(cf_loan[LoanId %chin% ls$LoanId], ls[, .(LoanId, uid, Amount, idx0)], by = "LoanId")
  inf[, idxt := match(Date, fac_dates)]
  inf[, pay_norm := pay / Amount]

  grid <- seq(-1.5, 3.0, by = 0.04); g <- length(grid)
  n_u <- nrow(ls)
  # Precompute PV matrix (n_u x g) using vectorized cumulative logG
  E <- matrix(-1.0, nrow = n_u, ncol = g)
  for (j in seq_len(g)) {
    G <- 1.0 + RF_v + a_m + grid[j] * MKT_v
    if (any(G <= 0.08)) { E[, j] <- NA_real_; next }
    lG <- c(0.0, cumsum(log(G)))
    disc <- exp(-(lG[inf$idxt + 1L] - lG[inf$idx0 + 1L]))
    # rowsum on matched uids
    rs <- rowsum(inf$pay_norm * disc, inf$uid, reorder = FALSE)
    E[as.integer(rownames(rs)), j] <- E[as.integer(rownames(rs)), j] + rs[, 1]
  }
  units <- split(seq_len(n_u), ls$Vintage)
  argmin_p <- function(y) {
    i <- which.min(y); if (i == 1L || i == g) return(grid[i])
    grid[i] + 0.02 * (y[i - 1L] - y[i + 1L]) / (y[i - 1L] - 2 * y[i] + y[i + 1L])
  }
  # Full-sample exact loan-level L2 and U0
  q_all <- rowSums(vapply(units, function(ix) {
    e <- E[ix, , drop = FALSE]; k <- nrow(e); m2 <- colSums(e)^2
    c(m2 / k^2, (m2 - colSums(e^2)) / (k * (k - 1)))
  }, numeric(2L * g)))
  l2_all <- argmin_p(q_all[seq_len(g)]); u0_all <- argmin_p(q_all[g + seq_len(g)])
  cat(sprintf("  %-16s (a=%+5.2f%%) | Full raw loans (N=%6d): L2=%+.3f, U0=%+.3f\n",
              label, alpha_yr, n_u, l2_all, u0_all))

  res_l <- list()
  for (n in n_vec) {
    set.seed(2026L + n + as.integer(round(10 * abs(alpha_yr))))
    b <- replicate(draws, {
      q <- rowSums(vapply(units, function(ix) {
        e <- E[if (length(ix) > n) sample(ix, n) else ix, , drop = FALSE]
        k <- nrow(e); m2 <- colSums(e)^2
        c(m2 / k^2, (m2 - colSums(e^2)) / (k * (k - 1)))
      }, numeric(2L * g)))
      c(argmin_p(q[seq_len(g)]), argmin_p(q[g + seq_len(g)]))
    })
    cat(sprintf("    n=%2d loans/qtr | L2 mean=%+.3f (sd=%.2f) | U0 mean=%+.3f (sd=%.2f) | gap=%+.3f\n",
                n, mean(b[1, ]), sd(b[1, ]), mean(b[2, ]), sd(b[2, ]), mean(b[1, ]) - u0_all))
    res_l[[length(res_l) + 1L]] <- data.frame(
      group = label, alpha_yr = alpha_yr, n = n, draws = draws, n_loans = n_u,
      l2_all = l2_all, u0_all = u0_all,
      l2_mean = mean(b[1, ]), l2_sd = sd(b[1, ]), u0_mean = mean(b[2, ]), u0_sd = sd(b[2, ])
    )
  }
  do.call(rbind, res_l)
}

pair_all <- run_loan_pairing(loans_all, "ALL (09-18)")
pair_ee  <- run_loan_pairing(loans_all[Country == "EE"], "EE (09-18)")
pair_sub <- run_loan_pairing(loans_all[orig_yr >= 2013L & rating_tier == "SUBPRIME"], "SUBPRIME (13-18)")
pair_prm <- run_loan_pairing(loans_all[orig_yr >= 2013L & rating_tier == "PRIME"],    "PRIME (13-18)")
df_pair <- rbind(pair_all, pair_ee, pair_sub, pair_prm)

# =============================================================================
# 4. 2D (alpha, beta) Diagnostics: Exact Bartlett SEs, Cohort Time Trends,
#    alpha = hat_alpha_2D Horizon Sweep, and alpha = hat_alpha_2D Loan Pairing
# =============================================================================
cat("\n--- 4. 2D (alpha, beta) U_{v,0} SEs, Cohort Time Trends & alpha != 0 Checks ---\n")

eval_2d_diag <- function(sp, wt) {
  du0 <- if (wt == "EW") ew_nc0  else fw_nc0
  dv0 <- if (wt == "EW") vew_nc0 else vfw_nc0
  du <- du0[du0$type == sp$tp & du0$Vintage >= sp$vmin - 1e-6 & du0$Vintage <= sp$vmax + 1e-6, ]
  dv <- dv0[dv0$type == sp$tp & dv0$Vintage >= sp$vmin - 1e-6 & dv0$Vintage <= sp$vmax + 1e-6, ]
  prep <- prepare_benchmark_fast(du, dv, fac_eur, sp$tp)
  fp_u <- prep$fp_u; fp_v <- prep$fp_v
  fp_u$vintage <- fp_u$vintage / 0.25
  fp_v$vintage <- fp_v$vintage / 0.25
  sizes <- if (wt == "FW") fp_u$size else rep(1, fp_u$n.units)
  V <- fp_v$n.units

  j0 <- fit_benchmark_joint_2d(fp_u, fp_v, sizes, 0L, NULL, "U", alpha_bounds = c(-0.030, 0.030))
  b_hat <- j0$par[["MKT"]]; a_hat <- j0$par[["Alpha"]]

  db <- 1e-4; da <- 1e-5
  u_fn <- function(b, a) fast.u.vintage.vec(c(MKT = b, Alpha = a), fp_u, 0L, sizes = sizes)$u
  u00 <- u_fn(b_hat, a_hat)
  ubp <- u_fn(b_hat + db, a_hat); ubm <- u_fn(b_hat - db, a_hat)
  uap <- u_fn(b_hat, a_hat + da); uam <- u_fn(b_hat, a_hat - da)
  upp <- u_fn(b_hat + db, a_hat + da); upm <- u_fn(b_hat + db, a_hat - da)
  ump <- u_fn(b_hat - db, a_hat + da); umm <- u_fn(b_hat - db, a_hat - da)

  G <- cbind((ubp - ubm) / (2 * db), (uap - uam) / (2 * da))
  H <- matrix(c(
    mean((ubp + ubm - 2 * u00) / db^2),
    mean((upp - upm - ump + umm) / (4 * db * da)),
    mean((upp - upm - ump + umm) / (4 * db * da)),
    mean((uap + uam - 2 * u00) / da^2)
  ), 2, 2)
  bk <- cohort_bartlett_kernel(fp_v$vintage, vintage_step = 1.0)
  Gc <- sweep(G, 2, colMeans(G))
  Om <- crossprod(Gc, bk$K %*% Gc) / V
  Hinv <- tryCatch(solve(H), error = function(e) matrix(NA_real_, 2, 2))
  Cov <- Hinv %*% Om %*% Hinv / V
  se_b <- sqrt(max(0, Cov[1, 1]))
  se_a_yr <- 1200 * sqrt(max(0, Cov[2, 2]))
  corr_ab <- Cov[1, 2] / sqrt(Cov[1, 1] * Cov[2, 2])
  crit_fb <- fixedb.crit.t(0.05, bk$b)

  # First-order cohort return vs. experienced MKT return & linear cohort index
  pv00 <- fast.unit.errors(c(MKT = 0, Alpha = 0), fp_v, 0L)
  Jb <- (fast.unit.errors(c(MKT = db, Alpha = 0), fp_v, 0L) - fast.unit.errors(c(MKT = -db, Alpha = 0), fp_v, 0L)) / (2 * db)
  Ja <- (fast.unit.errors(c(MKT = 0, Alpha = da), fp_v, 0L) - fast.unit.errors(c(MKT = 0, Alpha = -da), fp_v, 0L)) / (2 * da)
  F_coh_yr <- 1200 * (Jb / Ja)
  r_coh_yr <- -1200 * (pv00 / Ja)
  t_idx <- seq_len(V)

  data.frame(
    type = sp$tp, label = sp$lbl, sample_tag = sp$stag, weighting = wt, V = V,
    crit_fb = crit_fb, alpha_2d_u0_yr = 1200 * a_hat, se_alpha_yr = se_a_yr,
    beta_2d_u0 = b_hat, se_beta = se_b, corr_ab = corr_ab,
    cor_r_F = cor(r_coh_yr, F_coh_yr), cor_r_t = cor(r_coh_yr, t_idx), cor_F_t = cor(F_coh_yr, t_idx)
  )
}

diag_rows <- list()
for (sp in specs) {
  for (wt in c("EW", "FW")) {
    d <- eval_2d_diag(sp, wt)
    diag_rows[[length(diag_rows) + 1L]] <- d
    if (wt == "EW") {
      cat(sprintf("  [2D %-21s V=%2d c=%.2f] a=%+6.2f%% (SE %5.2f%%) b=%+.2f (SE %.2f) corr=%+.2f | cor(r,F)=%+.2f cor(r,t)=%+.2f cor(F,t)=%+.2f\n",
                  sp$lbl, d$V, d$crit_fb, d$alpha_2d_u0_yr, d$se_alpha_yr,
                  d$beta_2d_u0, d$se_beta, d$corr_ab, d$cor_r_F, d$cor_r_t, d$cor_F_t))
    }
  }
}
df_2d <- do.call(rbind, diag_rows)

# Horizon sweep of scale-normalized U-norm(H) with alpha fixed at 2D U0 hat_alpha (EW)
cat("\nHorizon sweep of U-norm(H) at alpha = hat_alpha_2D (EW):\n")
sw2d_rows <- list()
for (sp in specs[c(1L, 2L, 8L, 9L, 10L)]) {
  du <- ew_nc0[ew_nc0$type == sp$tp & ew_nc0$Vintage >= sp$vmin - 1e-6 & ew_nc0$Vintage <= sp$vmax + 1e-6, ]
  dv <- vew_nc0[vew_nc0$type == sp$tp & vew_nc0$Vintage >= sp$vmin - 1e-6 & vew_nc0$Vintage <= sp$vmax + 1e-6, ]
  prep <- prepare_benchmark_fast(du, dv, fac_eur, sp$tp)
  fp_u <- prep$fp_u; sizes <- rep(1, fp_u$n.units)
  j0 <- fit_benchmark_joint_2d(fp_u, prep$fp_v, sizes, 0L, NULL, "U", alpha_bounds = c(-0.030, 0.030))
  a2 <- j0$par[["Alpha"]]; b2 <- j0$par[["MKT"]]
  for (H in H_SWEEP) {
    m_h <- as.integer(round(12 * H))
    A_ref <- if (m_h > 0L) compute.A.ref(fp_u, m_h, ref = c(MKT = b2, Alpha = a2)) else NULL
    b_un <- fit_benchmark_u_1d(fp_u, sizes, a2, m_h, A_ref)$beta
    sw2d_rows[[length(sw2d_rows) + 1L]] <- data.frame(
      type = sp$tp, label = sp$lbl, sample_tag = sp$stag,
      alpha_2d_u0_yr = 1200 * a2, H_yr = H, b_unorm = b_un
    )
  }
  vals <- vapply(sw2d_rows[(length(sw2d_rows) - length(H_SWEEP) + 1L):length(sw2d_rows)], `[[`, 0, "b_unorm")
  cat(sprintf("  %-21s (a2D=%+5.2f%%) | H=(%s): %s\n",
              sp$lbl, 1200 * a2, paste(H_SWEEP, collapse = ","), paste(sprintf("%+.2f", vals), collapse = " ")))
}
df_sweep_2d <- do.call(rbind, sw2d_rows)

# Individual-loan pairing at alpha = hat_alpha_2D (U0) (500 draws, n = 2, 5, 20)
cat("\nIndividual-loan pairing at alpha = hat_alpha_2D (U0, 500 draws):\n")
get_a2 <- function(tp, stag) df_2d$alpha_2d_u0_yr[df_2d$type == tp & df_2d$sample_tag == stag & df_2d$weighting == "EW"][1]
pair2d_all <- run_loan_pairing(loans_all, "ALL (09-18)", draws = 500L, alpha_yr = get_a2("ALL", "09-18"))
pair2d_ee  <- run_loan_pairing(loans_all[Country == "EE"], "EE (09-18)", draws = 500L, alpha_yr = get_a2("EE", "09-18"))
pair2d_sub <- run_loan_pairing(loans_all[orig_yr >= 2013L & rating_tier == "SUBPRIME"], "SUBPRIME (13-18)", draws = 500L, alpha_yr = get_a2("SUBPRIME", "13-18"))
pair2d_prm <- run_loan_pairing(loans_all[orig_yr >= 2013L & rating_tier == "PRIME"],    "PRIME (13-18)",    draws = 500L, alpha_yr = get_a2("PRIME", "13-18"))
df_pair_2d <- rbind(pair2d_all, pair2d_ee, pair2d_sub, pair2d_prm)

fwrite(df_main,     file.path(OUT_DIR, "bondora_main_summary.csv"))
fwrite(df_sweep,    file.path(OUT_DIR, "bondora_horizon_sweep.csv"))
fwrite(df_sweep_2d, file.path(OUT_DIR, "bondora_horizon_sweep_2d.csv"))
fwrite(df_rob,      file.path(OUT_DIR, "bondora_robustness_summary.csv"))
fwrite(df_pair,     file.path(OUT_DIR, "bondora_loan_pairing.csv"))
fwrite(df_pair_2d,  file.path(OUT_DIR, "bondora_loan_pairing_2d.csv"))
fwrite(df_2d,       file.path(OUT_DIR, "bondora_2d_diagnostics.csv"))
cat("\nDONE: Bondora pilot summaries & 2D diagnostics saved to", OUT_DIR, "\n")
