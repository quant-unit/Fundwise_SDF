###############################################################################
# empirical/run_cas_benchmark.R
# =============================
# Reference dataset driver for CAS / NAIC Schedule P (1988-2007, 6 P&C lines)
# built on the reusable helper/public_cf_engine.R and helper/public_cf_exhibits.R.
#
# Reproduces all CSV outputs, publication-ready LaTeX tables, and trade-off
# figure for Additional Results Section S.8 (r_project/results/figures_public_cas/).
#
# Prerequisites (run from r_project/):
#   1. Rscript empirical/prep_cas_schedule_p.R
#   2. Rscript empirical/run_cas_benchmark.R
###############################################################################

if (sys.nframe() == 0L) rm(list = ls())

suppressPackageStartupMessages({
  library(data.table)
  source("helper/public_cf_engine.R")
  source("helper/public_cf_exhibits.R")
})

PREP_DIR <- "empirical/data_in/public_datasets/cas_schedule_p/prepared"
OUT_DIR  <- "results/figures_public_cas"
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

LINES <- c("PPAUTO", "COMAUTO", "WKCOMP", "OTHLIAB", "MEDMAL", "PRODLIAB")
LINE_LABELS <- c(
  PPAUTO   = "Personal Auto",
  COMAUTO  = "Commercial Auto",
  WKCOMP   = "Workers' Comp",
  OTHLIAB  = "Other Liability",
  MEDMAL   = "Medical Malpractice",
  PRODLIAB = "Product Liability"
)

fac_q5  <- load_benchmark_factors("empirical/data_prepared_2026/q_factors.csv")
fac_ff5 <- load_benchmark_factors("empirical/data_prepared_2026/ff5_factors.csv")

rf_mean <- mean(fac_q5$RF[fac_q5$Date >= as.Date("1988-01-01") & fac_q5$Date <= as.Date("2016-12-31")])
cat(sprintf("CAS / NAIC Schedule P benchmark | mean RF (1988-2016, q5) = %.2f%%/yr\n", 1200 * rf_mean))

# Load and validate prepared panels
res_ew_u <- fread(file.path(PREP_DIR, "cas_RES_EW_NAV100.csv"), data.table = FALSE)
res_fw_u <- fread(file.path(PREP_DIR, "cas_RES_FW_NAV100.csv"), data.table = FALSE)
res_ew_v <- fread(file.path(PREP_DIR, "cas_RES_EW_VYP_NAV100.csv"), data.table = FALSE)
res_fw_v <- fread(file.path(PREP_DIR, "cas_RES_FW_VYP_NAV100.csv"), data.table = FALSE)
validate_cf_panel(res_ew_u, factors = fac_q5, label = "CAS_RES_EW")

# Insurance-specific Path-IV (exact half-year development lags 1..9 or 1..10)
cas_path_iv <- function(max_lags) {
  function(fp_v, alpha_anchor, beta_null, T_eff_yr) {
    build_default_path_iv(fp_v, ref_alpha = alpha_anchor, ref_beta = beta_null,
                          decay_rate = max(0.25, 1.0 / max(T_eff_yr, 1.0)),
                          max_lags = max_lags, lag_step_months = 12L, first_lag_months = 6L)
  }
}

# =============================================================================
# 1. Primary Spec: Reserve Run-Off (RES, EW & FW, q5 factors)
# =============================================================================
cat("\n--- 1. Reserve Run-Off (RES, EW & FW) ---\n")
res_rows <- list(); curve_rows <- list(); sweep_rows <- list()
for (wt in c("EW", "FW")) {
  du <- if (wt == "EW") res_ew_u else res_fw_u
  dv <- if (wt == "EW") res_ew_v else res_fw_v
  for (tp in LINES) {
    out <- run_cf_benchmark(
      df_u = du, df_v = dv, factors = fac_q5,
      type_code = tp, label = LINE_LABELS[[tp]],
      dataset_id = "CAS_RES", weighting = wt,
      beta_null = 0.0, alpha_anchor = -rf_mean,
      do_curve = TRUE, a_grid = seq(-0.016, 0.006, by = 0.0005),
      do_fixed_beta = TRUE, alpha_tests = c(anchor = -rf_mean, zero = 0.0),
      do_sweep = (wt == "FW"), H_sweep_yr = c(0, 2, 4, 6, 8, 10, 12.5),
      path_iv_fn = cas_path_iv(9L)
    )
    res_rows[[length(res_rows) + 1L]] <- out$summary
    curve_rows[[length(curve_rows) + 1L]] <- out$curve
    if (!is.null(out$sweep)) sweep_rows[[length(sweep_rows) + 1L]] <- out$sweep
    r <- out$summary
    cat(sprintf("  [RES %-2s %-8s] T=%.2fy H*=%.1fy CV=%.2f | p(cv)=%.3f | L2=%+.2f U0=%+.2f Un=%+.2f (SE %.2f) PIV=%+.2f | 2D=(%+.1f%%,%+.2f) | a|_{b=0}=%+.2f%% [%+.1f,%+.1f]\n",
                wt, tp, r$T_eff_yr, r$H_used_yr, r$CV_u0, r$U0_p_hac_1s_2d,
                r$b1d_l2, r$b1d_u0, r$b1d_unorm, r$b1d_unorm_se, r$b1d_pathiv,
                r$j2d_un_alpha_yr, r$j2d_un_beta, r$fb_alpha_un_yr, r$fb_ci_lo_yr, r$fb_ci_hi_yr))
  }
}
df_res   <- do.call(rbind, res_rows)
df_curve <- do.call(rbind, curve_rows)
df_sweep <- do.call(rbind, sweep_rows)

# =============================================================================
# 2. Secondary Spec: Underwriting Premium-to-Claims (PREM, FW, e = 0, 0.25, 0.30)
#    Excludes corrupted WKCOMP AY 2001 EarnedPremNet glitch (see README/guide).
# =============================================================================
cat("\n--- 2. Underwriting Premium-to-Claims (PREM, FW) ---\n")
prem_fw_u <- fread(file.path(PREP_DIR, "cas_PREM_FW_NAV100.csv"), data.table = FALSE)
prem_fw_v <- fread(file.path(PREP_DIR, "cas_PREM_FW_VYP_NAV100.csv"), data.table = FALSE)

prem_rows <- list()
for (e_val in c(0.0, 0.25, 0.30)) {
  a_anc <- if (e_val == 0.0) -0.010 else 0.0
  for (tp in LINES) {
    drop_v <- if (tp == "WKCOMP") 2001L else numeric(0)
    out <- run_cf_benchmark(
      df_u = prem_fw_u, df_v = prem_fw_v, factors = fac_q5,
      type_code = tp, label = LINE_LABELS[[tp]],
      dataset_id = sprintf("CAS_PREM_e%02d", as.integer(round(100 * e_val))),
      weighting = "FW", beta_null = 0.0, alpha_anchor = a_anc,
      outlay_scale = 1.0 - e_val, drop_vintages = drop_v,
      do_curve = FALSE, do_fixed_beta = FALSE, do_sweep = FALSE,
      path_iv_fn = cas_path_iv(10L)
    )
    prem_rows[[length(prem_rows) + 1L]] <- out$summary
  }
}
df_prem <- do.call(rbind, prem_rows)

# =============================================================================
# 3. Robustness (FW RES: NC50, NC0, Log-Linear, FF5, Fixed PE H = 12.5y)
# =============================================================================
cat("\n--- 3. Robustness (FW RES) ---\n")
res_fw_nc50_u <- fread(file.path(PREP_DIR, "cas_RES_FW_NC50.csv"), data.table = FALSE)
res_fw_nc50_v <- fread(file.path(PREP_DIR, "cas_RES_FW_VYP_NC50.csv"), data.table = FALSE)
res_fw_nc0_u  <- fread(file.path(PREP_DIR, "cas_RES_FW_NC0.csv"), data.table = FALSE)
res_fw_nc0_v  <- fread(file.path(PREP_DIR, "cas_RES_FW_VYP_NC0.csv"), data.table = FALSE)

rob_rows <- list()
for (tp in LINES) {
  # Reuse exact Baseline FW row already computed in Part 1 (avoids redundant 2D + curve fit)
  r_base <- df_res[df_res$weighting == "FW" & df_res$type == tp, ][1, ]
  r_base$robustness <- "Baseline_q5_Hstar"
  rob_rows[[length(rob_rows) + 1L]] <- r_base

  specs_rob <- list(
    list(tag = "NC50_reserve50pct", du = res_fw_nc50_u, dv = res_fw_nc50_v, fac = fac_q5,  ll = FALSE, Ho = NULL),
    list(tag = "NC0_paid_only",     du = res_fw_nc0_u,  dv = res_fw_nc0_v,  fac = fac_q5,  ll = FALSE, Ho = NULL),
    list(tag = "LogLinear_defl",    du = res_fw_u,      dv = res_fw_v,      fac = fac_q5,  ll = TRUE,  Ho = NULL),
    list(tag = "FF5_factors",       du = res_fw_u,      dv = res_fw_v,      fac = fac_ff5, ll = FALSE, Ho = NULL),
    list(tag = "Fixed_PE_H12.5y",   du = res_fw_u,      dv = res_fw_v,      fac = fac_q5,  ll = FALSE, Ho = 12.5)
  )
  for (sr in specs_rob) {
    out <- run_cf_benchmark(
      df_u = sr$du, df_v = sr$dv, factors = sr$fac,
      type_code = tp, label = LINE_LABELS[[tp]],
      dataset_id = "CAS_RES", weighting = "FW",
      beta_null = 0.0, alpha_anchor = -rf_mean,
      H_override_yr = sr$Ho, loglin = sr$ll,
      do_curve = FALSE, do_fixed_beta = FALSE, do_sweep = FALSE,
      path_iv_fn = cas_path_iv(9L)
    )
    r <- out$summary
    r$robustness <- sr$tag
    rob_rows[[length(rob_rows) + 1L]] <- r
  }
}
df_rob <- do.call(rbind, rob_rows)

# =============================================================================
# 4. Write CSVs and Auto-Generated LaTeX Exhibits (Tables + Figure)
# =============================================================================
fwrite(df_res,   file.path(OUT_DIR, "cas_res_summary.csv"))
fwrite(df_prem,  file.path(OUT_DIR, "cas_prem_summary.csv"))
fwrite(df_rob,   file.path(OUT_DIR, "cas_robustness_summary.csv"))
fwrite(df_sweep, file.path(OUT_DIR, "cas_horizon_sweep.csv"))
fwrite(df_curve, file.path(OUT_DIR, "cas_tradeoff_curves.csv"))

df_res_fw <- df_res[df_res$weighting == "FW", ]
df_res_ew <- df_res[df_res$weighting == "EW", ]

write_cf_main_table_tex(
  df_fw = df_res_fw, df_ew = df_res_ew,
  out_path = file.path(OUT_DIR, "table_CAS_res_main.tex"),
  caption = "CAS / NAIC Schedule~P reserve run-off (1988--2007, $V=20$): paired, duration-matched, and fixed-$\\beta$ estimates",
  label = "tab:cas_res_main",
  notes = paste(
    "Six U.S.\\ property--casualty lines from CAS / NAIC Schedule~P (accident years 1988--2007, $V=20$, ex-ante filter $R_1 \\ge \\$500\\text{k}$; 1988--2016 U.S.\\ $q^5$ factors, mean $r_f = 3.06\\%$/yr).",
    "$T_{\\mathrm{eff}}$ is the effective run-off duration and $H^\\ast$ the plug-in duration-matched horizon (Proposition~\\ref{prop:optimal_H}) rounded to half-years.",
    "$\\mathrm{CV}$ is the inception cross-cohort dispersion ratio (Proposition~\\ref{prop:identification_geometry}).",
    "The direct test (Theorem~\\ref{thm:u_pair}(b)) evaluates $\\widehat{U}_0$ at the two-parameter inception fit with one-sided fixed-$b$ Bartlett $p$-value ($S=\\lceil1.3\\sqrt{20}\\rceil=6$, $b=0.30$).",
    "Single-factor columns fix $\\alpha = -\\bar r_f = -3.06\\%$/yr (the unbiased undiscounted statutory reserve benchmark); $\\breve{U}_{v,H^\\ast}$ reports the first-step-corrected Wald SE and null-evaluated fixed-$b$ score $p$-value for $\\beta = 0$.",
    "2D $\\breve{U}_{v,H^\\ast}$ is the joint $(\\alpha,\\beta)$ minimum ($\\hat\\alpha$ in \\%/yr).",
    "The last column reports the Online Supplement Remark~\\ref{rem:fixed_beta_vs_breakeven} fixed-$\\beta = 0$ return wedge $\\hat\\alpha|_{\\beta=0}$ and its 95\\% null-evaluated fixed-$b$ score interval.",
    "EW: equal-weighted insurers; FW: lag-1 reserve-weighted."
  ),
  script_name = "empirical/run_cas_benchmark.R",
  beta_null_str = "0", include_fixed_beta = TRUE
)

write_cf_horizon_rob_table_tex(
  df_sweep = df_sweep, df_rob = df_rob,
  out_path = file.path(OUT_DIR, "table_CAS_horizon_rob.tex"),
  caption = "CAS / NAIC Schedule~P reserve run-off (FW): horizon sweep, robustness, and first-order trade-off slopes",
  label = "tab:cas_horizon_rob",
  notes = paste(
    "Reserve-weighted (FW) estimates at $\\alpha = -\\bar r_f = -3.06\\%$/yr ($V=20$ accident years, 1988--2007).",
    "Panel~A compares scale-normalized $\\breve{U}_{v,H}$ against raw $U_{v,H}$ from inception ($H=0$) through Private Equity's horizon ($H=12.5$~yr).",
    "Panel~B varies the terminal lag-10 unpaid reserve haircut (50\\% and 100\\% write-off NC0), replaces the arithmetic benchmark with the strictly positive log-linear deflator, substitutes Fama--French factors (FF5), or fixes $H=12.5$~yr across all lines.",
    "The last column compares Proposition~\\ref{prop:identification_geometry}(c)'s first-order trade-off slope $-1/\\bar F^\\ast$ (per $+1\\%$/yr in $\\alpha$) against the empirical slope of $\\hat\\beta(\\alpha)$."
  ),
  script_name = "empirical/run_cas_benchmark.R"
)

write_cf_prem_table_tex(
  df_prem_fw = df_prem,
  out_path = file.path(OUT_DIR, "table_CAS_prem.tex"),
  caption = "CAS / NAIC Schedule~P underwriting cash flows (premium-to-claims, FW) across underwriting expense ratios",
  label = "tab:cas_prem",
  notes = paste(
    "Net-earned-premium-weighted (FW) underwriting cash flows ($P \\ge \\$1\\text{M}$, $V=20$ accident years 1988--2007; Workers' Comp drops AY~2001 due to a corrupted net-earned-premium record in the CAS 1998--2007 file, $V=19$).",
    "Inception outlay is $-(1-e)$ per dollar of net earned premium for $e \\in \\{0, 25\\%, 30\\%\\}$, followed by paid claims across lags 1--10 plus lag-10 unpaid reserve.",
    "One-parameter columns fix $\\alpha=-12\\%$/yr at $e=0$ and $\\alpha=0$ at $e\\in\\{25\\%,30\\%\\}$; $p_{c_v}$ is the one-sided fixed-$b$ direct shared-shock $p$-value at the 2D inception fit; 2D columns report joint $(\\hat\\alpha\\text{ in \\%/yr},\\, \\hat\\beta)$ under $\\breve{U}_{v,H^\\ast}$."
  ),
  script_name = "empirical/run_cas_benchmark.R"
)

write_cf_tradeoff_figure(
  df_curves = df_curve, df_fw = df_res_fw,
  out_pdf = file.path(OUT_DIR, "figure_CAS_tradeoff.pdf"),
  out_tex = file.path(OUT_DIR, "figure_CAS_tradeoff.tex"),
  main_title = "CAS / NAIC Schedule P Reserve Run-Off (1988-2007, V = 20): Trade-Off Curves & Zero-Beta Break-Even",
  caption = "Trade-off curves $\\hat\\beta(\\alpha)$ for CAS / NAIC Schedule~P reserve run-off across six P\\&C lines ($V=20$)",
  label = "fig:cas_tradeoff",
  notes = paste(
    "Two-step scale-normalized $\\breve{U}_{v,H^\\ast}$ profiled over $\\beta$ at each annual return wedge $\\alpha$ (U.S.\\ $q^5$ factors, 1988--2016).",
    "Solid red line: reserve-weighted (FW) with shaded approximate pointwise 95\\% first-step-corrected fixed-$b$ Wald band ($\\pm 2.852$\\,SE, $b=0.30$); dashed navy line: equal-weighted (EW).",
    "Vertical dotted line marks $\\alpha = -\\bar r_f = -3.06\\%$/yr (unbiased undiscounted statutory reserve benchmark); horizontal dashed line marks $\\beta=0$.",
    "Red circle and thick horizontal bar on $\\beta=0$ mark the FW break-even $\\hat\\alpha_{\\mathrm{be}}(\\beta=0)$ and its 95\\% null-evaluated fixed-$b$ score set (open to the right on $[-19.2\\%, +7.2\\%]$ when $\\mathrm{CV} > 1$; see Remark~\\ref{rem:fixed_beta_vs_breakeven}); green triangle marks the joint 2D $(\\hat\\alpha,\\hat\\beta)$ minimum."
  ),
  xlim = c(-16, 4), beta_null = 0.0, v_ref_pct_yr = -1200 * rf_mean,
  script_name = "empirical/run_cas_benchmark.R"
)

cat("\nALL CAS BENCHMARK EXHIBITS GENERATED IN:", OUT_DIR, "\n")
