###############################################################################
# empirical/public/insurance/run_cas_benchmark.R
# =============================
# Reserve run-off of U.S. property-casualty insurers (CAS / NAIC Schedule P,
# accident years 1988-2007, five lines): Additional Results Section S.8.
#
# Statutory reserves are (largely) undiscounted, so the benchmark return is
# G_u = 1 + alpha + beta * F_u without the risk-free rate: alpha = beta = 0 says
# that later payments add up to the booked reserve on average. Setting RF = 0 in
# the factor table imposes this exactly; alpha = -mean(RF) would not, because the
# risk-free rate fell from 8% to zero over the sample.
#
# Run from r_project/:
#   1. Rscript empirical/public/insurance/prep_cas_schedule_p.R
#   2. Rscript empirical/public/insurance/run_cas_benchmark.R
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

LINES <- c(PPAUTO = "Personal Auto", COMAUTO = "Commercial Auto", WKCOMP = "Workers' Comp",
           OTHLIAB = "Other Liability", PRODLIAB = "Product Liability")
H_SWEEP <- c(0, 2, 4, 8, 12.5)
H_SHOW  <- c(4, 8, 12.5)   # Panel B; H = 0 is the pair product with all insurers
N_SUB   <- c(2, 5, 20)

factors <- load_benchmark_factors("empirical/data_prepared_2026/q_factors.csv")
factors$RF <- 0

read_res <- function(weighting, tag, vyp = FALSE) {
  fread(file.path(PREP_DIR, sprintf("cas_RES_%s%s_%s.csv", weighting, if (vyp) "_VYP" else "", tag)),
        data.table = FALSE)
}

# Path instrument from public returns only: fixed payout profile, no realized payoffs
path_iv <- function(fp_v, alpha_anchor, beta_null, T_eff_yr) {
  build_default_path_iv(fp_v, ref_alpha = alpha_anchor, ref_beta = beta_null, decay_rate = 0.5, max_lags = 9L)
}

run_line <- function(tp, weighting, tag = "NAV100", sweep = FALSE) {
  run_cf_benchmark(read_res(weighting, tag), read_res(weighting, tag, vyp = TRUE), factors,
                   type_code = tp, label = LINES[[tp]], dataset_id = paste0("CAS_RES_", tag),
                   weighting = weighting, beta_null = 0, alpha_anchor = 0,
                   do_curve = FALSE, do_sweep = sweep, H_sweep_yr = H_SWEEP, path_iv_fn = path_iv)
}

# Cohort sizes: insurers and effective number 1 / sum(weight^2), medians over cohorts
cohort_size <- function(tp, weighting) {
  u <- unique(as.data.table(read_res("EW", "NAV100"))[type == tp, .(Fund.ID, Vintage, Size)])
  if (weighting == "EW") u[, Size := 1]
  u <- u[, .(n = .N, n_eff = sum(Size)^2 / sum(Size^2), top = max(Size) / sum(Size)), by = Vintage]
  data.frame(n_med = median(u$n), n_min = min(u$n), n_max = max(u$n), n_eff = median(u$n_eff), top_share = median(u$top))
}

# Undiscounted payments plus lag-10 reserve per dollar of lag-1 reserve, by cohort
payout_ratio <- function(tp, weighting) {
  d <- as.data.table(read_res(weighting, "NAV100"))[type == tp, .(r = sum(DIS) / -sum(CON)), by = Vintage]
  data.frame(ratio_mean = mean(d$r), ratio_min = min(d$r), ratio_min_year = d$Vintage[which.min(d$r)],
             ratio_max = max(d$r), ratio_max_year = d$Vintage[which.max(d$r)])
}

# Average L2 and U_{v,0} loadings over the same random draws of n insurers per cohort (all insurers in
# smaller cohorts). The minimizer of the expected L2 criterion would be larger: the minimizer is nonlinear in the draw.
subset_betas <- function(tp, n, draws = 5000L) {
  fp <- prepare_benchmark_fast(read_res("EW", "NAV100"), read_res("EW", "NAV100", vyp = TRUE), factors, tp)$fp_u
  grid <- seq(-1.9, 3, by = 0.02); g <- length(grid)
  E <- vapply(grid, function(b) fast.unit.errors(c(MKT = b, Alpha = 0), fp, 0L), numeric(fp$n.units))
  units <- split(seq_len(fp$n.units), fp$group)
  argmin <- function(y) {   # grid minimum, refined by a parabola through its neighbors
    i <- which.min(y); if (i == 1L || i == g) return(grid[i])
    grid[i] + 0.01 * (y[i - 1L] - y[i + 1L]) / (y[i - 1L] - 2 * y[i] + y[i + 1L])
  }
  set.seed(1)
  b <- replicate(draws, {
    q <- rowSums(vapply(units, function(i) {
      e <- E[if (length(i) > n) sample(i, n) else i, , drop = FALSE]; k <- nrow(e); m2 <- colSums(e)^2
      c(m2 / k^2, (m2 - colSums(e^2)) / (k * (k - 1)))
    }, numeric(2L * g)))
    c(argmin(q[seq_len(g)]), argmin(q[g + seq_len(g)]))
  })
  list(l2 = mean(b[1, ]), u0 = mean(b[2, ]), l2_sd = stats::sd(b[1, ]), u0_sd = stats::sd(b[2, ]))
}

rows <- list(); sweeps <- list()
for (tp in names(LINES)) for (w in c("EW", "FW")) {
  out <- run_line(tp, w, sweep = (w == "EW"))
  r <- cbind(out$summary, cohort_size(tp, w), payout_ratio(tp, w))
  r$b1d_unorm_paid_only <- run_line(tp, w, "NC0")$summary$b1d_unorm
  for (n in N_SUB) {
    b <- if (w == "EW") subset_betas(tp, n) else list(l2 = NA_real_, u0 = NA_real_, l2_sd = NA_real_, u0_sd = NA_real_)
    for (k in names(b)) r[[paste0(k, "_n", n)]] <- b[[k]]
  }
  rows[[length(rows) + 1L]] <- r
  if (w == "EW") sweeps[[length(sweeps) + 1L]] <- out$sweep
  cat(sprintf("%-8s %s L2 %+.2f U0 %+.2f Un %+.2f p0 %.3f p1 %.3f direct p %.3f\n",
              tp, w, r$b1d_l2, r$b1d_u0, r$b1d_unorm, r$b1d_p_score_bnull, r$b1d_p_score_b1, r$U0_p_hac_1s_1d))
}
res <- do.call(rbind, rows); swp <- do.call(rbind, sweeps)
fwrite(res, file.path(OUT_DIR, "cas_res_summary.csv"))
fwrite(swp, file.path(OUT_DIR, "cas_horizon_sweep.csv"))

# ------------------------------------------------------------------------------
# One table: Panel A estimates (EW and FW), Panel B pool size and horizon (EW)
# ------------------------------------------------------------------------------
panel_a <- unlist(lapply(names(LINES), function(tp) vapply(c("EW", "FW"), function(w) {
  r <- res[res$type == tp & res$weighting == w, ]
  paste0(paste(c(if (w == "EW") r$label else "", w, fmt_num(r$n_eff, 1), fmt_num(r$b1d_l2), fmt_num(r$b1d_u0),
                 sprintf("%s (%s)", fmt_num(r$b1d_unorm), fmt_num(r$b1d_unorm_se)),
                 fmt_p(r$b1d_p_score_bnull), fmt_p(r$b1d_p_score_b1), fmt_num(r$b1d_pathiv),
                 sprintf("(%s, %s)", fmt_num(r$j2d_un_alpha_yr, 1), fmt_num(r$j2d_un_beta)),
                 sprintf("%s (%s)", fmt_num(r$U0_sqrt_1d, 3), fmt_p(r$U0_p_hac_1s_1d))), collapse = " & "), " \\\\")
}, "")))
panel_b <- vapply(names(LINES), function(tp) {
  r <- res[res$type == tp & res$weighting == "EW", ]; s <- swp[swp$type == tp, ]
  paste0(paste(c(r$label, fmt_num(unlist(r[paste0("l2_n", N_SUB)])), fmt_num(r$b1d_l2), fmt_num(unlist(r[paste0("u0_n", N_SUB)])), fmt_num(r$b1d_u0),
                 fmt_num(r$T_eff_yr, 1), fmt_num(r$H_used_yr, 1), fmt_num(s$b_unorm[match(H_SHOW, s$H_yr)])), collapse = " & "), " \\\\")
}, "")

writeLines(c(
  sprintf("%% Auto-generated by r_project/empirical/public/insurance/run_cas_benchmark.R at commit %s", git_short_rev()), "",
  "\\begin{table}[!t]", "\\centering", "\\footnotesize",
  "\\caption{Insurance reserve run-off: market loadings of later claim payments per dollar reserved}",
  "\\label{tab:cas_res_main}",
  "\\resizebox{\\linewidth}{!}{%",
  "\\begin{tabular}{@{}ll c cc c cc c c c@{}}", "\\toprule",
  "\\multicolumn{11}{@{}l}{\\textit{Panel A: Estimates with zero discounting ($\\alpha = 0$), and joint fit}} \\\\", "\\addlinespace[2pt]",
  " & & Effective & L2 & $U_{v,0}$ & $\\breve U_{v,H^\\ast}$ & \\multicolumn{2}{c}{Score $p$} & Path-IV & Joint $\\breve U_{v,H^\\ast}$ & Direct test \\\\",
  "\\cmidrule(lr){7-8}",
  "Line & Wt. & insurers & $\\hat\\beta$ & $\\hat\\beta$ & $\\hat\\beta$ (SE) & $\\beta=0$ & $\\beta=1$ & $\\hat\\beta$ & ($\\hat\\alpha$ \\%/yr, $\\hat\\beta$) & $\\sqrt{\\widehat U_0}$ ($p$) \\\\",
  "\\midrule", panel_a, "\\bottomrule", "\\end{tabular}%", "}", "", "\\vspace{6pt}",
  "\\resizebox{\\linewidth}{!}{%",
  "\\begin{tabular}{@{}l cccc cccc cc ccc@{}}", "\\toprule",
  "\\multicolumn{14}{@{}l}{\\textit{Panel B: Pool size and horizon (EW, $\\alpha = 0$)}} \\\\", "\\addlinespace[2pt]",
  " & \\multicolumn{4}{c}{L2, $n$ insurers per cohort} & \\multicolumn{4}{c}{$U_{v,0}$, $n$ insurers per cohort} & $T_{\\mathrm{eff}}$ & $H^\\ast$ & \\multicolumn{3}{c}{$\\breve U_{v,H}$ at $H$ (yr)} \\\\",
  "\\cmidrule(lr){2-5}\\cmidrule(lr){6-9}\\cmidrule(lr){12-14}",
  paste0("Line & ", strrep(paste0(paste(sprintf("$n=%d$", N_SUB), collapse = " & "), " & All & "), 2L), "(yr) & (yr) & ",
         paste(sprintf("$%g$", H_SHOW), collapse = " & "), " \\\\"),
  "\\midrule", panel_b, "\\bottomrule", "\\end{tabular}%", "}",
  "\\par\\vspace{2pt}",
  paste0("\\parbox{\\linewidth}{\\footnotesize\\textit{Notes:} Accident-year cohorts 1988--2007 ($V=20$). Each insurer's outlay is its booked unpaid loss reserve at the end of the accident year; ",
         "the payoffs are its claim payments over the next nine years plus the reserve still booked in the tenth year. ",
         "The benchmark return is $1 + \\alpha + \\beta F_u$ with the $q^5$ market excess return $F_u$ and no risk-free rate, so $\\alpha=\\beta=0$ means that payments add up to the reserve on average. ",
         "EW: equal-weighted; FW: reserve-weighted. Effective insurers: median over cohorts of the inverse sum of squared weights. ",
         "Standard errors (first-step corrected), score tests, and the one-sided direct test of Theorem~\\ref{thm:u_pair}(b), evaluated at $\\alpha=0$ as in the main paper, use fixed-$b$ inference ($b=0.30$). ",
         "Path-IV uses public returns and a fixed payout profile that declines by a factor $e^{-0.5}$ a year. ",
         "$T_{\\mathrm{eff}}$: effective duration; $H^\\ast$: plug-in duration-matched horizon (Proposition~\\ref{prop:optimal_H}), rounded to half-years. ",
         "L2 and $U_{v,0}$ with $n$ insurers: average estimates over the same 5{,}000 random draws of $n$ insurers per cohort (all insurers in cohorts with fewer than $n$).}"),
  "\\end{table}"), file.path(OUT_DIR, "table_CAS_res_main.tex"))
cat("Wrote", file.path(OUT_DIR, "table_CAS_res_main.tex"), "\n")
