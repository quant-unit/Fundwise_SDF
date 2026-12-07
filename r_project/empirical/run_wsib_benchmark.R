###############################################################################
# empirical/run_wsib_benchmark.R
# ==============================
# Open private equity benchmark: WSIB fund cash flows (prep_wsib.R), priced with
# the estimators of the paper and compared with Preqin buyout funds on the same
# vintages, factors and data end.
#
# Run from r_project/ (fetch_wsib.py and parse_wsib.py first):
#   1. Rscript empirical/prep_wsib.R
#   2. Rscript empirical/run_wsib_benchmark.R
# The Preqin rows need the licensed files in empirical/data_prepared_2026_c and
# are skipped without them.
###############################################################################

if (sys.nframe() == 0L) rm(list = ls())
suppressPackageStartupMessages({
  library(data.table)
  source("helper/public_cf_engine.R")
  source("helper/public_cf_exhibits.R")
})

PREP_DIR <- "empirical/data_in/public_datasets/wsib_pe/prepared"
PREQIN   <- "empirical/data_prepared_2026_c/preqin_cashflows_%s%s_NAV.csv"
OUT_DIR  <- "results/figures_public_wsib"
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

VINTAGES <- 2003:2015
H_PAPER  <- 12.5                      # fixed horizon of the paper
END_PREQIN <- as.Date("2021-12-31")   # last cash-flow date, Preqin North America buyout (all regions: 2022-03-31)
DRAWS <- 5000L

ff5 <- load_benchmark_factors("empirical/data_prepared_2026/ff5_factors.csv")
q5  <- load_benchmark_factors("empirical/data_prepared_2026/q_factors.csv")

wsib <- function(tag) fread(file.path(PREP_DIR, sprintf("wsib_EW_%s.csv", tag)), data.table = FALSE)

# End the panel at `end` and book the NAV of that date; needs the NC0 file (no terminal NAV in DIS)
cut_panel <- function(end) {
  d <- as.data.table(wsib("NC0"))[as.Date(Date) <= end]
  d[, last := Date == max(Date), by = Fund.ID]
  d[last == TRUE, DIS := DIS + NAV]
  as.data.frame(d[, CF := CON + DIS][, last := NULL])
}

# Public instrument with a fixed payout profile; its decay rate is varied in wsib_pathiv.csv
path_iv <- function(decay) function(fp_v, alpha_anchor, beta_null, T_eff_yr) {
  build_default_path_iv(fp_v, ref_alpha = alpha_anchor, ref_beta = beta_null, decay_rate = decay, max_lags = 12L)
}

# One cell: all estimates at alpha = 0, plus the joint fit. Vintages need at least two funds.
run_cell <- function(ew, type, spec, weighting = "EW", factors = ff5, vintages = VINTAGES, H = H_PAPER, decay = 0.25) {
  ew <- ew[ew$type == type & ew$Vintage %in% vintages, ]
  n <- tapply(ew$Fund.ID, ew$Vintage, function(x) length(unique(x)))
  ew <- ew[ew$Vintage %in% names(n)[n >= 2], ]
  n <- n[n >= 2]
  q <- build_cf_panel_quad(ew)
  one <- function(b) {
    run_cf_benchmark(if (weighting == "EW") q$ew else q$fw, if (weighting == "EW") q$vyp_ew else q$vyp_fw, factors, type,
                     label = spec, dataset_id = "WSIB", weighting = weighting, beta_null = b, alpha_anchor = 0,
                     do_curve = FALSE, do_fixed_beta = (b == 1), H_override_yr = H, path_iv_fn = path_iv(decay))$summary
  }
  r <- one(1)
  r$p_score_b0 <- one(0)$b1d_p_score_bnull
  r <- cbind(r, n_min = min(n), n_med = median(n), n_max = max(n))
  cat(sprintf("%-34s %s %s V=%d n=%d  L2 %.2f  U0 %.2f  Un %.2f (%.2f)  p(b=0) %.3f  p(b=1) %.3f\n", spec, type, weighting,
              r$V, r$n_units, r$b1d_l2, r$b1d_u0, r$b1d_unorm, r$b1d_unorm_se, r$p_score_b0, r$b1d_p_score_b1))
  r
}

# ------------------------------------------------------------------------------
# A. Main estimates, B. robustness of equal-weighted buyout
# ------------------------------------------------------------------------------
base <- wsib("NAV100")
main <- rbind(run_cell(base, "BO", "Buyout"), run_cell(base, "BO", "Buyout", "FW"),
              run_cell(base, "PE", "Buyout, growth, venture"), run_cell(base, "PE", "Buyout, growth, venture", "FW"))
rob <- rbind(
  run_cell(wsib("NC50"), "BO", "Final NAV at 50\\%"),
  run_cell(wsib("NC0"), "BO", "Final NAV at zero"),
  run_cell(wsib("LATE"), "BO", "Flows in report gaps booked late"),
  run_cell(base, "BO", "Vintages 2003--2010", vintages = 2003:2010),
  run_cell(base, "BO", "Vintages 2003--2019", vintages = 2003:2019),
  run_cell(base, "BO", "Horizon 8 years", H = 8),
  run_cell(cut_panel(as.Date("2024-12-31")), "BO", "$q^5$ market factor, data to 2024", factors = q5),
  run_cell(base, "US", "U.S. managers only"))
piv <- rbindlist(lapply(c(0, 0.1, 0.25, 0.5), function(d) {
  r <- run_cell(base, "BO", sprintf("Path-IV decay %g", d), decay = d)
  data.frame(decay = d, beta = r$b1d_pathiv, se = r$b1d_pathiv_se)
}))

# ------------------------------------------------------------------------------
# C. Preqin on the same vintages, factors and data end
# ------------------------------------------------------------------------------
# Estimates from random Preqin samples with WSIB's number of funds in each vintage
matched_draws <- function(ew, n_by_vintage) {
  q <- build_cf_panel_quad(ew[ew$Vintage %in% names(n_by_vintage), ])
  fp <- prepare_benchmark_fast(q$ew, q$vyp_ew, ff5, "BO")$fp_u
  grid <- seq(-0.5, 3, by = 0.02); g <- length(grid)
  E <- vapply(grid, function(b) fast.unit.errors(c(MKT = b, Alpha = 0), fp, 0L), numeric(fp$n.units))
  A <- vapply(grid, function(b) fast.horizon.scale(c(MKT = b, Alpha = 0), fp, as.integer(12 * H_PAPER)), numeric(fp$n.units))
  units <- split(seq_len(fp$n.units), fp$vintage)
  n <- as.integer(n_by_vintage[names(units)])
  A2 <- t(A[vapply(units, `[`, 0L, 1L), ]^2)          # grid x vintage
  argmin <- function(y) {                             # grid minimum, refined by a parabola
    i <- which.min(y); if (i == 1L || i == g) return(grid[i])
    grid[i] + 0.01 * (y[i - 1L] - y[i + 1L]) / (y[i - 1L] - 2 * y[i] + y[i + 1L])
  }
  set.seed(1)
  out <- t(replicate(DRAWS, {
    l2 <- u0 <- matrix(0, g, length(units))
    for (v in seq_along(units)) {
      e <- E[sample(units[[v]], n[v]), , drop = FALSE]; m2 <- colSums(e)^2
      l2[, v] <- m2 / n[v]^2
      u0[, v] <- (m2 - colSums(e^2)) / (n[v] * (n[v] - 1))
    }
    i0 <- which.min(rowSums(u0))
    c(l2 = argmin(rowSums(l2)), u0 = argmin(rowSums(u0)), un = argmin(rowSums(u0 * A2 / rep(A2[i0, ], each = g))))
  }))
  as.data.frame(out)
}

cmp <- draws <- NULL
if (file.exists(sprintf(PREQIN, "EW", ""))) {
  preqin <- function(region) {
    d <- fread(sprintf(PREQIN, "EW", region), data.table = FALSE)
    d <- d[d$type == "BO", c("Fund.ID", "Date", "CF", "NAV", "CON", "DIS", "Vintage", "type", "Size")]
    d$Fund.ID <- as.character(d$Fund.ID)
    d
  }
  cut22 <- cut_panel(END_PREQIN)
  pairs <- list(list(type = "BO", region = "", w = "WSIB, all regions", p = "Preqin, all regions"),
                list(type = "US", region = "_North America", w = "WSIB, U.S.\\ managers", p = "Preqin, North America"))
  for (k in pairs) {
    w <- run_cell(cut22, k$type, k$w)
    u <- unique(cut22[cut22$type == k$type & cut22$Vintage %in% VINTAGES, c("Fund.ID", "Vintage")])
    n_v <- table(u$Vintage); n_v <- n_v[n_v >= 2]
    p_ew <- preqin(k$region)
    cmp <- rbind(cmp, w, run_cell(p_ew, "BO", k$p, vintages = as.integer(names(n_v))))
    d <- matched_draws(p_ew, n_v)
    est <- c(l2 = w$b1d_l2, u0 = w$b1d_u0, un = w$b1d_unorm)
    draws <- rbind(draws, data.frame(sample = k$p, estimator = names(est), wsib = est, mean = colMeans(d),
                                     q05 = apply(d, 2, quantile, 0.05), q95 = apply(d, 2, quantile, 0.95),
                                     share_below = vapply(names(est), function(j) mean(d[[j]] < est[[j]]), 0)))
  }
  fwrite(cmp, file.path(OUT_DIR, "wsib_vs_preqin.csv"))
  fwrite(draws, file.path(OUT_DIR, "wsib_vs_preqin_draws.csv"))
  print(draws, row.names = FALSE, digits = 3)
}
fwrite(main, file.path(OUT_DIR, "wsib_main.csv"))
fwrite(rob, file.path(OUT_DIR, "wsib_robustness.csv"))
fwrite(piv, file.path(OUT_DIR, "wsib_pathiv.csv"))
print(piv)

# ------------------------------------------------------------------------------
# Table
# ------------------------------------------------------------------------------
tex_row <- function(r, first) {
  paste0(paste(c(first, fmt_num(r$V, 0), sprintf("%d (%s)", r$n_units, fmt_num(r$n_med, 0)), fmt_num(r$b1d_l2), fmt_num(r$b1d_u0),
                 sprintf("%s (%s)", fmt_num(r$b1d_unorm), fmt_num(r$b1d_unorm_se)), fmt_p(r$p_score_b0), fmt_p(r$b1d_p_score_b1),
                 fmt_num(r$b1d_pathiv), sprintf("(%s, %s)", fmt_num(r$j2d_un_alpha_yr, 1), fmt_num(r$j2d_un_beta)),
                 sprintf("%s (%s)", fmt_num(r$U0_sqrt_1d, 2), fmt_p(r$U0_p_hac_1s_1d))), collapse = " & "), " \\\\")
}
rows <- function(d, label = d$label) vapply(seq_len(nrow(d)), function(i) tex_row(d[i, ], label[i]), "")
draw_row <- function(s) {
  d <- draws[draws$sample == s, ]; f <- function(e) sprintf("[%s, %s]", fmt_num(d$q05[d$estimator == e]), fmt_num(d$q95[d$estimator == e]))
  sprintf("\\quad 5--95\\%% of matched draws & & & %s & %s & %s & & & & & \\\\", f("l2"), f("u0"), f("un"))
}
panel <- function(x) sprintf("\\multicolumn{11}{@{}l}{\\textit{%s}} \\\\", x)
body_c <- if (!is.null(cmp)) c("\\addlinespace", panel("Panel C: Buyout, WSIB (data cut at December 2021) and Preqin (equal weights)"),
  rows(cmp[1:2, ]), draw_row(cmp$label[2]), rows(cmp[3:4, ]), draw_row(cmp$label[4]))
writeLines(c(
  sprintf("%% Auto-generated by r_project/empirical/run_wsib_benchmark.R at commit %s", git_short_rev()), "",
  "\\begin{table}[!t]", "\\centering", "\\footnotesize",
  "\\caption{Private equity funds of a public pension investor: market loadings from public records}",
  "\\label{tab:wsib_main}", "\\resizebox{\\linewidth}{!}{%",
  "\\begin{tabular}{@{}l cc cc c cc c c c@{}}", "\\toprule",
  " & & Funds & L2 & $U_{v,0}$ & $\\breve U_{v,H}$ & \\multicolumn{2}{c}{Score $p$} & Path-IV & Joint $\\breve U_{v,H}$ & Direct test \\\\",
  "\\cmidrule(lr){7-8}",
  " & $V$ & (median) & $\\hat\\beta$ & $\\hat\\beta$ & $\\hat\\beta$ (SE) & $\\beta=0$ & $\\beta=1$ & $\\hat\\beta$ & ($\\hat\\alpha$ \\%/yr, $\\hat\\beta$) & $\\sqrt{\\widehat U_0}$ ($p$) \\\\",
  "\\midrule", panel("Panel A: WSIB funds, vintages 2003--2015, data to June 2026"),
  rows(main, paste0(main$label, ", ", main$weighting)), "\\addlinespace",
  panel("Panel B: Robustness (buyout, equal weights)"), rows(rob), body_c,
  "\\bottomrule", "\\end{tabular}%", "}", "\\par\\vspace{2pt}",
  paste0("\\parbox{\\linewidth}{\\footnotesize\\textit{Notes:} Quarterly cash flows of the private equity funds of the Washington State Investment Board (WSIB), ",
         "rebuilt from changes in cumulative paid-in and distributed capital in 85 public quarterly reports. Vintage: year of WSIB's first investment. ",
         "EW: equal weights; FW: weights by WSIB's commitment. The final NAV counts as a distribution unless stated otherwise. ",
         "Funds (median): number of funds and median number per vintage. Estimates set $\\alpha=0$, except for the joint fit, and use the Fama--French market factor unless stated otherwise. ",
         "$H=12.5$ years unless stated otherwise. Standard errors, score tests and the one-sided direct test use fixed-$b$ inference. ",
         "Path-IV uses a fixed payout profile that declines by a factor $e^{-0.25}$ a year. ",
         "Matched draws: estimates from 5{,}000 random samples of Preqin funds with WSIB's number of funds in each vintage.}"),
  "\\end{table}"), file.path(OUT_DIR, "table_wsib_main.tex"))
cat("Wrote", file.path(OUT_DIR, "table_wsib_main.tex"), "\n")
