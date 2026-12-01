# Fama-French robustness exhibits (Online Supplement, appendix "Fama-French
# factors"): the empirical estimators of the main text with Fama-French five
# factors plus momentum in place of the q5 factors.
# Run from r_project/, after estimation and analysis:
#   LANG=en_US.UTF-8 Rscript -e 'source("run_empirical_study.R"); run_empirical_study(scenario_ids = c(
#     "ff5_ew_no_cv_north_america", "ff5_fw_no_cv_north_america",
#     "u_ff5_ew_no_cv_north_america", "u_ff5_fw_no_cv_north_america"))'
#   LANG=en_US.UTF-8 Rscript results/analyze_empirical_results.R --prefix=ff5_factors_preqin_ results/data_out_2026-emp-c-ff5
#   LANG=en_US.UTF-8 Rscript results/ff5_exhibits.R
#
# No estimation. Reads
#   results/data_out_2026-emp-c-ff5/cache_ff5_factors_preqin_*/0_asymptotic_inference_summary.csv
#     (through plot_empirical_estimates() and export_u_pair_tables(), the
#     functions that build the q5 table data)
#   results/figures_bovc_us_g1/empirical_{BO,VC}_US_MKT_data.csv and
#     upair_{BO,VC}_US_data.csv (the q5 data of Tables E1 and E2)
#   empirical/data_prepared_2026/{ff5,q}_factors.csv and the North American
#     vintage-pool cash flows (window of the factor correlations)
# Writes to results/figures_bovc_us_ff5/:
#   empirical_{BO,VC}_US_FF5_data.csv, empirical_{BO,VC}_US_FF5_Multi.pdf/_data.csv (L2),
#   upair_{BO,VC}_US_FF5_data.csv (U, q_v = 1)
#   table_FF_factor_correlations.tex  tab:ff_factor_corr
#   table_FF_beta.tex                 tab:ff_beta           single-factor beta, FF5 vs q5
#   figure_FF_beta_profiles.pdf/.tex  fig:ff_beta_profiles  the same across all horizons
#   table_FF_alpha_beta.tex           tab:ff_alpha_beta     (alpha, beta), FF5 vs q5
#   table_FF_two_factor.tex           tab:ff_two_factor     MKT + SMB, HML, RMW, CMA, MOM
#   exhibits_data.csv                 every printed number with its source
suppressPackageStartupMessages({
  library(here); library(dplyr); library(tidyr); library(ggplot2); library(scales); library(patchwork); library(grid)
})
source(here("helper/result_cache.R"))
source(here("helper/fixedb.R"))
# function definitions of plot_empirical_estimates.R only (as in export_g1_g2_tables.R)
for (ex in parse(here("results/plot_empirical_estimates.R"))) {
  if (is.call(ex) && identical(ex[[1]], as.name("<-"))) {
    if (as.character(ex[[2]])[1] %in% c("file.folder", "out.folder")) break
    eval(ex, .GlobalEnv)
  }
}

ff.dir <- "results/data_out_2026-emp-c-ff5"
q.dir <- "results/figures_bovc_us_g1"
out.dir <- "results/figures_bovc_us_ff5"
dir.create(out.dir, showWarnings = FALSE)
FF.FACTORS <- c("SMB", "HML", "RMW", "CMA", "MOM")
H.ALL <- c(0, 30, 60, 120, 150, 180, 210, 240, 270, 300, 330, 360)
H.BETA <- c(0, 60, 120, 150, 180, 360)
H.AB <- c(0, 60, 180, 360)
H.TWO <- c(0, 180)
TYPES <- c(BO = "Buyout", VC = "Venture capital")
WTS <- c(EW = "equally weighted", FW = "fund-size weighted")

# ---- 1) FF table data from the summaries (same functions as the q5 data) --------------
for (ft in names(TYPES)) {
  plot_empirical_estimates(data_dir = ff.dir, fund_type = ft, factors = "MKT", public_filename = "ff5_factors",
    export_csv = TRUE, weighting_filter = c("FW", "EW"), region = "North America",
    output_file = file.path(out.dir, sprintf("empirical_%s_US_FF5", ft)))
  plot_empirical_estimates(data_dir = ff.dir, fund_type = ft, factors = FF.FACTORS, public_filename = "ff5_factors",
    export_pdf = TRUE, height = 5, width = 17, y.max.mkt = if (ft == "VC") 3 else 2.5, y.min.mkt = -0.5, # VC L2 market loadings reach 2.97
    main.linewidth = 1, cex = 0.8, weighting_filter = c("FW", "EW"), region = "North America",
    output_file = file.path(out.dir, sprintf("empirical_%s_US_FF5_Multi", ft)))
  export_u_pair_tables(data_dir = ff.dir, fund_type = ft, region = "North America", public_filename = "ff5_factors",
    vintage_weights = "equal", factors = c("MKT", "Alpha", FF.FACTORS),
    output_file = file.path(out.dir, sprintf("upair_%s_US_FF5", ft)))
}

# ---- 2) inputs -----------------------------------------------------------------------
rd <- function(dir, f) read.csv(file.path(dir, f), stringsAsFactors = FALSE)
load.l2 <- function(dir, pat) { d <- do.call(rbind, lapply(names(TYPES), function(ty) rd(dir, sprintf(pat, ty)))); d[d$method == "Asymptotic", ] }
load.u <- function(dir, pat) { d <- do.call(rbind, lapply(names(TYPES), function(ty) rd(dir, sprintf(pat, ty)))); d[d$vintage.weights == "equal", ] }
DATA <- list(
  ff = list(l2 = load.l2(out.dir, "empirical_%s_US_FF5_data.csv"), u = load.u(out.dir, "upair_%s_US_FF5_data.csv"),
            src.l2 = "empirical_*_US_FF5_data.csv", src.u = "upair_*_US_FF5_data.csv"),
  q5 = list(l2 = load.l2(q.dir, "empirical_%s_US_MKT_data.csv"), u = load.u(q.dir, "upair_%s_US_data.csv"),
            src.l2 = "figures_bovc_us_g1/empirical_*_US_MKT_data.csv", src.u = "figures_bovc_us_g1/upair_*_US_data.csv"))
ff.l2 <- DATA$ff$l2; ff.u <- DATA$ff$u
stopifnot(all(ff.l2$pipeline.version == "2026-11-17-r5"), all(grepl("ff5_factors.csv$", ff.l2$public.path)),
  setequal(unique(ff.l2$Factor), c("MKT", "Alpha", FF.FACTORS)), setequal(unique(ff.u$model), c("MKT", "Alpha", FF.FACTORS)),
  !anyNA(match(H.ALL, ff.l2$max.month)), !anyNA(match(H.ALL, ff.u$max.month)))
if (any(ff.l2$git.dirty)) warning("FF5 L2 rows were generated from a dirty git tree")
# same samples and inference constants as q5: vintages and fixed-b b per type
for (ty in names(TYPES)) {
  stopifnot(identical(unique(ff.l2$hac.V[ff.l2$Type == ty]), unique(DATA$q5$l2$hac.V[DATA$q5$l2$Type == ty])),
    identical(unique(ff.u$hac.V[ff.u$Type == ty]), unique(DATA$q5$u$hac.V[DATA$q5$u$Type == ty])),
    identical(unique(ff.u$hac.b[ff.u$Type == ty]), unique(DATA$q5$u$hac.b[DATA$q5$u$Type == ty])))
}
FF.COMMIT.L2 <- unique(ff.l2$git.commit); FF.COMMIT.U <- unique(ff.u$git.commit)

# one cell: estimate, SE, fixed-b p (test of zero), fixed-b p (test of 1 for MKT), b, bound flag
cell.l2 <- function(set, type, w, m, model, par) {
  d <- DATA[[set]]$l2
  r <- d[d$Type == type & d$weighting == w & d$max.month == m & d$Factor == model, ]
  if (nrow(r) != 1) stop("L2 ", set, ": not one row for ", type, w, m, model)
  hb <- r$hac.b
  if (par == "MKT") {
    p1 <- if (!isTRUE(r$at.bound) && is.finite(r$SE.MKT) && is.finite(hb)) fixedb.q1.pvalue(((r$MKT - 1) / r$SE.MKT)^2, hb) else NA_real_
    list(est = r$MKT, se = r$SE.MKT, p = r$p.MKT, p1 = p1, b = hb, bound = isTRUE(r$at.bound), src = DATA[[set]]$src.l2)
  } else {
    list(est = r$Coef, se = r$SE.Coef, p = r$p.Coef, p1 = NA_real_, b = hb, bound = isTRUE(r$at.bound), src = DATA[[set]]$src.l2)
  }
}
cell.u <- function(set, type, w, m, model, par) {
  d <- DATA[[set]]$u
  r <- d[d$Type == type & d$weighting == w & d$max.month == m & d$model == model & d$parameter == par, ]
  if (nrow(r) != 1) stop("U ", set, ": not one row for ", type, w, m, model, par)
  hb <- r$hac.b
  p1 <- if (par == "MKT" && !isTRUE(r$at.bound) && is.finite(r$SE.A) && is.finite(hb)) fixedb.q1.pvalue(((r$estimate - 1) / r$SE.A)^2, hb) else NA_real_
  list(est = r$estimate, se = r$SE.A, p = r$p, p1 = p1, b = hb, bound = isTRUE(r$at.bound), src = DATA[[set]]$src.u)
}
# the q5 cells must reproduce the main-text table data (main_u/exhibits_data.csv)
main.rec <- read.csv(file.path(q.dir, "main_u", "exhibits_data.csv"), stringsAsFactors = FALSE)
chk <- 0
for (i in which(main.rec$exhibit == "E1.all" & main.rec$column %in% c("U.beta", "L2.beta"))) {
  r <- main.rec[i, ]
  c <- if (r$column == "U.beta") cell.u("q5", r$type, r$weighting, round(12 * r$H), "MKT", "MKT") else cell.l2("q5", r$type, r$weighting, round(12 * r$H), "MKT", "MKT")
  chk <- max(chk, abs(c$est - r$value))
}
stopifnot(chk < 1e-12)
message("q5 single-factor cells = main-text table data (largest difference ", signif(chk, 2), ")")

# ---- recording and formatting (as results/main_exhibits_u.R) ----------------------------
cells <- list()
rec <- function(exhibit, key, column, value, printed, source) {
  cells[[length(cells) + 1]] <<- data.frame(exhibit = exhibit, key, column = column, value = value, printed = printed, source = source, stringsAsFactors = FALSE)
  printed
}
f3 <- function(x) if (is.na(x)) "--" else formatC(round(x, 3) + 0, format = "f", digits = 3)
fp <- function(p) if (is.na(p)) "--" else if (p < 0.001) "<0.001" else formatC(round(p, 3) + 0, format = "f", digits = 3)
stars <- function(p) if (is.na(p)) "" else if (p < 0.001) "$^{***}$" else if (p < 0.01) "$^{**}$" else if (p < 0.05) "$^{*}$" else ""
DAG <- "$^{\\dagger}$"
# estimate (with dagger on a bound, optional significance marker) and SE, recorded
est.cell <- function(ex, key, c, col, scale = 1, marks = FALSE) {
  mk <- if (c$bound) DAG else if (marks) stars(c$p) else ""
  e <- rec(ex, key, col, c$est * scale, f3(c$est * scale), c$src)
  if (marks && !c$bound) rec(ex, key, paste0(col, ".p"), c$p, gsub("[^*]", "", mk), c$src)
  s <- if (c$bound) rec(ex, key, paste0(col, ".se"), NA, "--", c$src) else rec(ex, key, paste0(col, ".se"), c$se * scale, f3(c$se * scale), c$src)
  c(paste0(e, mk), s)
}
est.only <- function(ex, key, c, col, scale = 1) paste0(rec(ex, key, col, c$est * scale, f3(c$est * scale), c$src), if (c$bound) DAG else "")

GIT.STATE <- sprintf("%s%s", system("git rev-parse --short HEAD", intern = TRUE),
  if (length(system("git status --porcelain --untracked-files=no -- '*.R' '*.py' config", intern = TRUE))) " (uncommitted changes)" else "")
header <- function() c(sprintf("%% Auto-generated by r_project/results/ff5_exhibits.R at commit %s", GIT.STATE),
  sprintf("%% Estimation results (Fama-French): L2 commit(s) %s%s; U_{v,H} commit(s) %s; q5 comparison: results/figures_bovc_us_g1 data; no estimation in this script",
    paste(FF.COMMIT.L2, collapse = ", "), if (isTRUE(any(ff.l2$git.dirty))) " (run with uncommitted changes)" else "",
    paste(FF.COMMIT.U, collapse = ", ")), "")
write.tex <- function(file, body) { writeLines(c(header(), body), file.path(out.dir, file)); message("wrote ", file.path(out.dir, file)) }
hlab <- function(m) paste(format(m / 12), "yr")
nV <- function(d, ty) { v <- unique(d$hac.V[d$Type == ty]); stopifnot(length(v) == 1); v }

NOTE.SAMPLE <- sprintf(paste0("Same sample, raw $U_{v,H}$ and L2 estimators, and admissible domain as Tables~\\ref{tab:u_l2_beta_all} and~\\ref{tab:u_l2_alpha_beta_all} ",
  "(North America, vintages up to 2010; Buyout %d vintages; VC %d, of which the %d with at least two funds enter $U_{v,H}$; $U_{v,H}$ with $q_v=1$; ",
  "L2 on vintage portfolios; Bartlett sandwich SE over vintage years, $S=\\lceil1.3\\sqrt V\\rceil$, fixed-$b$ $p$-values), with the Fama--French ",
  "market factor and risk-free rate in place of the $q^5$ ones. "), nV(ff.l2, "BO"), nV(ff.l2, "VC"), nV(ff.u, "VC"))
NOTE.BOUND <- "$^{\\dagger}$: estimate on a bound of the admissible domain ($\\beta_{MKT}\\in[-1,4]$, $\\alpha\\in[-2\\%,2\\%]$ per month, gross benchmark return at least 0.08), no SE. "

# ---- 3) factor correlations, empirical window ------------------------------------------------
fac.ff <- read.csv("empirical/data_prepared_2026/ff5_factors.csv"); fac.ff$Date <- as.Date(fac.ff$Date)
fac.q <- read.csv("empirical/data_prepared_2026/q_factors.csv"); fac.q$Date <- as.Date(fac.q$Date)
cf <- read.csv("empirical/data_prepared_2026_c/preqin_cashflows_EW_VYP_North America_NAV.csv")
cf <- cf[cf$type %in% names(TYPES) & cf$Vintage <= 2010, ]
win <- range(as.Date(cf$Date))
fm <- merge(fac.ff, fac.q, by = "Date", suffixes = c(".ff", ".q"))
fm <- fm[fm$Date >= win[1] & fm$Date <= win[2], ]
stopifnot(nrow(fm) == length(seq(as.Date(format(win[1], "%Y-%m-01")), as.Date(format(win[2], "%Y-%m-01")), by = "month")))
ROWS.FF <- c(MKT = "MKT.ff", SMB = "SMB", HML = "HML", RMW = "RMW", CMA = "CMA", MOM = "MOM")
COLS.Q <- c(MKT = "MKT.q", ME = "ME", IA = "IA", ROE = "ROE", EG = "EG")
corr.lines <- character(0)
for (rn in names(ROWS.FF)) {
  v <- vapply(names(COLS.Q), function(cn) { x <- cor(fm[[ROWS.FF[[rn]]]], fm[[COLS.Q[[cn]]]])
    rec("FF.corr", data.frame(type = NA, weighting = NA, H = NA, row = rn), cn, x, formatC(round(x, 2) + 0, format = "f", digits = 2), "ff5_factors.csv, q_factors.csv") }, "")
  sdv <- 100 * sd(fm[[ROWS.FF[[rn]]]]); mv <- 100 * mean(fm[[ROWS.FF[[rn]]]])
  k <- data.frame(type = NA, weighting = NA, H = NA, row = rn)
  corr.lines <- c(corr.lines, sprintf("%s & %s & %s & %s \\\\", rn, paste(v, collapse = " & "),
    rec("FF.corr", k, "mean", mv, formatC(mv, format = "f", digits = 2), "ff5_factors.csv"),
    rec("FF.corr", k, "sd", sdv, formatC(sdv, format = "f", digits = 2), "ff5_factors.csv")))
}
q.mean <- vapply(names(COLS.Q), function(cn) { x <- 100 * mean(fm[[COLS.Q[[cn]]]]); rec("FF.corr", data.frame(type = NA, weighting = NA, H = NA, row = "q5 mean"), cn, x, formatC(x, format = "f", digits = 2), "q_factors.csv") }, "")
q.sd <- vapply(names(COLS.Q), function(cn) { x <- 100 * sd(fm[[COLS.Q[[cn]]]]); rec("FF.corr", data.frame(type = NA, weighting = NA, H = NA, row = "q5 sd"), cn, x, formatC(x, format = "f", digits = 2), "q_factors.csv") }, "")
rf.k <- data.frame(type = NA, weighting = NA, H = NA, row = "RF")
rf.cor <- rec("FF.corr", rf.k, "corr", cor(fm$RF.ff, fm$RF.q), formatC(cor(fm$RF.ff, fm$RF.q), format = "f", digits = 3), "ff5_factors.csv, q_factors.csv")
rf.m.ff <- rec("FF.corr", rf.k, "mean.ff", 100 * mean(fm$RF.ff), formatC(100 * mean(fm$RF.ff), format = "f", digits = 3), "ff5_factors.csv")
rf.m.q <- rec("FF.corr", rf.k, "mean.q", 100 * mean(fm$RF.q), formatC(100 * mean(fm$RF.q), format = "f", digits = 3), "q_factors.csv")
dm <- fm$MKT.ff - fm$MKT.q
mkt.sd.diff <- rec("FF.corr", data.frame(type = NA, weighting = NA, H = NA, row = "MKT"), "sd.diff", 100 * sd(dm), formatC(100 * sd(dm), format = "f", digits = 3), "ff5_factors.csv, q_factors.csv")
win.lab <- sprintf("%s to %s, %d months", format(win[1], "%Y:%m"), format(win[2], "%Y:%m"), nrow(fm))
write.tex("table_FF_factor_correlations.tex", c("\\begin{table}[htbp]", "\\centering", "\\footnotesize",
  "\\caption{Fama--French and $q^5$ factors: correlations over the empirical window}", "\\label{tab:ff_factor_corr}",
  "\\begin{tabular}{l rrrrr rr}", "\\toprule",
  " & \\multicolumn{5}{c}{Correlation with $q^5$ factor} & \\multicolumn{2}{c}{FF factor, \\% per month} \\\\",
  "\\cmidrule(lr){2-6} \\cmidrule(lr){7-8}",
  "FF factor & MKT & ME & IA & ROE & EG & Mean & SD \\\\", "\\midrule",
  corr.lines, "\\midrule",
  sprintf("$q^5$ mean & %s & & \\\\", paste(q.mean, collapse = " & ")),
  sprintf("$q^5$ SD & %s & & \\\\", paste(q.sd, collapse = " & ")),
  "\\bottomrule", "\\end{tabular}", "\\par\\vspace{2pt}",
  paste0("{\\scriptsize\\textit{Notes:} Monthly factor returns, ", win.lab, " (the months spanned by the cash flows of the North American Buyout and VC vintages up to 2010). ",
    "Fama--French: market excess return (MKT), SMB, HML, RMW and CMA of the five-factor model (2$\\times$3 sorts) and the momentum factor (MOM), ",
    "Kenneth R.\\ French Data Library, files built from the 202609 CRSP database (downloaded November 28, 2026). $q^5$: market, size (ME), investment (IA), ",
    "profitability (ROE) and expected growth (EG) factors of \\citet{HXZ15} and \\citet{hou2021augmented} (2024 release). The two market factors differ by a ",
    "monthly standard deviation of ", mkt.sd.diff, "\\%. The risk-free rates (one-month Treasury bill returns of the two libraries) have correlation ", rf.cor,
    " and means of ", rf.m.ff, "\\% (Fama--French) and ", rf.m.q, "\\% ($q^5$) per month.}"),
  "\\end{table}"))

# ---- 4) Table FF beta: single-factor beta, FF5 vs q5 --------------------------------------
beta.lines <- character(0)
for (ty in names(TYPES)) {
  beta.lines <- c(beta.lines, sprintf("\\multicolumn{15}{l}{\\textit{%s}} \\\\", TYPES[[ty]]))
  for (m in H.BETA) { key <- data.frame(type = ty, H = m / 12)
    v <- character(0)
    for (w in names(WTS)) { k <- cbind(key, weighting = w)
      cu <- cell.u("ff", ty, w, m, "MKT", "MKT"); cl <- cell.l2("ff", ty, w, m, "MKT", "MKT")
      qu <- cell.u("q5", ty, w, m, "MKT", "MKT"); ql <- cell.l2("q5", ty, w, m, "MKT", "MKT")
      ue <- est.cell("FF.beta", k, cu, "U.beta", marks = TRUE) # recorded in printed order: estimate, SE, p1
      p1 <- if (cu$bound) rec("FF.beta", k, "U.p1", NA_real_, "--", cu$src) else rec("FF.beta", k, "U.p1", cu$p1, fp(cu$p1), cu$src)
      v <- c(v, ue, p1, est.only("FF.beta", k, qu, "U.beta.q5"),
                est.cell("FF.beta", k, cl, "L2.beta"), est.only("FF.beta", k, ql, "L2.beta.q5")) }
    beta.lines <- c(beta.lines, sprintf("\\quad %s & %s \\\\", hlab(m), paste(v, collapse = " & "))) }
  if (ty == "BO") beta.lines <- c(beta.lines, "\\addlinespace")
}
write.tex("table_FF_beta.tex", c("\\begin{table}[htbp]", "\\centering", "\\footnotesize",
  "\\caption{Single-factor $\\hat\\beta_{MKT}$ ($\\alpha$ fixed at zero) with Fama--French factors: $U_{v,H}$ and L2, compared with $q^5$}", "\\label{tab:ff_beta}",
  "\\resizebox{\\linewidth}{!}{%",
  "\\begin{tabular}{l rrrr rrr rrrr rrr}", "\\toprule",
  " & \\multicolumn{7}{c}{Equally weighted funds (EW)} & \\multicolumn{7}{c}{Fund-size weighted funds (FW)} \\\\",
  "\\cmidrule(lr){2-8} \\cmidrule(lr){9-15}",
  " & \\multicolumn{4}{c}{Raw $U_{v,H}$} & \\multicolumn{3}{c}{L2} & \\multicolumn{4}{c}{Raw $U_{v,H}$} & \\multicolumn{3}{c}{L2} \\\\",
  "\\cmidrule(lr){2-5} \\cmidrule(lr){6-8} \\cmidrule(lr){9-12} \\cmidrule(lr){13-15}",
  " & \\multicolumn{3}{c}{FF} & $q^5$ & \\multicolumn{2}{c}{FF} & $q^5$ & \\multicolumn{3}{c}{FF} & $q^5$ & \\multicolumn{2}{c}{FF} & $q^5$ \\\\",
  "\\cmidrule(lr){2-4} \\cmidrule(lr){5-5} \\cmidrule(lr){6-7} \\cmidrule(lr){8-8} \\cmidrule(lr){9-11} \\cmidrule(lr){12-12} \\cmidrule(lr){13-14} \\cmidrule(lr){15-15}",
  "Horizon & $\\hat\\beta$ & SE & $p_1$ & $\\hat\\beta$ & $\\hat\\beta$ & SE & $\\hat\\beta$ & $\\hat\\beta$ & SE & $p_1$ & $\\hat\\beta$ & $\\hat\\beta$ & SE & $\\hat\\beta$ \\\\", "\\midrule",
  beta.lines, "\\bottomrule", "\\end{tabular}%", "}", "\\par\\vspace{2pt}",
  paste0("{\\scriptsize\\textit{Notes:} FF: Fama--French market factor and risk-free rate (Table~\\ref{tab:ff_factor_corr}); $q^5$: the estimates of Table~\\ref{tab:u_l2_beta_all} (and main Table~\\ref{tab:u_l2_beta} at $H=0$). ",
    NOTE.SAMPLE, "Markers and $p_1$ on FF raw $U_{v,H}$ are plug-in fixed-$b$ Wald comparisons against $q^5$ ($^{*}$\\,$p<0.05$, $^{**}$\\,$p<0.01$, $^{***}$\\,$p<0.001$ for $\\beta=0$; $p_1$ for $\\beta=1$; the headline two-step $\\breve{U}_{v,12.5}$ null-score checks appear in the text of Section~\\ref{sec:appendix_ff}). ",
    NOTE.BOUND, "All 12 horizons: Figure~\\ref{fig:ff_beta_profiles}.}"),
  "\\end{table}"))

# ---- 5) Figure: single-factor beta across horizons, FF5 vs q5 -----------------------------
bU <- c(BO = unique(ff.u$hac.b[ff.u$Type == "BO" & ff.u$model == "MKT"]), VC = unique(ff.u$hac.b[ff.u$Type == "VC" & ff.u$model == "MKT"]))
stopifnot(length(bU) == 2)
crit <- vapply(bU, function(b) fixedb.crit.t(0.05, b), 0)
SER <- c("U (q = 1), Fama-French", "U (q = 1), q5", "L2, Fama-French", "L2, q5")
fd <- do.call(rbind, lapply(names(TYPES), function(ty) do.call(rbind, lapply(names(WTS), function(w) do.call(rbind, lapply(H.ALL, function(m) {
  cs <- list(cell.u("ff", ty, w, m, "MKT", "MKT"), cell.u("q5", ty, w, m, "MKT", "MKT"), cell.l2("ff", ty, w, m, "MKT", "MKT"), cell.l2("q5", ty, w, m, "MKT", "MKT"))
  k <- data.frame(type = ty, weighting = w, H = m / 12)
  for (j in seq_along(cs)) rec("F.FF", k, c("U.beta", "U.beta.q5", "L2.beta", "L2.beta.q5")[j], cs[[j]]$est, NA, cs[[j]]$src)
  rec("F.FF", k, "U.se", if (cs[[1]]$bound) NA else cs[[1]]$se, NA, cs[[1]]$src)
  data.frame(type = TYPES[[ty]], weighting = paste0(w, ": ", WTS[[w]]), H = m / 12, series = SER,
    value = vapply(cs, `[[`, 0, "est"), bound = vapply(cs, `[[`, TRUE, "bound"),
    lo = c(if (cs[[1]]$bound) NA else cs[[1]]$est - crit[[ty]] * cs[[1]]$se, NA, NA, NA),
    hi = c(if (cs[[1]]$bound) NA else cs[[1]]$est + crit[[ty]] * cs[[1]]$se, NA, NA, NA))
}))))))
fd$series <- factor(fd$series, levels = SER); fd$type <- factor(fd$type, levels = TYPES)
COL <- setNames(c("#AB23CC", "#AB23CC", "#00897B", "#00897B"), SER)
# q5: open markers without lines (they sit on the Fama-French lines, so dashed lines would be hidden)
LTY <- setNames(c("solid", "blank", "solid", "blank"), SER)
SHP <- setNames(c(15, 0, 16, 1), SER)
SIZE <- setNames(c(1.3, 2.9, 1.3, 2.9), SER)
theme_paper <- theme_minimal(base_size = 10, base_family = "serif") +
  theme(panel.grid.major = element_line(color = "grey85", linewidth = 0.3), panel.grid.minor = element_blank(),
        panel.border = element_rect(color = "grey40", fill = NA, linewidth = 0.5), panel.background = element_rect(fill = "white", color = NA),
        plot.background = element_rect(fill = "white", color = NA),
        strip.text = element_text(face = "bold", size = 9), strip.background = element_rect(fill = "grey95", color = "grey40", linewidth = 0.5),
        axis.title = element_text(face = "bold", size = 9), axis.text = element_text(size = 8, color = "grey20"),
        axis.ticks = element_line(color = "grey40", linewidth = 0.3), legend.position = "bottom",
        legend.title = element_blank(), legend.text = element_text(size = 8))
p <- ggplot(fd, aes(H, value, colour = series, linetype = series, shape = series)) +
  geom_ribbon(data = fd[fd$series == SER[1] & is.finite(fd$lo), ], aes(ymin = lo, ymax = hi), fill = "#AB23CC", alpha = 0.12, colour = NA, show.legend = FALSE) +
  geom_line(data = fd[fd$series %in% SER[c(1, 3)], ], linewidth = 0.6) +
  geom_point(data = fd[!fd$bound, ], aes(size = series), stroke = 0.7) +
  geom_point(data = fd[fd$bound, ], shape = 4, size = 2.4, stroke = 0.9, show.legend = FALSE) +
  facet_grid(type ~ weighting, scales = "free_y") +
  scale_colour_manual(values = COL, breaks = SER, limits = SER) +
  scale_linetype_manual(values = LTY, breaks = SER, limits = SER) +
  scale_shape_manual(values = SHP, breaks = SER, limits = SER) +
  scale_size_manual(values = SIZE, breaks = SER, limits = SER) +
  scale_x_continuous(breaks = seq(0, 30, 5)) +
  labs(x = "Horizon H (years)", y = expression(bold("Single-factor ") * bolditalic(hat(beta))[MKT])) +
  guides(colour = guide_legend(nrow = 2), linetype = guide_legend(nrow = 2), shape = guide_legend(nrow = 2), size = guide_legend(nrow = 2)) +
  theme_paper + theme(legend.key.width = unit(1.4, "cm"))
ggsave(file.path(out.dir, "figure_FF_beta_profiles.pdf"), p, width = 7, height = 5.4, device = "pdf")
message("wrote ", file.path(out.dir, "figure_FF_beta_profiles.pdf"))
write.tex("figure_FF_beta_profiles.tex", c("\\begin{figure}[htbp]", "\\centering",
  "\\includegraphics[width=0.85\\textwidth]{figure_FF_beta_profiles.pdf}",
  "\\caption{Single-factor $\\hat\\beta_{MKT}$ across horizons with Fama--French and $q^5$ factors}", "\\label{fig:ff_beta_profiles}",
  "\\par\\vspace{2pt}",
  paste0("{\\scriptsize\\textit{Notes:} Lines and filled markers: Fama--French market factor and risk-free rate; open markers: $q^5$ (Figure~\\ref{fig:u_beta_profiles}), which lie on the Fama--French estimates at this scale (largest difference ", f3(max(abs(fd$value[fd$series == SER[1]] - fd$value[fd$series == SER[2]]), abs(fd$value[fd$series == SER[3]] - fd$value[fd$series == SER[4]]))), "). ",
    NOTE.SAMPLE, sprintf("Shaded band: pointwise 95\\%% fixed-$b$ band around the Fama--French $U_{v,H}$ ($\\pm%.3f$ SE for Buyout, $b=%.3f$; $\\pm%.3f$ SE for VC, $b=%.3f$). ",
      crit[["BO"]], bU[["BO"]], crit[["VC"]], bU[["VC"]]), "Crosses: estimates on a bound of the admissible domain. Values at selected horizons: Table~\\ref{tab:ff_beta}.}"),
  "\\end{figure}"))

# ---- 6) Table FF (alpha, beta) ---------------------------------------------------------------
ab.lines <- character(0)
for (ty in names(TYPES)) for (w in names(WTS)) {
  ab.lines <- c(ab.lines, sprintf("\\multicolumn{9}{l}{\\textit{%s, %s}} \\\\", TYPES[[ty]], WTS[[w]]))
  for (m in H.AB) { k <- data.frame(type = ty, weighting = w, H = m / 12)
    pair <- function(x) sprintf("%s (%s)", x[1], x[2])
    v <- c(pair(est.cell("FF.ab", k, cell.u("ff", ty, w, m, "Alpha", "MKT"), "U.beta")),
           pair(est.cell("FF.ab", k, cell.u("ff", ty, w, m, "Alpha", "Alpha"), "U.alpha", scale = 100)),
           est.only("FF.ab", k, cell.u("q5", ty, w, m, "Alpha", "MKT"), "U.beta.q5"),
           est.only("FF.ab", k, cell.u("q5", ty, w, m, "Alpha", "Alpha"), "U.alpha.q5", scale = 100),
           pair(est.cell("FF.ab", k, cell.l2("ff", ty, w, m, "Alpha", "MKT"), "L2.beta")),
           pair(est.cell("FF.ab", k, cell.l2("ff", ty, w, m, "Alpha", "Alpha"), "L2.alpha", scale = 100)),
           est.only("FF.ab", k, cell.l2("q5", ty, w, m, "Alpha", "MKT"), "L2.beta.q5"),
           est.only("FF.ab", k, cell.l2("q5", ty, w, m, "Alpha", "Alpha"), "L2.alpha.q5", scale = 100))
    ab.lines <- c(ab.lines, sprintf("\\quad %s & %s \\\\", hlab(m), paste(v, collapse = " & "))) }
  if (!(ty == "VC" && w == "FW")) ab.lines <- c(ab.lines, "\\addlinespace")
}
write.tex("table_FF_alpha_beta.tex", c("\\begin{table}[htbp]", "\\centering", "\\footnotesize",
  "\\caption{The $(\\alpha,\\beta)$ model with Fama--French factors: $U_{v,H}$ and L2, compared with $q^5$}", "\\label{tab:ff_alpha_beta}",
  "\\resizebox{\\linewidth}{!}{%",
  "\\begin{tabular}{l rrrr rrrr}", "\\toprule",
  " & \\multicolumn{4}{c}{Raw $U_{v,H}$} & \\multicolumn{4}{c}{L2} \\\\", "\\cmidrule(lr){2-5} \\cmidrule(lr){6-9}",
  " & \\multicolumn{2}{c}{FF} & \\multicolumn{2}{c}{$q^5$} & \\multicolumn{2}{c}{FF} & \\multicolumn{2}{c}{$q^5$} \\\\",
  "\\cmidrule(lr){2-3} \\cmidrule(lr){4-5} \\cmidrule(lr){6-7} \\cmidrule(lr){8-9}",
  "Horizon & $\\hat\\beta$ (SE) & $\\hat\\alpha$ (SE) & $\\hat\\beta$ & $\\hat\\alpha$ & $\\hat\\beta$ (SE) & $\\hat\\alpha$ (SE) & $\\hat\\beta$ & $\\hat\\alpha$ \\\\", "\\midrule",
  ab.lines, "\\bottomrule", "\\end{tabular}%", "}", "\\par\\vspace{2pt}",
  paste0("{\\scriptsize\\textit{Notes:} $\\hat\\alpha$ in percent per month. FF: Fama--French market factor and risk-free rate; $q^5$: the estimates of Table~\\ref{tab:u_l2_alpha_beta_all}. ",
    NOTE.SAMPLE, "As in Table~\\ref{tab:u_l2_alpha_beta_all}, significance markers are omitted (Monte Carlo over-rejection of two-parameter Wald tests and boundary distortion at 30 years); SEs are approximate precision measures. ",
    NOTE.BOUND, "}"),
  "\\end{table}"))

# ---- 7) Table FF two-factor models ------------------------------------------------------------
two.lines <- character(0)
for (ty in names(TYPES)) {
  two.lines <- c(two.lines, sprintf("\\multicolumn{9}{l}{\\textit{Panel %s: %s}} \\\\", if (ty == "BO") "A" else "B", TYPES[[ty]]))
  for (w in names(WTS)) {
    two.lines <- c(two.lines, sprintf("\\multicolumn{9}{l}{\\quad %s} \\\\", paste0(toupper(substr(WTS[[w]], 1, 1)), substring(WTS[[w]], 2), " funds (", w, ")")))
    for (fx in FF.FACTORS) {
      e <- character(0); s <- character(0)
      for (est in c("U", "L2")) for (m in H.TWO) {
        k <- data.frame(type = ty, weighting = w, H = m / 12, model = fx)
        for (par in c("MKT", fx)) {
          c <- if (est == "U") cell.u("ff", ty, w, m, fx, par) else cell.l2("ff", ty, w, m, fx, par)
          x <- est.cell("FF.two", k, c, paste0(est, ".", if (par == "MKT") "beta.MKT" else "beta.2"))
          e <- c(e, x[1]); s <- c(s, if (x[2] == "--") "" else paste0("(", x[2], ")"))
        }
      }
      two.lines <- c(two.lines, sprintf("\\quad\\quad MKT + %s & %s \\\\", fx, paste(e, collapse = " & ")),
                     sprintf(" & %s \\\\", paste(s, collapse = " & ")))
    }
  }
  if (ty == "BO") two.lines <- c(two.lines, "\\addlinespace")
}
# note numbers from the two-factor q5 Monte Carlo (Table S2 data): U_{v,0} second-loading SD and bound share
mc <- read.csv("results/mc_step4/paper/exhibits_data.csv", stringsAsFactors = FALSE)
mc <- mc[mc$exhibit == "S2" & mc$estimator == "U.eq" & mc$H == 0, ]
mc.sd <- mc$value[mc$column == "sd" & mc$parameter == mc$model & mc$model %in% c("ME", "IA", "ROE")]
mc.bd <- mc$value[mc$column == "on.bound"] # recorded once per model (fit on a bound)
stopifnot(length(mc.sd) == 3, length(mc.bd) == 4)
mc.k <- data.frame(type = NA, weighting = NA, H = 0, row = "MC S2, U.eq")
mc.sd.lo <- rec("FF.two.note", mc.k, "sd.min", min(mc.sd), f3(min(mc.sd)), "mc_step4/paper/exhibits_data.csv")
mc.sd.hi <- rec("FF.two.note", mc.k, "sd.max", max(mc.sd), f3(max(mc.sd)), "mc_step4/paper/exhibits_data.csv")
mc.bd.hi <- rec("FF.two.note", mc.k, "bound.max", 100 * max(mc.bd), formatC(100 * max(mc.bd), format = "f", digits = 1), "mc_step4/paper/exhibits_data.csv")
write.tex("table_FF_two_factor.tex", c("\\begin{table}[htbp]", "\\centering", "\\footnotesize",
  "\\caption{Two-factor models with Fama--French factors: market and second-factor loadings at $H=0$ and $H=15$ years}", "\\label{tab:ff_two_factor}", "\\renewcommand{\\arraystretch}{0.9}",
  # natural width (scaling up to \\linewidth made the 46-row table taller than the page)
  "\\begin{tabular}{l rrrr rrrr}", "\\toprule",
  " & \\multicolumn{4}{c}{Raw $U_{v,H}$} & \\multicolumn{4}{c}{L2} \\\\", "\\cmidrule(lr){2-5} \\cmidrule(lr){6-9}",
  " & \\multicolumn{2}{c}{$H=0$} & \\multicolumn{2}{c}{$H=15$ yr} & \\multicolumn{2}{c}{$H=0$} & \\multicolumn{2}{c}{$H=15$ yr} \\\\",
  "\\cmidrule(lr){2-3} \\cmidrule(lr){4-5} \\cmidrule(lr){6-7} \\cmidrule(lr){8-9}",
  "Model & $\\hat\\beta_{MKT}$ & $\\hat\\beta_{2}$ & $\\hat\\beta_{MKT}$ & $\\hat\\beta_{2}$ & $\\hat\\beta_{MKT}$ & $\\hat\\beta_{2}$ & $\\hat\\beta_{MKT}$ & $\\hat\\beta_{2}$ \\\\", "\\midrule",
  two.lines, "\\bottomrule", "\\end{tabular}", "\\par\\vspace{2pt}",
  paste0("{\\scriptsize\\textit{Notes:} Benchmark $1+r_f+\\beta_{MKT}F_{MKT}+\\beta_2F_2$ with $\\alpha$ fixed at zero and $F_2$ one of the Fama--French factors SMB, HML, RMW, CMA or MOM; SEs in parentheses. ",
    "Sample, estimators, admissible domain and SEs as in Table~\\ref{tab:ff_beta}. ", sprintf("Significance markers are omitted: in the two-factor $q^5$ Monte Carlo (Table~\\ref{tab:mc_two_factor}; true second loading 0.5) the $U_{v,0}$ second loading has a sampling SD of %s--%s for ME, IA and ROE, and up to %s\\%% of its estimates lie on a bound. ",
      mc.sd.lo, mc.sd.hi, mc.bd.hi),
    "$^{\\dagger}$: on a bound of the admissible domain (Table~\\ref{tab:ff_beta}), no SE. ", "L2 profiles across all horizons: Figures~\\ref{fig:ff_two_factor_BO} and~\\ref{fig:ff_two_factor_VC}.}"),
  "\\end{table}"))
for (ft in names(TYPES)) write.tex(sprintf("figure_FF_two_factor_%s.tex", ft), c("\\begin{figure}[htbp]", "\\centering",
  sprintf("\\includegraphics[width=0.99\\textwidth]{empirical_%s_US_FF5_Multi.pdf}", ft),
  sprintf("\\caption{\\textbf{Two-factor Fama--French L2 estimates for %s ($V \\le 2010$).} Market loading (top row) and second-factor loading (bottom row) across horizons for MKT paired with SMB, HML, RMW, CMA, and MOM under EW and FW.}", TYPES[[ft]]),
  sprintf("\\label{fig:ff_two_factor_%s}", ft), "\\end{figure}"))

cr <- do.call(rbind, lapply(cells, function(x) { for (k in c("type", "weighting", "H", "model", "row")) if (!k %in% names(x)) x[[k]] <- NA
  x[, c("exhibit", "type", "weighting", "H", "model", "row", "column", "value", "printed", "source")] }))
write.csv(cr, file.path(out.dir, "exhibits_data.csv"), row.names = FALSE)
message("recorded ", nrow(cr), " numbers (", sum(!is.na(cr$printed)), " printed) in ", file.path(out.dir, "exhibits_data.csv"))
