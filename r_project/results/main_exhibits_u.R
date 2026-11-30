# U-first main exhibits of the empirical section (JBES upgraded suite).
# Run from r_project/:  LANG=en_US.UTF-8 Rscript results/main_exhibits_u.R
#
# No heavy estimation: reads pre-computed result CSVs:
#   - results/figures_bovc_us_g1/empirical_{BO,VC}_US_MKT_data.csv (L2)
#   - results/figures_bovc_us_g1/upair_{BO,VC}_US_data.csv (U_{v,H}, q_v = 1)
#   - results/figures_bovc_us_g1/iv_comparison_rows.csv (matched L2-U gaps, jackknife SEs, AR sets)
#   - results/figures_bovc_us_g1/vc_alpha_without_1993_1997.csv
#   - results/figures_bovc_us_g1/extensions/B1_unified_comparison.csv
#   - results/figures_bovc_us_g1/extensions/B2_horizon_decomp_profiles.csv
#   - results/figures_bovc_us_g1/extensions/B3_se_iid_vs_hac.csv
#   - results/figures_bovc_us_g1/extensions/B4_alpha_beta_ridge_ar2d.csv
#
# Writes to results/figures_bovc_us_g1/main_u/:
#   figure_E1_beta_profiles.pdf/.tex   main text: single-factor beta across horizons (U, U_breve, L2, Path-IV)
#   table_E1_beta_jbes.tex             main text: single-factor beta (U, SE_HAC, SE_iid, U_breve, L2) + Panel B diagnostics
#   table_E1_beta.tex                  legacy 5-horizon table
#   table_E1_beta_all.tex              Online Appendix: all 12 horizons
#   table_E2_alpha_beta_jbes.tex       main text: (alpha, beta) + identified ridge (alpha + beta*Fbar) + Panel B 2D Path-IV AR test
#   table_E2_alpha_beta_all.tex        Online Appendix: all 7 horizons
#   table_OA_vc_without_1993_1997.tex  Online Appendix: VC (alpha, beta) without 1993-1997
#   exhibits_data.csv                  recorded printed numbers
suppressPackageStartupMessages(library(ggplot2))
source("helper/fixedb.R")
src.dir <- "results/figures_bovc_us_g1"
op.dir  <- file.path(src.dir, "extensions")
out.dir <- file.path(src.dir, "main_u")
dir.create(out.dir, showWarnings = FALSE)
H.ALL  <- c(0, 30, 60, 120, 150, 180, 210, 240, 270, 300, 330, 360)
H.MAIN <- c(0, 60, 150, 180, 360) # 0, 5, 12.5, 15, 30 yr (includes calibrated 12.5 yr)
H.E2   <- c(0, 30, 60, 120, 180, 240, 360)
TYPES  <- c(BO = "Buyout", VC = "Venture capital")
WTS    <- c(EW = "equally weighted", FW = "fund-size weighted")

# ---- inputs -------------------------------------------------------------------------
rd   <- function(f) read.csv(file.path(src.dir, f), stringsAsFactors = FALSE)
rdop <- function(f) read.csv(file.path(op.dir, f), stringsAsFactors = FALSE)
# 2026-11-29: the Table 5 note's H = 0 score-set sentence, computed from the null-score sets
# (results/empirical_g1_score_sets.R -> extensions/G1_score_sets.csv) instead of hard-coded numbers.
score.set.sentence <- function() {
  ss <- rdop("G1_score_sets.csv"); ss <- ss[ss$H == 0, ]
  pcs <- function(set) { m <- as.numeric(regmatches(set, gregexpr("-?[0-9]+\\.[0-9]+", set))[[1]]); matrix(m, ncol = 2, byrow = TRUE) }
  has <- function(set, x) { p <- pcs(set); any(x >= p[, 1] & x <= p[, 2]) }
  piece <- function(set, x) { p <- pcs(set); k <- which(x >= p[, 1] & x <= p[, 2]); sprintf("[%.2f, %.2f]", p[k, 1], p[k, 2]) }
  r <- function(ty, w) ss[ss$type == ty & ss$weighting == w, ]
  bo <- list(EW = r("BO", "EW"), FW = r("BO", "FW")); vc <- list(EW = r("VC", "EW"), FW = r("VC", "FW"))
  stopifnot(!has(bo$EW$set, 0), !has(bo$FW$set, 0))
  sprintf(paste0("Under null-evaluated fixed-$b$ score tests at $H=0$, the Buyout 95\\%% score sets exclude $\\beta=0$; ",
                 "the pieces containing the estimate are $%s$ (EW) and $%s$ (FW), and the sets have %d and %d pieces in all, ",
                 "with the others near the bounds of the parameter domain. The VC sets %s $\\beta=0$. "),
          piece(bo$EW$set, bo$EW$estimate), piece(bo$FW$set, bo$FW$estimate), bo$EW$n.pieces, bo$FW$n.pieces,
          if (has(vc$EW$set, 0) && has(vc$FW$set, 0)) "contain" else "do not both contain")
}
l2   <- rbind(rd("empirical_BO_US_MKT_data.csv"), rd("empirical_VC_US_MKT_data.csv"))
l2   <- l2[l2$method == "Asymptotic" & l2$Factor %in% c("MKT", "Alpha"), ]
u    <- rbind(rd("upair_BO_US_data.csv"), rd("upair_VC_US_data.csv"))
u    <- u[u$vintage.weights == "equal" & u$model %in% c("MKT", "Alpha"), ]
pred <- rd("iv_comparison_rows.csv")
vcx  <- rd("vc_alpha_without_1993_1997.csv")
b1   <- rdop("B1_unified_comparison.csv")
b2   <- rdop("B2_horizon_decomp_profiles.csv")
b3   <- rdop("B3_se_iid_vs_hac.csv")
b4   <- rdop("B4_alpha_beta_ridge_ar2d.csv")
stopifnot(!anyNA(match(H.ALL, l2$max.month)), !anyNA(match(H.ALL, u$max.month)))

cell.l2 <- function(type, w, m, model, par) {
  r <- l2[l2$Type == type & l2$weighting == w & l2$max.month == m & l2$Factor == model, ]
  if (nrow(r) != 1) stop("L2: not one row for ", type, w, m, model)
  hb <- r$hac.b
  if (par == "MKT") {
    p1 <- if (!isTRUE(r$at.bound) && is.finite(r$SE.MKT) && is.finite(hb)) fixedb.q1.pvalue(((r$MKT - 1) / r$SE.MKT)^2, hb) else NA_real_
    list(est = r$MKT, se = r$SE.MKT, p = r$p.MKT, p1 = p1, b = hb, bound = isTRUE(r$at.bound), src = "empirical_*_US_MKT_data.csv")
  } else {
    list(est = r$Coef, se = r$SE.Coef, p = r$p.Coef, p1 = NA_real_, b = hb, bound = isTRUE(r$at.bound), src = "empirical_*_US_MKT_data.csv")
  }
}
cell.u <- function(type, w, m, model, par) {
  r <- u[u$Type == type & u$weighting == w & u$max.month == m & u$model == model & u$parameter == par, ]
  if (nrow(r) != 1) stop("U: not one row for ", type, w, m, model, par)
  hb <- r$hac.b
  p1 <- if (par == "MKT" && !isTRUE(r$at.bound) && is.finite(r$SE.A) && is.finite(hb)) fixedb.q1.pvalue(((r$estimate - 1) / r$SE.A)^2, hb) else NA_real_
  list(est = r$estimate, se = r$SE.A, p = r$p, p1 = p1, b = hb, bound = isTRUE(r$at.bound), src = "upair_*_US_data.csv")
}

# ---- recording and formatting --------------------------------------------------------
cells <- list()
rec <- function(exhibit, key, column, value, printed, source) {
  cells[[length(cells) + 1]] <<- data.frame(exhibit = exhibit, key, column = column, value = value, printed = printed, source = source, stringsAsFactors = FALSE)
  printed
}
f3 <- function(x) if (is.na(x)) "--" else formatC(round(x, 3) + 0, format = "f", digits = 3)
f2 <- function(x) if (is.na(x)) "--" else formatC(round(x, 2) + 0, format = "f", digits = 2)
f1 <- function(x) if (is.na(x)) "--" else formatC(round(x, 1) + 0, format = "f", digits = 1)
fp <- function(p) if (is.na(p)) "--" else if (p < 0.001) "<.001" else sub("^0\\.", ".", formatC(round(p, 3) + 0, format = "f", digits = 3))
stars <- function(p) if (is.na(p)) "" else if (p < 0.001) "$^{***}$" else if (p < 0.01) "$^{**}$" else if (p < 0.05) "$^{*}$" else ""

est.cell <- function(ex, key, c, col, scale = 1, marks = FALSE) {
  e <- rec(ex, key, col, c$est * scale, f3(c$est * scale), c$src)
  mk <- if (c$bound) "$^{\\dagger}$" else if (marks) stars(c$p) else ""
  if (marks && !c$bound) rec(ex, key, paste0(col, ".p"), c$p, gsub("[^*]", "", mk), c$src)
  s <- if (c$bound) rec(ex, key, paste0(col, ".se"), NA, "--", c$src) else rec(ex, key, paste0(col, ".se"), c$se * scale, f3(c$se * scale), c$src)
  c(paste0(e, mk), s)
}

GIT.STATE <- sprintf("%s%s", system("git rev-parse --short HEAD", intern = TRUE),
  if (length(system("git status --porcelain --untracked-files=no -- '*.R' '*.py' config", intern = TRUE))) " (uncommitted changes)" else "")
header <- function() c(sprintf("%% Auto-generated by r_project/results/main_exhibits_u.R at commit %s", GIT.STATE), "")
write.tex <- function(file, body) { writeLines(c(header(), body), file.path(out.dir, file)); message("wrote ", file.path(out.dir, file)) }
hlab <- function(m) paste(format(m / 12), "yr")

nV <- function(d, ty) { v <- unique(d$hac.V[d$Type == ty]); stopifnot(length(v) == 1); v }
bU.BO <- unique(u$hac.b[u$Type == "BO" & u$model == "MKT"]); stopifnot(length(bU.BO) == 1)
bU.VC <- unique(u$hac.b[u$Type == "VC" & u$model == "MKT"]); stopifnot(length(bU.VC) == 1)
crit.BO <- fixedb.crit.t(0.05, bU.BO)
crit.VC <- fixedb.crit.t(0.05, bU.VC)

NOTE.COMMON <- paste0(sprintf("North America, vintages up to 2010 (FW baseline: within-vintage median fund-size imputation; sensitivity in Table~\\ref{tab:fw_imputation_sensitivity}): Buyout %d vintages; VC %d, of which the %d with at least two funds enter $U_{v,H}$. ",
    nV(l2, "BO"), nV(l2, "VC"), nV(u, "VC")),
  "$U_{v,H}$: within-cohort distinct-fund pair-product criterion ($q_v=1$), which removes $O(h_v)$ idiosyncratic diagonal variance while retaining shared vintage effects $c_v$ (Theorem~\\ref{thm:u_pair}). ",
  "L2: per-commitment squared loss on vintage-year portfolios (VYP). ",
  "Bartlett sandwich SEs use $S=\\lceil 1.3\\sqrt{V}\\rceil$. ")

# ---- Table E1 (All 12 horizons, Online Supplement; no misleading T7 stars on VC) ------
table.e1.all <- function(H, file, label, caption, ex) {
  lines <- character(0)
  for (ty in names(TYPES)) {
    lines <- c(lines, sprintf("\\multicolumn{11}{l}{\\textit{%s}} \\\\", TYPES[[ty]]))
    for (m in H) { key <- data.frame(type = ty, H = m / 12)
      v <- character(0)
      for (w in names(WTS)) { k <- cbind(key, weighting = w)
        cu <- cell.u(ty, w, m, "MKT", "MKT"); cl <- cell.l2(ty, w, m, "MKT", "MKT")
        p1.str <- if (cu$bound) rec(ex, k, "U.p1", NA_real_, "--", cu$src) else rec(ex, k, "U.p1", cu$p1, fp(cu$p1), cu$src)
        v <- c(v, est.cell(ex, k, cu, "U.beta", marks = FALSE), p1.str, est.cell(ex, k, cl, "L2.beta", marks = FALSE)) }
      lines <- c(lines, sprintf("\\quad %s & %s \\\\", hlab(m), paste(v, collapse = " & "))) }
    if (ty == "BO") lines <- c(lines, "\\addlinespace")
  }
  write.tex(file, c("\\begin{table}[htbp]", "\\centering", "\\footnotesize", sprintf("\\caption{%s}", caption), sprintf("\\label{%s}", label),
    "\\resizebox{\\linewidth}{!}{%",
    "\\begin{tabular}{l rrr rr rrr rr}", "\\toprule",
    " & \\multicolumn{5}{c}{Equally weighted funds (EW)} & \\multicolumn{5}{c}{Fund-size weighted funds (FW)} \\\\",
    "\\cmidrule(lr){2-6} \\cmidrule(lr){7-11}",
    " & \\multicolumn{3}{c}{$U_{v,H}$ ($q_v=1$)} & \\multicolumn{2}{c}{L2 (VYP)} & \\multicolumn{3}{c}{$U_{v,H}$ ($q_v=1$)} & \\multicolumn{2}{c}{L2 (VYP)} \\\\",
    "\\cmidrule(lr){2-4} \\cmidrule(lr){5-6} \\cmidrule(lr){7-9} \\cmidrule(lr){10-11}",
    "Horizon & $\\hat\\beta$ & $\\mathrm{SE}_{\\mathrm{HAC}}$ & $p_1$ & $\\hat\\beta$ & $\\mathrm{SE}_{\\mathrm{HAC}}$ & $\\hat\\beta$ & $\\mathrm{SE}_{\\mathrm{HAC}}$ & $p_1$ & $\\hat\\beta$ & $\\mathrm{SE}_{\\mathrm{HAC}}$ \\\\", "\\midrule",
    lines, "\\bottomrule", "\\end{tabular}%", "}", "\\par\\vspace{2pt}",
    paste0("{\\scriptsize\\textit{Notes:} Single-factor excess-return loading $\\hat\\beta_{\\mathrm{MKT}}$ ($\\alpha$ fixed at zero). ", NOTE.COMMON,
      "Significance stars are omitted because VC rejects the direct specification test ($p=0.007$, Table~\\ref{tab:u_l2_beta}), and plug-in Bartlett SEs for raw $U_{v,H}$ contract at 10--12.5~yr in Buyout due to negative sample score autocorrelation (Table~\\ref{tab:se_iid_hac}; in Buyout FW at 12.5~yr, $p_1=0.016$ under Bartlett HAC vs.\\ $0.115$ under lag-0 EHW and $0.097$ under null-evaluated score). ",
      "Scale-normalized $\\breve{U}_{v,H}$ profiles and vintage-heterogeneity decompositions appear in Tables~\\ref{tab:u_l2_beta} and~\\ref{tab:horizon_decomp}.}"),
    "\\end{table}"))
}
table.e1.all(H.ALL, "table_E1_beta_all.tex", "tab:u_l2_beta_all", "Single-factor $\\hat\\beta_{\\mathrm{MKT}}$ ($\\alpha$ fixed at zero): $U_{v,H}$ and L2, all 12 horizons", "E1.all")

# ---- Table E1 (JBES Main): Panel A (U, SE_HAC, SE_iid, U_breve, L2) + Panel B (full diagnostics) ----
shac.cmp <- if (file.exists(file.path(src.dir, "calendar_vs_index_shac.csv"))) rd("calendar_vs_index_shac.csv") else NULL

e1.lines <- character(0)
for (ty in names(TYPES)) {
  e1.lines <- c(e1.lines, sprintf("\\multicolumn{9}{l}{\\textit{%s}} \\\\", TYPES[[ty]]))
  for (m in H.MAIN) {
    H.yr <- m / 12
    v <- character(0)
    for (w in names(WTS)) {
      cu <- cell.u(ty, w, m, "MKT", "MKT")
      cl <- cell.l2(ty, w, m, "MKT", "MKT")
      rb2 <- b2[b2$type == ty & b2$weighting == w & abs(b2$H - H.yr) < 1e-6, ]
      rb3 <- b3[b3$type == ty & b3$weighting == w & abs(b3$H - H.yr) < 1e-6, ]
      u.str <- sprintf("%s (%s)", f3(cu$est), if (cu$bound) "--" else f3(cu$se))
      sei.str <- if (nrow(rb3) == 1L && is.finite(rb3$se.iid)) f3(rb3$se.iid) else "--"
      un.str <- if (nrow(rb2) == 1L && is.finite(rb2$U.norm.refU0)) f3(rb2$U.norm.refU0) else "--"
      l2.str <- sprintf("%s (%s)", f3(cl$est), if (cl$bound) "--" else f3(cl$se))
      v <- c(v, u.str, sei.str, un.str, l2.str)
      rec("E1", data.frame(type = ty, weighting = w, H = H.yr), "U.beta", cu$est, f3(cu$est), cu$src)
      rec("E1", data.frame(type = ty, weighting = w, H = H.yr), "U.se.hac", cu$se, f3(cu$se), cu$src)
      if (nrow(rb3) == 1L) rec("E1", data.frame(type = ty, weighting = w, H = H.yr), "U.se.iid", rb3$se.iid, sei.str, "B3_se_iid_vs_hac.csv")
      if (nrow(rb2) == 1L) rec("E1", data.frame(type = ty, weighting = w, H = H.yr), "Unorm.beta", rb2$U.norm.refU0, un.str, "B2_horizon_decomp_profiles.csv")
      rec("E1", data.frame(type = ty, weighting = w, H = H.yr), "L2.beta", cl$est, f3(cl$est), cl$src)
      rec("E1", data.frame(type = ty, weighting = w, H = H.yr), "L2.se.hac", cl$se, f3(cl$se), cl$src)
    }
    e1.lines <- c(e1.lines, sprintf("\\quad %s & %s \\\\", hlab(m), paste(v, collapse = " & ")))
  }
  if (ty == "BO") e1.lines <- c(e1.lines, "\\addlinespace")
}

panel.b.lines <- character(0)
for (ty in names(TYPES)) for (w in names(WTS)) {
  r0 <- pred[pred$type == ty & pred$weighting == w & pred$max.month == 0, ]
  rb1 <- b1[b1$type == ty & b1$weighting == w, ]
  stopifnot(nrow(r0) == 1L, nrow(rb1) == 1L)
  # Matched-vintage L2 - U_{v,0} with jackknife SE for BOTH Buyout and VC (fixes E7!)
  gap.s <- sprintf("%s (%s)", f3(r0$gap.l2u.matched), f3(r0$gap.l2u.matched.jse))
  cv.s  <- sprintf("%s (%s, %s)", f3(rb1$sqrt.U), f2(rb1$cv.t.hac), fp(rb1$cv.p1s.hac))
  bnd.s <- sprintf("+%s", f3(rb1$bias.bound.static))
  h0.s  <- sprintf("%s", f1(rb1$emp.H0.beta))
  piv.s <- sprintf("%s (%s)", f3(rb1$PathIV), f3(rb1$PathIV.se))
  cue.s <- sprintf("%s (%s)", f3(rb1$PathCUE), fp(rb1$PathCUE.pJ))
  neff.s <- if (!is.null(shac.cmp)) {
    nx <- shac.cmp$neff[shac.cmp$type == ty & shac.cmp$weighting == w & shac.cmp$estimator == "U.eq" & shac.cmp$H == 0]
    sprintf("%.1f", nx[1])
  } else "--"
  panel.b.lines <- c(panel.b.lines, sprintf("\\quad %s, %s & %s & %s & %s & %s & %s & %s & %s & %s \\\\",
    TYPES[[ty]], w, gap.s, cv.s, bnd.s, h0.s, piv.s, cue.s, neff.s, r0$ar.set))
}

write.tex("table_E1_beta_jbes.tex", c("\\begin{table}[htbp]", "\\centering", "\\footnotesize",
  "\\caption{Single-factor benchmark loading $\\hat\\beta_{\\mathrm{MKT}}$ ($\\alpha$ fixed at zero): horizon profiles, scale-normalized $\\breve{U}_{v,H}$, shared-shock tests, and linear Path-IV comparators}",
  "\\label{tab:u_l2_beta_legacy}",
  "\\resizebox{\\linewidth}{!}{%",
  "\\begin{tabular}{l rrrr rrrr}", "\\toprule",
  "\\multicolumn{9}{l}{\\textit{Panel A: Single-factor $\\hat\\beta_{\\mathrm{MKT}}$ ($\\alpha$ fixed at zero) across horizons --- raw $U_{v,H}$, scale-normalized $\\breve{U}_{v,H}$, and L2 (VYP)}} \\\\",
  "\\addlinespace[2pt]",
  " & \\multicolumn{4}{c}{Equally weighted funds (EW)} & \\multicolumn{4}{c}{Fund-size weighted funds (FW)} \\\\",
  "\\cmidrule(lr){2-5} \\cmidrule(lr){6-9}",
  "Horizon & $U_{v,H}$ ($\\mathrm{SE}_{\\mathrm{HAC}}$) & $\\mathrm{SE}_{\\mathrm{iid}}$ & $\\breve{U}_{v,H}$ & L2 ($\\mathrm{SE}_{\\mathrm{HAC}}$) & $U_{v,H}$ ($\\mathrm{SE}_{\\mathrm{HAC}}$) & $\\mathrm{SE}_{\\mathrm{iid}}$ & $\\breve{U}_{v,H}$ & L2 ($\\mathrm{SE}_{\\mathrm{HAC}}$) \\\\", "\\midrule",
  e1.lines, "\\bottomrule", "\\end{tabular}%", "}",
  "\\par\\vspace{4pt}",
  "\\resizebox{\\linewidth}{!}{%",
  "\\begin{tabular}{l c c r r c c r c}", "\\toprule",
  "\\multicolumn{9}{l}{\\textit{Panel B: Inception ($H=0$) matched L2$-U_{v,0}$ gaps, direct $c_v=0$ test, bias bounds, empirical $\\widehat{H}_0^\\ast$, Path-IV/CUE, $N_{\\mathrm{eff}}$, and Condition-(P) AR sets}} \\\\",
  "\\addlinespace[2pt]",
  "Series & L2$-U_{v,0}$ (jk SE) & $\\sqrt{\\widehat{U}_0}$ ($t_{\\mathrm{HAC}}, p$) & $c_v$ bound & $\\widehat{H}_0^\\ast$ (yr) & Path-IV (SE) & Path-CUE ($p_J$) & $N_{\\mathrm{eff}}$ & 95\\% AR set (P) \\\\", "\\midrule",
  panel.b.lines, "\\bottomrule", "\\end{tabular}%", "}",
  "\\par\\vspace{2pt}",
  paste0("\\parbox{\\linewidth}{\\scriptsize\\textit{Notes:} ",
    sprintf("Preqin North America, vintages $\\le 2010$ (%d Buyout; %d VC for L2/Path-IV/AR, %d with $n_v\\ge 2$ for $U_{v,H}$ and $\\breve{U}_{v,H}$), $\\alpha\\equiv 0$ (total excess-return discount-rate loading $\\approx\\beta+\\alpha/\\bar{F}$). ",
      nV(l2, "BO"), nV(l2, "VC"), nV(u, "VC")),
    "Panel~A compares raw $U_{v,H}$ ($q_v=1$, Bartlett $\\mathrm{SE}_{\\mathrm{HAC}}$ and lag-0 $\\mathrm{SE}_{\\mathrm{iid}}$; HC3 at $H=0$ is $0.159$/$0.147$ BO and $0.282$/$0.272$ VC), two-step scale-normalized $\\breve{U}_{v,H}$ ($\\theta_{\\mathrm{ref}}=\\hat\\beta_{U,0}$; Proposition~\\ref{prop:optimal_H}), and L2 (VYP). ",
    score.set.sentence(),   # 2026-11-29: computed from extensions/G1_score_sets.csv; replaces hard-coded intervals and t-statistics
    "Panel~B reports matched-vintage L2$-U_{v,0}$ gaps with leave-one-vintage-out jackknife SEs (identical 25 BO / 23 VC vintages; full 27-vintage VC gaps are $0.432$/$0.546$), the direct one-sided test of $c_v=0$ via $\\widehat{U}_0(\\hat\\beta_{U,0})>0$ ($19/23$ VC vintages positive, $p=0.007$), the first-order static shared-shock bias bound $+2\\hat{c}\\bar{S}^{\\mathrm{div}}/\\hat{\\mathcal{H}}_0$, empirical plug-in $\\widehat{H}_0^\\ast(\\beta)$, optimal-proxy Path-IV ($z_v^{\\mathrm{J}}$, unique interior root in all four series), two-moment Path-CUE ($Z_v=(1,z_v^{\\mathrm{J}})$, $p_J$: fixed-$b$ overidentification $p$-value), $N_{\\mathrm{eff}}(U_{v,0})$, and Condition-(P) 95\\% fixed-$b$ AR sets ($z_v\\equiv 1$). ",
    "Extended tables: Online Supplement Table~\\ref{tab:horizon_decomp} and Supplementary Results Tables~\\ref{tab:u_l2_beta_all}, \\ref{tab:iv_comparison}, and~\\ref{tab:se_iid_hac}.}"),
  "\\end{table}"))

# ---- Table E2 (JBES Main): Joint (alpha, beta) + Well-Identified Ridge + 2D Path-IV AR Test ----
make.e2.jbes <- function() {
  H.vec <- c(0, 60, 150, 180, 360)
  lines <- character(0)
  for (ty in names(TYPES)) for (w in names(WTS)) {
    lines <- c(lines, sprintf("\\multicolumn{6}{l}{\\textit{%s, %s}} \\\\", TYPES[[ty]], WTS[[w]]))
    for (m in H.vec) {
      H.yr <- m / 12
      fmt.c <- function(c, scale = 1) c(paste0(f3(c$est * scale), if (c$bound) "$^{\\dagger}$" else ""), if (c$bound) "--" else f3(c$se * scale))
      cu.b <- fmt.c(cell.u(ty, w, m, "Alpha", "MKT"))
      cu.a <- fmt.c(cell.u(ty, w, m, "Alpha", "Alpha"), 100)
      cl.b <- fmt.c(cell.l2(ty, w, m, "Alpha", "MKT"))
      cl.a <- fmt.c(cell.l2(ty, w, m, "Alpha", "Alpha"), 100)
      rb4 <- b4[b4$type == ty & b4$weighting == w & abs(b4$H - H.yr) < 1e-6, ]
      comb.str <- if (nrow(rb4) == 1L && !isTRUE(rb4$at.bound) && is.finite(rb4$comb.pct)) {
        sprintf("%s (%s) [%s]", f3(rb4$comb.pct), f3(rb4$se.comb.pct), f2(rb4$beta.eq))
      } else "--"
      v <- c(sprintf("%s (%s)", cu.b[1], cu.b[2]), sprintf("%s (%s)", cu.a[1], cu.a[2]),
             comb.str,
             sprintf("%s (%s)", cl.b[1], cl.b[2]), sprintf("%s (%s)", cl.a[1], cl.a[2]))
      lines <- c(lines, sprintf("\\quad %s & %s \\\\", hlab(m), paste(v, collapse = " & ")))
    }
    if (!(ty == "VC" && w == "FW")) lines <- c(lines, "\\addlinespace")
  }
  ar2.lines <- character(0)
  for (ty in names(TYPES)) for (w in names(WTS)) {
    r <- b4[b4$type == ty & b4$weighting == w & b4$H == 0, ]
    stopifnot(nrow(r) == 1L)
    ar2.lines <- c(ar2.lines, sprintf("\\quad %s, %s & (%s, %s\\%%) & %s & %s & %s & %s\\%% \\\\",
      TYPES[[ty]], w, f2(r$ar2.cue.beta), f2(r$ar2.cue.alpha.pct),
      f2(r$ar2.alpha0.minW), f3(r$ar2.alpha0.maxp), f2(r$ar2.alpha0.beta), f1(100 * r$ar2.set95.share)))
  }
  write.tex("table_E2_alpha_beta_jbes.tex", c("\\begin{table}[htbp]", "\\centering", "\\footnotesize",
    "\\caption{Joint $(\\alpha,\\beta_{\\mathrm{MKT}})$ estimates, identified total excess discount rate $\\hat\\alpha+\\hat\\beta\\bar{F}$, and 2D Path-IV AR test of $H_0\\!:\\alpha=0$}",
    "\\label{tab:u_l2_alpha_beta}",
    "\\resizebox{\\linewidth}{!}{%",
    "\\begin{tabular}{l rrc rr}", "\\toprule",
    "\\multicolumn{6}{l}{\\textit{Panel A: Joint $(\\alpha,\\beta_{\\mathrm{MKT}})$ estimates across horizons ($\\hat\\alpha$ and $\\hat\\alpha+\\hat\\beta\\bar{F}$ in \\%/month)}} \\\\",
    "\\addlinespace[2pt]",
    " & \\multicolumn{3}{c}{$U_{v,H}$ ($q_v=1$)} & \\multicolumn{2}{c}{L2 (VYP)} \\\\",
    "\\cmidrule(lr){2-4} \\cmidrule(lr){5-6}",
    "Horizon & $\\hat\\beta$ (SE) & $\\hat\\alpha$ (SE) & $\\hat\\alpha+\\hat\\beta\\bar{F}$ (SE) [$\\hat\\beta_{\\mathrm{eq}}$] & $\\hat\\beta$ (SE) & $\\hat\\alpha$ (SE) \\\\", "\\midrule",
    lines, "\\bottomrule", "\\end{tabular}%", "}",
    "\\par\\vspace{4pt}",
    "\\resizebox{\\linewidth}{!}{%",
    "\\begin{tabular}{l c r r r r}", "\\toprule",
    "\\multicolumn{6}{l}{\\textit{Panel B: Inception 2D Path-IV fixed-$b$ AR test of $H_0\\!:\\alpha=0$ ($Z_v=(1,z_v^{\\mathrm{J}})$, $q=2$)}} \\\\",
    "\\addlinespace[2pt]",
    "Series & 2D CUE ($\\hat\\beta, \\hat\\alpha$) & $\\min_\\beta W(0,\\beta)$ & $\\max_\\beta p(0,\\beta)$ & $\\arg\\min_\\beta W(0,\\beta)$ & 95\\% AR area in $\\Theta$ \\\\", "\\midrule",
    ar2.lines, "\\bottomrule", "\\end{tabular}%", "}",
    "\\par\\vspace{2pt}",
    "\\parbox{\\linewidth}{\\scriptsize\\textit{Notes:} Sample, estimators ($q_v=1$), and Bartlett SEs as in Table~\\ref{tab:u_l2_beta}; $\\bar{F}=0.793\\%$/mo (1985--2021 $q^5$ market excess return). Panel~A adds the well-identified ridge combination $\\hat\\alpha+\\hat\\beta\\bar{F}$ (Bartlett delta-method SE) and implied $\\alpha\\equiv 0$ equivalent loading $\\hat\\beta_{\\mathrm{eq}}=\\hat\\beta+\\hat\\alpha/\\bar{F}$ in brackets (computed at $H=0,5,12.5,15$~yr; at $H=0$ Buyout $U_{v,0}$ yields $0.892\\%$ EW and $0.916\\%$ FW, matching Table~\\ref{tab:u_l2_beta}'s $\\hat\\beta=1.147$/$1.197$). Significance stars are omitted because plug-in Wald tests over-reject $\\alpha=0$ in finite samples (12.1\\%/10.9\\% in the cores; 28.1\\%/31.2\\% under shared shocks). Panel~B reports the formal identification-robust profile-AR test along $\\alpha=0$ using $Z_v=(1,z_v^{\\mathrm{J}})$ and exact $q=2$ fixed-$b$ critical values (95\\% threshold $W\\approx 15.8$ BO, $15.0$ VC): $H_0\\!:\\alpha=0$ is not rejected in any series ($\\max p\\ge 0.40$; Figure~\\ref{fig:ar2d_alpha_beta}). $^{\\dagger}$: estimate on $\\partial\\Theta$ \\eqref{eq:admissible_domain}, no SE. Complete 7-horizon estimates: Online Supplement Table~\\ref{tab:u_l2_alpha_beta_all}.}",
    "\\end{table}"))
}
make.e2.jbes()

# Legacy / Online Supplement complete 7-horizon (alpha, beta) table
make.e2.all <- function(H.vec, file, label, caption) {
  lines <- character(0)
  for (ty in names(TYPES)) for (w in names(WTS)) {
    lines <- c(lines, sprintf("\\multicolumn{5}{l}{\\textit{%s, %s}} \\\\", TYPES[[ty]], WTS[[w]]))
    for (m in H.vec) { k <- data.frame(type = ty, weighting = w, H = m / 12)
      cu.b <- est.cell("E2", k, cell.u(ty, w, m, "Alpha", "MKT"), "U.beta", marks = FALSE)
      cu.a <- est.cell("E2", k, cell.u(ty, w, m, "Alpha", "Alpha"), "U.alpha", scale = 100, marks = FALSE)
      cl.b <- est.cell("E2", k, cell.l2(ty, w, m, "Alpha", "MKT"), "L2.beta", marks = FALSE)
      cl.a <- est.cell("E2", k, cell.l2(ty, w, m, "Alpha", "Alpha"), "L2.alpha", scale = 100, marks = FALSE)
      v <- vapply(list(cu.b, cu.a, cl.b, cl.a), function(x) sprintf("%s (%s)", x[1], x[2]), "")
      lines <- c(lines, sprintf("\\quad %s & %s \\\\", hlab(m), paste(v, collapse = " & "))) }
    if (!(ty == "VC" && w == "FW")) lines <- c(lines, "\\addlinespace")
  }
  write.tex(file, c("\\begin{table}[htbp]", "\\centering", "\\footnotesize",
    sprintf("\\caption{%s}", caption), sprintf("\\label{%s}", label),
    "\\begin{tabular}{l rr rr}", "\\toprule",
    " & \\multicolumn{2}{c}{$U_{v,H}$ ($q_v=1$)} & \\multicolumn{2}{c}{L2 (VYP)} \\\\", "\\cmidrule(lr){2-3} \\cmidrule(lr){4-5}",
    "Horizon & $\\hat\\beta$ (SE) & $\\hat\\alpha$ (SE) & $\\hat\\beta$ (SE) & $\\hat\\alpha$ (SE) \\\\", "\\midrule",
    lines, "\\bottomrule", "\\end{tabular}", "\\par\\vspace{2pt}",
    paste0("{\\scriptsize\\textit{Notes:} $\\hat\\alpha$ in percent per month. ", NOTE.COMMON,
      "Significance stars are omitted: plug-in Wald tests of $\\alpha=0$ over-reject at $H=0$ (12.1\\% Buyout / 10.9\\% VC in the cores; 28.1\\%/31.2\\% under shared shocks), and 30-year boundary hits reach 6.4--8.0\\%. ",
      "The one-dimensional trade-off curves and break-even abnormal-return score sets appear in main-text Table~\\ref{tab:pillar3} and Figure~\\ref{fig:tradeoff}. ",
      "$^{\\dagger}$: estimate on $\\partial\\Theta$, no SE. Without 1993--1997, VC $\\hat\\alpha$ is interior and negative at every horizon (Table~\\ref{tab:vc_without_1993_1997}).}"),
    "\\end{table}"))
}
make.e2.all(H.E2, "table_E2_alpha_beta_all.tex", "tab:u_l2_alpha_beta_all", "The $(\\alpha,\\beta)$ model: $U_{v,H}$ and L2 (all seven horizons)")

# ---- Online Appendix: VC (alpha, beta) without 1993-1997 -----------------------------------
chk.full <- 0
for (i in which(vcx$sample == "full")) { r <- vcx[i, ]
  ref <- if (r$estimator == "L2") cell.l2("VC", r$weighting, r$max.month, "Alpha", "MKT") else cell.u("VC", r$weighting, r$max.month, "Alpha", "MKT")
  refa <- if (r$estimator == "L2") cell.l2("VC", r$weighting, r$max.month, "Alpha", "Alpha") else cell.u("VC", r$weighting, r$max.month, "Alpha", "Alpha")
  chk.full <- max(chk.full, abs(r$beta - ref$est), abs(r$alpha - refa$est), as.numeric(r$at.bound != ref$bound)) }
stopifnot(chk.full < 1e-8, nrow(vcx) == 2 * 2 * 2 * length(H.E2))
lines <- character(0)
for (w in names(WTS)) for (e in c("U", "L2")) {
  lines <- c(lines, sprintf("\\multicolumn{5}{l}{\\textit{%s, %s}} \\\\", if (e == "U") "$U_{v,H}$ ($q_v=1$)" else "L2 (VYP)", WTS[[w]]))
  for (m in H.E2) { k <- data.frame(type = "VC", weighting = w, estimator = e, H = m / 12)
    v <- character(0)
    for (smp in c("full", "without 1993-1997")) { r <- vcx[vcx$weighting == w & vcx$estimator == e & vcx$max.month == m & vcx$sample == smp, ]; stopifnot(nrow(r) == 1)
      kk <- cbind(k, sample = smp); dg <- if (isTRUE(r$at.bound)) "$^{\\dagger}$" else ""
      v <- c(v, paste0(rec("OA.vc", kk, "beta", r$beta, f3(r$beta), "vc_alpha_without_1993_1997.csv"), dg),
                paste0(rec("OA.vc", kk, "alpha", 100 * r$alpha, f3(100 * r$alpha), "vc_alpha_without_1993_1997.csv"), dg)) }
    lines <- c(lines, sprintf("\\quad %s & %s \\\\", hlab(m), paste(v, collapse = " & "))) }
  if (!(w == "FW" && e == "L2")) lines <- c(lines, "\\addlinespace")
}
nv <- unique(vcx[, c("sample", "n.vintages")]); stopifnot(nrow(nv) == 2)
write.tex("table_OA_vc_without_1993_1997.tex", c("\\begin{table}[htbp]", "\\centering", "\\footnotesize",
  "\\caption{Venture capital, $(\\alpha,\\beta)$ model: full sample and without the 1993--1997 vintages}", "\\label{tab:vc_without_1993_1997}",
  "\\begin{tabular}{l rr rr}", "\\toprule",
  sprintf(" & \\multicolumn{2}{c}{Full sample (%d vintages)} & \\multicolumn{2}{c}{Without 1993--1997 (%d vintages)} \\\\",
    nv$n.vintages[nv$sample == "full"], nv$n.vintages[nv$sample == "without 1993-1997"]),
  "\\cmidrule(lr){2-3} \\cmidrule(lr){4-5}", "Horizon & $\\hat\\beta$ & $\\hat\\alpha$ & $\\hat\\beta$ & $\\hat\\alpha$ \\\\", "\\midrule",
  lines, "\\bottomrule", "\\end{tabular}", "\\par\\vspace{2pt}",
  paste0("{\\scriptsize\\textit{Notes:} Descriptive sensitivity refit (no inference is reported because the 1993--1997 cohort block was selected post hoc). ",
    "$\\hat\\alpha$ in percent per month. Full sample: Table~\\ref{tab:u_l2_alpha_beta_all}. Vintage counts in the header are those of L2; $U_{v,H}$ uses vintages with $n_v\\ge 2$. $^{\\dagger}$: estimate on $\\partial\\Theta$.}"),
  "\\end{table}"))

# ---- Figure E1: single-factor beta across horizons (raw U, scale-normalized U_breve, L2, Path-IV) ----
COL <- c(teal = "#00897B", orange = "#C26A00", purple = "#AB23CC", navy = "#1F4E79")
theme_paper <- theme_minimal(base_size = 10, base_family = "serif") +
  theme(panel.grid.major = element_line(color = "grey85", linewidth = 0.3), panel.grid.minor = element_blank(),
        panel.border = element_rect(color = "grey40", fill = NA, linewidth = 0.5), panel.background = element_rect(fill = "white", color = NA),
        plot.background = element_rect(fill = "white", color = NA),
        strip.text = element_text(face = "bold", size = 9), strip.background = element_rect(fill = "grey95", color = "grey40", linewidth = 0.5),
        axis.title = element_text(face = "bold", size = 9), axis.text = element_text(size = 8, color = "grey20"),
        axis.ticks = element_line(color = "grey40", linewidth = 0.3), legend.position = "bottom",
        legend.title = element_blank(), legend.text = element_text(size = 8))

SER <- c("raw_u", "norm_u", "l2", "path_iv")
SER.LABS <- c(
  raw_u   = expression("Raw " * italic(U)[v*","*H] * " (" * italic(q)[v] * " = 1), fixed-" * italic(b) * " 95% band"),
  norm_u  = expression("Scale-normalized pair products (two-step)"),
  l2      = expression("L2 (VYP)"),
  path_iv = expression("Path-IV (" * italic(H) * " = 0, linear " * italic(c)[v] * "-robust)")
)
p1.dm <- rdop("P1_plugin_H_empirical.csv")
dm.rng <- range(p1.dm$H.years[p1.dm$H.rule %in% c("beta root at 1 (e)", "plug-in (b)", "beta root at headline 12.5 estimate")])
fd <- do.call(rbind, lapply(names(TYPES), function(ty) {
  crit.ty <- if (ty == "BO") crit.BO else crit.VC
  do.call(rbind, lapply(names(WTS), function(w) {
    piv.val <- b1$PathIV[b1$type == ty & b1$weighting == w][1]
    sub.b2 <- b2[b2$type == ty & b2$weighting == w, ]
    r1 <- do.call(rbind, lapply(H.ALL, function(m) {
      cu <- cell.u(ty, w, m, "MKT", "MKT"); cl <- cell.l2(ty, w, m, "MKT", "MKT")
      data.frame(type = TYPES[[ty]], weighting = paste0(w, ": ", WTS[[w]]), H = m / 12,
                 series = c(SER[1], SER[3]),
                 value = c(cu$est, cl$est),
                 lo = c(if (cu$bound) NA else cu$est - crit.ty * cu$se, NA),
                 hi = c(if (cu$bound) NA else cu$est + crit.ty * cu$se, NA),
                 bound = c(cu$bound, cl$bound))
    }))
    r2 <- data.frame(type = TYPES[[ty]], weighting = paste0(w, ": ", WTS[[w]]), H = sub.b2$H,
                     series = SER[2], value = sub.b2$U.norm.refU0, lo = NA_real_, hi = NA_real_, bound = FALSE)
    r3 <- data.frame(type = TYPES[[ty]], weighting = paste0(w, ": ", WTS[[w]]), H = c(0, 30),
                     series = SER[4], value = rep(piv.val, 2), lo = NA_real_, hi = NA_real_, bound = FALSE)
    rbind(r1, r2, r3)
  }))
}))
fd <- fd[is.finite(fd$value), ]
fd$series <- factor(fd$series, levels = SER); fd$type <- factor(fd$type, levels = TYPES)
E1.COL <- setNames(c(COL[["purple"]], COL[["navy"]], COL[["teal"]], COL[["orange"]]), SER)
E1.LTY <- setNames(c("solid", "solid", "dashed", "dotted"), SER)
E1.SHP <- setNames(c(15, 17, 16, NA), SER)
p <- ggplot(fd, aes(H, value, colour = series, linetype = series, shape = series)) +
  annotate("rect", xmin = dm.rng[1], xmax = dm.rng[2], ymin = -Inf, ymax = Inf, fill = "grey75", alpha = 0.22) +
  geom_vline(xintercept = 12.5, colour = "grey45", linewidth = 0.35, linetype = "dashed") +
  geom_ribbon(data = fd[fd$series == SER[1] & is.finite(fd$lo), ], aes(ymin = lo, ymax = hi), fill = COL[["purple"]], alpha = 0.11, colour = NA, show.legend = FALSE) +
  geom_line(linewidth = 0.72) +
  geom_point(data = fd[!fd$bound & fd$series != SER[4], ], size = 1.7, stroke = 0.8) +
  geom_point(data = fd[fd$bound, ], shape = 4, size = 2.4, stroke = 0.9, show.legend = FALSE) +
  facet_grid(type ~ weighting, scales = "free_y") +
  scale_colour_manual(values = E1.COL, breaks = SER, limits = SER, labels = SER.LABS) +
  scale_linetype_manual(values = E1.LTY, breaks = SER, limits = SER, labels = SER.LABS) +
  scale_shape_manual(values = E1.SHP, breaks = SER, limits = SER, labels = SER.LABS, na.value = NA) +
  scale_x_continuous(breaks = seq(0, 30, 5)) +
  labs(x = "Horizon H (years)", y = expression(bold("Single-factor ") * bolditalic(hat(beta))[MKT])) +
  guides(colour = guide_legend(nrow = 2), linetype = guide_legend(nrow = 2), shape = guide_legend(nrow = 2)) +
  theme_paper + theme(legend.key.width = unit(1.3, "cm"))
ggsave(file.path(out.dir, "figure_E1_beta_profiles.pdf"), p, width = 7.2, height = 5.4, device = "pdf")
message("wrote ", file.path(out.dir, "figure_E1_beta_profiles.pdf"))
write.tex("figure_E1_beta_profiles.tex", c("\\begin{figure}[htbp]", "\\centering",
  "\\includegraphics[width=0.86\\textwidth]{figure_E1_beta_profiles.pdf}",
  "\\caption{Single-factor $\\hat\\beta_{\\mathrm{MKT}}$ across horizons: raw $U_{v,H}$, scale-normalized $\\breve{U}_{v,H}$, L2 (VYP), and inception Path-IV}", "\\label{fig:u_beta_profiles}",
  "\\par\\vspace{2pt}",
  paste0("\\parbox{\\linewidth}{\\scriptsize\\textit{Notes:} ",
    sprintf("Preqin North America, vintages $\\le 2010$ (%d Buyout; %d VC for L2/Path-IV, %d with $n_v\\ge 2$ for $U_{v,H}$ and $\\breve{U}_{v,H}$); $\\alpha\\equiv 0$, $q_v=1$. ",
      nV(l2, "BO"), nV(l2, "VC"), nV(u, "VC")),
    sprintf("Vertical shaded band marks the data's duration-match range (%.1f--%.1f years across loadings from $\\beta=1$ to the inception and headline estimates); dashed vertical line marks $H=12.5$ years. ",
      dm.rng[1], dm.rng[2]),
    sprintf("Purple shaded band: pointwise 95\\%% fixed-$b$ Bartlett CI around raw $U_{v,H}$ ($\\pm%.3f$ SE Buyout; $\\pm%.3f$ SE VC). ",
      crit.BO, crit.VC),
    "Two-step scale-normalized $\\breve{U}_{v,H}$ ($\\theta_{\\mathrm{ref}}=\\hat\\beta_{U,0}$, navy triangles) removes the cross-vintage $A_{v,H}^2$ reweighting artifact---eliminating the 5-year Venture Capital hump and the 30-year Buyout upward drift---and is flat across the duration-match range (dotted orange line: linear Path-IV). ",
    "Values: main-text Table~\\ref{tab:u_l2_beta}, Table~\\ref{tab:horizon_decomp}, and Supplementary Results Tables~\\ref{tab:u_l2_beta_all} and~\\ref{tab:iv_comparison}.}"),
  "\\end{figure}"))

cr <- do.call(rbind, lapply(cells, function(x) { for (k in c("type", "weighting", "estimator", "sample", "H")) if (!k %in% names(x)) x[[k]] <- NA; x[, c("exhibit", "type", "weighting", "estimator", "sample", "H", "column", "value", "printed", "source")] }))
write.csv(cr, file.path(out.dir, "exhibits_data.csv"), row.names = FALSE)
message("recorded ", nrow(cr), " numbers (", sum(!is.na(cr$printed)), " printed) in ", file.path(out.dir, "exhibits_data.csv"))
