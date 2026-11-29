######################
### Direction A, first-order check (revision_plan.md, "Direction A", A-G0). Exploratory.
### Per-vintage sensitivities J_v = d PV_v / d(alpha, beta) of the vintage pools at
### (alpha = 0, beta = beta_hat_{U,0}) over pair-eligible vintages. Ridge slope of vintage v:
### Fbar_v = J_beta / J_alpha (cash-flow-weighted realized market excess return, %/month).
### With H = sum_v J_v J_v' (U_{v,0}, q_v = 1): implied corr(alpha_hat, beta_hat) = -1/sqrt(1 + CV_w^2),
### CV_w the J_alpha^2-weighted coefficient of variation of Fbar_v; valley slope of beta(alpha):
### d beta / d alpha = -E_w[Fbar] / E_w[Fbar^2] = -1/Fbar*. The minimum-variance combination is alpha + m_F beta
### (m_F = E_w[Fbar]); alpha + Fbar* beta (constant along the valley floor) has (1 + CV_w^2) times its variance.
### Fbar_v is a deflator-adjusted excess return (F_u / G_u, about 0.24%/month below F_u over 1985-2021 at beta ~ 1.15),
### accumulated to each cash-flow date and weighted by the vintage's signed discounted cash flows.
### Run from r_project/:  LANG=en_US.UTF-8 Rscript results/exploratory/A0_ridge_check.R
### Output: results/figures_bovc_us_g1/extensions/A0_ridge_check.csv
######################
source("results/exploratory/common_load.R")
rows <- list()
for (ty in c("BO", "VC")) for (w in c("EW", "FW")) {
  ff <- load.units(w, FALSE, ty); fv <- load.units(w, TRUE, ty)
  b <- mc.fit(est.U(w), ff, "MKT", 0)$MKT
  elig <- sort(unique(ff$vintage[ff$group.n[ff$group] >= 2L]))
  ok <- as.character(fv$vintage) %in% as.character(elig)
  d <- 1e-5
  e <- function(a, bb) fast.unit.errors(c(MKT = bb, Alpha = a), fv, 0)
  Ja <- ((e(d, b) - e(-d, b)) / (2 * d))[ok]; Jb <- ((e(0, b + d) - e(0, b - d)) / (2 * d))[ok]
  s <- Jb / Ja; wt <- Ja^2 / sum(Ja^2)
  mF <- sum(wt * s); m2 <- sum(wt * s^2); sF <- sqrt(m2 - mF^2)
  H <- matrix(c(sum(Ja^2), sum(Ja * Jb), sum(Ja * Jb), sum(Jb^2)), 2)
  rows[[length(rows) + 1L]] <- data.frame(type = ty, weighting = w, V = sum(ok), beta.U0 = b,
    Fbar.mean.pct = 100 * mF, Fbar.sd.pct = 100 * sF, Fbar.cv = sF / mF,
    Fbar.min.pct = 100 * min(s), Fbar.max.pct = 100 * max(s),
    corr.implied = -H[1, 2] / sqrt(H[1, 1] * H[2, 2]), corr.formula = -1 / sqrt(1 + (sF / mF)^2),
    valley.slope.per.pct = -mF / (100 * m2),
    Fbar.star.pct = 100 * m2 / mF,            # inverse valley slope: alpha + Fbar* beta is constant along the valley floor
    var.ratio.at.Fbar.star = 1 + (sF / mF)^2, # Var(alpha + Fbar* beta) / Var(alpha + m_F beta); m_F gives the minimum-variance combination
    cond.scalefree = (1 + abs(-H[1, 2] / sqrt(H[1, 1] * H[2, 2]))) / (1 - abs(-H[1, 2] / sqrt(H[1, 1] * H[2, 2]))),
    cond.number.raw.units = kappa(H, exact = TRUE))  # depends on units (alpha in decimal per month); do not report
  print(rows[[length(rows)]])
}
write.csv(do.call(rbind, rows), file.path(out.dir, "A0_ridge_check.csv"), row.names = FALSE)
