######################
### Streamlined storyline check (revision_plan.md, Section 1A). Exploratory.
### (1) Two-step U-norm at each series' own plug-in horizon H0* (computed once from the data at
###     beta_hat_{U,0}), with first-step-corrected HAC SE, null-score p-value for beta = 1 and the
###     QLR set, compared with H = 12.5.
###     H-G1 variants (2026-11-29): (b) the beta root at beta_hat_{U,0}; (b1) one fixed-point step,
###     the beta root at the (b) estimate (post hoc, Section 1A); (c) the timing-only alpha root at
###     theta_ref = (0, 1); (e) the beta root at the fixed reference (0, 1) (post hoc, after an outside
###     review); the beta root at the headline \breve{U}_{12.5} estimate (the number the Section 3 plug-in paragraph
###     quotes, Q11/Q12); and the fixed 12.5 years.
### (2) Is the plug-in horizon stable along the alpha-beta ridge? H0* for beta evaluated at
###     (alpha = 0, beta_hat_{U,0}) and at the joint (alpha_hat, beta_hat) on the ridge.
### Run from r_project/:  LANG=en_US.UTF-8 Rscript results/exploratory/P1_plugin_H_empirical.R
### Output: results/figures_bovc_us_g1/extensions/P1_plugin_H_empirical.csv
######################
source("results/exploratory/common_load.R")
for (ex in parse("results/empirical_g1_unorm.R")) {            # reuse unorm.tests()
  txt <- paste(deparse(ex), collapse = "\n"); if (grepl("^unorm.tests <- ", txt)) eval(ex)
}
pieces <- function(grid, acc) { if (!any(acc)) return("empty"); r <- rle(acc); e <- cumsum(r$lengths); st <- e - r$lengths + 1L; k <- which(r$values)
  paste(sprintf("[%.3f, %.3f]", grid[st[k]], grid[e[k]]), collapse = " U ") }
# QLR set with and without the first-step correction (stacked influence, as in unorm.tests):
# Psi from c_v = g_v(bhat; b0) - (G_b / H0) g0_v(b0) instead of g_v alone.
qlr.sets <- function(ff, sz, m, b0, bh, db = 1e-3) {
  A0 <- compute.A.ref(ff, m, ref = c(MKT = b0)); Ap <- compute.A.ref(ff, m, ref = c(MKT = b0 + db)); Am <- compute.A.ref(ff, m, ref = c(MKT = b0 - db))
  gh <- u.vintage.grad.hess.1d(bh, ff, m, sz, A0); gp <- u.vintage.grad.hess.1d(bh, ff, m, sz, Ap); gm <- u.vintage.grad.hess.1d(bh, ff, m, sz, Am)
  g0 <- u.vintage.grad.hess.1d(b0, ff, 0, sz)
  V <- gh$V; S <- hac.bandwidth.llsw(V); b.rat <- S / V; K <- outer(gh$vint, gh$vint, bartlett.weight, bw = S)
  hac <- function(x) { xc <- x - mean(x); as.numeric(crossprod(xc, K %*% xc)) / V }
  H <- mean(gh$h); Gb <- (mean(gp$g) - mean(gm$g)) / (2 * db)
  Psi <- hac(gh$g); Psi.c <- hac(gh$g - (Gb / mean(g0$h)) * g0$g)
  crit <- stats::uniroot(function(t) fixedb.q1.pvalue(t^2, b.rat) - 0.05, c(1.5, 6))$root
  br <- feasible.interval(mc.domain(ff, "MKT")); grid <- seq(br[1], br[2], length.out = 401L)
  Q <- function(b) fast.u.norm.criterion(c(MKT = b), ff, m, sizes = sz, A.ref = A0); Qh <- Q(bh)
  dq <- vapply(grid, function(b) 2 * V * (Q(b) - Qh) * H, 0)
  list(set = pieces(grid, dq / Psi <= crit^2), set.corr = pieces(grid, dq / Psi.c <= crit^2),
       at1 = 2 * V * (Q(1) - Qh) * H / Psi, at1.corr = 2 * V * (Q(1) - Qh) * H / Psi.c, crit.sq = crit^2)
}
# Joint (alpha, beta) points on the ridge: Table 6 / B4 (alpha in %/month); BO at H = 0, VC at H = 12.5 (H = 0 is on the bound)
ridge <- list("BO EW" = c(MKT = 0.3624, Alpha = 0.006048), "BO FW" = c(MKT = 0.4389, Alpha = 0.005682),
              "VC EW" = c(MKT = 1.6216, Alpha = -0.002201), "VC FW" = c(MKT = 1.9150, Alpha = -0.003205))
rows <- list()
for (ty in c("BO", "VC")) for (w in c("EW", "FW")) {
  k <- paste(ty, w); ff <- load.units(w, FALSE, ty); sz <- u.sz(w, ff)
  b0 <- mc.fit(est.U(w), ff, "MKT", 0)$MKT
  Hs <- empirical.H0.star(ff, c(MKT = b0), sizes = sz)$H.star
  Hs.r <- tryCatch(empirical.H0.star(ff, ridge[[k]], sizes = sz)$H.star, error = function(e) NA_real_)
  b.b <- fit.u.norm(ff, "MKT", as.integer(round(12 * Hs)), sizes = sz, normalize = TRUE, ref = c(MKT = b0))$par[["MKT"]]
  Hs1 <- empirical.H0.star(ff, c(MKT = b.b), sizes = sz)$H.star
  Hc <- empirical.H0.star(ff, c(MKT = 1), sizes = sz, param = "Alpha")$H.star
  He <- empirical.H0.star(ff, c(MKT = 1), sizes = sz)$H.star
  b.head <- fit.u.norm(ff, "MKT", 150L, sizes = sz, normalize = TRUE, ref = c(MKT = b0))$par[["MKT"]]
  Hh <- empirical.H0.star(ff, c(MKT = b.head), sizes = sz)$H.star   # Section 3 paragraph: duration match at the headline estimate
  H.rules <- c("plug-in (b)" = Hs, "plug-in (b1)" = Hs1, "alpha root (c)" = Hc, "beta root at 1 (e)" = He,
               "beta root at headline 12.5 estimate" = Hh, "fixed 12.5" = 12.5)
  for (hr in names(H.rules)) {
    Hy <- H.rules[[hr]]
    m <- as.integer(round(12 * Hy))
    bh <- fit.u.norm(ff, "MKT", m, sizes = sz, normalize = TRUE, ref = c(MKT = b0))$par[["MKT"]]
    tt <- unorm.tests(bh, b0, 1, ff, m, sz)
    rows[[length(rows) + 1L]] <- data.frame(type = ty, weighting = w, H.rule = hr, beta.U0 = b0,
      H.years = Hy, H.months = m, H.star.on.ridge = Hs.r, Unorm = bh, se.hac.c = tt[["se.hac.c"]],
      wald.lo = bh - tt[["crit"]] * tt[["se.hac.c"]], wald.hi = bh + tt[["crit"]] * tt[["se.hac.c"]],
      p.beta1.score.c = tt[["p.scr.hac.c"]], p.beta1.wald.c = tt[["p.wald.hac.c"]],
      qlr.set.uncorrected = (qs <- qlr.sets(ff, sz, m, b0, bh))$set, qlr.set.corrected = qs$set.corr,
      qlr.at.beta1.corrected = qs$at1.corr, crit.sq = qs$crit.sq, stringsAsFactors = FALSE)
    print(rows[[length(rows)]][, c("type", "weighting", "H.rule", "H.years", "H.star.on.ridge", "Unorm", "se.hac.c", "p.beta1.score.c", "qlr.set.corrected")])
  }
}
write.csv(do.call(rbind, rows), file.path(out.dir, "P1_plugin_H_empirical.csv"), row.names = FALSE)
