######################
### Idea I2 (revision_plan.md, Section 11). Exploratory: criterion-based (QLR / distance-metric)
### confidence sets for two-step U-norm at 12.5 years, and the EW vintage intraclass correlation (I6).
### QLR(b) = 2 V (Q(b) - Q(bhat)) H / Psi; Psi = Bartlett HAC long-run variance of vintage scores at
### bhat; set = {b : QLR(b) <= c_KV(b)^2}. Reported without and with the first-step correction of Psi
### (the uncorrected version was the original exploratory run; only the corrected one is valid for the two-step estimator). ICC (H = 0, EW only) = Uhat_0 / (Uhat_0 + mean within-vintage variance).
### Run from r_project/:  LANG=en_US.UTF-8 Rscript results/exploratory/I2_qlr_sets.R
### Output: results/figures_bovc_us_g1/extensions/I2_qlr_sets.csv
######################
source("results/exploratory/common_load.R")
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
rows <- list()
for (ty in c("BO", "VC")) for (w in c("EW", "FW")) {
  ff <- load.units(w, FALSE, ty); sz <- u.sz(w, ff)
  b0 <- mc.fit(est.U(w), ff, "MKT", 0)$MKT
  m <- 150L
  bh <- fit.u.norm(ff, "MKT", m, sizes = sz, normalize = TRUE, ref = c(MKT = b0))$par[["MKT"]]
  qs <- qlr.sets(ff, sz, m, b0, bh)
  icc <- NA_real_
  if (w == "EW") {
    uv <- fast.u.vintage.vec(c(MKT = b0), ff, 0, sizes = sz); e <- fast.unit.errors(c(MKT = b0), ff, 0)
    within <- tapply(seq_along(e), ff$group, function(i) if (length(i) >= 2) stats::var(e[i]) else NA_real_)
    icc <- mean(uv$u) / (mean(uv$u) + mean(within, na.rm = TRUE))
  }
  rows[[length(rows) + 1L]] <- data.frame(type = ty, weighting = w, Unorm.125 = bh,
    qlr.set.uncorrected = qs$set, qlr.at.beta1.uncorrected = qs$at1,
    qlr.set.corrected = qs$set.corr, qlr.at.beta1.corrected = qs$at1.corr,
    crit.sq = qs$crit.sq, icc.H0.EW = icc, stringsAsFactors = FALSE)
  print(rows[[length(rows)]])
}
write.csv(do.call(rbind, rows), file.path(out.dir, "I2_qlr_sets.csv"), row.names = FALSE)
