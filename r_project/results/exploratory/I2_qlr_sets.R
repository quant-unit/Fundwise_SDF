######################
### Idea I2 (revision_plan.md, Section 11). Exploratory: criterion-based (QLR / distance-metric)
### confidence sets for two-step U-norm at 12.5 years, and the EW vintage intraclass correlation (I6).
### QLR(b) = 2 V (Q(b) - Q(bhat)) H / Psi; Psi = Bartlett HAC long-run variance of vintage scores at
### bhat; set = {b : QLR(b) <= c_KV(b)^2}. ICC (H = 0, EW only) = Uhat_0 / (Uhat_0 + mean within-vintage variance).
### Run from r_project/:  LANG=en_US.UTF-8 Rscript results/exploratory/I2_qlr_sets.R
### Output: results/figures_bovc_us_g1/extensions/I2_qlr_sets.csv
######################
source("results/exploratory/common_load.R")
pieces <- function(grid, acc) { if (!any(acc)) return("empty"); r <- rle(acc); e <- cumsum(r$lengths); st <- e - r$lengths + 1L; k <- which(r$values)
  paste(sprintf("[%.3f, %.3f]", grid[st[k]], grid[e[k]]), collapse = " U ") }
rows <- list()
for (ty in c("BO", "VC")) for (w in c("EW", "FW")) {
  ff <- load.units(w, FALSE, ty); sz <- u.sz(w, ff)
  b0 <- mc.fit(est.U(w), ff, "MKT", 0)$MKT
  m <- 150L; A0 <- compute.A.ref(ff, m, ref = c(MKT = b0))
  bh <- fit.u.norm(ff, "MKT", m, sizes = sz, normalize = TRUE, ref = c(MKT = b0))$par[["MKT"]]
  gh <- u.vintage.grad.hess.1d(bh, ff, m, sz, A0); V <- gh$V; S <- hac.bandwidth.llsw(V); b.rat <- S / V
  K <- outer(gh$vint, gh$vint, bartlett.weight, bw = S); gc <- gh$g - mean(gh$g)
  Psi <- as.numeric(crossprod(gc, K %*% gc)) / V; H <- mean(gh$h)
  crit <- stats::uniroot(function(t) fixedb.q1.pvalue(t^2, b.rat) - 0.05, c(1.5, 6))$root
  br <- feasible.interval(mc.domain(ff, "MKT")); grid <- seq(br[1], br[2], length.out = 401L)
  Q <- function(b) fast.u.norm.criterion(c(MKT = b), ff, m, sizes = sz, A.ref = A0)
  Qh <- Q(bh); qlr <- vapply(grid, function(b) 2 * V * (Q(b) - Qh) * H / Psi, 0)
  acc <- is.finite(qlr) & qlr <= crit^2
  icc <- NA_real_
  if (w == "EW") {
    uv <- fast.u.vintage.vec(c(MKT = b0), ff, 0, sizes = sz); e <- fast.unit.errors(c(MKT = b0), ff, 0)
    within <- tapply(seq_along(e), ff$group, function(i) if (length(i) >= 2) stats::var(e[i]) else NA_real_)
    icc <- mean(uv$u) / (mean(uv$u) + mean(within, na.rm = TRUE))
  }
  rows[[length(rows) + 1L]] <- data.frame(type = ty, weighting = w, Unorm.125 = bh, qlr.set = pieces(grid, acc),
    qlr.at.beta1 = 2 * V * (Q(1) - Qh) * H / Psi, crit.sq = crit^2, icc.H0.EW = icc, stringsAsFactors = FALSE)
  print(rows[[length(rows)]])
}
write.csv(do.call(rbind, rows), file.path(out.dir, "I2_qlr_sets.csv"), row.names = FALSE)
