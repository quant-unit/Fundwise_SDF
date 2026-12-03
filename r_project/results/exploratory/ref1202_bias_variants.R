## Point 4: three first-order shared-shock bias numbers for U_{v,0} at alpha = 0 (Preqin), static multiplicative shock.
##  paper  : 2 max(0, mean U_v) * mean(S_v) / H           (product of averages; current "bound")
##  avgprod: 2 mean(max(0,U_v) * S_v) / H                 (sample analog of 2 E[c_v S_v] / H, the first-order bias itself)
##  maxbnd : 2 mean(max(0,U_v)) * max_v |S_v| / H          (a true first-order upper bound when c_v >= 0)
source("results/exploratory/common_load.R")
for (ty in c("BO", "VC")) for (w in c("EW", "FW")) {
  ff <- load.units(w, FALSE, ty); sz <- u.sz(w, ff); b0 <- mc.fit(est.U(w), ff, "MKT", 0)$MKT; par <- c(MKT = b0)
  dg <- direct.cv.diagnostics(ff, par, sizes = sz)
  uv <- fast.u.vintage.vec(par, ff, 0, sizes = sz)$u; d <- 1e-4
  hv <- (fast.u.vintage.vec(par + d, ff, 0, sizes = sz)$u + fast.u.vintage.vec(par - d, ff, 0, sizes = sz)$u - 2 * uv) / d^2
  S <- empirical.div.sensitivity(ff, par, sizes = sz); H <- mean(hv); cp <- pmax(uv, 0)
  paper <- 2 * max(0, mean(uv)) * mean(S) / H; avgprod <- 2 * mean(cp * S) / H; avgprod.raw <- 2 * mean(uv * S) / H; maxb <- 2 * mean(cp) * max(abs(S)) / H
  cat(sprintf("%s %s: U0 %.3f | paper %.3f (check %.3f) | avg of products %.3f (raw U %.3f) | max-S bound %.3f | S range %.2f..%.2f, corr(U_v,S_v) %.2f\n",
              ty, w, b0, paper, dg$bias.bound.static, avgprod, avgprod.raw, maxb, min(S), max(S), cor(uv, S)))
}
