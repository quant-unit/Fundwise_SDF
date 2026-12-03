source("results/exploratory/common_load.R")
for (w in c("EW","FW")) { ff <- load.units(w, FALSE, "VC"); sz <- u.sz(w, ff); b0 <- mc.fit(est.U(w), ff, "MKT", 0)$MKT
  for (H in c(12.5, 15.25, 18.2)) { m <- as.integer(round(12 * H)); A0 <- compute.A.ref(ff, m, ref = c(MKT = b0))
    b <- stats::optimize(function(b) fast.u.norm.criterion(c(MKT = b, Alpha = 0), ff, m, sizes = sz, A.ref = A0), c(0, 3), tol = 1e-9)$minimum
    cat(sprintf("VC %s H %.2f: two-step beta %.3f\n", w, H, b)) } }
