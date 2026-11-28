######################
### Unit tests for helper/jive_pathiv_extensions.R
### Run from r_project/: Rscript helper/test_extensions_upgrades.R
######################
suppressMessages({
  source("simulation/mc_driver.R")
  source("helper/jive_pathiv_extensions.R")
})

pub <- mc.public.factors()
D   <- mc.load.designs()

cat("=== Test 1: Scale-normalized U_breve == U at H=0 and U/A_ref^2 at H=15 ===\n")
dr <- mc.draw(D$core_BO$design, 1L, pub)
ff <- mc.as.fast(dr, pub, "fund")
fv <- mc.as.fast(dr, pub, "vyp")

u0_orig <- mc.criterion(MC.ESTIMATORS$U.eq, ff, 0)(c(MKT = 1.2))
u0_norm <- fast.u.norm.criterion(c(MKT = 1.2), ff, 0, A.ref = compute.A.ref(ff, 0))
stopifnot(abs(u0_orig - u0_norm) < 1e-12)

A15 <- compute.A.ref(ff, 180, ref = c(MKT = 1))
uv15_raw  <- fast.u.vintage.vec(c(MKT = 1.2), ff, 180)$u
uv15_norm <- fast.u.vintage.vec(c(MKT = 1.2), ff, 180, A.ref = A15)$u
# Extract one A15 per eligible vintage ordered chronologically
ok <- ff$group.n >= 2L
rep.u <- vapply(which(ok), function(k) which(ff$group == k)[1], 0L)
v.ord <- order(ff$vintage[rep.u])
A15.v <- unname(A15[rep.u[v.ord]])
stopifnot(max(abs(uv15_norm - uv15_raw / (A15.v^2))) < 1e-12)
cat("  PASS: exact identity verified (< 1e-12)\n")

cat("=== Test 2: Zero-noise exact recovery for U_norm, PathIV, PathCUE, and LogLin ===\n")
des0 <- mc.design(mc.data.shape("BO"), theta0 = c(MKT = 1.5), sigma = 0, shared.sd = 0,
                  no.deals = 15, investment.period = 5, max.holding.period = 11.5,
                  t.max = as.Date("2021-12-31"), quarterly = TRUE)
dr0 <- mc.draw(des0, 1L, pub)
ff0 <- mc.as.fast(dr0, pub, "fund")
fv0 <- mc.as.fast(dr0, pub, "vyp")
con0 <- mc.domain(fv0, "MKT"); br0 <- feasible.interval(con0)

fit_un <- fit.u.norm(ff0, "MKT", 180, normalize = TRUE)
Z0 <- build.path.instruments(fv0)
fit_piv <- fit.path.iv.1d(fv0, Z0[, "j_beta"], br0)
# CUE at sigma = 0 has (b - b0)^2 cancellation in gbar' Omega^{-1} gbar; test at tiny noise sigma = 1e-4
des_tiny <- mc.design(mc.data.shape("BO"), theta0 = c(MKT = 1.5), sigma = 1e-4, shared.sd = 0,
                      no.deals = 15, investment.period = 5, max.holding.period = 11.5,
                      t.max = as.Date("2021-12-31"), quarterly = TRUE)
fv_tiny <- mc.as.fast(mc.draw(des_tiny, 1L, pub), pub, "vyp")
fit_cue <- fit.path.cue.1d(fv_tiny, build.path.instruments(fv_tiny)[, c("const", "j_beta")], br0)
stopifnot(abs(fit_un$par[["MKT"]] - 1.5) < 1e-6)
stopifnot(abs(fit_piv$beta - 1.5) < 1e-6)
stopifnot(abs(fit_cue$beta - 1.5) < 1e-3)

# Power-law zero-noise exact recovery by log-linear deflator!
dr_pow0 <- mc.draw.nonaffine(des0, 1L, pub, payoff.mode = "power_raw")
ff_pow0 <- mc.as.fast(dr_pow0, pub, "fund")
e_pow0 <- fast.unit.errors.loglin(c(MKT = 1.5), ff_pow0, 0)
stopifnot(max(abs(e_pow0)) < 1e-11)
fit_ll0 <- fit.u.norm(ff_pow0, "MKT", 0, normalize = FALSE, loglin = TRUE)
stopifnot(abs(fit_ll0$par[["MKT"]] - 1.5) < 1e-6)
cat("  PASS: zero-noise exact recovery verified for all estimators including log-linear\n")

cat("=== Test 3: Tier-1 se.hac matches mc.sandwich() ===\n")
fit_orig <- mc.fit(MC.ESTIMATORS$U.eq, ff, "MKT", 0)
t1 <- tier1.test.1d(fit_orig$MKT, 1.0, ff, 0, B.wild = 199L, seed = 42L)
stopifnot(abs(t1[["se.hac"]] - fit_orig$SE.MKT) < 1e-7)
stopifnot(all(is.finite(t1)))
cat(sprintf("  PASS: se.hac=%.6f matches mc.sandwich=%.6f\n", t1[["se.hac"]], fit_orig$SE.MKT))

cat("=== Test 4: Direct c_v diagnostics, empirical H_0^*, Kleibergen K, and 2D AR ===\n")
dc <- direct.cv.diagnostics(ff, c(MKT = fit_orig$MKT))
eh <- empirical.H0.star(ff, c(MKT = fit_orig$MKT))
Z1 <- build.path.instruments(fv)
con1 <- mc.domain(fv, "MKT"); br1 <- feasible.interval(con1)
kk <- eval.kleibergen.k.1d(1.0, fv, Z1[, c("const", "j_beta")])
con2 <- mc.domain(fv, c("MKT", "Alpha"))
ar2 <- eval.path.ar.2d(fv, Z1[, c("const", "j_beta")], con = con2,
                       alpha.grid = seq(-0.01, 0.01, length.out = 11L),
                       beta.grid = seq(0.0, 2.0, length.out = 21L))
stopifnot(is.finite(dc$t.hac), is.finite(eh$H.star), is.finite(kk$Kstat), is.finite(ar2$alpha0.maxp))
cat(sprintf("  PASS: mean.U=%.4f, H0*=%.2f yr, K(1)=%.3f (p=%.3f), 2D-AR alpha=0 maxp=%.3f\n",
            dc$mean.U, eh$H.star, kk$Kstat, kk$p, ar2$alpha0.maxp))
cat("ALL UNIT TESTS PASSED!\n")
