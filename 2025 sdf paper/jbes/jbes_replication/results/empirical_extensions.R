######################
### Phase B Empirical Master Suite (Methodological Extensions Revision Plan: WS1-WS5)
### Computes all upgraded Preqin empirical diagnostics, tables, and figures:
###   B1: Unified single-factor estimator comparison (L2, U_{v,0}, U_{v,12.5},
###       \breve{U}_{v,12.5}, \breve{U}_{v,15}, PathIV, PathGMM2, PathCUE, AR, K)
###       + Direct c_v = 0 test, empirical H_0^*, static shared-shock bias bound,
###       Tier-1 (score/wild/iid) vs Tier-2 (HAC) inference, and score/PV ACF.
###   B2: Vintage-level heterogeneity & Fix-A U_{v,H} vs Full U_{v,H} vs \breve{U}_{v,H}
###       (explaining VC 5-yr hump and Buyout 30-yr drift).
###   B3: Buyout 10/12.5-yr SE dip audit (SE_iid vs SE_HAC, score ACF) &
###       BO FW 1987 block-bootstrap boundary diagnosis (affine vs log-linear).
###   B4: Joint (alpha, beta) identified ridge (alpha + beta * Fbar, implied beta_eq)
###       + 2D fixed-b Path-IV AR confidence sets & formal profile-AR test of alpha = 0.
###   B5: Log-linear / power-law benchmark deflator empirical robustness
###       (single-factor across horizons, joint (alpha, beta), and block bootstrap).
### Run from r_project/:
###   LANG=en_US.UTF-8 Rscript results/empirical_extensions.R
######################
suppressPackageStartupMessages(library(ggplot2))
suppressMessages({
  source("simulation/mc_driver.R")
  source("helper/jive_pathiv_extensions.R")
})

out.dir <- "results/figures_bovc_us_g1/extensions"
dir.create(out.dir, recursive = TRUE, showWarnings = FALSE)

pub <- mc.public.factors()
fc  <- unique(c("RF", setdiff(colnames(pub), "Date")))

load.units <- function(w, vyp, type) {
  d <- read.csv(sprintf("empirical/data_prepared_2026_c/preqin_cashflows_%s%s_North America_NAV.csv",
                        w, if (vyp) "_VYP" else ""), stringsAsFactors = FALSE)
  d$Date <- as.Date(d$Date)
  d$Fund.ID <- as.factor(paste(d$Fund.ID, d$type, sep = "_"))
  d <- pad.all.units(d, "first.cf", max(d$Date))
  d <- merge(d, pub, by = "Date", all.x = TRUE)
  d <- d[d$type == type & d$Vintage <= 2010, ]
  d$Fund.ID <- droplevels(as.factor(as.character(d$Fund.ID)))
  prepare.fast(d, fc)
}

cells <- expand.grid(type = c("BO", "VC"), w = c("EW", "FW"), stringsAsFactors = FALSE)
DATA <- list()
for (i in seq_len(nrow(cells))) {
  k <- paste(cells$type[i], cells$w[i])
  DATA[[k]] <- list(vyp = load.units(cells$w[i], TRUE, cells$type[i]),
                    fund = load.units(cells$w[i], FALSE, cells$type[i]))
}
est.U <- function(w) if (w == "FW") MC.ESTIMATORS$U.eq.fw else MC.ESTIMATORS$U.eq
u.sz  <- function(w, ff) if (w == "FW") ff$size else rep(1, ff$n.units)

COL <- c(teal = "#00897B", orange = "#C26A00", purple = "#AB23CC", navy = "#1B3B6F")
theme_paper <- theme_minimal(base_size = 10, base_family = "serif") +
  theme(panel.grid.major = element_line(color = "grey85", linewidth = 0.3), panel.grid.minor = element_blank(),
        panel.border = element_rect(color = "grey40", fill = NA, linewidth = 0.5),
        panel.background = element_rect(fill = "white", color = NA),
        plot.background = element_rect(fill = "white", color = NA),
        strip.text = element_text(face = "bold", size = 9),
        strip.background = element_rect(fill = "grey95", color = "grey40", linewidth = 0.5),
        axis.title = element_text(face = "bold", size = 9), axis.text = element_text(size = 8, color = "grey20"),
        legend.position = "bottom", legend.title = element_blank(), legend.text = element_text(size = 8))

# ==============================================================================
# B1: Unified Estimator Comparison, Direct c_v = 0 Test, Empirical H_0^*,
#     Calibrated Shared-Shock Bias Bound, & Tier-1 vs Tier-2 Inference
# ==============================================================================
cat("=== B1: Unified Estimator Comparison & Direct Shared-Shock Diagnostics ===\n")
b1.rows <- list()
for (i in seq_len(nrow(cells))) {
  ty <- cells$type[i]; w <- cells$w[i]; k <- paste(ty, w)
  fv <- DATA[[k]]$vyp; ff <- DATA[[k]]$fund
  sz <- u.sz(w, ff)
  con <- mc.domain(fv, "MKT"); br <- feasible.interval(con)
  con.f <- mc.domain(ff, "MKT"); br.f <- feasible.interval(con.f)

  # Estimators
  f.l2   <- mc.fit(MC.ESTIMATORS$L2.vyp, fv, "MKT", 0)
  f.u0   <- mc.fit(est.U(w), ff, "MKT", 0)
  f.u125 <- mc.fit(est.U(w), ff, "MKT", 150)
  f.un125 <- fit.u.norm(ff, "MKT", 150, sizes = sz, normalize = TRUE)
  f.un15  <- fit.u.norm(ff, "MKT", 180, sizes = sz, normalize = TRUE)

  # Direct c_v = 0 diagnostics & empirical plug-in H_0^* (for MKT and Alpha)
  dc <- direct.cv.diagnostics(ff, c(MKT = f.u0$MKT), sizes = sz)
  eh.b <- empirical.H0.star(ff, c(MKT = f.u0$MKT), sizes = sz, param = "MKT")
  eh.a <- empirical.H0.star(ff, c(MKT = f.u0$MKT), sizes = sz, param = "Alpha")

  # Tier-1 score confidence sets for U_{v,0}
  sc.set <- invert.u.score.set(ff, 0, br.f, sizes = sz, n.grid = 201L, B.wild = 999L, seed = 20261128L + i)
  t1.0 <- tier1.test.1d(f.u0$MKT, 0.0, ff, 0, sizes = sz, B.wild = 999L, seed = 100L + i)
  t1.1 <- tier1.test.1d(f.u0$MKT, 1.0, ff, 0, sizes = sz, B.wild = 999L, seed = 200L + i)

  # Optimal-proxy PathIV, PathGMM2, PathCUE, Kleibergen-K, and Naive AR (z = 1)
  Z <- build.path.instruments(fv, ref = c(MKT = 1))
  piv <- fit.path.iv.1d(fv, Z[, "j_beta"], br, n.grid = 201L)
  cue <- fit.path.cue.1d(fv, Z[, c("const", "j_beta")], br, n.grid = 201L, do.k = TRUE)
  ar0 <- fit.path.iv.1d(fv, Z[, "const"], br, n.grid = 201L)

  # Alternative J-curve sensitivity (shorter 3/8 yr vs baseline 5/11.5 yr)
  Z.alt <- build.path.instruments(fv, ref = c(MKT = 1), inv.years = 3, hold.max = 8)
  piv.alt <- fit.path.iv.1d(fv, Z.alt[, "j_beta"], br, n.grid = 201L)

  # Scale-normalized \breve{U}_{v,12.5} Tier-1/2 SEs
  t1.un125 <- tier1.test.1d(f.un125$par[["MKT"]], 1.0, ff, 150, sizes = sz, A.ref = f.un125$A.ref, B.wild = 499L, seed = 300L + i)

  b1.rows[[k]] <- data.frame(
    type = ty, weighting = w, V.full = fv$n.units, V.elig = dc$V,
    L2.0 = f.l2$MKT, L2.0.se = f.l2$SE.MKT,
    U.0 = f.u0$MKT, U.0.se.hac = f.u0$SE.MKT, U.0.se.iid = t1.1[["se.iid"]], U.0.se.hc3 = t1.1[["se.hc3"]],
    U.0.p0.scr.iid = t1.0[["p.score.iid.t"]], U.0.p0.wild = t1.0[["p.wild.rad"]],
    U.0.p1.scr.iid = t1.1[["p.score.iid.t"]], U.0.p1.wild = t1.1[["p.wild.rad"]],
    U.0.ci.scr.iid.lo = sc.set$ci.score.iid[1], U.0.ci.scr.iid.hi = sc.set$ci.score.iid[2],
    U.0.ci.wild.lo = sc.set$ci.score.wild[1], U.0.ci.wild.hi = sc.set$ci.score.wild[2],
    U.0.ci.scr.hac.lo = sc.set$ci.score.hac[1], U.0.ci.scr.hac.hi = sc.set$ci.score.hac[2],
    U.125 = f.u125$MKT, Unorm.125 = f.un125$par[["MKT"]], Unorm.125.se.iid = t1.un125[["se.iid"]],
    Unorm.125.se.hac = t1.un125[["se.hac"]], Unorm.15 = f.un15$par[["MKT"]],
    PathIV = piv$beta, PathIV.se = piv$se, PathIV.roots = piv$n.roots,
    PathIV.ar.lo = piv$ar.lo, PathIV.ar.hi = piv$ar.hi, PathIV.alt38 = piv.alt$beta,
    PathGMM2 = cue$beta.gmm2, PathCUE = cue$beta, PathCUE.Wmin = cue$W.min, PathCUE.pJ = cue$p.J,
    PathCUE.ar.lo = cue$ar.lo, PathCUE.ar.hi = cue$ar.hi,
    PathCUE.k.lo = cue$k.lo, PathCUE.k.hi = cue$k.hi,
    NaiveAR.lo = ar0$ar.lo, NaiveAR.hi = ar0$ar.hi,
    mean.U = dc$mean.U, sqrt.U = dc$sqrt.U, share.U.pos = dc$share.pos, n.U.pos = dc$n.pos,
    cv.t.iid = dc$t.iid, cv.p1s.iid = dc$p.iid.1s, cv.t.hac = dc$t.hac, cv.p1s.hac = dc$p.hac.1s,
    acf.pv1 = dc$acf.pv1, acf.score1 = dc$acf.score1,
    bias.bound.static = dc$bias.bound.static,
    emp.H0.beta = eh.b$H.star, emp.H0.alpha = eh.a$H.star,
    stringsAsFactors = FALSE
  )
  r <- b1.rows[[k]]
  cat(sprintf("  %s %s | L2=%.3f U0=%.3f Un12.5=%.3f PathIV=%.3f(r=%d) GMM2=%.3f CUE=%.3f | c_v t_hac=%.2f(p=%.3f) biasBnd=+%.3f H0*(b/a)=%.1f/%.1f | ScoreCI=[%.2f,%.2f] WildCI=[%.2f,%.2f]\n",
              ty, w, r$L2.0, r$U.0, r$Unorm.125, r$PathIV, r$PathIV.roots, r$PathGMM2, r$PathCUE,
              r$cv.t.hac, r$cv.p1s.hac, r$bias.bound.static, r$emp.H0.beta, r$emp.H0.alpha,
              r$U.0.ci.scr.iid.lo, r$U.0.ci.scr.iid.hi, r$U.0.ci.wild.lo, r$U.0.ci.wild.hi))
}
b1.df <- do.call(rbind, b1.rows)
write.csv(b1.df, file.path(out.dir, "B1_unified_comparison.csv"), row.names = FALSE)

# ==============================================================================
# B2: Vintage-Level Heterogeneity, Hessian Weights, & Fix-A U vs Full U vs U_breve
# ==============================================================================
cat("\n=== B2: Vintage Heterogeneity & Fix-A U vs Scale-Normalized U_breve ===\n")
hs.m <- c(0, 30, 60, 120, 150, 180, 240, 360)
b2.prof.rows <- list()
b2.vint.rows <- list()
for (i in seq_len(nrow(cells))) {
  ty <- cells$type[i]; w <- cells$w[i]; k <- paste(ty, w)
  fv <- DATA[[k]]$vyp; ff <- DATA[[k]]$fund
  sz <- u.sz(w, ff)
  b.ref <- b1.df$U.0[b1.df$type == ty & b1.df$weighting == w]
  con.f <- mc.domain(ff, "MKT"); br.f <- feasible.interval(con.f)

  # Per-horizon: Full U_{v,H}, Fix-A U_{v,H} (frozen A at b.ref), Scale-normalized \breve{U}_{v,H} (ref=1 and ref=b.ref)
  for (m in hs.m) {
    full.u <- fit.u.norm(ff, "MKT", m, sizes = sz, normalize = FALSE)$par[["MKT"]]
    norm1  <- fit.u.norm(ff, "MKT", m, sizes = sz, normalize = TRUE, ref = c(MKT = 1))$par[["MKT"]]
    norm0  <- fit.u.norm(ff, "MKT", m, sizes = sz, normalize = TRUE, ref = c(MKT = b.ref))$par[["MKT"]]
    # Fix-A U: minimize mean_v (A_{v,H}(b.ref)^2 * U_{v,0}(b))
    A.fix <- compute.A.ref(ff, m, ref = c(MKT = b.ref))
    f.fixA <- function(b) {
      e0 <- fast.unit.errors(c(MKT = b), ff, 0)
      if (any(!is.finite(e0))) return(1e10)
      fast.u.criterion(e0 * A.fix, ff, sz, vintage.weights = "equal")
    }
    fixA.u <- stats::optimize(f.fixA, br.f, tol = 1e-7)$minimum
    b2.prof.rows[[length(b2.prof.rows) + 1L]] <- data.frame(
      type = ty, weighting = w, H = m / 12,
      U.full = full.u, U.fixA = fixA.u, U.jac.diff = full.u - fixA.u,
      U.norm.ref1 = norm1, U.norm.refU0 = norm0, stringsAsFactors = FALSE
    )
  }

  # Vintage-level weights w_v(H) proportional to A_{v,H}(b.ref)^2 * J_v(b.ref)^2
  uv0 <- fast.u.vintage.vec(c(MKT = b.ref), ff, 0, sizes = sz)
  d <- 1e-4
  pv.p <- fast.unit.errors(c(MKT = b.ref + d), fv, 0)
  pv.m <- fast.unit.errors(c(MKT = b.ref - d), fv, 0)
  pv.0 <- fast.unit.errors(c(MKT = b.ref),     fv, 0)
  dpv  <- (pv.p - pv.m) / (2 * d)
  v.ord.vyp <- match(uv0$vint, fv$vintage)
  J2 <- dpv[v.ord.vyp]^2
  A.mat <- sapply(c(0, 60, 150, 180, 360), function(m) {
    fast.horizon.scale(c(MKT = b.ref), fv, m)[v.ord.vyp]
  })
  colnames(A.mat) <- c("A0", "A5", "A12.5", "A15", "A30")
  W.mat <- apply(A.mat, 2, function(a) 100 * (a^2 * J2) / sum(a^2 * J2))
  colnames(W.mat) <- c("w0", "w5", "w12.5", "w15", "w30")
  # Vintage-specific root of PV_v(beta) = 0 on br.f
  b.vint <- vapply(v.ord.vyp, function(j) {
    sub <- fast.subset(fv, seq_len(fv$n.units) == j)
    g <- seq(br.f[1] + 0.01, br.f[2] - 0.01, length.out = 150L)
    vals <- vapply(g, function(b) fast.unit.errors(c(MKT = b), sub, 0), 0)
    sc <- which(is.finite(vals[-1]) & is.finite(vals[-length(vals)]) & vals[-1] * vals[-length(vals)] <= 0)
    if (!length(sc)) return(NA_real_)
    rts <- vapply(sc, function(ii) stats::uniroot(function(b) fast.unit.errors(c(MKT = b), sub, 0), g[c(ii, ii + 1L)])$root, 0)
    rts[which.min(abs(rts - b.ref))]
  }, 0)
  b2.vint.rows[[k]] <- data.frame(
    type = ty, weighting = w, Vintage = uv0$vint, n.funds = uv0$n,
    PV.bref = pv.0[v.ord.vyp], U0.bref = uv0$u, beta.v = b.vint, J2 = J2,
    A.mat, W.mat, stringsAsFactors = FALSE
  )
}
b2.prof.df <- do.call(rbind, b2.prof.rows)
b2.vint.df <- do.call(rbind, b2.vint.rows)
write.csv(b2.prof.df, file.path(out.dir, "B2_horizon_decomp_profiles.csv"), row.names = FALSE)
write.csv(b2.vint.df, file.path(out.dir, "B2_vintage_heterogeneity_weights.csv"), row.names = FALSE)
print(b2.prof.df[b2.prof.df$H %in% c(0, 5, 12.5, 15, 30), ], digits = 3, row.names = FALSE)

# ==============================================================================
# B3: Buyout 10/12.5-yr SE Collapse Audit & BO FW Block-Bootstrap 1987 Audit
# ==============================================================================
cat("\n=== B3: SE_iid vs SE_HAC across Horizons (BO & VC) ===\n")
b3.se.rows <- list()
for (i in seq_len(nrow(cells))) {
  ty <- cells$type[i]; w <- cells$w[i]; k <- paste(ty, w)
  ff <- DATA[[k]]$fund; sz <- u.sz(w, ff)
  for (m in c(0, 60, 120, 150, 180)) {
    fit <- fit.u.norm(ff, "MKT", m, sizes = sz, normalize = FALSE)
    bhat <- fit$par[["MKT"]]
    gh <- u.vintage.grad.hess.1d(bhat, ff, m, sizes = sz)
    t1 <- tier1.test.1d(bhat, 1.0, ff, m, sizes = sz, B.wild = 499L, seed = 400L + m + i)
    acf1 <- as.numeric(stats::acf(gh$g, lag.max = 1L, plot = FALSE)$acf[2])
    b3.se.rows[[length(b3.se.rows) + 1L]] <- data.frame(
      type = ty, weighting = w, H = m / 12, beta = bhat,
      se.hac = t1[["se.hac"]], se.iid = t1[["se.iid"]], se.ratio = t1[["se.hac"]] / t1[["se.iid"]],
      score.acf1 = acf1,
      p1.wald.hac = t1[["p.wald.hac"]], p1.wald.iid = t1[["p.wald.iid.t"]],
      p1.scr.iid = t1[["p.score.iid.t"]], p1.wild.rad = t1[["p.wild.rad"]],
      stringsAsFactors = FALSE
    )
  }
}
b3.se.df <- do.call(rbind, b3.se.rows)
write.csv(b3.se.df, file.path(out.dir, "B3_se_iid_vs_hac.csv"), row.names = FALSE)
print(b3.se.df[b3.se.df$type == "BO", ], digits = 3, row.names = FALSE)

# ==============================================================================
# B4: Joint (alpha, beta): Identified Ridge (alpha + beta * Fbar) & 2D Path-IV AR
# ==============================================================================
cat("\n=== B4: Joint (alpha, beta) Ridge & 2D Path-IV AR Test of alpha = 0 ===\n")
mkt.sub <- pub[pub$Date >= as.Date("1985-01-31") & pub$Date <= as.Date("2021-12-31"), ]
Fbar <- mean(mkt.sub$MKT)
b4.rows <- list()
ar2.plot.rows <- list()
for (i in seq_len(nrow(cells))) {
  ty <- cells$type[i]; w <- cells$w[i]; k <- paste(ty, w)
  fv <- DATA[[k]]$vyp; ff <- DATA[[k]]$fund; sz <- u.sz(w, ff)
  Z <- build.path.instruments(fv, ref = c(MKT = 1))
  con2 <- mc.domain(fv, c("MKT", "Alpha"))
  # 2D Path-IV AR on (alpha, beta) with Z = (1, j_beta)
  ar2 <- eval.path.ar.2d(fv, Z[, c("const", "j_beta")], con = con2,
                         alpha.grid = seq(-0.015, 0.020, length.out = 71L),
                         beta.grid  = seq(-0.5, 3.5, length.out = 81L))
  if (w == "EW") {
    gd <- ar2$grid
    gd$series <- ifelse(ty == "BO", "Buyout (EW)", "Venture Capital (EW)")
    ar2.plot.rows[[ty]] <- gd
  }
  for (m in c(0, 60, 150, 180)) {
    fit <- mc.fit(est.U(w), ff, "Alpha", m)
    if (!isTRUE(fit$at.bound)) {
      b <- fit$MKT; a <- fit$Coef
      comb <- a + b * Fbar
      se.comb <- sqrt(fit$SE.Coef^2 + Fbar^2 * fit$SE.MKT^2 + 2 * Fbar * fit$cov.MKT.Coef)
      beq <- comb / Fbar; se.beq <- se.comb / Fbar
    } else {
      b <- fit$MKT; a <- fit$Coef; comb <- NA_real_; se.comb <- NA_real_; beq <- NA_real_; se.beq <- NA_real_
    }
    b4.rows[[length(b4.rows) + 1L]] <- data.frame(
      type = ty, weighting = w, H = m / 12, at.bound = isTRUE(fit$at.bound),
      beta = b, se.beta = fit$SE.MKT, alpha.pct = 100 * a, se.alpha.pct = 100 * fit$SE.Coef,
      comb.pct = 100 * comb, se.comb.pct = 100 * se.comb, beta.eq = beq, se.beta.eq = se.beq,
      ar2.cue.beta = if (m == 0) ar2$cue.beta else NA_real_,
      ar2.cue.alpha.pct = if (m == 0) 100 * ar2$cue.alpha else NA_real_,
      ar2.alpha0.minW = if (m == 0) ar2$alpha0.minW else NA_real_,
      ar2.alpha0.maxp = if (m == 0) ar2$alpha0.maxp else NA_real_,
      ar2.alpha0.beta = if (m == 0) ar2$alpha0.beta else NA_real_,
      ar2.set95.share = if (m == 0) ar2$set95.share else NA_real_,
      stringsAsFactors = FALSE
    )
  }
  cat(sprintf("  %s %s | 2D Path-IV AR: CUE=(b=%.2f, a=%.2f%%) | H0: alpha=0 minW=%.2f, maxp=%.3f (at b=%.2f), 95%% area=%.1f%%\n",
              ty, w, ar2$cue.beta, 100 * ar2$cue.alpha, ar2$alpha0.minW, ar2$alpha0.maxp, ar2$alpha0.beta, 100 * ar2$set95.share))
}
b4.df <- do.call(rbind, b4.rows)
write.csv(b4.df, file.path(out.dir, "B4_alpha_beta_ridge_ar2d.csv"), row.names = FALSE)

# Save 2D fixed-b AR confidence set plot for BO EW and VC EW
ar2.plot.df <- do.call(rbind, ar2.plot.rows)
ar2.plot.df$alpha.pct <- 100 * ar2.plot.df$alpha
ar2.plot.df$in95 <- is.finite(ar2.plot.df$p) & ar2.plot.df$p >= 0.05
ar2.plot.df$in90 <- is.finite(ar2.plot.df$p) & ar2.plot.df$p >= 0.10
p.ar2 <- ggplot(ar2.plot.df[is.finite(ar2.plot.df$p), ], aes(beta, alpha.pct)) +
  geom_raster(aes(fill = p), interpolate = FALSE) +
  geom_contour(aes(z = p), breaks = c(0.05, 0.10), colour = "white", linewidth = 0.6) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = COL[["orange"]], linewidth = 0.6) +
  facet_wrap(~series, ncol = 2) +
  scale_fill_viridis_c(option = "mako", name = "Fixed-b AR p-value", limits = c(0, 1)) +
  labs(x = expression(bolditalic(beta)[MKT]), y = expression(bolditalic(alpha) * bold(" (% / month)"))) +
  theme_paper + theme(legend.position = "right")
ggsave(file.path(out.dir, "figure_ar2d_alpha_beta.pdf"), p.ar2, width = 8.2, height = 3.8, device = "pdf")

# ==============================================================================
# B5: Log-Linear / Power-Law Benchmark Deflator Robustness + 4-yr Block Bootstrap
# ==============================================================================
cat("\n=== B5: Log-Linear / Power-Law Benchmark Deflator & Block Bootstrap Audit ===\n")
boot.sample.vintages <- function(vintages, block.len = 4L) {
  v.min <- min(vintages); v.max <- max(vintages)
  starts <- seq(v.min, max(v.min, v.max - block.len + 1L))
  n.blocks <- ceiling((v.max - v.min + 1L) / block.len)
  picked <- integer()
  for (s in sample(starts, n.blocks, replace = TRUE)) {
    picked <- c(picked, vintages[vintages >= s & vintages < s + block.len])
  }
  if (!length(picked)) picked <- sample(vintages, length(vintages), replace = TRUE)
  picked
}

b5.rows <- list()
for (i in seq_len(nrow(cells))) {
  ty <- cells$type[i]; w <- cells$w[i]; k <- paste(ty, w)
  fv <- DATA[[k]]$vyp; ff <- DATA[[k]]$fund; sz <- u.sz(w, ff)
  f.aff0  <- fit.u.norm(ff, "MKT", 0,   sizes = sz, normalize = FALSE, loglin = FALSE)
  f.log0  <- fit.u.norm(ff, "MKT", 0,   sizes = sz, normalize = FALSE, loglin = TRUE)
  f.log12 <- fit.u.norm(ff, "MKT", 150, sizes = sz, normalize = TRUE,  loglin = TRUE)
  f.logab <- fit.u.norm(ff, "Alpha", 0, sizes = sz, normalize = FALSE, loglin = TRUE)
  t1.log  <- tier1.test.1d(f.log0$par[["MKT"]], 1.0, ff, 0, sizes = sz, B.wild = 499L, seed = 500L + i, loglin = TRUE)

  # 4-yr block bootstrap (B = 1000) for BOTH affine and log-linear U_{v,0}
  # Also compute affine interior-only stats to document the BO FW 1987 boundary branch
  set.seed(20261122L)
  v.all <- sort(unique(fv$vintage))
  uv.chk <- fast.u.vintage.vec(c(MKT = 1), ff, 0, sizes = sz, loglin = TRUE)
  elig.v <- uv.chk$vint
  con.f <- mc.domain(ff, "MKT"); br.aff <- feasible.interval(con.f)
  g.aff <- seq(br.aff[1], br.aff[2], length.out = 201L)
  g.log <- seq(-1, 4, length.out = 201L)
  U.aff.mat <- vapply(g.aff, function(b) fast.u.vintage.vec(c(MKT = b), ff, 0, sizes = sz, loglin = FALSE)$u, numeric(length(elig.v)))
  U.log.mat <- vapply(g.log, function(b) fast.u.vintage.vec(c(MKT = b), ff, 0, sizes = sz, loglin = TRUE)$u,  numeric(length(elig.v)))
  B.BOOT <- 1000L
  dr.aff <- numeric(B.BOOT); dr.log <- numeric(B.BOOT)
  for (bb in seq_len(B.BOOT)) {
    samp <- boot.sample.vintages(v.all, 4L)
    wu <- as.numeric(tabulate(match(samp[samp %in% elig.v], elig.v), nbins = length(elig.v)))
    if (sum(wu) == 0) { dr.aff[bb] <- NA_real_; dr.log[bb] <- NA_real_; next }
    dr.aff[bb] <- g.aff[which.min(as.numeric(wu %*% U.aff.mat))]
    dr.log[bb] <- g.log[which.min(as.numeric(wu %*% U.log.mat))]
  }
  aff.bnd <- mean(dr.aff >= br.aff[2] - 0.03 | dr.aff <= br.aff[1] + 0.03, na.rm = TRUE)
  aff.int <- dr.aff[is.finite(dr.aff) & dr.aff < br.aff[2] - 0.03 & dr.aff > br.aff[1] + 0.03]
  log.bnd <- mean(dr.log >= 3.97 | dr.log <= -0.97, na.rm = TRUE)

  b5.rows[[k]] <- data.frame(
    type = ty, weighting = w,
    aff.beta0 = f.aff0$par[["MKT"]], aff.crit0 = f.aff0$value,
    log.beta0 = f.log0$par[["MKT"]], log.crit0 = f.log0$value,
    log.se.iid = t1.log[["se.iid"]], log.se.hac = t1.log[["se.hac"]],
    log.Unorm12.5 = f.log12$par[["MKT"]],
    log.ab.beta = f.logab$par[["MKT"]], log.ab.alpha.pct = 100 * f.logab$par[["Alpha"]], log.ab.bound = f.logab$at.bound,
    aff.boot.sd = stats::sd(dr.aff, na.rm = TRUE), aff.boot.bnd.pct = 100 * aff.bnd,
    aff.boot.int.sd = stats::sd(aff.int), aff.boot.int.lo = stats::quantile(aff.int, 0.025), aff.boot.int.hi = stats::quantile(aff.int, 0.975),
    log.boot.sd = stats::sd(dr.log, na.rm = TRUE), log.boot.bnd.pct = 100 * log.bnd,
    log.boot.lo = stats::quantile(dr.log, 0.025, na.rm = TRUE), log.boot.hi = stats::quantile(dr.log, 0.975, na.rm = TRUE),
    stringsAsFactors = FALSE
  )
  r <- b5.rows[[k]]
  cat(sprintf("  %s %s | Aff=%.3f (crit=%.4f, bootSD=%.3f, bnd=%.1f%%, intSD=%.3f) | LogLin=%.3f (crit=%.4f, Un12.5=%.3f, bootSD=%.3f, bnd=%.1f%%, CI=[%.2f,%.2f])\n",
              ty, w, r$aff.beta0, r$aff.crit0, r$aff.boot.sd, r$aff.boot.bnd.pct, r$aff.boot.int.sd,
              r$log.beta0, r$log.crit0, r$log.Unorm12.5, r$log.boot.sd, r$log.boot.bnd.pct, r$log.boot.lo, r$log.boot.hi))
}
b5.df <- do.call(rbind, b5.rows)
write.csv(b5.df, file.path(out.dir, "B5_loglin_and_bootstrap_audit.csv"), row.names = FALSE)
cat("\nPhase B empirical suite complete! Files written to", out.dir, "\n")
