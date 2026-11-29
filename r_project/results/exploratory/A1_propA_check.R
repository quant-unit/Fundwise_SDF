######################
### Proposition A check (revision_plan.md, Section 1B, A-G1). Exploratory.
###
### Proposition A is first-order: it builds the curvature of the population criterion from
### the vintage Jacobians J_v = d PV_v / d(alpha, beta). A0_ridge_check.R computes those
### J-based quantities, but its "corr.implied = corr.formula" is an algebraic identity.
### This script tests the first-order geometry against the actual sample criteria, at
### alpha = 0 and beta = beta_hat(0) of each criterion:
###   U0    = U_{v,0} (inception pair products);
###   Unorm = two-step \breve{U}_{v,12.5} with reference (0, beta_hat_{U,0});
###   Uraw  = raw U_{v,12.5} (no scale normalization).
### For each criterion it computes:
###   - the empirical profile beta_hat(alpha) on a small alpha grid, its local slope at 0, and the
###     chord to alpha = +/-0.3%/month;
###   - the numerical Hessian at (0, beta_hat(0)) and its implied corr(alpha, beta);
###   - the first-order predictions from J_v with criterion-specific vintage weights:
###       U0: q_v = 1; Unorm: (A_{v,H}(theta)/A_{v,H}(theta_ref))^2; Uraw: A_{v,H}(theta)^2
###     (Proposition A(v): scale normalization keeps the H = 0 weights, raw compounding does not);
###   - the break-even alpha (beta_hat(alpha) = 1, root of the beta-score), from the profile and
###     at first order, Fbar* (beta_hat(0) - 1);
###   - for contrast, argmin_alpha Q(alpha, 1) (the alpha-score at beta = 1), which is NOT reported.
### Run from r_project/:  LANG=en_US.UTF-8 Rscript results/exploratory/A1_propA_check.R
### Output: results/figures_bovc_us_g1/extensions/A1_propA_check.csv
######################
source("results/exploratory/common_load.R")
m12 <- 150L

rows <- list()
for (ty in c("BO", "VC")) for (w in c("EW", "FW")) {
  ff <- load.units(w, FALSE, ty); fv <- load.units(w, TRUE, ty); sz <- u.sz(w, ff)
  b0 <- mc.fit(est.U(w), ff, "MKT", 0)$MKT
  A.ref <- compute.A.ref(ff, m12, ref = c(MKT = b0))
  crit <- list(
    U0    = function(a, b) fast.u.norm.criterion(c(MKT = b, Alpha = a), ff, 0, sizes = sz),
    Unorm = function(a, b) fast.u.norm.criterion(c(MKT = b, Alpha = a), ff, m12, sizes = sz, A.ref = A.ref),
    Uraw  = function(a, b) fast.u.norm.criterion(c(MKT = b, Alpha = a), ff, m12, sizes = sz))
  # pair-eligible vintages, in the vintage-pool file's order
  elig <- sort(unique(ff$vintage[ff$group.n[ff$group] >= 2L]))
  ok <- as.character(fv$vintage) %in% as.character(elig)
  for (cn in names(crit)) {
    Q <- crit[[cn]]
    prof <- function(a) {                     # beta_hat(alpha): grid, then a local optimize
      g <- seq(b0 - 1.5, b0 + 1.5, by = 0.01); v <- vapply(g, function(b) Q(a, b), 0)
      k <- which.min(v); stats::optimize(function(b) Q(a, b), c(g[max(1, k - 2)], g[min(length(g), k + 2)]), tol = 1e-9)$minimum
    }
    bh0 <- prof(0); d <- 0.0005
    slope.loc <- (prof(d) - prof(-d)) / (2 * d) / 100           # per 1%/month
    slope.chord.up <- (prof(0.003) - bh0) / 0.3                  # chord to +0.3%/month, per 1%/month
    slope.chord.dn <- (bh0 - prof(-0.003)) / 0.3
    # numerical Hessian of the sample criterion at (0, bh0)
    ha <- 2e-4; hb <- 2e-3
    f00 <- Q(0, bh0)
    Haa <- (Q(ha, bh0) - 2 * f00 + Q(-ha, bh0)) / ha^2
    Hbb <- (Q(0, bh0 + hb) - 2 * f00 + Q(0, bh0 - hb)) / hb^2
    Hab <- (Q(ha, bh0 + hb) - Q(ha, bh0 - hb) - Q(-ha, bh0 + hb) + Q(-ha, bh0 - hb)) / (4 * ha * hb)
    corr.emp <- -Hab / sqrt(Haa * Hbb)
    # first-order prediction from J_v at (0, bh0) with criterion-specific weights
    e <- function(a, b) fast.unit.errors(c(MKT = b, Alpha = a), fv, 0)
    dd <- 1e-5
    Ja <- ((e(dd, bh0) - e(-dd, bh0)) / (2 * dd))[ok]; Jb <- ((e(0, bh0 + dd) - e(0, bh0 - dd)) / (2 * dd))[ok]
    wv <- switch(cn, U0 = rep(1, sum(ok)),
                 Unorm = (fast.horizon.scale(c(MKT = bh0), fv, m12) / fast.horizon.scale(c(MKT = b0), fv, m12))[ok]^2,
                 Uraw  = fast.horizon.scale(c(MKT = bh0), fv, m12)[ok]^2)
    om <- wv * Ja^2 / sum(wv * Ja^2); Fb <- Jb / Ja
    mF <- sum(om * Fb); m2 <- sum(om * Fb^2); sF <- sqrt(m2 - mF^2); Fstar <- m2 / mF
    # break-even alpha: profile root of beta_hat(alpha) = 1 (beta-score), and the alpha-score at beta = 1
    a.be <- tryCatch(stats::uniroot(function(a) prof(a) - 1, if (bh0 > 1) c(0, 0.012) else c(-0.012, 0), tol = 1e-7)$root,
                     error = function(err) NA_real_)
    a.given1 <- stats::optimize(function(a) Q(a, 1), c(-0.015, 0.015), tol = 1e-9)$minimum
    rows[[length(rows) + 1L]] <- data.frame(type = ty, weighting = w, criterion = cn, V = sum(ok),
      beta.hat0 = bh0,
      slope.local.emp = slope.loc, slope.chord.up = slope.chord.up, slope.chord.down = slope.chord.dn,
      slope.pred = -1 / (100 * Fstar),
      corr.hessian.emp = corr.emp, corr.pred = -sign(mF) / sqrt(1 + (sF / mF)^2),
      mF.pct = 100 * mF, Fstar.pct = 100 * Fstar, cv = sF / abs(mF),
      cond.scalefree.pred = (1 + 1 / sqrt(1 + (sF / mF)^2)) / (1 - 1 / sqrt(1 + (sF / mF)^2)),
      alpha.be.emp.pctyr = 1200 * a.be, alpha.be.pred.pctyr = 1200 * Fstar * (bh0 - 1),
      alpha.given.beta1.pctyr = 1200 * a.given1,  # contrast only; its first-order value needs the joint minimum, not (0, beta_hat(0))
      stringsAsFactors = FALSE)
    r <- rows[[length(rows)]]
    cat(sprintf("%s %s %-5s beta(0) %.3f | slope emp %.3f (chords %.3f/%.3f) vs pred %.3f | corr emp %.3f vs pred %.3f | CV %.2f | a_be emp %.2f vs pred %.2f %%/yr | a(beta=1) %.2f\n",
                ty, w, cn, r$beta.hat0, r$slope.local.emp, r$slope.chord.up, r$slope.chord.down, r$slope.pred,
                r$corr.hessian.emp, r$corr.pred, r$cv, r$alpha.be.emp.pctyr, r$alpha.be.pred.pctyr,
                r$alpha.given.beta1.pctyr))
  }
}
write.csv(do.call(rbind, rows), file.path(out.dir, "A1_propA_check.csv"), row.names = FALSE)
cat("Saved A1_propA_check.csv\n")
