## J-curve representation of the pricing-error sensitivities (Online Supplement lemma lem:jcurve; referee point 2, 2026-12-02).
## Run from r_project/:  LANG=en_US.UTF-8 Rscript results/empirical_sign_lemma.R   (needs the licensed Preqin panels)
## Output: results/figures_bovc_us_g1/extensions/sign_lemma_vintages.csv and sign_lemma_summary.csv (supplement table
## via results/jbes_supp_exhibits.R).
## Identity (summation by parts): for fund i with inception k0 and last flow T,
##   grad_theta PV_i(theta) = sum_{u=k0+1}^{T} (Dcum_i(u-1) - PV_i) * (1, F_u) / G_u,
##   Dcum_i(t) := sum_{s<=t} D_s CF_{i,s} (discounted J-curve), D_s = prod_{u=k0+1}^{s} 1/G_u.
## Checks: (1) the identity against finite differences of PV_i at theta = (0, beta_hat_U0);
## (2) diagnostics with realized cash flows: share of funds with J_alpha < 0 and with a J-curve that stays
##     below its end value; within-vintage pairs with opposite-sign J_beta; per-vintage pair curvature in beta
##     (unbiased for the conditional product sum, since realized gradients of different funds are independent);
##     within- vs between-vintage dispersion of the fund ridge slopes Fbar_i = J_beta / J_alpha.
source("results/exploratory/common_load.R")
out <- "results/figures_bovc_us_g1/extensions"; summ <- list()
res <- list()
for (ty in c("BO", "VC")) {
  ff <- load.units("EW", FALSE, ty); b0 <- mc.fit(est.U("EW"), ff, "MKT", 0)$MKT; par <- c(MKT = b0)
  X <- ff$X; r0 <- min(ff$grids$k0); Tl <- nrow(X)
  G <- rep(NA_real_, Tl); G[r0:Tl] <- 1 + X[r0:Tl, "RF"] + b0 * X[r0:Tl, "MKT"]
  L <- rep(NA_real_, Tl + 1L); L[r0:(Tl + 1L)] <- c(0, cumsum(log(G[r0:Tl])))
  k0u <- ff$grids$k0[ff$unit.grid]
  J <- t(vapply(seq_len(ff$n.units), function(i) {
    sel <- ff$cf.unit == i; rows <- ff$cf.row[sel]; cf <- ff$cf.val[sel]; k0 <- k0u[i]
    if (!length(rows)) return(c(NA, NA, NA))
    o <- order(rows); rows <- rows[o]; cf <- cf[o]; Tm <- max(rows)
    dcf <- cf * exp(-(L[rows + 1L] - L[k0 + 1L])); pv <- sum(dcf)
    u <- (k0 + 1L):Tm; Dc <- vapply(u, function(uu) sum(dcf[rows <= uu - 1L]), 0) - pv
    c(pv, sum(Dc / G[u]), sum(Dc * X[u, "MKT"] / G[u]))
  }, c(0, 0, 0)))
  colnames(J) <- c("pv", "Ja", "Jb")
  # (1) identity check by finite differences on fund-level PVs (max.month = 0)
  e <- function(a, b) fast.unit.errors(c(MKT = b, Alpha = a), ff, 0); d <- 1e-6
  fa <- (e(d, b0) - e(-d, b0)) / (2 * d); fb <- (e(0, b0 + d) - e(0, b0 - d)) / (2 * d)
  chk <- c(pv = max(abs(J[, "pv"] - e(0, b0))), Ja = max(abs(J[, "Ja"] - fa)) / max(abs(fa)), Jb = max(abs(J[, "Jb"] - fb)) / max(abs(fb)))
  # (2) diagnostics
  grp <- ff$group; ok <- ff$group.n[grp] >= 2L
  jc.below <- vapply(seq_len(ff$n.units), function(i) {      # realized J-curve stays at or below its end value
    sel <- ff$cf.unit == i; rows <- ff$cf.row[sel]; cf <- ff$cf.val[sel]; k0 <- k0u[i]; o <- order(rows)
    dcf <- (cf * exp(-(L[rows + 1L] - L[k0 + 1L])))[o]; cs <- cumsum(dcf); all(cs[-length(cs)] <= cs[length(cs)] + 1e-12) }, TRUE)
  pairs <- do.call(rbind, lapply(split(which(ok), grp[ok]), function(ix) {
    w <- rep(1 / length(ix), length(ix)); h <- sum(w^2); jb <- J[ix, "Jb"]; ja <- J[ix, "Ja"]
    P <- outer(jb, jb); diag(P) <- 0; W <- outer(w, w); diag(W) <- 0
    Pa <- outer(ja, ja); diag(Pa) <- 0
    data.frame(vint = ff$vintage[ix[1]], n = length(ix), opp.share = mean((outer(sign(jb), sign(jb)) < 0)[upper.tri(P)]),
               curv.pair.b = sum(W * P) / (1 - h), curv.pair.a = sum(W * Pa) / (1 - h), curv.pool.b = sum(w * jb)^2)
  }))
  Fb <- J[ok, "Jb"] / J[ok, "Ja"]; wa <- J[ok, "Ja"]^2; g <- grp[ok]
  mF <- sum(wa * Fb) / sum(wa); tot <- sum(wa * (Fb - mF)^2) / sum(wa)
  gm <- tapply(wa * Fb, g, sum) / tapply(wa, g, sum); within <- sum(wa * (Fb - gm[as.character(g)])^2) / sum(wa)
  g0 <- u.vintage.grad.hess.1d(b0, ff, 0)
  cat(sprintf("%s EW at (0, %.3f): identity check max|dPV| %.1e, rel. err J_alpha %.1e, J_beta %.1e\n", ty, b0, chk[["pv"]], chk[["Ja"]], chk[["Jb"]]))
  cat(sprintf("  funds %d | J_alpha < 0: %.1f%% | realized J-curve at or below its end value: %.1f%%\n", nrow(J), 100 * mean(J[, "Ja"] < 0), 100 * mean(jc.below)))
  cat(sprintf("  within-vintage pairs with opposite-sign J_beta: %.1f%% (median vintage %.1f%%) | vintages with negative pair curvature in beta: %d of %d; in alpha: %d\n",
              100 * weighted.mean(pairs$opp.share, choose(pairs$n, 2)), 100 * median(pairs$opp.share), sum(pairs$curv.pair.b < 0), nrow(pairs), sum(pairs$curv.pair.a < 0)))
  cat(sprintf("  pooled pair curvature in beta (mean over vintages) %.4f vs pooled-mean curvature %.4f; 2 x pair curvature / sample Hessian of U0 = %.2f\n",
              mean(pairs$curv.pair.b), mean(pairs$curv.pool.b), 2 * mean(pairs$curv.pair.b) / mean(g0$h)))
  cat(sprintf("  fund ridge slopes Fbar_i (J_alpha^2 weights): within-vintage share of dispersion %.1f%%\n", 100 * within / tot))
  res[[ty]] <- cbind(type = ty, pairs)
  summ[[ty]] <- data.frame(type = ty, n.funds = nrow(J), n.vintages = nrow(pairs), identity.rel.err = max(chk[["Ja"]], chk[["Jb"]]),
    share.Ja.neg = mean(J[, "Ja"] < 0), share.jcurve.below = mean(jc.below), opp.share = weighted.mean(pairs$opp.share, choose(pairs$n, 2)),
    neg.curv.a = sum(pairs$curv.pair.a < 0), neg.curv.b = sum(pairs$curv.pair.b < 0),
    neg.curv.b.vintages = paste(pairs$vint[pairs$curv.pair.b < 0], collapse = ", "), neg.curv.a.vintages = paste(pairs$vint[pairs$curv.pair.a < 0], collapse = ", "),
    pair.over.hessian = 2 * mean(pairs$curv.pair.b) / mean(g0$h), within.share = within / tot)
}
write.csv(do.call(rbind, summ), file.path(out, "sign_lemma_summary.csv"), row.names = FALSE)
write.csv(do.call(rbind, res), file.path(out, "sign_lemma_vintages.csv"), row.names = FALSE)
