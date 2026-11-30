######################
### A-G3: pillar-3 empirics on Preqin, the break-even table (main Table 3) and the
### trade-off figure, with the specification of the A-G2 Monte Carlo (simulation/mc_ag2_pillar3.R).
###
### For each series (Buyout/VC x EW/FW), with two-step \breve{U}_{v,12.5}, reference
### theta_ref = (0, beta_hat_{U,0}) fixed across alpha, H = 12.5 years:
###   - the trade-off curve beta_hat(alpha) on a grid of alpha (% a year), with pointwise
###     first-step-corrected fixed-b HAC Wald bands;
###   - the break-even alpha (root of beta_hat(alpha) = 1, the beta-score) and its score set,
###     {alpha: the null-score test of beta = 1 at alpha does not reject}, reported in full,
###     with the connected piece containing the estimate highlighted;
###   - the joint (alpha, beta) fit; r_perp = alpha + m_F beta with a first-step-corrected
###     sandwich SE (if the joint fit is interior);
###   - Proposition A diagnostics (m_F, CV, Fbar*, rho = -1/sqrt(1 + CV^2)) at the Ugr weights,
###     at the joint estimate and at the alpha = 0 point;
###   - the local slope at alpha = 0, per +1% a year.
### Checks: beta_hat(0), and the score and Wald p-values of beta = 1 at alpha = 0, must equal
### the fixed-12.5 rows of extensions/P1_plugin_H_empirical.csv (Table 5).
### Run from r_project/:  LANG=en_US.UTF-8 Rscript results/pillar3_exhibits.R
### Output: results/figures_bovc_us_g1/pillar3/pillar3_summary.csv, pillar3_curves.csv
######################
source("results/exploratory/common_load.R")
p3.dir <- "results/figures_bovc_us_g1/pillar3"
dir.create(p3.dir, recursive = TRUE, showWarnings = FALSE)
m12 <- 150L; db <- 1e-3
a.grid <- seq(-15, 9, by = 0.25) / 1200          # alpha grid in decimal per month (-15% to +9% a year)

series.fit <- function(ty, w) {
  ff <- load.units(w, FALSE, ty); fv <- load.units(w, TRUE, ty); sz <- u.sz(w, ff)
  b0 <- mc.fit(est.U(w), ff, "MKT", 0)$MKT
  A0 <- compute.A.ref(ff, m12, ref = c(MKT = b0)); Ap <- compute.A.ref(ff, m12, ref = c(MKT = b0 + db))
  Am <- compute.A.ref(ff, m12, ref = c(MKT = b0 - db))
  g0 <- u.vintage.grad.hess.1d(b0, ff, 0, sz); H0 <- mean(g0$h)
  V <- g0$V; S <- hac.bandwidth.llsw(V); b.rat <- S / V
  K <- outer(g0$vint, g0$vint, bartlett.weight, bw = S)
  hac <- function(x) { xc <- x - mean(x); max(1e-18, as.numeric(crossprod(xc, K %*% xc)) / V) }
  crit <- stats::uniroot(function(t) fixedb.q1.pvalue(t^2, b.rat) - 0.05, c(1.5, 6))$root
  Q <- function(a, b, Aref = A0) fast.u.norm.criterion(c(MKT = b, Alpha = a), ff, m12, sizes = sz, A.ref = Aref)
  prof <- function(a, center) {
    for (it in 1:6) {
      g <- seq(center - 0.75, center + 0.75, by = 0.05); v <- vapply(g, function(b) Q(a, b), 0)
      if (all(v >= 1e9)) return(NA_real_)
      k <- which.min(v); if (k > 1 && k < length(g)) break
      center <- g[k]
    }
    stats::optimize(function(b) Q(a, b), c(g[max(1, k - 1)], g[min(length(g), k + 1)]), tol = 1e-9)$minimum
  }
  vv <- function(par, Aref = A0) fast.u.vintage.vec(par, ff, m12, sizes = sz, A.ref = Aref)
  gb <- function(beta, a, Aref, d = 1e-4) {          # per-vintage beta-score and Hessian at fixed alpha
    u0 <- vv(c(MKT = beta, Alpha = a), Aref); up <- vv(c(MKT = beta + d, Alpha = a), Aref); um <- vv(c(MKT = beta - d, Alpha = a), Aref)
    if (is.null(u0) || is.null(up) || is.null(um)) return(NULL)
    list(g = (up$u - um$u) / (2 * d), h = (up$u + um$u - 2 * u0$u) / d^2)
  }
  corr.score <- function(beta, a) {                  # first-step-corrected beta-score at (a, beta)
    gN <- gb(beta, a, A0); gp <- gb(beta, a, Ap); gm <- gb(beta, a, Am)
    if (is.null(gN) || is.null(gp) || is.null(gm)) return(NULL)
    Gb <- (mean(gp$g) - mean(gm$g)) / (2 * db)
    list(cv = gN$g - (Gb / H0) * g0$g, H = mean(gN$h))
  }
  p.score1 <- function(a) { t1 <- corr.score(1, a); if (is.null(t1)) NA_real_ else fixedb.q1.pvalue((mean(t1$cv) / sqrt(hac(t1$cv) / V))^2, b.rat) }
  # ---- the curve, warm-started outward from alpha = 0 ----
  i0 <- which.min(abs(a.grid)); bh <- rep(NA_real_, length(a.grid))
  bh[i0] <- prof(a.grid[i0], b0)
  for (i in (i0 + 1):length(a.grid)) bh[i] <- prof(a.grid[i], if (is.finite(bh[i - 1])) bh[i - 1] - 0.12 * 0.25 else b0)
  for (i in (i0 - 1):1) bh[i] <- prof(a.grid[i], if (is.finite(bh[i + 1])) bh[i + 1] + 0.12 * 0.25 else b0)
  se <- p1 <- rep(NA_real_, length(a.grid))
  for (i in seq_along(a.grid)) {
    if (is.finite(bh[i])) { t <- corr.score(bh[i], a.grid[i]); if (!is.null(t) && t$H > 0) se[i] <- sqrt(hac(t$cv) / (V * t$H^2)) }
    p1[i] <- p.score1(a.grid[i])
  }
  curve <- data.frame(type = ty, weighting = w, alpha.pctyr = 1200 * a.grid, beta = bh, se = se,
                      lo = bh - crit * se, hi = bh + crit * se, p.score.beta1 = p1)
  # ---- alpha = 0 point and checks ----
  b.at0 <- prof(0, b0); b.fit <- fit.u.norm(ff, "MKT", m12, sizes = sz, normalize = TRUE, ref = c(MKT = b0))$par[["MKT"]]
  t0 <- corr.score(b.at0, 0); p.wald0 <- fixedb.q1.pvalue(((b.at0 - 1) / sqrt(hac(t0$cv) / (V * t0$H^2)))^2, b.rat)
  d.s <- 5e-4; slope0 <- (prof(d.s, b.at0) - prof(-d.s, b.at0)) / (2 * d.s)
  # ---- break-even alpha: crossings of beta_hat = 1 on the grid, refined; keep the one closest to 0 ----
  hh <- bh - 1; chg <- which(is.finite(hh[-1]) & is.finite(hh[-length(hh)]) & hh[-1] * hh[-length(hh)] <= 0)
  roots <- vapply(chg, function(j) tryCatch(stats::uniroot(function(a) prof(a, (bh[j] + bh[j + 1]) / 2) - 1, c(a.grid[j], a.grid[j + 1]), tol = 1e-9)$root,
                                            error = function(e) NA_real_), 0)
  a.be <- if (any(is.finite(roots))) roots[is.finite(roots)][which.min(abs(roots[is.finite(roots)]))] else NA_real_
  # ---- break-even score set: pieces of {p >= 0.05}, endpoints refined between grid points ----
  acc <- is.finite(p1) & p1 >= 0.05
  edge <- function(j1, j2) tryCatch(stats::uniroot(function(a) p.score1(a) - 0.05, sort(c(a.grid[j1], a.grid[j2])), tol = 1e-8)$root, error = function(e) NA_real_)
  pieces <- list()
  if (any(acc)) { r <- rle(acc); ends <- cumsum(r$lengths); starts <- ends - r$lengths + 1L
    for (k in which(r$values)) {
      lo <- if (starts[k] > 1) edge(starts[k] - 1, starts[k]) else -Inf
      hi <- if (ends[k] < length(a.grid)) edge(ends[k], ends[k] + 1) else Inf
      pieces[[length(pieces) + 1L]] <- c(lo = lo, hi = hi) } }
  fmt.piece <- function(pc) sprintf("[%s, %s]", if (is.finite(pc[["lo"]])) sprintf("%.2f", 1200 * pc[["lo"]]) else "<-15",
                                    if (is.finite(pc[["hi"]])) sprintf("%.2f", 1200 * pc[["hi"]]) else ">9")
  main <- if (is.finite(a.be) && length(pieces)) Filter(function(pc) a.be >= pc[["lo"]] && a.be <= pc[["hi"]], pieces) else list()
  # ---- joint fit and r_perp ----
  fj <- fit.u.norm(ff, "Alpha", m12, sizes = sz, normalize = TRUE, ref = c(MKT = b0))
  aj <- fj$par[["Alpha"]]; bj <- fj$par[["MKT"]]
  # Proposition A diagnostics from the vintage pools, U-norm weights, at a point (a, b)
  elig <- sort(unique(ff$vintage[ff$group.n[ff$group] >= 2L])); ok <- as.character(fv$vintage) %in% as.character(elig)
  geo <- function(a, b) {
    e <- function(aa, bb) fast.unit.errors(c(MKT = bb, Alpha = aa), fv, 0); dd <- 1e-5
    Ja <- ((e(a + dd, b) - e(a - dd, b)) / (2 * dd))[ok]; Jb <- ((e(a, b + dd) - e(a, b - dd)) / (2 * dd))[ok]
    wv <- (fast.horizon.scale(c(MKT = b, Alpha = a), fv, m12) / fast.horizon.scale(c(MKT = b0), fv, m12))[ok]^2
    om <- wv * Ja^2 / sum(wv * Ja^2); Fb <- Jb / Ja; mF <- sum(om * Fb); m2 <- sum(om * Fb^2); cv <- sqrt(max(0, m2 - mF^2)) / abs(mF)
    c(mF = mF, cv = cv, Fstar = m2 / mF, rho = -sign(mF) / sqrt(1 + cv^2))
  }
  gj <- geo(aj, bj); gz <- geo(0, b.at0)
  r.perp <- r.se <- corr.sand <- NA_real_
  if (!fj$at.bound) {
    d2 <- c(1e-5, 1e-4)
    g2 <- function(par, Aref) {                       # per-vintage 2D gradient (alpha, beta)
      fa <- function(x) vv(c(MKT = par[2], Alpha = par[1] + x), Aref)$u; fb <- function(x) vv(c(MKT = par[2] + x, Alpha = par[1]), Aref)$u
      cbind((fa(d2[1]) - fa(-d2[1])) / (2 * d2[1]), (fb(d2[2]) - fb(-d2[2])) / (2 * d2[2]))
    }
    th <- c(aj, bj); G <- g2(th, A0)
    Hm <- matrix(0, 2, 2)                              # Hessian of the mean criterion
    for (k in 1:2) { e <- c(0, 0); e[k] <- d2[k]; Hm[, k] <- (colMeans(g2(th + e, A0)) - colMeans(g2(th - e, A0))) / (2 * d2[k]) }
    Hm <- (Hm + t(Hm)) / 2
    Gb <- (colMeans(g2(th, Ap)) - colMeans(g2(th, Am))) / (2 * db)
    C <- G - outer(g0$g / H0, Gb)
    Cc <- sweep(C, 2, colMeans(C)); Om <- t(Cc) %*% K %*% Cc / V
    Vt <- solve(Hm) %*% Om %*% solve(Hm) / V
    a.vec <- c(1, gj[["mF"]])
    r.perp <- sum(a.vec * th); r.se <- sqrt(as.numeric(t(a.vec) %*% Vt %*% a.vec))
    corr.sand <- Vt[1, 2] / sqrt(Vt[1, 1] * Vt[2, 2])
  }
  summ <- data.frame(type = ty, weighting = w, V = V, crit = crit, b.U0 = b0,
    beta.at0 = b.at0, beta.at0.fit.u.norm = b.fit, p.score.beta1.at0 = p1[i0], p.wald.beta1.at0 = p.wald0,
    slope.at0.per.pctyr = slope0 * 0.01 / 12, slope.first.order.per.pctyr = -0.01 / 12 / gz[["Fstar"]],
    alpha.be.pctyr = 1200 * a.be, n.crossings = length(chg),
    be.set.full = if (length(pieces)) paste(vapply(pieces, fmt.piece, ""), collapse = " U ") else "empty",
    be.set.main = if (length(main)) fmt.piece(main[[1]]) else NA_character_, be.set.pieces = length(pieces),
    joint.alpha.pctyr = 1200 * aj, joint.beta = bj, joint.at.bound = fj$at.bound,
    r.perp.pctyr = 1200 * r.perp, r.perp.se.pctyr = 1200 * r.se,
    r.perp.lo = 1200 * (r.perp - crit * r.se), r.perp.hi = 1200 * (r.perp + crit * r.se), corr.sandwich = corr.sand,
    mF.joint.pctmo = 100 * gj[["mF"]], cv.joint = gj[["cv"]], rho.joint = gj[["rho"]], Fstar.joint.pctmo = 100 * gj[["Fstar"]],
    mF.at0.pctmo = 100 * gz[["mF"]], cv.at0 = gz[["cv"]], rho.at0 = gz[["rho"]], Fstar.at0.pctmo = 100 * gz[["Fstar"]],
    stringsAsFactors = FALSE)
  list(summ = summ, curve = curve)
}

res <- list()
for (ty in c("BO", "VC")) for (w in c("EW", "FW")) {
  t0 <- proc.time()[["elapsed"]]; res[[paste(ty, w)]] <- series.fit(ty, w)
  s <- res[[paste(ty, w)]]$summ
  cat(sprintf("%s %s (%.0fs): beta(0) %.4f [fit.u.norm %.4f] p.score %.4f p.wald %.4f | slope %.4f per %%/yr (first order %.4f) | alpha_be %.2f %%/yr (%d crossings), set %s, main %s | joint (%.2f %%/yr, %.3f) bound %s | r_perp %.2f (SE %.2f) | CV joint %.2f at0 %.2f, rho %.3f / %.3f, sandwich corr %.3f\n",
              ty, w, proc.time()[["elapsed"]] - t0, s$beta.at0, s$beta.at0.fit.u.norm, s$p.score.beta1.at0, s$p.wald.beta1.at0,
              s$slope.at0.per.pctyr, s$slope.first.order.per.pctyr, s$alpha.be.pctyr, s$n.crossings, s$be.set.full, s$be.set.main,
              s$joint.alpha.pctyr, s$joint.beta, s$joint.at.bound, s$r.perp.pctyr, s$r.perp.se.pctyr, s$cv.joint, s$cv.at0,
              s$rho.joint, s$rho.at0, s$corr.sandwich))
}
S <- do.call(rbind, lapply(res, `[[`, "summ")); C <- do.call(rbind, lapply(res, `[[`, "curve"))
write.csv(S, file.path(p3.dir, "pillar3_summary.csv"), row.names = FALSE)
write.csv(C, file.path(p3.dir, "pillar3_curves.csv"), row.names = FALSE)
# checks against Table 5 (P1, fixed 12.5)
p1 <- read.csv("results/figures_bovc_us_g1/extensions/P1_plugin_H_empirical.csv"); p1 <- p1[p1$H.rule == "fixed 12.5", ]
x <- merge(S, p1[, c("type", "weighting", "Unorm", "p.beta1.score.c", "p.beta1.wald.c")], by = c("type", "weighting"))
cat(sprintf("\nChecks vs Table 5: max |beta(0) - Unorm| = %.1e (profile), %.1e (fit.u.norm); max |p.score - P1| = %.1e; max |p.wald - P1| = %.1e\n",
            max(abs(x$beta.at0 - x$Unorm)), max(abs(x$beta.at0.fit.u.norm - x$Unorm)),
            max(abs(x$p.score.beta1.at0 - x$p.beta1.score.c)), max(abs(x$p.wald.beta1.at0 - x$p.beta1.wald.c))))
cat("Saved pillar3_summary.csv and pillar3_curves.csv\n")
