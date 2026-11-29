######################
### Gate A-G2 (revision_plan.md, Section 1B): pillar 3 (Proposition A) in the Monte Carlo.
### Specification and criteria were fixed in the plan on 2026-11-29, before this script was run.
###
### Cells (8): alpha0 in {0, +0.5%/month} x shared shock log-sd in {0, 0.306} x
###   V = 25: Buyout calendar (mc.data.shape("BO"), historical path; the alpha0 = 0 cells are
###           the G1 designs core_BO and m4_shared2, with theta0 extended by Alpha);
###   V = 100: consecutive vintages 1906-2005, 15 funds each, paths resampled i.i.d. 1967-2021.
### beta0 = 1, sigma = 0.130, 15 deals, 5-year investment period, holdings up to 11.5 years.
### 500 draws per cell, seeds 1-500.
###
### Estimator (Q10/Q11): first step beta_hat_{U,0} at alpha = 0; two-step \breve{U}_{v,12.5}
### with reference theta_ref = (0, beta_hat_{U,0}) fixed across alpha; profile over beta at
### fixed alpha. Tests: first-step-corrected fixed-b HAC Wald test, and the null-evaluated
### score test of beta = 1 at fixed alpha (same correction as mc_g1_feasible_unorm.R).
### In the two (alpha0 = +0.5%, 2c) cells the fixed 12.5 is a mismatched horizon (H0*(theta0)
### is about a year shorter), so they are evaluated at 12.5 and at the infeasible H0*(theta0),
### the beta root at theta0; B1/B2 use H0*(theta0) there.
###
### Binding (decide A-G4): B1 |mean(beta_hat(alpha0)) - 1| <= 0.03; B2 rejection of the score
### test of beta = 1 at alpha0 <= 7.5% (= non-coverage of the break-even CI, since alpha_be =
### alpha0 when beta0 = 1). Reported: D1 Wald-band coverage at alpha0; D2 median ratio of the
### local slope of the estimated curve to the first-order -1/Fbar* (draw's J_v at theta0, U-norm
### weights); D3 median CV ratios U-norm/U0 and raw U_{v,12.5}/U0; D4 break-even estimate bias,
### CI length and bounded share; D5 beta_hat(0) against beta0 + alpha0/Fbar*.
### Built-in checks (alpha0 = 0, V = 25, seeds <= 300): beta_hat_{U,0} and \breve{U} at alpha = 0
### reproduce G1's U.0 and Utwo.H125; the profile optimizer agrees with fit.u.norm.
###
### Run from r_project/:
###   LANG=en_US.UTF-8 Rscript simulation/mc_ag2_pillar3.R [mode] [workers]
### mode: "full" (default) or "smoke" (2 draws per cell)
### Output: results/mc_extensions/AG2_pillar3.csv (summary), AG2_pillar3_draws.csv (per draw)
######################
suppressMessages({
  source("simulation/mc_driver.R")
  source("helper/jive_pathiv_extensions.R")
})
args <- commandArgs(TRUE)
mode <- if (length(args) >= 1L) args[1] else "full"
workers <- if (length(args) >= 2L) as.integer(args[2]) else 10L
out.dir <- "results/mc_extensions"
pub <- mc.public.factors()
D <- mc.load.designs()
R <- if (mode == "smoke") 2L else 500L

with.alpha <- function(des, a0) { des$theta0 <- c(MKT = 1, Alpha = a0); des }
des.V100 <- function(a0, sh) mc.design(setNames(rep(15L, 100), as.character(1906:2005)), theta0 = c(MKT = 1, Alpha = a0),
  sigma = 0.130, shared.sd = sh, no.deals = 15, investment.period = 5, max.holding.period = 11.5,
  t.max = as.Date("2021-12-31"), quarterly = TRUE, path = list(resample = "iid", from = "1967-01-31", to = "2021-12-31"))
cells <- list(
  V25_a0_noshock  = list(design = with.alpha(D$core_BO$design, 0),        a0 = 0,     shared = 0,     V = 25,  g1 = "core_BO"),
  V25_a0_2c       = list(design = with.alpha(D$m4_shared2$design, 0),     a0 = 0,     shared = 0.306, V = 25,  g1 = "m4_shared2"),
  V25_a05_noshock = list(design = with.alpha(D$core_BO$design, 0.005),    a0 = 0.005, shared = 0,     V = 25,  g1 = NA),
  V25_a05_2c      = list(design = with.alpha(D$m4_shared2$design, 0.005), a0 = 0.005, shared = 0.306, V = 25,  g1 = NA),
  V100_a0_noshock = list(design = des.V100(0, 0),         a0 = 0,     shared = 0,     V = 100, g1 = NA),
  V100_a0_2c      = list(design = des.V100(0, 0.306),     a0 = 0,     shared = 0.306, V = 100, g1 = NA),
  V100_a05_noshock= list(design = des.V100(0.005, 0),     a0 = 0.005, shared = 0,     V = 100, g1 = NA),
  V100_a05_2c     = list(design = des.V100(0.005, 0.306), a0 = 0.005, shared = 0.306, V = 100, g1 = NA))
stopifnot(D$core_BO$design$shared.sd == 0, D$m4_shared2$design$shared.sd == 0.306, D$core_BO$design$sigma == 0.130)
mismatched <- function(cl) cl$a0 > 0 && cl$shared > 0
clip.H <- function(H) if (is.finite(H)) min(20, max(5, H)) else 12.5

# ---- helpers: everything at a fixed alpha -------------------------------------
gh.a <- function(beta, a, ff, m, A.ref, delta = 1e-4) {     # per-vintage beta-score and Hessian at (a, beta)
  f <- function(b) fast.u.vintage.vec(c(MKT = b, Alpha = a), ff, m, A.ref = A.ref)
  u0 <- f(beta); up <- f(beta + delta); um <- f(beta - delta)
  if (is.null(u0) || is.null(up) || is.null(um)) return(NULL)
  list(g = (up$u - um$u) / (2 * delta), h = (up$u + um$u - 2 * u0$u) / delta^2, vint = u0$vint, V = length(u0$u))
}
prof <- function(a, ff, m, A.ref, center) {                 # beta_hat(a): window grid, then optimize
  Q <- function(b) fast.u.norm.criterion(c(MKT = b, Alpha = a), ff, m, A.ref = A.ref)
  for (it in 1:4) {
    g <- seq(center - 0.75, center + 0.75, by = 0.05); v <- vapply(g, Q, 0)
    if (all(v >= 1e9)) return(NA_real_)
    k <- which.min(v)
    if (k > 1 && k < length(g)) break
    center <- g[k]
  }
  stats::optimize(Q, c(g[max(1, k - 1)], g[min(length(g), k + 1)]), tol = 1e-8)$minimum
}

one.draw <- function(s, cl) {
  dr <- mc.draw(cl$design, s, pub)
  ff <- mc.as.fast(dr, pub, "fund"); fv <- mc.as.fast(dr, pub, "vyp")
  a0 <- cl$a0
  f.u0 <- fit.u.norm(ff, "MKT", 0, normalize = FALSE); b0 <- f.u0$par[["MKT"]]
  g0 <- u.vintage.grad.hess.1d(b0, ff, 0); H0 <- mean(g0$h)
  V <- g0$V; S <- hac.bandwidth.llsw(V); b.rat <- S / V
  K <- outer(g0$vint, g0$vint, bartlett.weight, bw = S)
  hac <- function(x) { xc <- x - mean(x); max(1e-18, as.numeric(crossprod(xc, K %*% xc)) / V) }
  # first-order geometry at theta0 from the vintage pools (Proposition A)
  elig <- sort(unique(ff$vintage[ff$group.n[ff$group] >= 2L])); ok <- as.character(fv$vintage) %in% as.character(elig)
  e <- function(a, b) fast.unit.errors(c(MKT = b, Alpha = a), fv, 0); dd <- 1e-5
  Ja <- ((e(a0 + dd, 1) - e(a0 - dd, 1)) / (2 * dd))[ok]; Jb <- ((e(a0, 1 + dd) - e(a0, 1 - dd)) / (2 * dd))[ok]; Fb <- Jb / Ja
  geo <- function(wv) { om <- wv * Ja^2 / sum(wv * Ja^2); mF <- sum(om * Fb); m2 <- sum(om * Fb^2)
                        c(mF = mF, cv = sqrt(max(0, m2 - mF^2)) / abs(mF), Fstar = m2 / mF) }
  Hs <- list(H125 = 150L)
  H.oracle <- NA_real_
  if (mismatched(cl)) {
    H.oracle <- tryCatch(empirical.H0.star(ff, c(MKT = 1, Alpha = a0))$H.star, error = function(err) NA_real_)
    Hs$Horacle <- as.integer(round(12 * clip.H(H.oracle)))
  }
  rows <- list()
  for (hn in names(Hs)) {
    m <- Hs[[hn]]; db <- 1e-3
    A0 <- compute.A.ref(ff, m, ref = c(MKT = b0)); Ap <- compute.A.ref(ff, m, ref = c(MKT = b0 + db)); Am <- compute.A.ref(ff, m, ref = c(MKT = b0 - db))
    sc <- function(par) fast.horizon.scale(par, fv, m)[ok]
    g.u0 <- geo(rep(1, sum(ok)))
    g.un <- geo((sc(c(MKT = 1, Alpha = a0)) / sc(c(MKT = b0)))^2)
    g.raw <- geo(sc(c(MKT = 1, Alpha = a0))^2)
    # curve at alpha0, local slope, and alpha = 0
    c0 <- b0 - 140 * a0
    bA <- prof(a0, ff, m, A0, c0)
    dA <- 5e-4
    slope <- (prof(a0 + dA, ff, m, A0, bA) - prof(a0 - dA, ff, m, A0, bA)) / (2 * dA)
    bZ <- if (a0 == 0) bA else prof(0, ff, m, A0, b0)
    # corrected tests at alpha0
    sc.test <- function(beta, a) {      # corrected statistic for the beta-score at (a, beta)
      gN <- gh.a(beta, a, ff, m, A0); gp <- gh.a(beta, a, ff, m, Ap); gm <- gh.a(beta, a, ff, m, Am)
      if (is.null(gN) || is.null(gp) || is.null(gm)) return(NULL)
      Gb <- (mean(gp$g) - mean(gm$g)) / (2 * db)
      list(cv = gN$g - (Gb / H0) * g0$g, g = gN$g, H = mean(gN$h))
    }
    tA <- sc.test(bA, a0)
    p.wald <- if (!is.null(tA) && tA$H > 0) fixedb.q1.pvalue(((bA - 1) / sqrt(hac(tA$cv) / (V * tA$H^2)))^2, b.rat) else NA_real_
    p.score <- function(a) { t1 <- sc.test(1, a); if (is.null(t1)) NA_real_ else fixedb.q1.pvalue((mean(t1$cv) / sqrt(hac(t1$cv) / V))^2, b.rat) }
    p.sc.a0 <- p.score(a0)
    # break-even alpha: root of beta_hat(alpha) = 1, bracketed on the curve over alpha0 +/- 1%/month
    # (0.1%/month steps, warm-started outward from alpha0), refined by uniroot; the root closest to
    # alpha0 is kept, NA if the curve does not cross 1 in the range. (Replaces a secant search that
    # could diverge where the curve is locally flat; fixed 2026-11-29 after the first run.)
    ag <- a0 + seq(-0.01, 0.01, by = 0.001); i0 <- which.min(abs(ag - a0)); bg <- rep(NA_real_, length(ag)); bg[i0] <- bA
    st <- if (is.finite(slope)) slope * 0.001 else 0
    for (i in (i0 + 1):length(ag)) bg[i] <- prof(ag[i], ff, m, A0, if (is.finite(bg[i - 1])) bg[i - 1] + st else bA)
    for (i in (i0 - 1):1) bg[i] <- prof(ag[i], ff, m, A0, if (is.finite(bg[i + 1])) bg[i + 1] - st else bA)
    hh <- bg - 1; chg <- which(is.finite(hh[-1]) & is.finite(hh[-length(hh)]) & hh[-1] * hh[-length(hh)] <= 0)
    a.be <- NA_real_
    if (length(chg)) {
      roots <- vapply(chg, function(j) tryCatch(stats::uniroot(function(a) prof(a, ff, m, A0, (bg[j] + bg[j + 1]) / 2) - 1,
                                                             c(ag[j], ag[j + 1]), tol = 1e-7)$root, error = function(err) NA_real_), 0)
      if (any(is.finite(roots))) a.be <- roots[is.finite(roots)][which.min(abs(roots[is.finite(roots)] - a0))]
    }
    n.roots <- length(chg)
    # break-even CI: invert the score test of beta = 1 over alpha0 +/- 1%/month
    agrid <- seq(a0 - 0.01, a0 + 0.01, by = 0.00025)
    acc <- vapply(agrid, function(a) { p <- p.score(a); is.finite(p) && p >= 0.05 }, TRUE)
    ci.lo <- if (any(acc)) min(agrid[acc]) else NA_real_; ci.hi <- if (any(acc)) max(agrid[acc]) else NA_real_
    rows[[hn]] <- data.frame(rep = s, horizon = hn, H.years = m / 12, H.oracle = H.oracle, b0 = b0,
      beta.a0 = bA, beta.0 = bZ, slope.est = slope, slope.pred = -1 / g.un[["Fstar"]],
      proj.pred = 1 + a0 / g.un[["Fstar"]],
      cv.u0 = g.u0[["cv"]], cv.unorm = g.un[["cv"]], cv.raw = g.raw[["cv"]],
      p.wald.a0 = p.wald, p.score.a0 = p.sc.a0,
      a.be = a.be, n.roots = n.roots, ci.lo = ci.lo, ci.hi = ci.hi, ci.pieces = sum(rle(acc)$values),
      ci.bounded = as.numeric(any(acc) && !acc[1] && !acc[length(acc)]),
      check.g1.unorm = if (a0 == 0 && hn == "H125") fit.u.norm(ff, "MKT", 150, normalize = TRUE, ref = c(MKT = b0))$par[["MKT"]] else NA_real_)
  }
  do.call(rbind, rows)
}

g1d <- if (mode == "full") read.csv(file.path(out.dir, "G1_feasible_unorm_draws.csv"), stringsAsFactors = FALSE) else NULL
summ <- list(); draws <- list()
for (nm in names(cells)) {
  cl <- cells[[nm]]; t0 <- proc.time()[["elapsed"]]
  res <- parallel::mclapply(seq_len(R), function(s) tryCatch(one.draw(s, cl), error = function(err) conditionMessage(err)),
                            mc.cores = workers, mc.preschedule = FALSE)
  bad <- !vapply(res, is.data.frame, TRUE)
  if (any(bad)) cat("  errors:", head(unique(unlist(res[bad])), 3), "\n")
  res <- do.call(rbind, res[!bad]); res$cell <- nm; draws[[nm]] <- res
  # built-in checks against G1 (alpha0 = 0, V = 25)
  chk <- c(b0 = NA, unorm = NA, prof = NA)
  if (!is.na(cl$g1) && !is.null(g1d)) {
    x <- merge(res[res$horizon == "H125", ], g1d[g1d$design == cl$g1, c("rep", "U.0", "Utwo.H125")], by = "rep")
    chk <- c(b0 = max(abs(x$b0 - x$U.0)), unorm = max(abs(x$check.g1.unorm - x$Utwo.H125)), prof = max(abs(x$beta.a0 - x$check.g1.unorm)))
  }
  for (hn in unique(res$horizon)) {
    z <- res[res$horizon == hn, ]
    eb <- z$beta.a0[is.finite(z$beta.a0)] - 1
    summ[[length(summ) + 1L]] <- data.frame(cell = nm, horizon = hn, a0.pct.mo = 100 * cl$a0, shared = cl$shared, V = cl$V, n = nrow(z),
      H.used.med = stats::median(z$H.years), H.oracle.med = stats::median(z$H.oracle, na.rm = TRUE),
      B1.bias = mean(eb), B1.mcse = stats::sd(eb) / sqrt(length(eb)), rmse = sqrt(mean(eb^2)),
      B2.rej.pct = 100 * mean(z$p.score.a0 < 0.05, na.rm = TRUE),
      D1.wald.cover.pct = 100 * mean(z$p.wald.a0 >= 0.05, na.rm = TRUE),
      D2.slope.ratio.med = stats::median(z$slope.est / z$slope.pred, na.rm = TRUE),
      D2.slope.est.med = stats::median(z$slope.est, na.rm = TRUE) / 100, D2.slope.pred.med = stats::median(z$slope.pred, na.rm = TRUE) / 100,
      D3.cv.unorm.over.u0 = stats::median(z$cv.unorm / z$cv.u0), D3.cv.raw.over.u0 = stats::median(z$cv.raw / z$cv.u0),
      D3.cv.u0.med = stats::median(z$cv.u0),
      D4.abe.bias.pctyr = 1200 * mean(z$a.be - cl$a0, na.rm = TRUE), D4.abe.median.err.pctyr = 1200 * stats::median(z$a.be - cl$a0, na.rm = TRUE),
      D4.abe.na = mean(!is.finite(z$a.be)), D4.multi.roots = mean(z$n.roots > 1),
      D4.ci.len.med.pctyr = 1200 * stats::median(z$ci.hi - z$ci.lo, na.rm = TRUE), D4.ci.bounded = mean(z$ci.bounded),
      D4.ci.multi = mean(z$ci.pieces > 1),
      D5.beta0.mean = mean(z$beta.0, na.rm = TRUE), D5.proj.pred.mean = mean(z$proj.pred, na.rm = TRUE),
      check.b0 = chk[["b0"]], check.unorm = chk[["unorm"]], check.prof = chk[["prof"]], stringsAsFactors = FALSE)
    r <- summ[[length(summ)]]
    cat(sprintf("[%-16s %-7s %4.0fs] H %.1f | B1 %+.4f (MCSE %.4f, RMSE %.3f) | B2 %.1f%% | D1 %.1f%% | D2 %.3f | D3 %.2f / %.2f | D4 %+.2f %%/yr, len %.1f, bounded %.0f%% | D5 %.3f vs %.3f | checks %.1e %.1e %.1e\n",
                nm, hn, proc.time()[["elapsed"]] - t0, r$H.used.med, r$B1.bias, r$B1.mcse, r$rmse, r$B2.rej.pct, r$D1.wald.cover.pct,
                r$D2.slope.ratio.med, r$D3.cv.unorm.over.u0, r$D3.cv.raw.over.u0, r$D4.abe.bias.pctyr, r$D4.ci.len.med.pctyr,
                100 * r$D4.ci.bounded, r$D5.beta0.mean, r$D5.proj.pred.mean, r$check.b0, r$check.unorm, r$check.prof))
  }
}
S <- do.call(rbind, summ)
if (mode == "full") {
  write.csv(S, file.path(out.dir, "AG2_pillar3.csv"), row.names = FALSE)
  write.csv(do.call(rbind, draws), file.path(out.dir, "AG2_pillar3_draws.csv"), row.names = FALSE)
  ev <- S[(S$horizon == "Horacle") | (S$horizon == "H125" & !(S$cell %in% S$cell[S$horizon == "Horacle"])), ]
  cat("\nBinding criteria (B1 |bias| <= 0.03; B2 rejection <= 7.5%), at the evaluation horizon:\n")
  for (i in seq_len(nrow(ev))) cat(sprintf("  %-16s (%s): B1 %s (%+.4f) | B2 %s (%.1f%%)\n", ev$cell[i], ev$horizon[i],
    if (abs(ev$B1.bias[i]) <= 0.03) "pass" else "FAIL", ev$B1.bias[i], if (ev$B2.rej.pct[i] <= 7.5) "pass" else "FAIL", ev$B2.rej.pct[i]))
  pass <- abs(ev$B1.bias) <= 0.03 & ev$B2.rej.pct <= 7.5
  ag4 <- if (all(pass)) "pillar 3 in the main text" else if (all(pass[ev$shared == 0])) "main text, with the shared-shock limitation stated" else "Proposition A as a remark; curve to the supplement"
  cat("A-G4 implication (rule fixed in the plan):", ag4, "\nSaved AG2 outputs\n")
}
