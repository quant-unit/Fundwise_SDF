######################
### A-G2b (follow-up to mc_ag2_pillar3.R, 2026-11-30): break-even score sets OFF the truth.
### A-G2 sets beta0 = 1, so the break-even alpha_be equals alpha0 and its coverage is the size of the
### score test at theta0. The Preqin Buyout curve has beta_hat(0) of about 1.25, so the score test that
### delimits its break-even set runs at a pseudo-true point (alpha_be, 1) away from theta0, where each
### vintage's score has a nonzero path-conditional mean. This script checks coverage there.
###
### Cells (4): beta0 = 1.25, alpha0 = 0 x shared shock log-sd in {0, 0.306} x
###   V = 25 (Buyout calendar, historical path; G1 designs core_BO / m4_shared2 with theta0 replaced) and
###   V = 100 (consecutive vintages 1906-2005, 15 funds each, paths resampled i.i.d. 1967-2021).
### sigma = 0.130, 15 deals, 5-year investment period, holdings up to 11.5 years. 500 draws, seeds 1-500
### (the A-G2 seeds, so cells pair with the beta0 = 1 cells draw by draw).
###
### Target. For each draw, a noise-free twin (sigma = 0, no shared shock, same seed) has the same factor
### path and deal schedule (mc.draw draws path, then schedule, then noise), and every deal is priced
### exactly at theta0. On the twin, the two-step \breve U_{v,H} criterion with reference (0, beta0) is
### the path-conditional population criterion of Theorem 2(a); its profile beta_dagger(alpha) passes
### through theta0, and the target alpha_be solves beta_dagger(alpha_be) = 1 on it (per horizon).
###
### Estimator and tests as A-G2: first step beta_hat_{U,0} at alpha = 0; two-step \breve U_{v,H} with
### reference (0, beta_hat_{U,0}) fixed across alpha; first-step-corrected null-evaluated fixed-b score
### test of beta = 1 at fixed alpha; break-even set near the target by inversion over target +/- 1%/month
### (0.025%/month steps; ci.lo, ci.hi, ci.pieces, edges). Where a set that misses the target lies is decided
### over the whole domain Theta (|alpha| <= 24% a year, endpoints included; 0.25-point grid, then 0.05 on a
### side where nothing is accepted), because such a set can have a second piece far from the target
### (2026-12-13; before, the +/- 1%/month window decided it). Shared-shock cells are evaluated at H = 12.5
### and at the timing rule at the true parameters (label "Horacle").
### Reported: coverage of alpha_be (score test of beta = 1 at the target does not reject); one-sided
### errors (set entirely above / below the target, over Theta); Wald-test coverage at the target; beta_hat(0) bias;
### alpha_be estimate error; power of the score test of beta = 1 at alpha = 0; size of the score test of
### beta = beta0 at alpha = 0 (sanity); search-edge shares.
### Built-in checks: twin schedule identical to the draw; twin first step and twin curve at alpha = 0
### reproduce beta0.
###
### Run from r_project/ (or the replication archive root):
###   LANG=en_US.UTF-8 Rscript simulation/mc_ag2b_breakeven_offtruth.R [mode] [workers]
### mode: "full" (default) or "smoke" (2 draws per cell)
### Output: results/mc_extensions/AG2b_breakeven_offtruth.csv (summary), AG2b_breakeven_offtruth_draws.csv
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
B0 <- 1.25

with.theta <- function(des) { des$theta0 <- c(MKT = B0, Alpha = 0); des }
des.V100 <- function(sh) mc.design(setNames(rep(15L, 100), as.character(1906:2005)), theta0 = c(MKT = B0, Alpha = 0),
  sigma = 0.130, shared.sd = sh, no.deals = 15, investment.period = 5, max.holding.period = 11.5,
  t.max = as.Date("2021-12-31"), quarterly = TRUE, path = list(resample = "iid", from = "1967-01-31", to = "2021-12-31"))
cells <- list(
  V25_b125_noshock  = list(design = with.theta(D$core_BO$design),    shared = 0,     V = 25),
  V25_b125_2c       = list(design = with.theta(D$m4_shared2$design), shared = 0.306, V = 25),
  V100_b125_noshock = list(design = des.V100(0),                     shared = 0,     V = 100),
  V100_b125_2c      = list(design = des.V100(0.306),                 shared = 0.306, V = 100))
stopifnot(D$core_BO$design$shared.sd == 0, D$m4_shared2$design$shared.sd == 0.306, D$core_BO$design$sigma == 0.130)
clip.H <- function(H) if (is.finite(H)) min(20, max(5, H)) else 12.5

# ---- helpers (as mc_ag2_pillar3.R) ---------------------------------------------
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
# root of beta(a) = 1 for a decreasing profile, searched upward from alpha = 0 where beta(0) > 1
be.root <- function(ff, m, A.ref, b.at0) {
  f <- function(a) prof(a, ff, m, A.ref, 1) - 1
  tryCatch(stats::uniroot(f, c(0, 0.004), extendInt = "downX", tol = 1e-8)$root, error = function(err) NA_real_)
}

# nearest alpha on side d of `from` that `ok` accepts, over Theta with its endpoint (NA: nothing found on the grids)
nearest.accepted <- function(ok, from, d, a.max = 24 / 1200) {
  for (by in c(0.25, 0.05) / 1200) {
    g <- unique(c(seq(from + d * by, d * a.max, by = d * by), d * a.max))
    for (a in g) if (isTRUE(ok(a))) return(a)
  }
  NA_real_
}

one.draw <- function(s, cl) {
  dr <- mc.draw(cl$design, s, pub)
  des0 <- cl$design; des0$sigma <- 0; des0$shared.sd <- 0
  dr0 <- mc.draw(des0, s, pub)                                # noise-free twin: same path and schedule
  key <- c("vintage", "fund", "start", "end")
  twin.ok <- identical(dr$deals[, key], dr0$deals[, key]) && (is.null(dr$public) || identical(dr$public, dr0$public))
  ff <- mc.as.fast(dr, pub, "fund"); ff0 <- mc.as.fast(dr0, pub, "fund")
  b0 <- fit.u.norm(ff, "MKT", 0, normalize = FALSE)$par[["MKT"]]
  b0.tw <- fit.u.norm(ff0, "MKT", 0, normalize = FALSE)$par[["MKT"]]
  g0 <- u.vintage.grad.hess.1d(b0, ff, 0); H0 <- mean(g0$h)
  V <- g0$V; S <- hac.bandwidth.llsw(V); b.rat <- S / V
  K <- outer(g0$vint, g0$vint, bartlett.weight, bw = S)
  hac <- function(x) { xc <- x - mean(x); max(1e-18, as.numeric(crossprod(xc, K %*% xc)) / V) }
  Hs <- list(H125 = 150L); H.oracle <- NA_real_
  if (cl$shared > 0) {
    H.oracle <- tryCatch(empirical.H0.star(ff, c(MKT = B0, Alpha = 0))$H.star, error = function(err) NA_real_)
    Hs$Horacle <- as.integer(round(12 * clip.H(H.oracle)))
  }
  rows <- list()
  for (hn in names(Hs)) {
    m <- Hs[[hn]]; db <- 1e-3
    # ---- target on the noise-free twin, reference (0, beta0) ----
    A.tw <- compute.A.ref(ff0, m, ref = c(MKT = B0))
    tw.at0 <- prof(0, ff0, m, A.tw, B0)
    at <- be.root(ff0, m, A.tw, tw.at0)
    # ---- estimator on the draw ----
    A0 <- compute.A.ref(ff, m, ref = c(MKT = b0)); Ap <- compute.A.ref(ff, m, ref = c(MKT = b0 + db)); Am <- compute.A.ref(ff, m, ref = c(MKT = b0 - db))
    sc.test <- function(beta, a) {
      gN <- gh.a(beta, a, ff, m, A0); gp <- gh.a(beta, a, ff, m, Ap); gm <- gh.a(beta, a, ff, m, Am)
      if (is.null(gN) || is.null(gp) || is.null(gm)) return(NULL)
      Gb <- (mean(gp$g) - mean(gm$g)) / (2 * db)
      list(cv = gN$g - (Gb / H0) * g0$g, H = mean(gN$h))
    }
    p.score <- function(beta, a) { t1 <- sc.test(beta, a); if (is.null(t1)) NA_real_ else fixedb.q1.pvalue((mean(t1$cv) / sqrt(hac(t1$cv) / V))^2, b.rat) }
    bZ <- prof(0, ff, m, A0, b0)
    a.hat <- be.root(ff, m, A0, bZ)
    p.sc.at <- p.wald.at <- NA_real_; ci.lo <- ci.hi <- NA_real_; pieces <- NA_integer_; lo.edge <- hi.edge <- NA
    near <- c(below = NA_real_, above = NA_real_)
    if (is.finite(at)) {
      p.sc.at <- p.score(1, at)
      bT <- prof(at, ff, m, A0, 1); tT <- sc.test(bT, at)
      if (!is.null(tT) && tT$H > 0) p.wald.at <- fixedb.q1.pvalue(((bT - 1) / sqrt(hac(tT$cv) / (V * tT$H^2)))^2, b.rat)
      agrid <- at + seq(-0.01, 0.01, by = 0.00025)
      acc <- vapply(agrid, function(a) { p <- p.score(1, a); is.finite(p) && p >= 0.05 }, TRUE)
      if (any(acc)) { ci.lo <- min(agrid[acc]); ci.hi <- max(agrid[acc]) }
      pieces <- sum(rle(acc)$values); lo.edge <- acc[1]; hi.edge <- acc[length(acc)]
      if (is.finite(p.sc.at) && p.sc.at < 0.05)               # nearest accepted value on each side, over Theta
        near <- vapply(c(below = -1, above = 1), function(d) nearest.accepted(function(a) p.score(1, a) >= 0.05, at, d), 0)
    }
    rows[[hn]] <- data.frame(rep = s, horizon = hn, H.years = m / 12, H.oracle = H.oracle, twin.ok = twin.ok,
      b0 = b0, b0.twin = b0.tw, twin.beta.at0 = tw.at0, target = at,
      beta.0 = bZ, a.be.hat = a.hat,
      p.score.target = p.sc.at, p.wald.target = p.wald.at,
      near.below = near[["below"]], near.above = near[["above"]],
      ci.lo = ci.lo, ci.hi = ci.hi, ci.pieces = pieces, lo.edge = lo.edge, hi.edge = hi.edge,
      p.score.beta1.at0 = p.score(1, 0), p.score.beta0.at0 = p.score(B0, 0))
  }
  do.call(rbind, rows)
}

summ <- list(); draws <- list()
for (nm in names(cells)) {
  cl <- cells[[nm]]; t0 <- proc.time()[["elapsed"]]
  res <- parallel::mclapply(seq_len(R), function(s) tryCatch(one.draw(s, cl), error = function(err) conditionMessage(err)),
                            mc.cores = workers, mc.preschedule = FALSE)
  bad <- !vapply(res, is.data.frame, TRUE)
  if (any(bad)) cat("  errors:", head(unique(unlist(res[bad])), 3), "\n")
  res <- do.call(rbind, res[!bad]); res$cell <- nm; draws[[nm]] <- res
  for (hn in unique(res$horizon)) {
    z <- res[res$horizon == hn, ]; ok <- is.finite(z$target) & is.finite(z$p.score.target)
    zz <- z[ok, ]; rej <- zz$p.score.target < 0.05
    summ[[length(summ) + 1L]] <- data.frame(cell = nm, horizon = hn, shared = cl$shared, V = cl$V, n = nrow(z), n.used = nrow(zz),
      H.used.med = stats::median(z$H.years), H.oracle.med = stats::median(z$H.oracle, na.rm = TRUE),
      target.mean.pctyr = 1200 * mean(zz$target), target.sd.pctyr = 1200 * stats::sd(zz$target),
      cover.score.pct = 100 * mean(!rej),
      err.set.above.pct = 100 * mean(rej & is.na(zz$near.below) & !is.na(zz$near.above)),  # wholly above, over Theta
      err.set.below.pct = 100 * mean(rej & !is.na(zz$near.below) & is.na(zz$near.above)),  # wholly below, over Theta
      err.both.pct = 100 * mean(rej & !is.na(zz$near.below) & !is.na(zz$near.above)),
      err.empty.pct = 100 * mean(rej & is.na(zz$near.below) & is.na(zz$near.above)),
      cover.wald.pct = 100 * mean(zz$p.wald.target >= 0.05, na.rm = TRUE),
      beta0.bias = mean(z$beta.0 - B0, na.rm = TRUE), beta0.mcse = stats::sd(z$beta.0, na.rm = TRUE) / sqrt(sum(is.finite(z$beta.0))),
      abe.err.mean.pctyr = 1200 * mean(z$a.be.hat - z$target, na.rm = TRUE), abe.err.med.pctyr = 1200 * stats::median(z$a.be.hat - z$target, na.rm = TRUE),
      lo.dist.med.pctyr = 1200 * stats::median(zz$target - zz$ci.lo, na.rm = TRUE),
      lo.edge.pct = 100 * mean(zz$lo.edge), hi.edge.pct = 100 * mean(zz$hi.edge), multi.pct = 100 * mean(zz$ci.pieces > 1),
      power.beta1.at0.pct = 100 * mean(z$p.score.beta1.at0 < 0.05, na.rm = TRUE),
      size.beta0.at0.pct = 100 * mean(z$p.score.beta0.at0 < 0.05, na.rm = TRUE),
      check.twin.ok = all(z$twin.ok), check.twin.b0 = max(abs(z$b0.twin - B0)), check.twin.curve = max(abs(z$twin.beta.at0 - B0), na.rm = TRUE),
      stringsAsFactors = FALSE)
    r <- summ[[length(summ)]]
    cat(sprintf("[%-17s %-7s %5.0fs] n %d/%d H %.1f | target %.2f%%/yr (sd %.2f) | cover score %.1f%% (above %.1f, below %.1f, both sides %.1f, empty %.1f) wald %.1f%% | beta(0) bias %+.4f | abe err %+.2f | lo dist %.2f | edges lo %.0f%% hi %.0f%% | power b=1@0 %.1f%% size b0@0 %.1f%% | checks %s %.1e %.1e\n",
                nm, hn, proc.time()[["elapsed"]] - t0, r$n.used, r$n, r$H.used.med, r$target.mean.pctyr, r$target.sd.pctyr,
                r$cover.score.pct, r$err.set.above.pct, r$err.set.below.pct, r$err.both.pct, r$err.empty.pct, r$cover.wald.pct, r$beta0.bias,
                r$abe.err.mean.pctyr, r$lo.dist.med.pctyr, r$lo.edge.pct, r$hi.edge.pct, r$power.beta1.at0.pct, r$size.beta0.at0.pct,
                r$check.twin.ok, r$check.twin.b0, r$check.twin.curve))
  }
}
S <- do.call(rbind, summ)
if (mode == "full") {
  write.csv(S, file.path(out.dir, "AG2b_breakeven_offtruth.csv"), row.names = FALSE)
  write.csv(do.call(rbind, draws), file.path(out.dir, "AG2b_breakeven_offtruth_draws.csv"), row.names = FALSE)
  cat("Saved AG2b outputs\n")
}
