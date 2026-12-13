######################
### What the break-even score set covers (Online Supplement Proposition prop:breakeven_coverage).
### mode "restricted": the truth is (alpha0, 1); rejection rate of the null-score test of (alpha0, 1), i.e. the
###   non-coverage of the true abnormal return under a unit loading, for three statistics:
###     corr    the paper's first-step-corrected score, reference (0, beta_hat_{U,0})   [= A-G2 p.score.a0, checked]
###     uncorr  the same second-step score without the correction term
###     nullref no first step; scale reference fixed at the hypothesized point (alpha0, 1)
###   Cells and seeds of simulation/mc_ag2_pillar3.R (H = 12.5).
### mode "averaged": beta0 = 1.25, alpha0 = 0, V = 100 resampled paths (the AG2b cells). The population
###   (averaged-over-paths) first-step root b_dagger and break-even alpha_be are found by averaging the vintage
###   scores of 2,000 separate target draws (seeds 10001-12000, reported with their Monte Carlo error); coverage of
###   alpha_be by the corrected test is then evaluated on draws 1-500, with lower-tail (set above the target)
###   and upper-tail (set below the target) misses.
### Run from r_project/:  LANG=en_US.UTF-8 Rscript simulation/mc_breakeven_targets.R [mode] [workers]
### Output: results/mc_extensions/BT_restricted_target.csv (+ _draws.csv), BT_breakeven_averaged.csv, BT_breakeven_endpoints.csv (+ _draws.csv)
######################
suppressMessages({ source("simulation/mc_driver.R"); source("helper/jive_pathiv_extensions.R") })
args <- commandArgs(TRUE); mode <- if (length(args) >= 1) args[1] else "all"
workers <- if (length(args) >= 2) as.integer(args[2]) else 10L
out.dir <- "results/mc_extensions"; pub <- mc.public.factors(); D <- mc.load.designs()
m <- 150L; db <- 1e-3
gA <- function(beta, a, ff, A.ref, d = 1e-4) {
  up <- fast.u.vintage.vec(c(MKT = beta + d, Alpha = a), ff, m, A.ref = A.ref)
  um <- fast.u.vintage.vec(c(MKT = beta - d, Alpha = a), ff, m, A.ref = A.ref)
  if (is.null(up) || is.null(um)) return(NULL); (up$u - um$u) / (2 * d)
}
tstat <- function(x, K, V) { xc <- x - mean(x); mean(x) / sqrt(max(1e-18, as.numeric(crossprod(xc, K %*% xc)) / V) / V) }
first.step <- function(ff) {
  b0 <- fit.u.norm(ff, "MKT", 0, normalize = FALSE)$par[["MKT"]]; g0 <- u.vintage.grad.hess.1d(b0, ff, 0)
  V <- g0$V; S <- hac.bandwidth.llsw(V)
  list(b0 = b0, g0 = g0, H0 = mean(g0$h), V = V, S = S, b.rat = S / V, K = outer(g0$vint, g0$vint, bartlett.weight, bw = S))
}
corr.score <- function(ff, fs, a) {
  sc <- gA(1, a, ff, compute.A.ref(ff, m, ref = c(MKT = fs$b0)))
  Gb <- (mean(gA(1, a, ff, compute.A.ref(ff, m, ref = c(MKT = fs$b0 + db)))) - mean(gA(1, a, ff, compute.A.ref(ff, m, ref = c(MKT = fs$b0 - db))))) / (2 * db)
  list(corr = sc - (Gb / fs$H0) * fs$g0$g, uncorr = sc)
}
pv <- function(t, b.rat) fixedb.q1.pvalue(t^2, b.rat)

if (mode %in% c("all", "restricted")) {
  with.alpha <- function(des, a0) { des$theta0 <- c(MKT = 1, Alpha = a0); des }
  des.V100 <- function(a0, sh) mc.design(setNames(rep(15L, 100), as.character(1906:2005)), theta0 = c(MKT = 1, Alpha = a0),
    sigma = 0.130, shared.sd = sh, no.deals = 15, investment.period = 5, max.holding.period = 11.5,
    t.max = as.Date("2021-12-31"), quarterly = TRUE, path = list(resample = "iid", from = "1967-01-31", to = "2021-12-31"))
  cells <- list(
    V25_a0_noshock  = list(design = with.alpha(D$core_BO$design, 0),        a0 = 0,     shared = 0,     V = 25),
    V25_a0_2c       = list(design = with.alpha(D$m4_shared2$design, 0),     a0 = 0,     shared = 0.306, V = 25),
    V25_a05_noshock = list(design = with.alpha(D$core_BO$design, 0.005),    a0 = 0.005, shared = 0,     V = 25),
    V25_a05_2c      = list(design = with.alpha(D$m4_shared2$design, 0.005), a0 = 0.005, shared = 0.306, V = 25),
    V100_a05_noshock= list(design = des.V100(0.005, 0),     a0 = 0.005, shared = 0,     V = 100),
    V100_a05_2c     = list(design = des.V100(0.005, 0.306), a0 = 0.005, shared = 0.306, V = 100))
  draws <- list(); summ <- list()
  for (nm in names(cells)) { cl <- cells[[nm]]
    z <- do.call(rbind, parallel::mclapply(seq_len(500L), function(s) tryCatch({
      ff <- mc.as.fast(mc.draw(cl$design, s, pub), pub, "fund"); fs <- first.step(ff); cs <- corr.score(ff, fs, cl$a0)
      sn <- gA(1, cl$a0, ff, compute.A.ref(ff, m, ref = c(MKT = 1, Alpha = cl$a0)))
      data.frame(cell = nm, rep = s, p.corr = pv(tstat(cs$corr, fs$K, fs$V), fs$b.rat), p.uncorr = pv(tstat(cs$uncorr, fs$K, fs$V), fs$b.rat),
                 p.nullref = pv(tstat(sn, fs$K, fs$V), fs$b.rat))
    }, error = function(e) NULL), mc.cores = workers))
    draws[[nm]] <- z
    summ[[nm]] <- data.frame(cell = nm, V = cl$V, a0.pctyr = 1200 * cl$a0, shared = cl$shared, n = nrow(z),
      rej.corr = 100 * mean(z$p.corr < .05), rej.uncorr = 100 * mean(z$p.uncorr < .05), rej.nullref = 100 * mean(z$p.nullref < .05))
    cat(sprintf("%-16s n %d | rejection: corr %.1f%% uncorr %.1f%% nullref %.1f%%\n", nm, nrow(z), summ[[nm]]$rej.corr, summ[[nm]]$rej.uncorr, summ[[nm]]$rej.nullref))
  }
  dd <- do.call(rbind, draws)
  ag <- read.csv(file.path(out.dir, "AG2_pillar3_draws.csv")); ag <- ag[ag$horizon == "H125", c("cell", "rep", "p.score.a0")]
  mm <- merge(dd, ag, by = c("cell", "rep")); chk <- max(abs(mm$p.corr - mm$p.score.a0))
  cat(sprintf("check vs A-G2 (corrected statistic at alpha0): %d draws, max |diff| %.1e\n", nrow(mm), chk)); stopifnot(chk < 1e-8)
  write.csv(do.call(rbind, summ), file.path(out.dir, "BT_restricted_target.csv"), row.names = FALSE)
  write.csv(dd, file.path(out.dir, "BT_restricted_target_draws.csv"), row.names = FALSE)
}

if (mode %in% c("all", "averaged")) {
  R <- 500L; R.target <- 2000L; B0 <- 1.25; res <- list()
  for (sh in c(0, 0.306)) {
    des <- mc.design(setNames(rep(15L, 100), as.character(1906:2005)), theta0 = c(MKT = B0, Alpha = 0),
      sigma = 0.130, shared.sd = sh, no.deals = 15, investment.period = 5, max.holding.period = 11.5,
      t.max = as.Date("2021-12-31"), quarterly = TRUE, path = list(resample = "iid", from = "1967-01-31", to = "2021-12-31"))
    run <- function(f, seeds) do.call(rbind, parallel::mclapply(seeds, function(s) tryCatch(f(s), error = function(e) NA_real_), mc.cores = workers))
    bg <- seq(1.05, 1.75, by = 0.025); ag <- seq(-1, 9, by = 0.5) / 1200
    target.seeds <- 10000L + seq_len(R.target)
    M0.d <- run(function(s) { ff <- mc.as.fast(mc.draw(des, s, pub), pub, "fund")
      vapply(bg, function(b) mean(u.vintage.grad.hess.1d(b, ff, 0)$g), 0) }, target.seeds)
    M0 <- colMeans(M0.d, na.rm = TRUE)
    i <- which(diff(sign(M0)) != 0)[1]; bdag <- stats::approx(M0[i:(i + 1)], bg[i:(i + 1)], xout = 0)$y
    G.d <- run(function(s) { ff <- mc.as.fast(mc.draw(des, s, pub), pub, "fund"); A <- compute.A.ref(ff, m, ref = c(MKT = bdag))
      vapply(ag, function(a) mean(gA(1, a, ff, A)), 0) }, target.seeds)
    G <- colMeans(G.d, na.rm = TRUE)
    j <- which(diff(sign(G)) != 0)[1]; abe <- stats::approx(G[j:(j + 1)], ag[j:(j + 1)], xout = 0)$y
    # Monte Carlo standard error of the target: spread of the draws' scores at the root over the local slope, with
    # the first-step root estimated from the same draws (joint influence G_j - (G_b / H_0) F_j)
    slope <- (G[j + 1] - G[j]) / (ag[j + 1] - ag[j]); H0.t <- (M0[i + 1] - M0[i]) / (bg[i + 1] - bg[i])
    at.root <- run(function(s) { ff <- mc.as.fast(mc.draw(des, s, pub), pub, "fund")
      g <- function(b) mean(gA(1, abe, ff, compute.A.ref(ff, m, ref = c(MKT = b))))
      c(G = g(bdag), Gb = (g(bdag + db) - g(bdag - db)) / (2 * db), F = mean(u.vintage.grad.hess.1d(bdag, ff, 0)$g)) }, target.seeds)
    infl <- at.root[, 1] - mean(at.root[, 2], na.rm = TRUE) / H0.t * at.root[, 3]
    abe.se <- stats::sd(infl, na.rm = TRUE) / sqrt(sum(is.finite(infl))) / abs(slope)
    xx <- run(function(s) { ff <- mc.as.fast(mc.draw(des, s, pub), pub, "fund"); fs <- first.step(ff)
      cs <- corr.score(ff, fs, abe)$corr; c(tstat(cs, fs$K, fs$V), mean(cs)) }, seq_len(R))
    tt <- xx[, 1]; num <- xx[is.finite(tt), 2]
    crit <- sqrt(stats::uniroot(function(W) fixedb.q1.pvalue(W, hac.bandwidth.llsw(100) / 100) - 0.05, c(2, 30))$root)
    tt <- tt[is.finite(tt)]
    res[[length(res) + 1]] <- data.frame(V = 100, beta0 = B0, alpha0 = 0, shared = sh, n = length(tt), n.target = R.target, b.dagger = bdag, alpha.be.pctyr = 1200 * abe, alpha.be.se.pctyr = 1200 * abe.se,
      numerator.mean.sd = mean(num) / stats::sd(num),
      cover.pct = 100 * mean(abs(tt) <= crit), miss.lower.pct = 100 * mean(tt < -crit), miss.upper.pct = 100 * mean(tt > crit), mean.t = mean(tt))
    cat(sprintf("averaged target, shared %.3f: b_dagger %.4f, alpha_be %.3f (MC se %.3f) %%/yr | coverage %.1f%% (lower-tail %.1f%%, upper-tail %.1f%%), mean t %+.2f\n",
                sh, bdag, 1200 * abe, 1200 * abe.se, tail(res, 1)[[1]]$cover.pct, tail(res, 1)[[1]]$miss.lower.pct, tail(res, 1)[[1]]$miss.upper.pct, mean(tt)))
  }
  write.csv(do.call(rbind, res), file.path(out.dir, "BT_breakeven_averaged.csv"), row.names = FALSE)
}

### mode "endpoints": where the inverted sets of the "averaged" cells lie. A rejection at the target gives point
###   non-coverage but not the location of a possibly disconnected set, so for every draw that rejects the averaged
###   target the corrected test is evaluated over Theta (|alpha| <= 24% a year, endpoints included), outward from the target on a
###   0.25-point grid and, on a side where nothing is accepted, again on a 0.05-point grid. Same draws, first steps,
###   statistic and critical value as mode "averaged" (checked: coverage and tail counts reproduce).
###   Output: results/mc_extensions/BT_breakeven_endpoints.csv (+ _draws.csv)
if (mode %in% c("all", "endpoints")) {
  avg <- read.csv(file.path(out.dir, "BT_breakeven_averaged.csv"))
  crit <- sqrt(stats::uniroot(function(W) fixedb.q1.pvalue(W, hac.bandwidth.llsw(100) / 100) - 0.05, c(2, 30))$root)
  a.max <- 24 / 1200; coarse <- 0.25 / 1200; fine <- 0.05 / 1200
  ends <- list(); dd <- list()
  for (k in seq_len(nrow(avg))) {
    sh <- avg$shared[k]; abe <- avg$alpha.be.pctyr[k] / 1200
    des <- mc.design(setNames(rep(15L, 100), as.character(1906:2005)), theta0 = c(MKT = avg$beta0[k], Alpha = 0),
      sigma = 0.130, shared.sd = sh, no.deals = 15, investment.period = 5, max.holding.period = 11.5,
      t.max = as.Date("2021-12-31"), quarterly = TRUE, path = list(resample = "iid", from = "1967-01-31", to = "2021-12-31"))
    z <- do.call(rbind, parallel::mclapply(seq_len(500L), function(s) tryCatch({
      ff <- mc.as.fast(mc.draw(des, s, pub), pub, "fund"); fs <- first.step(ff)
      A0 <- compute.A.ref(ff, m, ref = c(MKT = fs$b0))
      Ap <- compute.A.ref(ff, m, ref = c(MKT = fs$b0 + db)); Am <- compute.A.ref(ff, m, ref = c(MKT = fs$b0 - db))
      tq <- function(a) { s0 <- gA(1, a, ff, A0); sp <- gA(1, a, ff, Ap); sm <- gA(1, a, ff, Am)
        if (is.null(s0) || is.null(sp) || is.null(sm)) return(NA_real_)
        Gb <- (mean(sp) - mean(sm)) / (2 * db); tstat(s0 - (Gb / fs$H0) * fs$g0$g, fs$K, fs$V) }
      first.acc <- function(from, to, by) { for (a in unique(c(seq(from, to, by = by), to))) { t <- tq(a); if (is.finite(t) && abs(t) <= crit) return(a) }; NA_real_ }
      t0 <- tq(abe); rej <- is.finite(t0) && abs(t0) > crit; lo <- hi <- NA_real_
      if (rej) {                                       # nearest accepted value below and above the target
        lo <- first.acc(abe - coarse, -a.max, -coarse); if (is.na(lo)) lo <- first.acc(abe - fine, -a.max, -fine)
        hi <- first.acc(abe + coarse, a.max, coarse);   if (is.na(hi)) hi <- first.acc(abe + fine, a.max, fine)
      }
      data.frame(shared = sh, rep = s, t.target = t0, reject = rej, nearest.acc.below.pctyr = 1200 * lo, nearest.acc.above.pctyr = 1200 * hi)
    }, error = function(e) NULL), mc.cores = workers))
    z$class <- ifelse(!z$reject, "covers", ifelse(is.na(z$nearest.acc.below.pctyr) & !is.na(z$nearest.acc.above.pctyr), "wholly above",
               ifelse(is.na(z$nearest.acc.above.pctyr) & !is.na(z$nearest.acc.below.pctyr), "wholly below",
               ifelse(is.na(z$nearest.acc.below.pctyr), "empty", "both sides"))))
    tt <- z$t.target[is.finite(z$t.target)]
    chk <- c(100 * mean(abs(tt) <= crit) - avg$cover.pct[k], 100 * mean(tt < -crit) - avg$miss.lower.pct[k], 100 * mean(tt > crit) - avg$miss.upper.pct[k])
    cat(sprintf("shared %.3f: n %d | check vs mode averaged (coverage, lower, upper): %s\n", sh, nrow(z), paste(sprintf("%+.2f", chk), collapse = " ")))
    stopifnot(all(abs(chk) < 1e-9))
    ends[[k]] <- data.frame(V = 100, beta0 = avg$beta0[k], shared = sh, n = nrow(z), alpha.be.pctyr = 1200 * abe,
      cover.pct = 100 * mean(z$class == "covers"), lower.tail.pct = 100 * mean(z$reject & z$t.target < -crit),
      upper.tail.pct = 100 * mean(z$reject & z$t.target > crit), set.above.pct = 100 * mean(z$class == "wholly above"),
      set.below.pct = 100 * mean(z$class == "wholly below"), both.sides.pct = 100 * mean(z$class == "both sides"),
      empty.pct = 100 * mean(z$class == "empty"))
    print(ends[[k]], row.names = FALSE); print(table(z$class, sign(z$t.target)))
    dd[[k]] <- z
  }
  write.csv(do.call(rbind, ends), file.path(out.dir, "BT_breakeven_endpoints.csv"), row.names = FALSE)
  write.csv(do.call(rbind, dd), file.path(out.dir, "BT_breakeven_endpoints_draws.csv"), row.names = FALSE)
}
cat("done\n")
