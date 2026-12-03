## Review of the draft Proposition C.3 (2026-12-02). Run from r_project/:
##   LANG=en_US.UTF-8 Rscript results/exploratory/breakeven_coverage_checks.R [part]   part in {drift, cv}
## drift: Remark C.4(i) on the A-G2 cell V = 25, alpha0 = 6%/yr, beta0 = 1, no shared shock (historical path):
##        (1) exact path-conditional first-step score means m_v from the noise-free twin, sum ~ 0;
##        (2) first-order formula m_v ~ -2 alpha0 Ja^2 Fbar (1 - Fbar/F*) from vintage-pool sensitivities;
##        (3) size of the drift term (Ghat_b/Hhat_0) * partial sums of (m_v - mbar) / sqrt(V), relative to the
##            Bartlett scale of the uncorrected second-step score, across draws.
## cv:    95% two-sided quantile of the fixed-b t statistic on the Buyout calendar (S = 7) under several
##        vintage-score variance profiles.
suppressMessages({ source("simulation/mc_driver.R"); source("helper/jive_pathiv_extensions.R") })
part <- commandArgs(TRUE)[1]; out <- Sys.getenv("OUTDIR", "results/exploratory/breakeven_checks_out")
pub <- mc.public.factors(); D <- mc.load.designs()
if (part == "drift") {
  a0 <- if (length(commandArgs(TRUE)) >= 2) as.numeric(commandArgs(TRUE)[2]) else 0.005
  cat(sprintf("alpha0 = %.2f%% a year\n", 1200 * a0)); des <- D$core_BO$design; des$theta0 <- c(MKT = 1, Alpha = a0)
  des0 <- des; des0$sigma <- 0; des0$shared.sd <- 0
  m <- 150L; db <- 1e-3; R <- 100L
  one <- function(s) {
    dr <- mc.draw(des, s, pub); dr0 <- mc.draw(des0, s, pub)
    ff <- mc.as.fast(dr, pub, "fund"); ff0 <- mc.as.fast(dr0, pub, "fund"); fv0 <- mc.as.fast(dr0, pub, "vyp")
    bt <- fit.u.norm(ff0, "MKT", 0, normalize = FALSE)$par[["MKT"]]          # conditional pseudo-true first step
    g0t <- u.vintage.grad.hess.1d(bt, ff0, 0); mv <- g0t$g                      # exact m_v (twin = conditional means)
    elig <- g0t$vint; ok <- as.character(fv0$vintage) %in% as.character(elig)
    e <- function(a, b) fast.unit.errors(c(MKT = b, Alpha = a), fv0, 0); dd <- 1e-5
    Ja <- ((e(a0 + dd, 1) - e(a0 - dd, 1)) / (2 * dd))[ok]; Jb <- ((e(a0, 1 + dd) - e(a0, 1 - dd)) / (2 * dd))[ok]
    Fb <- Jb / Ja; Fs <- sum(Ja^2 * Fb^2) / sum(Ja^2 * Fb)
    mf <- -2 * a0 * Ja^2 * Fb * (1 - Fb / Fs)
    # draw: first step, G_b at the truth, uncorrected score and its Bartlett scale
    b0 <- fit.u.norm(ff, "MKT", 0, normalize = FALSE)$par[["MKT"]]
    g0 <- u.vintage.grad.hess.1d(b0, ff, 0); H0 <- mean(g0$h); V <- g0$V; S <- hac.bandwidth.llsw(V)
    K <- outer(g0$vint, g0$vint, bartlett.weight, bw = S)
    A0 <- compute.A.ref(ff, m, ref = c(MKT = b0)); Ap <- compute.A.ref(ff, m, ref = c(MKT = b0 + db)); Am <- compute.A.ref(ff, m, ref = c(MKT = b0 - db))
    gs <- function(Aref) { up <- fast.u.vintage.vec(c(MKT = 1 + 1e-4, Alpha = a0), ff, m, A.ref = Aref)$u
                           um <- fast.u.vintage.vec(c(MKT = 1 - 1e-4, Alpha = a0), ff, m, A.ref = Aref)$u; (up - um) / 2e-4 }
    sN <- gs(A0); Gb <- (mean(gs(Ap)) - mean(gs(Am))) / (2 * db)
    sc <- sN - mean(sN); lam <- as.numeric(crossprod(sc, K %*% sc)) / V
    drift <- (Gb / H0) * cumsum(mv - mean(mv)) / sqrt(V)
    data.frame(rep = s, bt = bt, sum.mv.rel = sum(mv) / sum(abs(mv)), corr.formula = cor(mv, mf), slope.formula = unname(coef(lm(mv ~ mf - 1))),
               sqrtV.Gb = sqrt(V) * Gb, drift.rel = max(abs(drift)) / sqrt(lam))
  }
  z <- do.call(rbind, parallel::mclapply(seq_len(R), function(s) tryCatch(one(s), error = function(e) NULL), mc.cores = 10))
  write.csv(z, file.path(out, sprintf("review_drift_a%g.csv", 1200 * a0)), row.names = FALSE)
  q <- function(x) sprintf("median %.3f [p10 %.3f, p90 %.3f]", median(x), quantile(x, .1), quantile(x, .9))
  cat(sprintf("draws %d | twin first step b_dagger %s (alpha0/F* predicts > 1)\n", nrow(z), q(z$bt)))
  cat(sprintf("sum m_v / sum |m_v|: %s (should be ~0)\n", q(z$sum.mv.rel)))
  cat(sprintf("corr(exact m_v, first-order formula): %s ; slope %s\n", q(z$corr.formula), q(z$slope.formula)))
  cat(sprintf("sqrt(V) Ghat_b: %s (O_p(1), centred near 0)\n", q(z$sqrtV.Gb)))
  cat(sprintf("sup_r |drift term| / Bartlett scale of s: %s\n", q(z$drift.rel)))
}
if (part == "cv") {
  set.seed(7); Rk <- 200000
  d <- read.csv("empirical/data_prepared_2026_c/preqin_cashflows_EW_North America_NAV.csv")
  d <- d[d$type == "BO" & d$Vintage <= 2010, ]; nv <- tapply(d$Fund.ID, d$Vintage, function(x) length(unique(x)))
  y <- as.integer(names(nv)); nv <- as.numeric(nv); V <- length(y); S <- ceiling(1.3 * sqrt(V))
  K <- outer(y, y, function(a, b) pmax(1 - abs(a - b) / S, 0))
  q95 <- function(lam) { Z <- matrix(rnorm(Rk * V), V) * sqrt(lam); mm <- colMeans(Z); Zc <- sweep(Z, 2, mm)
    lh <- colSums(Zc * (K %*% Zc)) / V; unname(quantile(abs(mm / sqrt(lh / V)), 0.95)) }
  prof <- list(equal = rep(1, V), inv.n = 1 / nv, inv.n.plus.shared = 1 / nv + 1 / median(nv), prop.n = nv,
               early10x = c(rep(10, 5), rep(1, V - 5)), late10x = c(rep(1, V - 5), rep(10, 5)), middle10x = { l <- rep(1, V); l[11:15] <- 10; l })
  for (k in names(prof)) cat(sprintf("%-18s 95%% quantile %.3f\n", k, q95(prof[[k]])))
  rl <- replicate(20, q95(exp(rnorm(V, 0, 1)))); cat(sprintf("lognormal(sd 1) x20  range %.3f-%.3f\n", min(rl), max(rl)))
  cat(sprintf("KV value used: %.3f\n", sqrt(stats::uniroot(function(W) fixedb.q1.pvalue(W, S / V) - 0.05, c(2, 30))$root)))
}
## uncond: Proposition C.3(a) target in the AG2b V = 100 cells (beta0 = 1.25, alpha0 = 0, paths resampled).
##   The population (averaged-over-paths) first-step root b_dagger and break-even alpha_be are found by averaging
##   the vintage scores of all R draws (Monte Carlo integration over paths and noise); coverage is the share of
##   draws in which the corrected null-score test of beta = 1 at alpha_be does not reject.
if (part == "uncond") {
  sh <- as.numeric(commandArgs(TRUE)[2]); R <- 500L; m <- 150L; db <- 1e-3; B0 <- 1.25
  des <- mc.design(setNames(rep(15L, 100), as.character(1906:2005)), theta0 = c(MKT = B0, Alpha = 0),
    sigma = 0.130, shared.sd = sh, no.deals = 15, investment.period = 5, max.holding.period = 11.5,
    t.max = as.Date("2021-12-31"), quarterly = TRUE, path = list(resample = "iid", from = "1967-01-31", to = "2021-12-31"))
  bg <- seq(1.05, 1.75, by = 0.025); ag <- seq(-1, 9, by = 0.5) / 1200
  run <- function(f) do.call(rbind, parallel::mclapply(seq_len(R), function(s) tryCatch(f(s), error = function(e) rep(NA_real_, 1)), mc.cores = 10))
  t0 <- proc.time()[["elapsed"]]
  P1 <- run(function(s) { ff <- mc.as.fast(mc.draw(des, s, pub), pub, "fund")
    vapply(bg, function(b) mean(u.vintage.grad.hess.1d(b, ff, 0)$g), 0) })
  M0 <- colMeans(P1, na.rm = TRUE); i <- which(diff(sign(M0)) != 0)[1]
  bdag <- stats::approx(M0[i:(i + 1)], bg[i:(i + 1)], xout = 0)$y
  P2 <- run(function(s) { ff <- mc.as.fast(mc.draw(des, s, pub), pub, "fund"); A <- compute.A.ref(ff, m, ref = c(MKT = bdag))
    vapply(ag, function(a) { up <- fast.u.vintage.vec(c(MKT = 1 + 1e-4, Alpha = a), ff, m, A.ref = A)$u
      um <- fast.u.vintage.vec(c(MKT = 1 - 1e-4, Alpha = a), ff, m, A.ref = A)$u; mean((up - um) / 2e-4) }, 0) })
  G <- colMeans(P2, na.rm = TRUE); j <- which(diff(sign(G)) != 0)[1]
  abe <- stats::approx(G[j:(j + 1)], ag[j:(j + 1)], xout = 0)$y
  P3 <- run(function(s) { ff <- mc.as.fast(mc.draw(des, s, pub), pub, "fund")
    b0 <- fit.u.norm(ff, "MKT", 0, normalize = FALSE)$par[["MKT"]]; g0 <- u.vintage.grad.hess.1d(b0, ff, 0); H0 <- mean(g0$h)
    V <- g0$V; S <- hac.bandwidth.llsw(V); K <- outer(g0$vint, g0$vint, bartlett.weight, bw = S)
    gs <- function(Aref) { up <- fast.u.vintage.vec(c(MKT = 1 + 1e-4, Alpha = abe), ff, m, A.ref = Aref)$u
      um <- fast.u.vintage.vec(c(MKT = 1 - 1e-4, Alpha = abe), ff, m, A.ref = Aref)$u; (up - um) / 2e-4 }
    sN <- gs(compute.A.ref(ff, m, ref = c(MKT = b0)))
    Gb <- (mean(gs(compute.A.ref(ff, m, ref = c(MKT = b0 + db)))) - mean(gs(compute.A.ref(ff, m, ref = c(MKT = b0 - db))))) / (2 * db)
    x <- sN - (Gb / H0) * g0$g; xc <- x - mean(x)
    fixedb.q1.pvalue((mean(x) / sqrt(as.numeric(crossprod(xc, K %*% xc)) / V / V))^2, S / V) })
  p <- as.numeric(P3)
  cat(sprintf("V100, beta0 = 1.25, shared sd %.3f: b_dagger %.4f | population break-even %.3f %%/yr | coverage %.1f%% (n %d) | %.0fs\n",
              sh, bdag, 1200 * abe, 100 * mean(p >= 0.05, na.rm = TRUE), sum(is.finite(p)), proc.time()[["elapsed"]] - t0))
}
## uncond_diag: for the population target found by "uncond" (passed as args), coverage of the corrected test
## under larger bandwidths and the autocorrelation of the corrected vintage scores (pooled over draws).
##   Rscript ... uncond_diag <shared sd> <b_dagger> <alpha_be in %/yr>
if (part == "uncond_diag") {
  a <- commandArgs(TRUE); sh <- as.numeric(a[2]); bdag <- as.numeric(a[3]); abe <- as.numeric(a[4]) / 1200
  R <- 500L; m <- 150L; db <- 1e-3; B0 <- 1.25
  des <- mc.design(setNames(rep(15L, 100), as.character(1906:2005)), theta0 = c(MKT = B0, Alpha = 0),
    sigma = 0.130, shared.sd = sh, no.deals = 15, investment.period = 5, max.holding.period = 11.5,
    t.max = as.Date("2021-12-31"), quarterly = TRUE, path = list(resample = "iid", from = "1967-01-31", to = "2021-12-31"))
  Ss <- c(13, 25, 50, 100)
  Z <- parallel::mclapply(seq_len(R), function(s) tryCatch({
    ff <- mc.as.fast(mc.draw(des, s, pub), pub, "fund")
    b0 <- fit.u.norm(ff, "MKT", 0, normalize = FALSE)$par[["MKT"]]; g0 <- u.vintage.grad.hess.1d(b0, ff, 0); H0 <- mean(g0$h); V <- g0$V
    gs <- function(Aref) { up <- fast.u.vintage.vec(c(MKT = 1 + 1e-4, Alpha = abe), ff, m, A.ref = Aref)$u
      um <- fast.u.vintage.vec(c(MKT = 1 - 1e-4, Alpha = abe), ff, m, A.ref = Aref)$u; (up - um) / 2e-4 }
    sN <- gs(compute.A.ref(ff, m, ref = c(MKT = b0)))
    Gb <- (mean(gs(compute.A.ref(ff, m, ref = c(MKT = b0 + db)))) - mean(gs(compute.A.ref(ff, m, ref = c(MKT = b0 - db))))) / (2 * db)
    x <- sN - (Gb / H0) * g0$g; xc <- x - mean(x)
    p <- vapply(Ss, function(S) { K <- outer(g0$vint, g0$vint, bartlett.weight, bw = S)
      fixedb.q1.pvalue((mean(x) / sqrt(as.numeric(crossprod(xc, K %*% xc)) / V / V))^2, min(1, S / V)) }, 0)
    list(p = p, x = x)
  }, error = function(e) NULL), mc.cores = 10)
  Z <- Filter(Negate(is.null), Z)
  P <- do.call(rbind, lapply(Z, `[[`, "p"))
  cat(sprintf("shared sd %.3f, alpha_be %.3f %%/yr: coverage by bandwidth S = %s: %s\n", sh, 1200 * abe, paste(Ss, collapse = "/"),
              paste(sprintf("%.1f%%", 100 * colMeans(P >= 0.05)), collapse = " / ")))
  X <- do.call(cbind, lapply(Z, `[[`, "x")); X <- sweep(X, 2, colMeans(X))
  ac <- vapply(c(1, 2, 5, 10, 15, 20, 25), function(k) mean(colSums(X[1:(nrow(X) - k), ] * X[(1 + k):nrow(X), ]) / colSums(X^2)), 0)
  cat(sprintf("  autocorrelation of corrected vintage scores at lags 1/2/5/10/15/20/25: %s\n", paste(sprintf("%.2f", ac), collapse = " / ")))
}
## uncond_diag2: is the under-coverage a centering (bias) or a variance problem? For each draw at (alpha_be, 1):
## t-statistics of (i) the corrected score (feasible), (ii) the oracle score with the population reference b_dagger
## and no correction; one-sided rejection shares; mean and sd of t; mean of sqrt(V) * score mean across draws.
if (part == "uncond_diag2") {
  a <- commandArgs(TRUE); sh <- as.numeric(a[2]); bdag <- as.numeric(a[3]); abe <- as.numeric(a[4]) / 1200
  R <- 500L; m <- 150L; db <- 1e-3; B0 <- 1.25
  des <- mc.design(setNames(rep(15L, 100), as.character(1906:2005)), theta0 = c(MKT = B0, Alpha = 0),
    sigma = 0.130, shared.sd = sh, no.deals = 15, investment.period = 5, max.holding.period = 11.5,
    t.max = as.Date("2021-12-31"), quarterly = TRUE, path = list(resample = "iid", from = "1967-01-31", to = "2021-12-31"))
  Z <- do.call(rbind, parallel::mclapply(seq_len(R), function(s) tryCatch({
    ff <- mc.as.fast(mc.draw(des, s, pub), pub, "fund")
    b0 <- fit.u.norm(ff, "MKT", 0, normalize = FALSE)$par[["MKT"]]; g0 <- u.vintage.grad.hess.1d(b0, ff, 0); H0 <- mean(g0$h); V <- g0$V
    S <- hac.bandwidth.llsw(V); K <- outer(g0$vint, g0$vint, bartlett.weight, bw = S)
    gs <- function(Aref) { up <- fast.u.vintage.vec(c(MKT = 1 + 1e-4, Alpha = abe), ff, m, A.ref = Aref)$u
      um <- fast.u.vintage.vec(c(MKT = 1 - 1e-4, Alpha = abe), ff, m, A.ref = Aref)$u; (up - um) / 2e-4 }
    tt <- function(x) { xc <- x - mean(x); mean(x) / sqrt(as.numeric(crossprod(xc, K %*% xc)) / V / V) }
    sN <- gs(compute.A.ref(ff, m, ref = c(MKT = b0)))
    Gb <- (mean(gs(compute.A.ref(ff, m, ref = c(MKT = b0 + db)))) - mean(gs(compute.A.ref(ff, m, ref = c(MKT = b0 - db))))) / (2 * db)
    so <- gs(compute.A.ref(ff, m, ref = c(MKT = bdag)))
    c(t.corr = tt(sN - (Gb / H0) * g0$g), t.oracle = tt(so), m.oracle = sqrt(V) * mean(so), sd.oracle = sd(so), b0 = b0)
  }, error = function(e) rep(NA_real_, 5)), mc.cores = 10))
  cv <- sqrt(stats::uniroot(function(W) fixedb.q1.pvalue(W, 13 / 100) - 0.05, c(2, 30))$root)
  for (k in c("t.corr", "t.oracle")) { t <- Z[, k]; t <- t[is.finite(t)]
    cat(sprintf("%-9s mean %+.3f sd %.3f | reject %.1f%% (upper %.1f%%, lower %.1f%%), crit %.3f\n", k, mean(t), sd(t), 100 * mean(abs(t) > cv), 100 * mean(t > cv), 100 * mean(t < -cv), cv)) }
  mo <- Z[, "m.oracle"]; cat(sprintf("sqrt(V) x oracle score mean: mean %.4f, sd %.4f (centering ratio %.3f) | first step b0 mean %.4f vs b_dagger %.4f\n",
    mean(mo, na.rm = TRUE), sd(mo, na.rm = TRUE), mean(mo, na.rm = TRUE) / sd(mo, na.rm = TRUE), mean(Z[, "b0"], na.rm = TRUE), bdag))
}
