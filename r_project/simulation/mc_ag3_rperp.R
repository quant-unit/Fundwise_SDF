######################
### Q13 (revision_plan.md, Section 8): Monte Carlo validation of the r_perp standard error.
### Design and decision rule fixed in the plan on 2026-11-29 before this script was run.
###
### Cells (6), 500 draws each, seeds 1-500, H = 12.5, reference (0, beta_hat_{U,0}):
###   the four V = 25 cells of A-G2 (Buyout calendar; alpha0 in {0, +0.5%/month} x {no shocks, 2c})
###   and two VC-shaped cells at alpha0 = 0: core_VC (no shocks) and u_vc_shared (log-sd 0.50).
### Estimator exactly as in results/pillar3_exhibits.R (A-G3): joint two-step \breve{U}_{12.5}
### fit; m_F_hat from the draw's vintage pools at the joint estimate with U-norm weights;
### r_perp_hat = alpha_hat + m_F_hat beta_hat; first-step-corrected 2D sandwich SE; fixed-b
### q = 1 critical value. Target: alpha0 + m_F_hat beta0 (the estimated combination at the truth).
### Binding R1: nominal 95% coverage >= 90% of interior draws in every cell
###   -> pass: Table 6 reports r_perp with its SE (option a); any failure: text only (option b).
### Reported: bound share, bias of r_perp_hat, marginal alpha/beta Wald coverage, median sandwich
### and curvature correlations and the share with a positive sandwich correlation, m_F_hat vs m_F(theta0).
### Run from r_project/:  LANG=en_US.UTF-8 Rscript simulation/mc_ag3_rperp.R [mode] [workers]
### mode: "full" (default) or "smoke" (2 draws per cell)
### Output: results/mc_extensions/AG3_rperp.csv (summary), AG3_rperp_draws.csv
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
cells <- list(
  V25_a0_noshock  = list(design = with.alpha(D$core_BO$design, 0),        a0 = 0),
  V25_a0_2c       = list(design = with.alpha(D$m4_shared2$design, 0),     a0 = 0),
  V25_a05_noshock = list(design = with.alpha(D$core_BO$design, 0.005),    a0 = 0.005),
  V25_a05_2c      = list(design = with.alpha(D$m4_shared2$design, 0.005), a0 = 0.005),
  VC_a0_noshock   = list(design = with.alpha(D$core_VC$design, 0),        a0 = 0),
  VC_a0_ushared   = list(design = with.alpha(D$u_vc_shared$design, 0),    a0 = 0))
stopifnot(D$u_vc_shared$design$shared.sd == 0.50, D$core_VC$design$sigma == 0.154)
m12 <- 150L; db <- 1e-3

one.draw <- function(s, cl) {
  dr <- mc.draw(cl$design, s, pub)
  ff <- mc.as.fast(dr, pub, "fund"); fv <- mc.as.fast(dr, pub, "vyp"); a0 <- cl$a0
  b0 <- fit.u.norm(ff, "MKT", 0, normalize = FALSE)$par[["MKT"]]
  A0 <- compute.A.ref(ff, m12, ref = c(MKT = b0)); Ap <- compute.A.ref(ff, m12, ref = c(MKT = b0 + db)); Am <- compute.A.ref(ff, m12, ref = c(MKT = b0 - db))
  g0 <- u.vintage.grad.hess.1d(b0, ff, 0); H0 <- mean(g0$h)
  V <- g0$V; S <- hac.bandwidth.llsw(V); b.rat <- S / V
  K <- outer(g0$vint, g0$vint, bartlett.weight, bw = S)
  crit <- stats::uniroot(function(t) fixedb.q1.pvalue(t^2, b.rat) - 0.05, c(1.5, 6))$root
  fj <- fit.u.norm(ff, "Alpha", m12, normalize = TRUE, ref = c(MKT = b0))
  aj <- fj$par[["Alpha"]]; bj <- fj$par[["MKT"]]
  elig <- sort(unique(ff$vintage[ff$group.n[ff$group] >= 2L])); ok <- as.character(fv$vintage) %in% as.character(elig)
  mF.at <- function(a, b) {
    e <- function(aa, bb) fast.unit.errors(c(MKT = bb, Alpha = aa), fv, 0); dd <- 1e-5
    Ja <- ((e(a + dd, b) - e(a - dd, b)) / (2 * dd))[ok]; Jb <- ((e(a, b + dd) - e(a, b - dd)) / (2 * dd))[ok]
    wv <- (fast.horizon.scale(c(MKT = b, Alpha = a), fv, m12) / fast.horizon.scale(c(MKT = b0), fv, m12))[ok]^2
    om <- wv * Ja^2 / sum(wv * Ja^2); sum(om * Jb / Ja)
  }
  out <- data.frame(rep = s, b0 = b0, alpha.hat = aj, beta.hat = bj, at.bound = as.numeric(fj$at.bound), crit = crit,
                    mF.hat = NA_real_, mF.true = mF.at(a0, 1), r.hat = NA_real_, r.target = NA_real_, r.se = NA_real_,
                    se.alpha = NA_real_, se.beta = NA_real_, corr.sandwich = NA_real_, corr.curvature = NA_real_)
  if (fj$at.bound) return(out)
  vv <- function(par, Aref) fast.u.vintage.vec(par, ff, m12, A.ref = Aref)$u
  d2 <- c(1e-5, 1e-4)
  g2 <- function(par, Aref) {
    fa <- function(x) vv(c(MKT = par[2], Alpha = par[1] + x), Aref); fb <- function(x) vv(c(MKT = par[2] + x, Alpha = par[1]), Aref)
    cbind((fa(d2[1]) - fa(-d2[1])) / (2 * d2[1]), (fb(d2[2]) - fb(-d2[2])) / (2 * d2[2]))
  }
  th <- c(aj, bj); G <- g2(th, A0)
  Hm <- matrix(0, 2, 2)
  for (k in 1:2) { e <- c(0, 0); e[k] <- d2[k]; Hm[, k] <- (colMeans(g2(th + e, A0)) - colMeans(g2(th - e, A0))) / (2 * d2[k]) }
  Hm <- (Hm + t(Hm)) / 2
  if (any(!is.finite(Hm)) || det(Hm) <= 0) return(out)
  Gb <- (colMeans(g2(th, Ap)) - colMeans(g2(th, Am))) / (2 * db)
  C <- G - outer(g0$g / H0, Gb); Cc <- sweep(C, 2, colMeans(C)); Om <- t(Cc) %*% K %*% Cc / V
  Hi <- solve(Hm); Vt <- Hi %*% Om %*% Hi / V
  mF <- mF.at(aj, bj); a.vec <- c(1, mF)
  out$mF.hat <- mF; out$r.hat <- aj + mF * bj; out$r.target <- a0 + mF * 1
  out$r.se <- sqrt(max(0, as.numeric(t(a.vec) %*% Vt %*% a.vec)))
  out$se.alpha <- sqrt(max(0, Vt[1, 1])); out$se.beta <- sqrt(max(0, Vt[2, 2]))
  out$corr.sandwich <- Vt[1, 2] / sqrt(Vt[1, 1] * Vt[2, 2]); out$corr.curvature <- Hi[1, 2] / sqrt(Hi[1, 1] * Hi[2, 2])
  out
}

summ <- list(); draws <- list()
for (nm in names(cells)) {
  cl <- cells[[nm]]; t0 <- proc.time()[["elapsed"]]
  res <- parallel::mclapply(seq_len(R), function(s) tryCatch(one.draw(s, cl), error = function(err) conditionMessage(err)),
                            mc.cores = workers, mc.preschedule = FALSE)
  bad <- !vapply(res, is.data.frame, TRUE)
  if (any(bad)) cat("  errors:", head(unique(unlist(res[bad])), 3), "\n")
  res <- do.call(rbind, res[!bad]); res$cell <- nm; draws[[nm]] <- res
  z <- res[res$at.bound == 0 & is.finite(res$r.se) & res$r.se > 0, ]
  cov <- function(est, tgt, se) 100 * mean(abs(est - tgt) <= z$crit * se)
  summ[[nm]] <- data.frame(cell = nm, a0.pct.mo = 100 * cl$a0, n = nrow(res), interior = nrow(z), bound.share = mean(res$at.bound),
    R1.cover.rperp = cov(z$r.hat, z$r.target, z$r.se),
    r.bias.pctyr = 1200 * mean(z$r.hat - z$r.target), r.se.med.pctyr = 1200 * stats::median(z$r.se), r.sd.pctyr = 1200 * stats::sd(z$r.hat - z$r.target),
    cover.alpha = cov(z$alpha.hat, cl$a0, z$se.alpha), cover.beta = cov(z$beta.hat, 1, z$se.beta),
    corr.sandwich.med = stats::median(z$corr.sandwich), corr.sandwich.pos.share = mean(z$corr.sandwich > 0),
    corr.curvature.med = stats::median(z$corr.curvature),
    mF.hat.med.pctmo = 100 * stats::median(z$mF.hat), mF.true.med.pctmo = 100 * stats::median(z$mF.true), stringsAsFactors = FALSE)
  r <- summ[[nm]]
  cat(sprintf("[%-16s %4.0fs] interior %d/%d | R1 r_perp coverage %.1f%% | bias %+.2f %%/yr, SE med %.2f vs SD %.2f | alpha cov %.1f%%, beta cov %.1f%% | corr sandwich med %+.2f (pos %.0f%%), curvature %+.2f | mF %.3f vs true %.3f\n",
              nm, proc.time()[["elapsed"]] - t0, r$interior, r$n, r$R1.cover.rperp, r$r.bias.pctyr, r$r.se.med.pctyr, r$r.sd.pctyr,
              r$cover.alpha, r$cover.beta, r$corr.sandwich.med, 100 * r$corr.sandwich.pos.share, r$corr.curvature.med,
              r$mF.hat.med.pctmo, r$mF.true.med.pctmo))
}
if (mode == "full") {
  S <- do.call(rbind, summ)
  write.csv(S, file.path(out.dir, "AG3_rperp.csv"), row.names = FALSE)
  write.csv(do.call(rbind, draws), file.path(out.dir, "AG3_rperp_draws.csv"), row.names = FALSE)
  pass <- S$R1.cover.rperp >= 90
  cat("\nR1 (coverage >= 90% in every cell):", paste(sprintf("%s %s", S$cell, ifelse(pass, "pass", "FAIL")), collapse = "; "), "\n")
  cat("Q13 by the fixed rule:", if (all(pass)) "option (a), r_perp with its SE in Table 6" else "option (b), point estimate in the text only", "\nSaved AG3 outputs\n")
}
