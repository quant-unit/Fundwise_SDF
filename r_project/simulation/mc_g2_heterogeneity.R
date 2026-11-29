######################
### Gate G2 (revision_plan.md, Section 2): shared shocks versus vintage heterogeneity
###
### Pure vintage heterogeneity with c_v = 0: each vintage's deals are priced
### exactly at their own beta_v. mc.draw() builds payoffs as
###   mult = exp(lG_beta0[b+1] - lG_beta0[a+1] + noise),
### so the benchmark factor is swapped for the vintage's own factor at beta_v and
### the noise draw is kept. Funds within a vintage stay conditionally independent
### (no shared shock), so any positive U level comes from heterogeneity alone.
###
### Per draw it reports, for L2, U_{v,0}, raw U_{v,12.5}, two-step \breve{U}_{v,12.5}
### and Path-IV:
###   - the estimate on the noisy draw;
###   - the noise-free pseudo-true value: the same estimator on a copy of the draw
###     with all payoff noise set to 1;
###   - two reference targets: the simple mean of beta_v over pair-eligible
###     vintages, and the J-weighted mean sum J_v^2 beta_v / sum J_v^2 (the
###     first-order U_{v,0} target, eq. heterogeneity_target), J_v = d PV_v / d beta
###     at beta_v on the noise-free vintage pools;
###   - the direct c_v = 0 test and sqrt(U_hat_0) per commitment (deal units / 15).
### Run from r_project/:
###   LANG=en_US.UTF-8 Rscript simulation/mc_g2_heterogeneity.R [mode] [workers]
### mode: "full" (4 designs), "extra" (VC calendar, beta_v SD 0.6 and 1.0), "smoke"
### Output: results/mc_extensions/G2_heterogeneity.csv, G2_heterogeneity_draws.csv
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
D   <- mc.load.designs()

beta.dotcom <- function(vint, s) setNames(ifelse(vint >= 1993 & vint <= 1997, 2, 1), vint)
beta.random <- function(vint, s) { set.seed(s + 700000L); setNames(1 + 0.3 * rnorm(length(vint)), vint) }
beta.random.sd <- function(sd) function(vint, s) { set.seed(s + 700000L); setNames(1 + sd * rnorm(length(vint)), vint) }

specs <- list(
  het_dotcom_VC = list(design = D$core_VC$design, reps = 300L, beta.fun = beta.dotcom),
  het_dotcom_BO = list(design = D$core_BO$design, reps = 300L, beta.fun = beta.dotcom),
  het_rand_VC   = list(design = D$core_VC$design, reps = 300L, beta.fun = beta.random),
  het_rand_BO   = list(design = D$core_BO$design, reps = 300L, beta.fun = beta.random)
)
if (mode == "extra") specs <- list(
  het_rand_VC_sd06 = list(design = D$core_VC$design, reps = 300L, beta.fun = beta.random.sd(0.6)),
  het_rand_VC_sd10 = list(design = D$core_VC$design, reps = 300L, beta.fun = beta.random.sd(1.0)))
if (mode == "smoke") { specs <- specs[c("het_dotcom_VC", "het_rand_BO")]; for (nm in names(specs)) specs[[nm]]$reps <- 3L }

# Re-price a draw at vintage-specific beta_v; returns the noisy and noise-free draws
reprice <- function(dr, design, beta.v) {
  cal <- pub[match(dr$dates, pub$Date), ]
  lG <- function(b) c(0, cumsum(log(1 + cal$RF + b * cal$MKT)))
  lG0 <- lG(design$theta0[["MKT"]])
  a <- dr$deals$start; b <- dr$deals$end
  bv <- beta.v[as.character(dr$deals$vintage)]
  f.new <- numeric(nrow(dr$deals))
  for (bb in unique(bv)) { i <- which(bv == bb); L <- lG(bb); f.new[i] <- L[b[i] + 1L] - L[a[i] + 1L] }
  f.old <- lG0[b + 1L] - lG0[a + 1L]
  noisy <- dr; noisy$deals$mult <- dr$deals$mult * exp(f.new - f.old)
  clean <- dr; clean$deals$mult <- exp(f.new)
  list(noisy = noisy, clean = clean)
}

fit.all <- function(dr) {
  ff <- mc.as.fast(dr, pub, "fund"); fv <- mc.as.fast(dr, pub, "vyp")
  br <- feasible.interval(mc.domain(fv, "MKT"))
  b0 <- fit.u.norm(ff, "MKT", 0, normalize = FALSE)$par[["MKT"]]
  Z <- build.path.instruments(fv, ref = c(MKT = 1))
  list(ff = ff, fv = fv, Z = Z,
       est = c(L2.0 = mc.fit(MC.ESTIMATORS$L2.vyp, fv, "MKT", 0)$MKT,
               U.0 = b0,
               U.125 = fit.u.norm(ff, "MKT", 150, normalize = FALSE)$par[["MKT"]],
               Utwo.125 = fit.u.norm(ff, "MKT", 150, normalize = TRUE, ref = c(MKT = b0))$par[["MKT"]],
               PathIV = fit.path.iv.1d(fv, Z[, "j_beta"], br, n.grid = 101L)$beta))
}

one.draw <- function(s, sp) {
  dr <- mc.draw(sp$design, s, pub)
  vint <- sort(unique(dr$deals$vintage))
  bv <- sp$beta.fun(vint, s)
  rp <- reprice(dr, sp$design, bv)
  fn <- fit.all(rp$noisy); fc <- fit.all(rp$clean)
  # Reference targets on noise-free vintage pools
  ff <- fn$ff; fvc <- fc$fv
  elig <- sort(unique(ff$vintage[ff$group.n[ff$group] >= 2L]))
  d <- 1e-4; J <- setNames(rep(NA_real_, length(fvc$vintage)), fvc$vintage)
  for (bb in unique(bv)) {
    ep <- fast.unit.errors(c(MKT = bb + d), fvc, 0); em <- fast.unit.errors(c(MKT = bb - d), fvc, 0)
    k <- which(bv[as.character(fvc$vintage)] == bb)
    J[k] <- (ep[k] - em[k]) / (2 * d)
  }
  ok <- as.character(fvc$vintage) %in% as.character(elig)
  bvu <- bv[as.character(fvc$vintage)]
  tgt.jw <- sum(J[ok]^2 * bvu[ok]) / sum(J[ok]^2)
  zj <- fc$Z[, "j_beta"]
  tgt.piv <- sum(zj * J * bvu) / sum(zj * J)
  dc <- direct.cv.diagnostics(ff, c(MKT = fn$est[["U.0"]]))
  out <- data.frame(rep = s, t(fn$est), t(setNames(fc$est, paste0(names(fc$est), ".clean"))),
                    tgt.mean.elig = mean(bv[as.character(elig)]), tgt.mean.all = mean(bv),
                    tgt.jw = tgt.jw, tgt.piv = tgt.piv,
                    mean.U = dc$mean.U, sqrtU.commit = sqrt(max(0, dc$mean.U)) / 15,
                    dc.rej.iid = as.numeric(dc$p.iid.1s < 0.05), dc.rej.hac = as.numeric(dc$p.hac.1s < 0.05),
                    share.pos = dc$share.pos)
  out
}

summ <- list(); draws <- list()
for (nm in names(specs)) {
  sp <- specs[[nm]]; t0 <- proc.time()[["elapsed"]]
  res <- parallel::mclapply(seq_len(sp$reps), function(s) tryCatch(one.draw(s, sp), error = function(e) conditionMessage(e)),
                            mc.cores = workers, mc.preschedule = FALSE)
  bad <- !vapply(res, is.data.frame, TRUE)
  if (any(bad)) cat("  errors:", unique(unlist(res[bad])), "\n")
  res <- do.call(rbind, res[!bad]); res$design <- nm; draws[[nm]] <- res
  for (e in c("L2.0", "U.0", "U.125", "Utwo.125", "PathIV")) {
    x <- res[[e]]; xc <- res[[paste0(e, ".clean")]]
    summ[[length(summ) + 1L]] <- data.frame(design = nm, estimator = e, n = sum(is.finite(x)),
      mean.est = mean(x, na.rm = TRUE), sd.est = stats::sd(x, na.rm = TRUE),
      mean.clean = mean(xc, na.rm = TRUE),
      bias.vs.clean = mean(x - xc, na.rm = TRUE),
      bias.vs.jw = mean(x - res$tgt.jw, na.rm = TRUE), rmse.vs.jw = sqrt(mean((x - res$tgt.jw)^2, na.rm = TRUE)),
      bias.vs.mean = mean(x - res$tgt.mean.elig, na.rm = TRUE), rmse.vs.mean = sqrt(mean((x - res$tgt.mean.elig)^2, na.rm = TRUE)),
      clean.minus.jw = mean(xc - res$tgt.jw, na.rm = TRUE), clean.minus.mean = mean(xc - res$tgt.mean.elig, na.rm = TRUE),
      mean.tgt.jw = mean(res$tgt.jw), mean.tgt.mean = mean(res$tgt.mean.elig), mean.tgt.piv = mean(res$tgt.piv, na.rm = TRUE),
      dc.rej.iid = 100 * mean(res$dc.rej.iid), dc.rej.hac = 100 * mean(res$dc.rej.hac),
      med.sqrtU.commit = stats::median(res$sqrtU.commit), med.share.pos = stats::median(res$share.pos),
      stringsAsFactors = FALSE)
  }
  g <- function(e, col) { z <- do.call(rbind, summ); z[[col]][z$design == nm & z$estimator == e] }
  cat(sprintf("[%-13s R=%d %3.0fs] targets: mean %.3f, J-weighted %.3f, PathIV-weighted %.3f | direct test rej iid %.1f%% hac %.1f%% | med sqrtU/commit %.3f\n",
              nm, nrow(res), proc.time()[["elapsed"]] - t0, mean(res$tgt.mean.elig), mean(res$tgt.jw), mean(res$tgt.piv, na.rm = TRUE),
              100 * mean(res$dc.rej.iid), 100 * mean(res$dc.rej.hac), stats::median(res$sqrtU.commit)))
  for (e in c("L2.0", "U.0", "U.125", "Utwo.125", "PathIV"))
    cat(sprintf("    %-9s est %.3f | noise-free %.3f | est - noisefree %+.3f | est - Jw %+.3f (rmse %.3f) | est - mean %+.3f\n",
                e, g(e, "mean.est"), g(e, "mean.clean"), g(e, "bias.vs.clean"), g(e, "bias.vs.jw"), g(e, "rmse.vs.jw"), g(e, "bias.vs.mean")))
}
suffix <- if (mode == "smoke") "_smoke" else if (mode == "extra") "_extra" else ""
write.csv(do.call(rbind, summ), file.path(out.dir, paste0("G2_heterogeneity", suffix, ".csv")), row.names = FALSE)
write.csv(do.call(rbind, draws), file.path(out.dir, paste0("G2_heterogeneity_draws", suffix, ".csv")), row.names = FALSE)
cat("Saved G2 outputs\n")
