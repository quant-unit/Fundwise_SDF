######################
### R2-11 (revision_plan.md, Section 3): Path-IV under a J-curve mismatch
###
### Path-IV's instrument z_v^J is built from a fixed reference J-curve
### (build.path.instruments: inv.years = 5, hold.max = 11.5), which is exactly the
### schedule that generates the core simulated funds. Here every vintage departs
### from that proxy in the same direction (shorter 3/8 or longer 6/14 schedules),
### and Path-IV with the paper's proxy is compared with an oracle Path-IV whose
### proxy matches the true schedule, with U_{v,0}, and with two-step
### \breve{U}_{v,12.5} (whose fixed horizon is also tuned to the 5/11.5 schedule).
### Also: two-step \breve{U} at the per-draw plug-in horizon H0* (clipped to 5-20 years).
### Run from r_project/:
###   LANG=en_US.UTF-8 Rscript simulation/mc_r211_jcurve_mismatch.R [workers]
### Output: results/mc_extensions/R211_jcurve_mismatch.csv, R211_jcurve_mismatch_draws.csv
######################
suppressMessages({
  source("simulation/mc_driver.R")
  source("helper/jive_pathiv_extensions.R")
})
args <- commandArgs(TRUE)
workers <- if (length(args) >= 1L) as.integer(args[1]) else 10L
out.dir <- "results/mc_extensions"
pub <- mc.public.factors()
D   <- mc.load.designs()

# Reuse unorm.tests() and NA.TESTS from the G1 script without running it
for (ex in parse("simulation/mc_g1_feasible_unorm.R")) {
  txt <- paste(deparse(ex), collapse = "\n")
  if (grepl("^(unorm.tests|NA.TESTS) <- ", txt)) eval(ex)
}

sched <- function(design, inv, hold) { design$investment.period <- inv; design$max.holding.period <- hold; design }
specs <- list(
  core_BO_short    = list(design = sched(D$core_BO$design, 3, 8),      reps = 300L),
  core_BO_long     = list(design = sched(D$core_BO$design, 6, 14),     reps = 300L),
  core_VC_short    = list(design = sched(D$core_VC$design, 3, 8),      reps = 300L),
  m4_shared2_short = list(design = sched(D$m4_shared2$design, 3, 8),   reps = 300L),
  m4_shared2_long  = list(design = sched(D$m4_shared2$design, 6, 14),  reps = 300L),
  u_vc_shared_short = list(design = sched(D$u_vc_shared$design, 3, 8), reps = 250L)
)

one.draw <- function(s, sp) {
  des <- sp$design
  dr <- mc.draw(des, s, pub)
  ff <- mc.as.fast(dr, pub, "fund"); fv <- mc.as.fast(dr, pub, "vyp")
  br <- feasible.interval(mc.domain(fv, "MKT"))
  b0 <- fit.u.norm(ff, "MKT", 0, normalize = FALSE)$par[["MKT"]]
  f2 <- fit.u.norm(ff, "MKT", 150, normalize = TRUE, ref = c(MKT = b0))
  tt <- if (!f2$at.bound) unorm.tests(f2$par[["MKT"]], b0, 1, ff, 150) else NULL
  if (is.null(tt)) tt <- NA.TESTS
  Zp <- build.path.instruments(fv, ref = c(MKT = 1))                                    # paper's proxy (5 / 11.5)
  Zo <- build.path.instruments(fv, ref = c(MKT = 1), inv.years = des$investment.period, # oracle proxy (true schedule)
                               hold.max = des$max.holding.period)
  piv.p <- fit.path.iv.1d(fv, Zp[, "j_beta"], br, n.grid = 101L)
  piv.o <- fit.path.iv.1d(fv, Zo[, "j_beta"], br, n.grid = 101L)
  Hs <- tryCatch(empirical.H0.star(ff, c(MKT = b0))$H.star, error = function(e) NA_real_)
  m.pl <- as.integer(round(12 * (if (is.finite(Hs)) min(20, max(5, Hs)) else 12.5)))
  fpl <- fit.u.norm(ff, "MKT", m.pl, normalize = TRUE, ref = c(MKT = b0))
  tpl <- if (!fpl$at.bound) unorm.tests(fpl$par[["MKT"]], b0, 1, ff, m.pl) else NULL
  if (is.null(tpl)) tpl <- NA.TESTS
  data.frame(rep = s, U.0 = b0, Utwo.125 = f2$par[["MKT"]],
             Uplug = fpl$par[["MKT"]], Uplug.p.wald.hac.c = tpl[["p.wald.hac.c"]], Uplug.p.scr.hac.c = tpl[["p.scr.hac.c"]],
             Utwo.p.wald.hac.c = tt[["p.wald.hac.c"]], Utwo.p.scr.hac.c = tt[["p.scr.hac.c"]],
             PathIV = piv.p$beta, PathIV.oracle = piv.o$beta,
             PathIV.ar.rej = as.numeric(eval.linear.ar(c(MKT = 1), fv, Zp[, "j_beta", drop = FALSE])$p < 0.05),
             PathIV.oracle.ar.rej = as.numeric(eval.linear.ar(c(MKT = 1), fv, Zo[, "j_beta", drop = FALSE])$p < 0.05),
             proxy.corr = stats::cor(Zp[, "j_beta"], Zo[, "j_beta"]),
             H.star = Hs)
}

rows <- list(); draws <- list()
for (nm in names(specs)) {
  sp <- specs[[nm]]; t0 <- proc.time()[["elapsed"]]
  res <- parallel::mclapply(seq_len(sp$reps), function(s) tryCatch(one.draw(s, sp), error = function(e) conditionMessage(e)),
                            mc.cores = workers, mc.preschedule = FALSE)
  bad <- !vapply(res, is.data.frame, TRUE)
  if (any(bad)) cat("  errors:", head(unique(unlist(res[bad])), 3), "\n")
  res <- do.call(rbind, res[!bad]); res$design <- nm; draws[[nm]] <- res
  st <- function(x) { e <- x[is.finite(x)] - 1; c(bias = mean(e), rmse = sqrt(mean(e^2))) }
  r <- data.frame(design = nm, inv = sp$design$investment.period, hold = sp$design$max.holding.period, n = nrow(res),
    U0.bias = st(res$U.0)[["bias"]], U0.rmse = st(res$U.0)[["rmse"]],
    Utwo.bias = st(res$Utwo.125)[["bias"]], Utwo.rmse = st(res$Utwo.125)[["rmse"]],
    Utwo.wald.c = 100 * mean(res$Utwo.p.wald.hac.c < 0.05, na.rm = TRUE),
    Utwo.scr.c = 100 * mean(res$Utwo.p.scr.hac.c < 0.05, na.rm = TRUE),
    Uplug.bias = st(res$Uplug)[["bias"]], Uplug.rmse = st(res$Uplug)[["rmse"]],
    Uplug.wald.c = 100 * mean(res$Uplug.p.wald.hac.c < 0.05, na.rm = TRUE),
    Uplug.scr.c = 100 * mean(res$Uplug.p.scr.hac.c < 0.05, na.rm = TRUE),
    PathIV.bias = st(res$PathIV)[["bias"]], PathIV.rmse = st(res$PathIV)[["rmse"]],
    PathIV.oracle.bias = st(res$PathIV.oracle)[["bias"]], PathIV.oracle.rmse = st(res$PathIV.oracle)[["rmse"]],
    PathIV.ar = 100 * mean(res$PathIV.ar.rej, na.rm = TRUE), PathIV.oracle.ar = 100 * mean(res$PathIV.oracle.ar.rej, na.rm = TRUE),
    PathIV.noroot = mean(!is.finite(res$PathIV)), proxy.corr = stats::median(res$proxy.corr),
    H.star.med = stats::median(res$H.star, na.rm = TRUE), stringsAsFactors = FALSE)
  rows[[nm]] <- r
  cat(sprintf("[%-17s %g/%g, %3.0fs] U0 %+.3f/%.3f | Ŭ12.5 %+.3f/%.3f (Wald %.1f%%, score %.1f%%) | PathIV %+.3f/%.3f (AR %.1f%%) | oracle PathIV %+.3f/%.3f (AR %.1f%%) | proxy corr %.2f | H* %.1f | U-norm plug-in H %+.3f/%.3f (Wald %.1f%%, score %.1f%%)\n",
              nm, r$inv, r$hold, proc.time()[["elapsed"]] - t0, r$U0.bias, r$U0.rmse, r$Utwo.bias, r$Utwo.rmse, r$Utwo.wald.c, r$Utwo.scr.c,
              r$PathIV.bias, r$PathIV.rmse, r$PathIV.ar, r$PathIV.oracle.bias, r$PathIV.oracle.rmse, r$PathIV.oracle.ar, r$proxy.corr, r$H.star.med,
              r$Uplug.bias, r$Uplug.rmse, r$Uplug.wald.c, r$Uplug.scr.c))
}
write.csv(do.call(rbind, rows), file.path(out.dir, "R211_jcurve_mismatch.csv"), row.names = FALSE)
write.csv(do.call(rbind, draws), file.path(out.dir, "R211_jcurve_mismatch_draws.csv"), row.names = FALSE)
cat("Saved R211 outputs\n")
