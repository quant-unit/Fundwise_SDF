######################
### Duration match of the population criterion (static shared-shock designs)
###
### main Table tab:mc_three_panel evaluates the timing rule at the true loading
### in every draw. This script uses the fixed horizon at which the EXPECTED
### score of the two-step criterion vanishes at the true loading, so what bias
### remains is sampling bias. The roots integrate over deal schedules and shocks
### on the historical path (2025 sdf paper/jbes/math_review/duration.py; m is
### the number of monthly valuation dates, b.dagger the first-step limit).
### Check: the average simulated score at the true loading, with the reference
### fixed at b.dagger, is zero at m within Monte Carlo error.
###
### Run from r_project/:
###   LANG=en_US.UTF-8 Rscript simulation/mc_population_match.R [reps] [workers]
### Output: results/mc_extensions/population_match.csv
######################
suppressMessages({
  source("simulation/mc_driver.R")
  source("helper/jive_pathiv_extensions.R")
})
args <- commandArgs(TRUE)
reps <- if (length(args) >= 1L) as.integer(args[1]) else 10000L
workers <- if (length(args) >= 2L) as.integer(args[2]) else 10L
pub <- mc.public.factors()
D <- mc.load.designs()
for (e in parse("simulation/mc_g1_feasible_unorm.R", keep.source = FALSE)) {
  if (grepl("^(draw_het_timing|b15_shared2|b15_shared2\\$theta0|specs|unorm.tests) <- ", paste(deparse(e), collapse = " "))) eval(e)
}
sched <- function(nm, inv, hold) { s <- specs[[nm]]; s$design$investment.period <- inv; s$design$max.holding.period <- hold; s }
specs <- c(specs, list(m4_shared2_short = sched("m4_shared2", 3, 8), m4_shared2_long = sched("m4_shared2", 6, 14), u_vc_shared_short = sched("u_vc_shared", 3, 8)))
cells <- data.frame(
  design   = c("m4_shared2", "u_vc_shared", "m4_shared2_short", "u_vc_shared_short", "m4_shared2_long", "b15_shared2"),
  H.root   = c(12.4607, 12.5900, 8.1624, 8.0596, 15.1408, 11.1537),
  b.dagger = c(1.15561, 1.29463, 1.15733, 1.26028, 1.15187, 1.57530))

out <- list()
for (k in seq_len(nrow(cells))) {
  nm <- cells$design[k]; sp <- specs[[nm]]; tr <- sp$truth; m <- as.integer(round(12 * cells$H.root[k])); bd <- cells$b.dagger[k]
  r <- do.call(rbind, parallel::mclapply(seq_len(reps), function(s) tryCatch({
    ff <- mc.as.fast(mc.draw(sp$design, s, pub), pub, "fund")
    f0 <- fit.u.norm(ff, "MKT", 0, normalize = FALSE); b0 <- f0$par[["MKT"]]
    f <- fit.u.norm(ff, "MKT", m, normalize = TRUE, ref = c(MKT = b0))
    tt <- if (!f$at.bound && !f0$at.bound) unorm.tests(f$par[["MKT"]], b0, tr, ff, m) else NULL
    sc <- function(mm) mean(u.vintage.grad.hess.1d(tr, ff, mm, A.ref = compute.A.ref(ff, mm, ref = c(MKT = bd)))$g)
    data.frame(beta = f$par[["MKT"]], p = if (is.null(tt)) NA_real_ else tt[["p.scr.hac.c"]], score.m = sc(m), score.150 = sc(150L))
  }, error = function(e) NULL), mc.cores = workers))
  err <- r$beta - tr; se <- function(x) stats::sd(x) / sqrt(length(x))
  out[[k]] <- data.frame(design = nm, truth = tr, n = nrow(r), dates = m, H.root = cells$H.root[k], bias = mean(err), bias.se = se(err), rmse = sqrt(mean(err^2)),
    size = 100 * mean(r$p < 0.05, na.rm = TRUE), score.at.root = mean(r$score.m), score.at.root.se = se(r$score.m), score.at.150 = mean(r$score.150), score.at.150.se = se(r$score.150))
  print(out[[k]], digits = 4, row.names = FALSE)
}
if (reps >= 1000L) write.csv(do.call(rbind, out), "results/mc_extensions/population_match.csv", row.names = FALSE)
