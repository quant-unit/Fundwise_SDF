######################
### How often does the linear Path-IV moment have no root, or several?
###
### fit.path.iv.1d() returns the root nearest one and, without a sign change,
### the minimizer of the squared moment. This script replays the draws behind
### Online Supplement Table tab:mc_horse_race (same seeds and estimator as
### simulation/mc_main_tables.R), checks each estimate against the archived
### one, and counts the roots on a fine grid over the feasible interval.
###
### Run from r_project/:
###   LANG=en_US.UTF-8 Rscript simulation/mc_path_iv_roots.R [reps] [workers]
### Output: results/mc_extensions/path_iv_roots.csv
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
  if (grepl("^(draw_het_timing|b15_shared2|b15_shared2\\$theta0|specs) <- ", paste(deparse(e), collapse = " "))) eval(e)
}
designs <- c("core_BO", "core_VC", "het_time_BO", "m4_shared", "m4_shared2", "m4p_shared2", "u_vc_shared", "cal_R3b_BO", "pd_V25_2c", "pd_V100_2c")
stopifnot(all(designs %in% names(specs)))

one <- function(s, sp) {
  dr <- if (sp$het) draw_het_timing(sp$design, s, pub) else mc.draw(sp$design, s, pub)
  fv <- mc.as.fast(dr, pub, "vyp")
  br <- feasible.interval(mc.domain(fv, "MKT"))
  z <- build.path.instruments(fv, ref = c(MKT = 1))[, "j_beta"]
  fit <- fit.path.iv.1d(fv, z, br, n.grid = 101L)
  g <- vapply(seq(br[1], br[2], length.out = 401L), function(b) mean(z * fast.unit.errors(c(MKT = b), fv, 0)), 0)
  c(rep = s, beta = fit$beta, fallback = fit$fit.method != "root", n.roots = sum(diff(sign(g)) != 0))
}

out <- list()
for (nm in designs) {
  r <- as.data.frame(do.call(rbind, parallel::mclapply(seq_len(reps), one, sp = specs[[nm]], mc.cores = workers)))
  f <- file.path("simulation/data_out_mc/main_tables/reps_10000", paste0(nm, ".rds"))
  gap <- NA_real_
  if (file.exists(f)) { old <- readRDS(f); gap <- max(abs(old$PathIV[match(r$rep, old$rep)] - r$beta), na.rm = TRUE) }
  keep <- r$fallback == 0
  out[[nm]] <- data.frame(design = nm, reps = nrow(r), fallback.pct = 100 * mean(!keep), no.root.pct = 100 * mean(r$n.roots == 0), multi.root.pct = 100 * mean(r$n.roots > 1),
    bias = mean(r$beta) - 1, rmse = sqrt(mean((r$beta - 1)^2)), bias.roots.only = mean(r$beta[keep]) - 1, rmse.roots.only = sqrt(mean((r$beta[keep] - 1)^2)), max.gap.archive = gap)
  print(out[[nm]], row.names = FALSE)
}
if (reps >= 1000L) write.csv(do.call(rbind, out), "results/mc_extensions/path_iv_roots.csv", row.names = FALSE)
