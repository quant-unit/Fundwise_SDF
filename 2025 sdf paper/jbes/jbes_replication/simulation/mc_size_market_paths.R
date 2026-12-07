######################
### Size of the two-step \breve{U}_{v,12.5} tests with many replications
###
### The G1 study uses 200 to 300 replications per design. This script runs its
### twelve designs with 10,000 each: the ten Condition-(X) designs on the
### historical factor path and the two Design A' ones on their own paths (path
### "design"). Four Buyout designs (no shock, shared 2c, persistent 2c, calendar
### shock) also run on paths resampled month by month (i.i.d., 1967-2021), a new
### one for each replication. The seeds are those of G1, so its replications are
### the first ones here; the script checks this. The summary feeds the supplement
### table table_supp_g1_size.tex (results/jbes_supp_exhibits.R).
###
### Run from r_project/:
###   LANG=en_US.UTF-8 Rscript simulation/mc_size_market_paths.R [reps] [workers]
### Output: results/mc_extensions/size_market_paths.csv (summary),
###         results/mc_extensions/size_market_paths_draws.rds (per draw)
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

# The G1 designs and tests themselves, taken from the G1 script without running it
for (e in parse("simulation/mc_g1_feasible_unorm.R", keep.source = FALSE)) {
  if (grepl("^(draw_het_timing|b15_shared2|b15_shared2\\$theta0|specs|unorm.tests) <- ", paste(deparse(e), collapse = " "))) eval(e)
}
stopifnot(length(specs) == 12L, is.function(unorm.tests), specs$b15_shared2$design$theta0 == 1.5,
          vapply(specs, function(s) s$group == "X_fails" || is.null(s$design$path), NA))
specs <- lapply(names(specs), function(nm) c(specs[[nm]], name = nm, path = if (specs[[nm]]$group == "X_fails") "design" else "historical"))
for (sp in specs) if (sp$name %in% c("core_BO", "m4_shared2", "m4p_shared2", "cal_R3b_BO")) {
  sp$path <- "resampled"
  sp$design$path <- list(resample = "iid", from = as.Date("1967-01-31"), to = as.Date("2021-12-31"))
  specs[[length(specs) + 1L]] <- sp
}

one <- function(s, sp, m = 150L) {
  dr <- if (sp$het) draw_het_timing(sp$design, s, pub) else mc.draw(sp$design, s, pub)
  ff <- mc.as.fast(dr, pub, "fund")
  f0 <- fit.u.norm(ff, "MKT", 0, normalize = FALSE); b0 <- f0$par[["MKT"]]
  f2 <- fit.u.norm(ff, "MKT", m, normalize = TRUE, ref = c(MKT = b0))
  f1 <- fit.u.norm(ff, "MKT", m, normalize = TRUE, ref = c(MKT = 1))
  t0 <- tier1.test.1d(b0, sp$truth, ff, 0, B.wild = 9L, seed = 1L)
  tt <- if (!f2$at.bound && !f0$at.bound) unorm.tests(f2$par[["MKT"]], b0, sp$truth, ff, m) else NULL
  dt <- direct.cv.diagnostics(ff, c(MKT = b0))
  data.frame(rep = s, U0 = b0, Ufix = f1$par[["MKT"]], Utwo = f2$par[["MKT"]], bound = f0$at.bound || f2$at.bound,
             p.wald.U0 = if (is.null(t0)) NA_real_ else t0[["p.wald.hac"]],
             p.wald = if (is.null(tt)) NA_real_ else tt[["p.wald.hac.c"]],
             p.score = if (is.null(tt)) NA_real_ else tt[["p.scr.hac.c"]], p.direct = dt$p.hac.1s)
}

draws <- list(); summ <- list()
for (sp in specs) {
  t0 <- proc.time()[["elapsed"]]
  r <- parallel::mclapply(seq_len(reps), function(s) tryCatch(one(s, sp), error = function(e) NULL), mc.cores = workers)
  failed <- sum(!vapply(r, is.data.frame, NA)); r <- do.call(rbind, r[vapply(r, is.data.frame, NA)])
  rej <- function(p) 100 * mean(p < 0.05, na.rm = TRUE)
  ok <- !is.na(r$p.direct) & r$p.direct >= 0.05
  summ[[length(summ) + 1L]] <- data.frame(design = sp$name, path = sp$path, truth = sp$truth, reps = reps, failed = failed, n.tested = sum(is.finite(r$p.score)),
    bias.U0 = mean(r$U0) - sp$truth, rmse.U0 = sqrt(mean((r$U0 - sp$truth)^2)), bias.Ufix = mean(r$Ufix) - sp$truth, bias.Utwo = mean(r$Utwo) - sp$truth, rmse.Utwo = sqrt(mean((r$Utwo - sp$truth)^2)),
    score = rej(r$p.score), score.se = 100 * sqrt(mean(r$p.score < 0.05, na.rm = TRUE) * mean(r$p.score >= 0.05, na.rm = TRUE) / sum(is.finite(r$p.score))),
    wald = rej(r$p.wald), wald.U0 = rej(r$p.wald.U0), direct = rej(r$p.direct), score.if.direct.passes = rej(r$p.score[ok]), n.direct.passes = sum(ok))
  draws[[length(draws) + 1L]] <- cbind(design = sp$name, path = sp$path, r)
  print(summ[[length(summ)]], digits = 3, row.names = FALSE); cat(sprintf("%.0f s\n", proc.time()[["elapsed"]] - t0))
}
draws <- do.call(rbind, draws); summ <- do.call(rbind, summ)

# The G1 replications must come out again
g1 <- read.csv("results/mc_extensions/G1_feasible_unorm_draws.csv")
for (nm in unique(draws$design)) {
  a <- g1[g1$design == nm, ]; b <- draws[draws$design == nm & draws$path != "resampled", ]
  k <- intersect(a$rep, b$rep); a <- a[match(k, a$rep), ]; b <- b[match(k, b$rep), ]
  cat(sprintf("%s: %d G1 replications, max abs difference in estimates %.1e, in p-values %.1e; score rejections G1 %.1f%%, here %.1f%%\n", nm, length(k),
              max(abs(a$Utwo.H125 - b$Utwo), abs(a$Ufix.H125 - b$Ufix), abs(a$U.0 - b$U0)),
              max(abs(a$Utwo.H125.p.scr.hac.c - b$p.score), abs(a$Utwo.H125.p.wald.hac.c - b$p.wald), abs(a$U.0.p.wald.hac - b$p.wald.U0), na.rm = TRUE),
              100 * mean(a$Utwo.H125.p.scr.hac.c < 0.05, na.rm = TRUE), 100 * mean(b$p.score < 0.05, na.rm = TRUE)))
}
if (reps >= 1000L) {
  write.csv(summ, "results/mc_extensions/size_market_paths.csv", row.names = FALSE)
  saveRDS(draws, "results/mc_extensions/size_market_paths_draws.rds", compress = "xz")
}
