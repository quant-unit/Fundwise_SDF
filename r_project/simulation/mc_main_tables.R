######################
### Main Monte Carlo table and its supplement companions with many replications
###
### One script, one set of draws, for main Table tab:mc_three_panel and the
### supplement tables on the same designs: horse race, horizon rules, deal
### schedules, and direction of the duration match. The studies A1, G1, G3, R211
### and H-G1 introduced these estimators with 200 to 300 replications each; the
### seeds here are theirs, so their replications come first, and the script
### checks this. Definitions are unchanged:
###   L2.0, U.0, U.125 (raw), PathIV, PathCUE, NaiveIV       A1
###   Ufix  12.5 years, reference (0, beta_hat_{U,0})         G1 (Utwo.H125), H-G1 (a)
###   Uplug duration match at beta_hat_{U,0}                  G3, H-G1 (b)
###   Ualp  root in the direction of alpha at (0, 1)          H-G1 (c)
###   Ubet  root in the direction of beta at (0, 1)           H-G1 (e)
###   PathIV.matched  proxy built from the true schedule      R211
### Horizons are clipped to [5, 20] years, 12.5 if there is no root.
###
### Run from r_project/ (about four hours with 10 workers):
###   LANG=en_US.UTF-8 Rscript simulation/mc_main_tables.R [reps] [workers]
### Output: results/mc_extensions/main_tables.csv (summary); per-draw files in
###   simulation/data_out_mc/main_tables/ (one per design; a finished design is
###   read back, not rerun)
######################
suppressMessages({
  source("simulation/mc_driver.R")
  source("helper/jive_pathiv_extensions.R")
})
args <- commandArgs(TRUE)
reps <- if (length(args) >= 1L) as.integer(args[1]) else 10000L
workers <- if (length(args) >= 2L) as.integer(args[2]) else 10L
mc.dir <- "results/mc_extensions"
draw.dir <- sprintf("simulation/data_out_mc/main_tables/reps_%d", reps); dir.create(draw.dir, recursive = TRUE, showWarnings = FALSE)
pub <- mc.public.factors()
D <- mc.load.designs()

# The twelve G1 designs and the tests themselves, taken from the G1 script without running it
for (e in parse("simulation/mc_g1_feasible_unorm.R", keep.source = FALSE)) {
  if (grepl("^(draw_het_timing|b15_shared2|b15_shared2\\$theta0|specs|unorm.tests) <- ", paste(deparse(e), collapse = " "))) eval(e)
}
sched <- function(nm, inv, hold) { s <- specs[[nm]]; s$design$investment.period <- inv; s$design$max.holding.period <- hold; s$sched <- TRUE; s }
specs <- c(specs, list(core_BO_short = sched("core_BO", 3, 8), core_BO_long = sched("core_BO", 6, 14), core_VC_short = sched("core_VC", 3, 8),
  m4_shared2_short = sched("m4_shared2", 3, 8), m4_shared2_long = sched("m4_shared2", 6, 14), u_vc_shared_short = sched("u_vc_shared", 3, 8)))
stopifnot(length(specs) == 18L, is.function(unorm.tests), specs$b15_shared2$design$theta0 == 1.5)

clip.H <- function(H) if (is.finite(H)) min(20, max(5, H)) else 12.5
root.H <- function(...) tryCatch(empirical.H0.star(...)$H.star, error = function(e) NA_real_)

one <- function(s, sp) {
  tr <- sp$truth
  dr <- if (sp$het) draw_het_timing(sp$design, s, pub) else mc.draw(sp$design, s, pub)
  ff <- mc.as.fast(dr, pub, "fund"); fv <- mc.as.fast(dr, pub, "vyp")
  br <- feasible.interval(mc.domain(fv, "MKT"))
  f0 <- fit.u.norm(ff, "MKT", 0, normalize = FALSE); b0 <- f0$par[["MKT"]]
  r <- list(rep = s, L2.0 = mc.fit(MC.ESTIMATORS$L2.vyp, fv, "MKT", 0)$MKT, U.0 = b0,
            U.125 = fit.u.norm(ff, "MKT", 150, normalize = FALSE)$par[["MKT"]])
  H <- c(Ufix = 12.5, Uplug = root.H(ff, c(MKT = b0)), Ualp = root.H(ff, c(MKT = 1), param = "Alpha"), Ubet = root.H(ff, c(MKT = 1)))
  for (v in names(H)) {
    m <- as.integer(round(12 * clip.H(H[[v]])))
    f <- fit.u.norm(ff, "MKT", m, normalize = TRUE, ref = c(MKT = b0))
    tt <- if (!f$at.bound && !f0$at.bound) unorm.tests(f$par[["MKT"]], b0, tr, ff, m) else NULL
    r[[v]] <- f$par[["MKT"]]; r[[paste0(v, ".H")]] <- H[[v]]
    r[[paste0(v, ".p.wald")]] <- if (is.null(tt)) NA_real_ else tt[["p.wald.hac.c"]]
    r[[paste0(v, ".p.score")]] <- if (is.null(tt)) NA_real_ else tt[["p.scr.hac.c"]]
  }
  ar <- function(Z) as.numeric(eval.linear.ar(c(MKT = tr), fv, Z)$p < 0.05)
  Z <- build.path.instruments(fv, ref = c(MKT = 1)); Z2 <- Z[, c("const", "j_beta")]
  r$PathIV <- fit.path.iv.1d(fv, Z[, "j_beta"], br, n.grid = 101L)$beta; r$PathIV.ar <- ar(Z[, "j_beta", drop = FALSE])
  r$PathCUE <- fit.path.cue.1d(fv, Z2, br, n.grid = 101L, do.k = FALSE)$beta; r$PathCUE.ar <- ar(Z2)
  r$PathCUE.k <- as.numeric(eval.kleibergen.k.1d(tr, fv, Z2)$p < 0.05)
  iv <- mc.fit(MC.ESTIMATORS$IV, fv, "MKT", 0)
  r$NaiveIV <- if (iv$n.roots > 0) iv$MKT else NA_real_; r$NaiveIV.ar <- ar(Z[, "const", drop = FALSE])
  r$PathIV.matched <- r$PathIV.matched.ar <- NA_real_
  if (isTRUE(sp$sched)) {
    Zo <- build.path.instruments(fv, ref = c(MKT = 1), inv.years = sp$design$investment.period, hold.max = sp$design$max.holding.period)
    r$PathIV.matched <- fit.path.iv.1d(fv, Zo[, "j_beta"], br, n.grid = 101L)$beta; r$PathIV.matched.ar <- ar(Zo[, "j_beta", drop = FALSE])
  }
  as.data.frame(r)
}

# Stored replications of the earlier studies, as design, rep, then this script's column names (a missing file is skipped)
old <- function(file, cols) { if (!file.exists(file.path(mc.dir, file))) return(NULL); z <- read.csv(file.path(mc.dir, file), stringsAsFactors = FALSE); setNames(z[, c("design", "rep", cols)], c("design", "rep", names(cols))) }
stored <- list(
  G1   = old("G1_feasible_unorm_draws.csv", c(U.0 = "U.0", U.125 = "U.125", Ufix = "Utwo.H125", Ufix.p.wald = "Utwo.H125.p.wald.hac.c", Ufix.p.score = "Utwo.H125.p.scr.hac.c", PathIV = "PathIV", PathIV.ar = "PathIV.ar.rej", NaiveIV.ar = "NaiveAR.rej")),
  G3   = old("G3_plugin_H_draws.csv", c(Uplug = "Uplug", Uplug.H = "H.star", Uplug.p.score = "p.scr.hac.c")),
  R211 = old("R211_jcurve_mismatch_draws.csv", c(U.0 = "U.0", Ufix = "Utwo.125", Ufix.p.score = "Utwo.p.scr.hac.c", Uplug = "Uplug", Uplug.p.score = "Uplug.p.scr.hac.c", PathIV = "PathIV", PathIV.matched = "PathIV.oracle", PathIV.matched.ar = "PathIV.oracle.ar.rej")),
  HGc  = old("HG1_horizon_variants_draws.csv", c(Ualp = "Uc", Ualp.H = "H.c", Ualp.p.score = "Uc.p.scr.hac.c")),
  HGe  = old("HG1_horizon_variants_e_draws.csv", c(Ubet = "Ue", Ubet.H = "H.e", Ubet.p.score = "Ue.p.scr.hac.c")))
stored <- Filter(Negate(is.null), stored)
a1 <- read.csv(file.path(mc.dir, "A1_horse_race.csv"), stringsAsFactors = FALSE)
check <- function(nm, r) {
  d <- vapply(stored, function(z) { z <- z[z$design == nm & z$rep <= reps, ]; if (!nrow(z)) return(NA_real_)
    x <- r[match(z$rep, r$rep), names(z)[-(1:2)]]; max(abs(as.matrix(x) - as.matrix(z[, -(1:2)])), na.rm = TRUE) }, 0)
  # A1 kept only summaries: compare the bias over its replications
  z <- a1[a1$design == nm & a1$estimator %in% c("L2.0", "PathCUE", "NaiveIV"), ]
  if (nrow(z) && reps >= z$reps[1]) d <- c(d, A1 = max(abs(vapply(z$estimator, function(e) mean(r[[e]][r$rep <= z$reps[1]], na.rm = TRUE) - 1, 0) - z$bias)))
  paste(sprintf("%s %.0e", names(d)[!is.na(d)], d[!is.na(d)]), collapse = ", ")
}

rows <- list(); t.all <- proc.time()[["elapsed"]]
for (nm in names(specs)) {
  sp <- specs[[nm]]; t0 <- proc.time()[["elapsed"]]; f <- file.path(draw.dir, paste0(nm, ".rds"))
  if (file.exists(f)) r <- readRDS(f) else {
    r <- parallel::mclapply(seq_len(reps), function(s) tryCatch(one(s, sp), error = function(e) conditionMessage(e)), mc.cores = workers)
    bad <- !vapply(r, is.data.frame, NA); if (any(bad)) cat("  ", nm, "errors:", sum(bad), head(unique(unlist(r[bad])), 3), "\n")
    r <- do.call(rbind, r[!bad]); saveRDS(r, f)
  }
  rej <- function(col, scale = 1) if (col %in% names(r)) 100 * mean(if (scale == 1) r[[col]] < 0.05 else r[[col]], na.rm = TRUE) else NA_real_
  for (e in c("L2.0", "U.0", "U.125", "Ufix", "Uplug", "Ualp", "Ubet", "PathIV", "PathIV.matched", "PathCUE", "NaiveIV")) {
    x <- r[[e]]; err <- x[is.finite(x)] - sp$truth; H <- r[[paste0(e, ".H")]]
    if (!length(err)) next
    rows[[length(rows) + 1L]] <- data.frame(design = nm, truth = sp$truth, inv = sp$design$investment.period, hold = sp$design$max.holding.period, estimator = e,
      reps = reps, failed = reps - nrow(r), n = length(err), no.estimate = 100 * mean(!is.finite(x)), bias = mean(err), rmse = sqrt(mean(err^2)), bias.se = stats::sd(err) / sqrt(length(err)),
      score = rej(paste0(e, ".p.score")), wald = rej(paste0(e, ".p.wald")), ar = rej(paste0(e, ".ar"), 0), k = rej(paste0(e, ".k"), 0),
      H.med = if (is.null(H)) NA_real_ else stats::median(H, na.rm = TRUE), H.p10 = if (is.null(H)) NA_real_ else stats::quantile(H, 0.1, na.rm = TRUE, names = FALSE),
      H.p90 = if (is.null(H)) NA_real_ else stats::quantile(H, 0.9, na.rm = TRUE, names = FALSE), H.na = if (is.null(H)) NA_real_ else 100 * mean(!is.finite(H)))
  }
  z <- do.call(rbind, rows); z <- z[z$design == nm, ]
  cat(sprintf("[%s, %.0f s] %s\n   largest difference from stored draws: %s\n", nm, proc.time()[["elapsed"]] - t0,
              paste(sprintf("%s %+.3f/%.3f", z$estimator, z$bias, z$rmse), collapse = " | "), check(nm, r)))
}
if (reps >= 1000L) write.csv(do.call(rbind, rows), file.path(mc.dir, "main_tables.csv"), row.names = FALSE)
cat(sprintf("done in %.0f minutes\n", (proc.time()[["elapsed"]] - t.all) / 60))
