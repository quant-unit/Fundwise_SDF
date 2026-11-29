######################
### Gate G3 check (revision_plan.md, Section 2): plug-in horizon vs fixed 12.5 years
### for two-step scale-normalized U. Per draw: first-step beta_hat_{U,0}, plug-in
### H0* = empirical.H0.star(beta_hat_{U,0}) (fallback 12.5 if no root; clipped to
### [5, 20] years), then two-step \breve{U} at the plug-in H, with the null-score
### and Wald tests at the truth. Same seeds and designs as mc_g1_feasible_unorm.R,
### so the fixed-12.5 comparison comes from G1_feasible_unorm_draws.csv.
### Run from r_project/:
###   LANG=en_US.UTF-8 Rscript simulation/mc_g3_plugin_H.R [workers]
### Output: results/mc_extensions/G3_plugin_H.csv, G3_plugin_H_draws.csv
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

# Reuse draw_het_timing() and unorm.tests() from the G1 script without running it
g1 <- parse("simulation/mc_g1_feasible_unorm.R")
for (ex in g1) {
  txt <- paste(deparse(ex), collapse = "\n")
  if (grepl("^(draw_het_timing|unorm.tests|NA.TESTS) <- ", txt)) eval(ex)
}

b15_shared2 <- D$m4_shared2$design; b15_shared2$theta0 <- c(MKT = 1.5)
specs <- list(
  core_BO      = list(design = D$core_BO$design,         reps = 300L, het = FALSE, truth = 1),
  core_VC      = list(design = D$core_VC$design,         reps = 300L, het = FALSE, truth = 1),
  het_time_BO  = list(design = D$core_BO$design,         reps = 300L, het = TRUE,  truth = 1),
  m7_beta2     = list(design = D$m7_beta2$design,        reps = 300L, het = FALSE, truth = 2),
  m4_shared    = list(design = D$m4_shared$design,       reps = 300L, het = FALSE, truth = 1),
  m4_shared2   = list(design = D$m4_shared2$design,      reps = 300L, het = FALSE, truth = 1),
  u_vc_shared  = list(design = D$u_vc_shared$design,     reps = 250L, het = FALSE, truth = 1),
  b15_shared2  = list(design = b15_shared2,              reps = 300L, het = FALSE, truth = 1.5),
  m4p_shared2  = list(design = D$m4p_shared2$design,     reps = 300L, het = FALSE, truth = 1),
  cal_R3b_BO   = list(design = D$optH_R3b_iid_BO$design, reps = 250L, het = FALSE, truth = 1)
)

one.draw <- function(s, sp) {
  dr <- if (sp$het) draw_het_timing(sp$design, s, pub) else mc.draw(sp$design, s, pub)
  ff <- mc.as.fast(dr, pub, "fund")
  f.u0 <- fit.u.norm(ff, "MKT", 0, normalize = FALSE)
  b0 <- f.u0$par[["MKT"]]
  Hs <- tryCatch(empirical.H0.star(ff, c(MKT = b0))$H.star, error = function(e) NA_real_)
  H.use <- if (is.finite(Hs)) min(20, max(5, Hs)) else 12.5
  m <- as.integer(round(12 * H.use))
  f2 <- fit.u.norm(ff, "MKT", m, normalize = TRUE, ref = c(MKT = b0))
  tt <- if (!f2$at.bound && !f.u0$at.bound) unorm.tests(f2$par[["MKT"]], b0, sp$truth, ff, m) else NULL
  if (is.null(tt)) tt <- NA.TESTS
  data.frame(rep = s, H.star = Hs, H.used = m / 12, Uplug = f2$par[["MKT"]], Uplug.bound = as.numeric(f2$at.bound),
             p.wald.hac.c = tt[["p.wald.hac.c"]], p.scr.hac.c = tt[["p.scr.hac.c"]])
}

g1d <- read.csv(file.path(out.dir, "G1_feasible_unorm_draws.csv"), stringsAsFactors = FALSE)
rows <- list(); draws <- list()
for (nm in names(specs)) {
  sp <- specs[[nm]]
  res <- parallel::mclapply(seq_len(sp$reps), function(s) tryCatch(one.draw(s, sp), error = function(e) NULL),
                            mc.cores = workers, mc.preschedule = FALSE)
  res <- do.call(rbind, res[!vapply(res, is.null, TRUE)]); res$design <- nm
  draws[[nm]] <- res
  fx <- g1d[g1d$design == nm, ]
  e.pl <- res$Uplug - sp$truth; e.fx <- fx$Utwo.H125 - sp$truth
  r <- data.frame(design = nm, truth = sp$truth, n = nrow(res),
    H.star.med = stats::median(res$H.star, na.rm = TRUE), H.star.p10 = stats::quantile(res$H.star, 0.1, na.rm = TRUE),
    H.star.p90 = stats::quantile(res$H.star, 0.9, na.rm = TRUE), H.star.na = mean(!is.finite(res$H.star)),
    plug.bias = mean(e.pl, na.rm = TRUE), plug.rmse = sqrt(mean(e.pl^2, na.rm = TRUE)),
    fix.bias = mean(e.fx, na.rm = TRUE), fix.rmse = sqrt(mean(e.fx^2, na.rm = TRUE)),
    plug.wald.c = 100 * mean(res$p.wald.hac.c < 0.05, na.rm = TRUE),
    fix.wald.c  = 100 * mean(fx$Utwo.H125.p.wald.hac.c < 0.05, na.rm = TRUE),
    plug.scr.c  = 100 * mean(res$p.scr.hac.c < 0.05, na.rm = TRUE),
    fix.scr.c   = 100 * mean(fx$Utwo.H125.p.scr.hac.c < 0.05, na.rm = TRUE),
    stringsAsFactors = FALSE, row.names = NULL)
  rows[[nm]] <- r
  cat(sprintf("[%-12s] H*: med %.1f (p10 %.1f, p90 %.1f, NA %.0f%%) | plug %+.3f/%.3f vs fixed %+.3f/%.3f | Wald %.1f vs %.1f | score %.1f vs %.1f\n",
              nm, r$H.star.med, r$H.star.p10, r$H.star.p90, 100 * r$H.star.na, r$plug.bias, r$plug.rmse, r$fix.bias, r$fix.rmse,
              r$plug.wald.c, r$fix.wald.c, r$plug.scr.c, r$fix.scr.c))
}
write.csv(do.call(rbind, rows), file.path(out.dir, "G3_plugin_H.csv"), row.names = FALSE)
write.csv(do.call(rbind, draws), file.path(out.dir, "G3_plugin_H_draws.csv"), row.names = FALSE)
cat("Saved G3_plugin_H.csv\n")
