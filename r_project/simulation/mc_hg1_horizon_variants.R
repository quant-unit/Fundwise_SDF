######################
### Gate H-G1 (revision_plan.md, Section 1A): choice of the plug-in horizon for
### two-step scale-normalized U.
###
### Variants (Section 1A):
###   (a) fixed 12.5 years;
###   (b) beta-based root H0*(beta_hat_{U,0}) (the G3 / R2-11 plug-in);
###   (c) timing-only root of the alpha-duration bracket at theta_ref = (0, 1),
###       pooled over vintages: empirical.H0.star(ff, c(MKT = 1), param = "Alpha");
###   (d) per-vintage alpha roots: built only if (c) fails the bias criterion
###       (run order fixed in the plan before this run).
### Exploratory, NOT pre-registered (added after (c) failed; label as post hoc):
###   (b1) one fixed-point step of (b): H1 = H0*(\breve{U} at H0*(beta_hat_{U,0})).
### Mode "full" runs (c); mode "d" runs (d) and (b1) and writes the combined table.
### (a) and (b) are read from the existing draws on the same
### seeds: G1_feasible_unorm_draws.csv (a, G1 designs), G3_plugin_H_draws.csv
### (b, G1 designs) and R211_jcurve_mismatch_draws.csv (a and b, R2-11 designs).
### Designs: the 10 (X) designs of G1/G3 and the 6 R2-11 schedule designs.
### As in G3: H clipped to [5, 20] years, fallback 12.5 if no root; the second
### step keeps the two-step reference beta_hat_{U,0}; tests at the truth.
### Pass criteria (fixed before the run): |bias| <= 0.03 in every design; among
### passing variants, lowest median RMSE ratio to (a); ties go to (c) before (d).
### Run from r_project/:
###   LANG=en_US.UTF-8 Rscript simulation/mc_hg1_horizon_variants.R [mode] [workers]
### mode: "full" (default; variant (c)), "d" (variants (d) and (b1); needs the
###       "full" draws), "e" (variant (e), the beta root at the fixed reference
###       (0, 1); needs the "full" and "d" draws), "smoke", "smoke_d" or "smoke_e"
###       (3 reps, 3 designs)
### Output: results/mc_extensions/HG1_horizon_variants.csv (summary, a/b/c),
###         HG1_horizon_variants_draws.csv (variant (c) per draw);
###         mode "d": HG1_horizon_variants_d_draws.csv and HG1_horizon_variants_all.csv
###         (summary for a, b, c, d, b1);
###         mode "e": HG1_horizon_variants_e_draws.csv and HG1_horizon_variants_six.csv
###         (summary for a, b, c, d, b1, e and Path-IV)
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

# Reuse draw_het_timing(), unorm.tests() and NA.TESTS from the G1 script without running it
for (ex in parse("simulation/mc_g1_feasible_unorm.R")) {
  txt <- paste(deparse(ex), collapse = "\n")
  if (grepl("^(draw_het_timing|unorm.tests|NA.TESTS) <- ", txt)) eval(ex)
}

b15_shared2 <- D$m4_shared2$design; b15_shared2$theta0 <- c(MKT = 1.5)
sched <- function(design, inv, hold) { design$investment.period <- inv; design$max.holding.period <- hold; design }
specs <- list(
  # G1 / G3 (X) designs, source of (a) = G1 draws, (b) = G3 draws
  core_BO      = list(design = D$core_BO$design,         reps = 300L, het = FALSE, truth = 1,   src = "G1"),
  core_VC      = list(design = D$core_VC$design,         reps = 300L, het = FALSE, truth = 1,   src = "G1"),
  het_time_BO  = list(design = D$core_BO$design,         reps = 300L, het = TRUE,  truth = 1,   src = "G1"),
  m7_beta2     = list(design = D$m7_beta2$design,        reps = 300L, het = FALSE, truth = 2,   src = "G1"),
  m4_shared    = list(design = D$m4_shared$design,       reps = 300L, het = FALSE, truth = 1,   src = "G1"),
  m4_shared2   = list(design = D$m4_shared2$design,      reps = 300L, het = FALSE, truth = 1,   src = "G1"),
  u_vc_shared  = list(design = D$u_vc_shared$design,     reps = 250L, het = FALSE, truth = 1,   src = "G1"),
  b15_shared2  = list(design = b15_shared2,              reps = 300L, het = FALSE, truth = 1.5, src = "G1"),
  m4p_shared2  = list(design = D$m4p_shared2$design,     reps = 300L, het = FALSE, truth = 1,   src = "G1"),
  cal_R3b_BO   = list(design = D$optH_R3b_iid_BO$design, reps = 250L, het = FALSE, truth = 1,   src = "G1"),
  # R2-11 schedule-mismatch designs, source of (a) and (b) = R211 draws
  core_BO_short     = list(design = sched(D$core_BO$design, 3, 8),      reps = 300L, het = FALSE, truth = 1, src = "R211"),
  core_BO_long      = list(design = sched(D$core_BO$design, 6, 14),     reps = 300L, het = FALSE, truth = 1, src = "R211"),
  core_VC_short     = list(design = sched(D$core_VC$design, 3, 8),      reps = 300L, het = FALSE, truth = 1, src = "R211"),
  m4_shared2_short  = list(design = sched(D$m4_shared2$design, 3, 8),   reps = 300L, het = FALSE, truth = 1, src = "R211"),
  m4_shared2_long   = list(design = sched(D$m4_shared2$design, 6, 14),  reps = 300L, het = FALSE, truth = 1, src = "R211"),
  u_vc_shared_short = list(design = sched(D$u_vc_shared$design, 3, 8),  reps = 250L, het = FALSE, truth = 1, src = "R211")
)
if (mode %in% c("smoke", "smoke_d", "smoke_e")) {
  specs <- specs[c("core_BO", "u_vc_shared", "m4_shared2_short")]
  for (nm in names(specs)) specs[[nm]]$reps <- 3L
}

clip.H <- function(H) if (is.finite(H)) min(20, max(5, H)) else 12.5

one.draw <- function(s, sp) {
  dr <- if (sp$het) draw_het_timing(sp$design, s, pub) else mc.draw(sp$design, s, pub)
  ff <- mc.as.fast(dr, pub, "fund")
  f.u0 <- fit.u.norm(ff, "MKT", 0, normalize = FALSE)
  b0 <- f.u0$par[["MKT"]]
  Hc <- tryCatch(empirical.H0.star(ff, c(MKT = 1), param = "Alpha")$H.star, error = function(e) NA_real_)
  m <- as.integer(round(12 * clip.H(Hc)))
  f2 <- fit.u.norm(ff, "MKT", m, normalize = TRUE, ref = c(MKT = b0))
  tt <- if (!f2$at.bound && !f.u0$at.bound) unorm.tests(f2$par[["MKT"]], b0, sp$truth, ff, m) else NULL
  if (is.null(tt)) tt <- NA.TESTS
  data.frame(rep = s, U.0 = b0, H.c = Hc, H.c.used = m / 12, Uc = f2$par[["MKT"]], Uc.bound = as.numeric(f2$at.bound),
             Uc.p.wald.hac.c = tt[["p.wald.hac.c"]], Uc.p.scr.hac.c = tt[["p.scr.hac.c"]])
}

# ---- Variant (d): per-vintage alpha roots, i.e. per-unit horizons -------------
# Scalar max.month calls go to the original helpers unchanged; a per-unit vector
# compounds unit u over min(m_u, n_u) months (same algebra as fast.unit.errors()).
fast.unit.errors.scalar <- fast.unit.errors
fast.horizon.scale.scalar <- fast.horizon.scale
per.unit.A <- function(par, fp, m.u) {
  par0 <- c(RF = 1, par); g <- fp$grids; r0 <- min(g$k0)
  L <- rep(NA_real_, nrow(fp$X) + 1L)
  L[r0:(nrow(fp$X) + 1L)] <- c(0, cumsum(log(1 + as.numeric(fp$X[r0:nrow(fp$X), names(par0), drop = FALSE] %*% par0))))
  m.u <- pmax(as.integer(m.u), 1L)
  key <- paste(fp$unit.grid, m.u); first <- which(!duplicated(key))
  A.k <- vapply(first, function(u) { k <- fp$unit.grid[u]; j <- min(m.u[u], g$n[k])
    sum(exp(L[g$k0[k] + seq_len(j)] - L[g$k0[k]])) / j }, 0)
  k.u <- fp$unit.grid
  list(A = A.k[match(key, key[first])], L = L, A1 = exp(L[g$k0[k.u] + 1L] - L[g$k0[k.u]]))
}
fast.unit.errors <- function(par, fp, max.month) {
  if (length(max.month) == 1L) return(fast.unit.errors.scalar(par, fp, max.month))
  pa <- per.unit.A(par, fp, max.month); g <- fp$grids; base <- pa$L[g$k0]
  disc <- exp(pa$L[fp$cf.row + 1L] - base[fp$unit.grid[fp$cf.unit]])
  dcf <- numeric(fp$n.units); s <- rowsum(fp$cf.val / disc, fp$cf.unit, reorder = TRUE)
  dcf[as.integer(rownames(s))] <- s[, 1]
  setNames(dcf * pa$A, fp$fund.id)
}
fast.horizon.scale <- function(par, fp, max.month) {
  if (length(max.month) == 1L) return(fast.horizon.scale.scalar(par, fp, max.month))
  pa <- per.unit.A(par, fp, max.month); setNames(pa$A / pa$A1, fp$fund.id)
}
compute.A.ref <- function(fp, max.month, ref = c(MKT = 1), loglin = FALSE) {
  if (length(max.month) == 1L && max.month == 0) return(rep(1, fp$n.units))
  if (loglin) fast.horizon.scale.loglin(ref, fp, max.month) else fast.horizon.scale(ref, fp, max.month)
}
# Two-step \breve{U} with per-unit horizons; same optimizer and bounds as fit.u.norm()
fit.unorm.mv <- function(ff, m.u, b0) {
  A.ref <- compute.A.ref(ff, m.u, ref = c(MKT = b0))
  con <- mc.domain(ff, "MKT"); br <- feasible.interval(con); par <- c(MKT = 1)
  ans <- stats::optim(par, function(p) fast.u.norm.criterion(setNames(p, "MKT"), ff, m.u, A.ref = A.ref),
                      method = "Brent", lower = br[1], upper = br[2])
  par[] <- ans$par
  list(par = par, at.bound = length(active.constraints(par, con)) > 0)
}
# Per-vintage roots of S^comp_{v,alpha}(H) - S^eff_{v,alpha} at theta_ref = (0, 1);
# pooling the same rows reproduces empirical.H0.star(ff, c(MKT = 1), param = "Alpha")
vintage.alpha.roots <- function(ff, H.grid = seq(0.5, 30, by = 0.25), d = 1e-4) {
  S.eff <- empirical.div.sensitivity(ff, c(MKT = 1), param = "Alpha")
  ok <- ff$group.n >= 2L
  rep.u <- vapply(which(ok), function(k) which(ff$group == k)[1], 0L)
  rep.u <- rep.u[order(ff$vintage[rep.u])]
  fv <- fast.subset(ff, seq_len(ff$n.units) %in% rep.u); o2 <- order(fv$vintage)
  Dm <- vapply(H.grid, function(H) { m <- as.integer(round(12 * H))
    (log(fast.horizon.scale(c(MKT = 1, Alpha = d), fv, m)[o2]) -
       log(fast.horizon.scale(c(MKT = 1, Alpha = -d), fv, m)[o2])) / (2 * d) - S.eff }, numeric(length(S.eff)))
  rt <- function(x) { ch <- which(x[-1] * x[-length(x)] <= 0)
    if (!length(ch)) NA_real_ else { i <- ch[1]; H.grid[i] - x[i] / (x[i + 1] - x[i]) * (H.grid[i + 1] - H.grid[i]) } }
  list(vint = sort(fv$vintage), H = apply(Dm, 1, rt), H.pool = rt(colMeans(Dm)))
}

one.draw.d <- function(s, sp) {
  dr <- if (sp$het) draw_het_timing(sp$design, s, pub) else mc.draw(sp$design, s, pub)
  ff <- mc.as.fast(dr, pub, "fund")
  f.u0 <- fit.u.norm(ff, "MKT", 0, normalize = FALSE)
  b0 <- f.u0$par[["MKT"]]
  # (d): per-vintage alpha roots; no root -> pooled (c) root; both clipped to [5, 20]
  vr <- vintage.alpha.roots(ff)
  H.fb <- clip.H(vr$H.pool)
  Hv <- ifelse(is.finite(vr$H), pmin(20, pmax(5, vr$H)), H.fb)
  m.u <- rep(as.integer(round(12 * H.fb)), ff$n.units)
  idx <- match(ff$vintage, vr$vint); m.u[!is.na(idx)] <- as.integer(round(12 * Hv[idx[!is.na(idx)]]))
  fd <- fit.unorm.mv(ff, m.u, b0)
  td <- if (!fd$at.bound && !f.u0$at.bound) unorm.tests(fd$par[["MKT"]], b0, sp$truth, ff, m.u) else NULL
  if (is.null(td)) td <- NA.TESTS
  # (b1), post hoc: one fixed-point step of the beta-based plug-in
  Hb <- clip.H(tryCatch(empirical.H0.star(ff, c(MKT = b0))$H.star, error = function(e) NA_real_))
  Ub <- fit.u.norm(ff, "MKT", as.integer(round(12 * Hb)), normalize = TRUE, ref = c(MKT = b0))$par[["MKT"]]
  Hb1 <- tryCatch(empirical.H0.star(ff, c(MKT = Ub))$H.star, error = function(e) NA_real_)
  m1 <- as.integer(round(12 * clip.H(Hb1)))
  f1 <- fit.u.norm(ff, "MKT", m1, normalize = TRUE, ref = c(MKT = b0))
  t1 <- if (!f1$at.bound && !f.u0$at.bound) unorm.tests(f1$par[["MKT"]], b0, sp$truth, ff, m1) else NULL
  if (is.null(t1)) t1 <- NA.TESTS
  data.frame(rep = s, U.0.d = b0, H.d.med = stats::median(Hv), H.d.min = min(Hv), H.d.max = max(Hv),
             H.d.noroot = mean(!is.finite(vr$H)), Ud = fd$par[["MKT"]], Ud.bound = as.numeric(fd$at.bound),
             Ud.p.wald.hac.c = td[["p.wald.hac.c"]], Ud.p.scr.hac.c = td[["p.scr.hac.c"]],
             Ub.check = Ub, H.b1 = Hb1, Ub1 = f1$par[["MKT"]], Ub1.bound = as.numeric(f1$at.bound),
             Ub1.p.wald.hac.c = t1[["p.wald.hac.c"]], Ub1.p.scr.hac.c = t1[["p.scr.hac.c"]])
}

if (!(mode %in% c("smoke", "smoke_d", "smoke_e"))) {
  g1d <- read.csv(file.path(out.dir, "G1_feasible_unorm_draws.csv"), stringsAsFactors = FALSE)
  g3d <- read.csv(file.path(out.dir, "G3_plugin_H_draws.csv"), stringsAsFactors = FALSE)
  r2d <- read.csv(file.path(out.dir, "R211_jcurve_mismatch_draws.csv"), stringsAsFactors = FALSE)
}

# Variant (a) and (b) draws for a design, aligned to rep
ab.draws <- function(nm, src) {
  if (src == "G1") {
    a <- g1d[g1d$design == nm, c("rep", "U.0", "Utwo.H125", "Utwo.H125.p.wald.hac.c", "Utwo.H125.p.scr.hac.c")]
    b <- g3d[g3d$design == nm, c("rep", "H.star", "Uplug", "p.wald.hac.c", "p.scr.hac.c")]
  } else {
    a <- r2d[r2d$design == nm, c("rep", "U.0", "Utwo.125", "Utwo.p.wald.hac.c", "Utwo.p.scr.hac.c")]
    b <- r2d[r2d$design == nm, c("rep", "H.star", "Uplug", "Uplug.p.wald.hac.c", "Uplug.p.scr.hac.c")]
  }
  names(a) <- c("rep", "U.0.a", "Ua", "Ua.p.wald.hac.c", "Ua.p.scr.hac.c")
  names(b) <- c("rep", "H.b", "Ub", "Ub.p.wald.hac.c", "Ub.p.scr.hac.c")
  merge(a, b, by = "rep")
}

summ <- list(); draws <- list()
for (nm in if (mode %in% c("full", "smoke")) names(specs) else character(0)) {
  sp <- specs[[nm]]; t0 <- proc.time()[["elapsed"]]
  res <- parallel::mclapply(seq_len(sp$reps), function(s) tryCatch(one.draw(s, sp), error = function(e) conditionMessage(e)),
                            mc.cores = workers, mc.preschedule = FALSE)
  bad <- !vapply(res, is.data.frame, TRUE)
  if (any(bad)) cat("  errors:", head(unique(unlist(res[bad])), 3), "\n")
  res <- do.call(rbind, res[!bad]); res$design <- nm; res$truth <- sp$truth
  draws[[nm]] <- res
  if (mode == "smoke") { print(res); next }
  ab <- ab.draws(nm, sp$src)
  x <- merge(res, ab, by = "rep")
  # Same draws: the first step must agree with the stored runs
  max.b0.diff <- max(abs(x$U.0 - x$U.0.a))
  st <- function(est, pw, ps) {
    e <- est[is.finite(est)] - sp$truth
    c(bias = mean(e), rmse = sqrt(mean(e^2)),
      wald = 100 * mean(pw < 0.05, na.rm = TRUE), score = 100 * mean(ps < 0.05, na.rm = TRUE))
  }
  va <- st(x$Ua, x$Ua.p.wald.hac.c, x$Ua.p.scr.hac.c)
  vb <- st(x$Ub, x$Ub.p.wald.hac.c, x$Ub.p.scr.hac.c)
  vc <- st(x$Uc, x$Uc.p.wald.hac.c, x$Uc.p.scr.hac.c)
  for (v in c("a", "b", "c")) {
    z <- get(paste0("v", v))
    H <- switch(v, a = rep(12.5, nrow(x)), b = x$H.b, c = x$H.c)
    summ[[length(summ) + 1L]] <- data.frame(design = nm, src = sp$src, truth = sp$truth, n = nrow(x), variant = v,
      bias = z[["bias"]], rmse = z[["rmse"]], rmse.ratio.a = z[["rmse"]] / va[["rmse"]],
      wald.c = z[["wald"]], score.c = z[["score"]],
      H.med = stats::median(H, na.rm = TRUE), H.p10 = stats::quantile(H, 0.1, na.rm = TRUE, names = FALSE),
      H.p90 = stats::quantile(H, 0.9, na.rm = TRUE, names = FALSE), H.na = mean(!is.finite(H)),
      H.clipped = if (v == "c") mean(is.finite(x$H.c) & (x$H.c < 5 | x$H.c > 20)) else NA_real_,
      max.b0.diff = max.b0.diff, stringsAsFactors = FALSE)
  }
  cat(sprintf("[%-17s %3.0fs] H(c) med %.1f [%.1f, %.1f] | (a) %+.3f/%.3f | (b) %+.3f/%.3f | (c) %+.3f/%.3f (Wald %.1f%%, score %.1f%%) | b0 diff %.1e\n",
              nm, proc.time()[["elapsed"]] - t0, stats::median(x$H.c, na.rm = TRUE),
              stats::quantile(x$H.c, 0.1, na.rm = TRUE), stats::quantile(x$H.c, 0.9, na.rm = TRUE),
              va[["bias"]], va[["rmse"]], vb[["bias"]], vb[["rmse"]], vc[["bias"]], vc[["rmse"]], vc[["wald"]], vc[["score"]], max.b0.diff))
}
if (mode == "full") {
  S <- do.call(rbind, summ)
  write.csv(S, file.path(out.dir, "HG1_horizon_variants.csv"), row.names = FALSE)
  write.csv(do.call(rbind, draws), file.path(out.dir, "HG1_horizon_variants_draws.csv"), row.names = FALSE)
  cat("\nPass criteria (|bias| <= 0.03 in every design; median RMSE ratio to (a)):\n")
  for (v in c("a", "b", "c")) {
    z <- S[S$variant == v, ]
    cat(sprintf("  (%s) max |bias| %.3f (%s) | fails in: %s | median RMSE ratio %.3f\n", v, max(abs(z$bias)),
                z$design[which.max(abs(z$bias))], paste(z$design[abs(z$bias) > 0.03], collapse = ", "),
                stats::median(z$rmse.ratio.a)))
  }
  cat("Saved HG1 outputs\n")
}

# ---- Mode "d": run (d) and (b1), then the combined table for all five variants ----
if (mode %in% c("d", "smoke_d")) {
  if (mode == "d") cd <- read.csv(file.path(out.dir, "HG1_horizon_variants_draws.csv"), stringsAsFactors = FALSE)
  dd <- list(); S <- list()
  for (nm in names(specs)) {
    sp <- specs[[nm]]; t0 <- proc.time()[["elapsed"]]
    res <- parallel::mclapply(seq_len(sp$reps), function(s) tryCatch(one.draw.d(s, sp), error = function(e) conditionMessage(e)),
                              mc.cores = workers, mc.preschedule = FALSE)
    bad <- !vapply(res, is.data.frame, TRUE)
    if (any(bad)) cat("  errors:", head(unique(unlist(res[bad])), 3), "\n")
    res <- do.call(rbind, res[!bad]); res$design <- nm; dd[[nm]] <- res
    if (mode == "smoke_d") { print(res); next }
    x <- merge(merge(ab.draws(nm, sp$src), cd[cd$design == nm, setdiff(names(cd), c("design", "truth"))], by = "rep"), res, by = "rep")
    chk <- c(b0 = max(abs(x$U.0.d - x$U.0.a)), Ub = max(abs(x$Ub.check - x$Ub), na.rm = TRUE))
    V <- list(a  = list(est = x$Ua,  w = x$Ua.p.wald.hac.c,  sc = x$Ua.p.scr.hac.c,  H = rep(12.5, nrow(x))),
              b  = list(est = x$Ub,  w = x$Ub.p.wald.hac.c,  sc = x$Ub.p.scr.hac.c,  H = x$H.b),
              c  = list(est = x$Uc,  w = x$Uc.p.wald.hac.c,  sc = x$Uc.p.scr.hac.c,  H = x$H.c),
              d  = list(est = x$Ud,  w = x$Ud.p.wald.hac.c,  sc = x$Ud.p.scr.hac.c,  H = x$H.d.med),
              b1 = list(est = x$Ub1, w = x$Ub1.p.wald.hac.c, sc = x$Ub1.p.scr.hac.c, H = x$H.b1))
    rm.a <- NA_real_
    for (v in names(V)) {
      e <- V[[v]]$est[is.finite(V[[v]]$est)] - sp$truth
      rmse <- sqrt(mean(e^2)); if (v == "a") rm.a <- rmse
      H <- V[[v]]$H
      S[[length(S) + 1L]] <- data.frame(design = nm, src = sp$src, truth = sp$truth, n = nrow(x), variant = v,
        preregistered = v != "b1", bias = mean(e), rmse = rmse, rmse.ratio.a = rmse / rm.a,
        wald.c = 100 * mean(V[[v]]$w < 0.05, na.rm = TRUE), score.c = 100 * mean(V[[v]]$sc < 0.05, na.rm = TRUE),
        H.med = stats::median(H, na.rm = TRUE), H.p10 = stats::quantile(H, 0.1, na.rm = TRUE, names = FALSE),
        H.p90 = stats::quantile(H, 0.9, na.rm = TRUE, names = FALSE), H.na = mean(!is.finite(H)),
        check.b0 = chk[["b0"]], check.Ub = chk[["Ub"]], stringsAsFactors = FALSE)
    }
    z <- do.call(rbind, S); z <- z[z$design == nm, ]
    cat(sprintf("[%-17s %3.0fs] %s | H(d) med %.1f, H(b1) med %.1f | checks %.1e %.1e\n", nm, proc.time()[["elapsed"]] - t0,
                paste(sprintf("(%s) %+.3f/%.3f", z$variant, z$bias, z$rmse), collapse = " "),
                stats::median(x$H.d.med), stats::median(x$H.b1, na.rm = TRUE), chk[["b0"]], chk[["Ub"]]))
  }
  if (mode == "d") {
    S <- do.call(rbind, S)
    write.csv(do.call(rbind, dd), file.path(out.dir, "HG1_horizon_variants_d_draws.csv"), row.names = FALSE)
    write.csv(S, file.path(out.dir, "HG1_horizon_variants_all.csv"), row.names = FALSE)
    cat("\nPass criteria (|bias| <= 0.03 in every design; median RMSE ratio to (a)). (b1) is post hoc:\n")
    for (v in c("a", "b", "c", "d", "b1")) {
      z <- S[S$variant == v, ]
      cat(sprintf("  (%-2s) max |bias| %.3f (%s) | fails in %d: %s | median RMSE ratio %.3f | max Wald %.1f%% | max score %.1f%%\n",
                  v, max(abs(z$bias)), z$design[which.max(abs(z$bias))], sum(abs(z$bias) > 0.03),
                  paste(z$design[abs(z$bias) > 0.03], collapse = ", "), stats::median(z$rmse.ratio.a), max(z$wald.c), max(z$score.c)))
    }
    cat("Saved HG1 (d) outputs\n")
  }
}

# ---- Mode "e" (added 2026-11-29 after an outside review; post hoc like (b1)) ----
# (e) beta root at the fixed reference theta_ref = (0, 1): the beta-direction
#     bracket (as in (b)) evaluated at beta = 1 instead of beta_hat_{U,0}, so the
#     horizon depends only on cash-flow timing and the public path (no feedback).
# Writes HG1_horizon_variants_e_draws.csv and HG1_horizon_variants_six.csv: all six
# variants plus Path-IV (paper's proxy; its AR rejection rate in the score.c column).
one.draw.e <- function(s, sp) {
  dr <- if (sp$het) draw_het_timing(sp$design, s, pub) else mc.draw(sp$design, s, pub)
  ff <- mc.as.fast(dr, pub, "fund")
  f.u0 <- fit.u.norm(ff, "MKT", 0, normalize = FALSE)
  b0 <- f.u0$par[["MKT"]]
  He <- tryCatch(empirical.H0.star(ff, c(MKT = 1))$H.star, error = function(e) NA_real_)
  m <- as.integer(round(12 * clip.H(He)))
  fe <- fit.u.norm(ff, "MKT", m, normalize = TRUE, ref = c(MKT = b0))
  te <- if (!fe$at.bound && !f.u0$at.bound) unorm.tests(fe$par[["MKT"]], b0, sp$truth, ff, m) else NULL
  if (is.null(te)) te <- NA.TESTS
  data.frame(rep = s, U.0.e = b0, H.e = He, Ue = fe$par[["MKT"]], Ue.bound = as.numeric(fe$at.bound),
             Ue.p.wald.hac.c = te[["p.wald.hac.c"]], Ue.p.scr.hac.c = te[["p.scr.hac.c"]])
}
if (mode %in% c("e", "smoke_e")) {
  if (mode == "e") {
    cd <- read.csv(file.path(out.dir, "HG1_horizon_variants_draws.csv"), stringsAsFactors = FALSE)
    ddr <- read.csv(file.path(out.dir, "HG1_horizon_variants_d_draws.csv"), stringsAsFactors = FALSE)
  }
  ed <- list(); S <- list()
  for (nm in names(specs)) {
    sp <- specs[[nm]]; t0 <- proc.time()[["elapsed"]]
    res <- parallel::mclapply(seq_len(sp$reps), function(s) tryCatch(one.draw.e(s, sp), error = function(e) conditionMessage(e)),
                              mc.cores = workers, mc.preschedule = FALSE)
    bad <- !vapply(res, is.data.frame, TRUE)
    if (any(bad)) cat("  errors:", head(unique(unlist(res[bad])), 3), "\n")
    res <- do.call(rbind, res[!bad]); res$design <- nm; ed[[nm]] <- res
    if (mode == "smoke_e") { print(res); next }
    piv <- if (sp$src == "G1") g1d[g1d$design == nm, c("rep", "PathIV", "PathIV.ar.rej")] else r2d[r2d$design == nm, c("rep", "PathIV", "PathIV.ar.rej")]
    x <- merge(merge(merge(merge(ab.draws(nm, sp$src), cd[cd$design == nm, setdiff(names(cd), c("design", "truth"))], by = "rep"),
                           ddr[ddr$design == nm, setdiff(names(ddr), "design")], by = "rep"), res, by = "rep"), piv, by = "rep")
    chk <- max(abs(x$U.0.e - x$U.0.a))
    V <- list(a  = list(est = x$Ua,  w = x$Ua.p.wald.hac.c,  sc = x$Ua.p.scr.hac.c,  H = rep(12.5, nrow(x))),
              b  = list(est = x$Ub,  w = x$Ub.p.wald.hac.c,  sc = x$Ub.p.scr.hac.c,  H = x$H.b),
              c  = list(est = x$Uc,  w = x$Uc.p.wald.hac.c,  sc = x$Uc.p.scr.hac.c,  H = x$H.c),
              d  = list(est = x$Ud,  w = x$Ud.p.wald.hac.c,  sc = x$Ud.p.scr.hac.c,  H = x$H.d.med),
              b1 = list(est = x$Ub1, w = x$Ub1.p.wald.hac.c, sc = x$Ub1.p.scr.hac.c, H = x$H.b1),
              e  = list(est = x$Ue,  w = x$Ue.p.wald.hac.c,  sc = x$Ue.p.scr.hac.c,  H = x$H.e),
              PathIV = list(est = x$PathIV, w = rep(NA_real_, nrow(x)), sc = ifelse(x$PathIV.ar.rej == 1, 0, 1), H = rep(NA_real_, nrow(x))))
    rm.a <- NA_real_
    for (v in names(V)) {
      e <- V[[v]]$est[is.finite(V[[v]]$est)] - sp$truth
      rmse <- sqrt(mean(e^2)); if (v == "a") rm.a <- rmse
      H <- V[[v]]$H
      S[[length(S) + 1L]] <- data.frame(design = nm, src = sp$src, truth = sp$truth, n = nrow(x), variant = v,
        preregistered = v %in% c("a", "b", "c", "d"), bias = mean(e), mcse = stats::sd(e) / sqrt(length(e)),
        rmse = rmse, rmse.ratio.a = rmse / rm.a,
        wald.c = 100 * mean(V[[v]]$w < 0.05, na.rm = TRUE), score.c = 100 * mean(V[[v]]$sc < 0.05, na.rm = TRUE),
        H.med = stats::median(H, na.rm = TRUE), H.p10 = stats::quantile(H, 0.1, na.rm = TRUE, names = FALSE),
        H.p90 = stats::quantile(H, 0.9, na.rm = TRUE, names = FALSE), check.b0 = chk, stringsAsFactors = FALSE)
    }
    z <- do.call(rbind, S); z <- z[z$design == nm, ]
    cat(sprintf("[%-17s %3.0fs] (e) H med %.1f [%.1f, %.1f] | %s | check %.1e\n", nm, proc.time()[["elapsed"]] - t0,
                stats::median(x$H.e, na.rm = TRUE), stats::quantile(x$H.e, 0.1, na.rm = TRUE), stats::quantile(x$H.e, 0.9, na.rm = TRUE),
                paste(sprintf("%s %+.3f/%.3f", z$variant, z$bias, z$rmse), collapse = " "), chk))
  }
  if (mode == "e") {
    S <- do.call(rbind, S)
    write.csv(do.call(rbind, ed), file.path(out.dir, "HG1_horizon_variants_e_draws.csv"), row.names = FALSE)
    write.csv(S, file.path(out.dir, "HG1_horizon_variants_six.csv"), row.names = FALSE)
    cat("\nAll rules (|bias| > 0.03 count; max |bias|; median RMSE ratio to (a); max score/AR size):\n")
    for (v in c("a", "b", "c", "d", "b1", "e", "PathIV")) {
      z <- S[S$variant == v, ]
      cat(sprintf("  %-6s fails %d: %s | max |bias| %.3f | median RMSE ratio %.3f | max test size %.1f%%\n", v, sum(abs(z$bias) > 0.03),
                  paste(z$design[abs(z$bias) > 0.03], collapse = ", "), max(abs(z$bias)), stats::median(z$rmse.ratio.a), max(z$score.c)))
    }
    cat("Saved HG1 (e) outputs\n")
  }
}
