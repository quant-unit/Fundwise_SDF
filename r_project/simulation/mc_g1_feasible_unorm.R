######################
### Gate G1 (revision_plan.md, Section 2): feasible two-step scale-normalized U
###
### The A1 horse race (mc_extensions.R) fits \breve{U}_{v,H} with the reference
### set to the true beta (ref = c(MKT = 1) in designs with beta0 = 1): an oracle.
### The empirical tables use the feasible two-step reference theta_ref =
### beta_hat_{U,0}. This script evaluates the feasible estimator on the same
### seeds as A1 (draws are identical), adds two designs with beta0 != 1, and
### reports test rejection rates, including SEs that account for the first step.
###
### Run from r_project/:
###   LANG=en_US.UTF-8 Rscript simulation/mc_g1_feasible_unorm.R [mode] [workers]
### mode: "smoke" (3 reps, 3 designs) or "full" (default)
### Output: results/mc_extensions/G1_feasible_unorm.csv (summary),
###         results/mc_extensions/G1_feasible_unorm_draws.csv (per draw)
######################
suppressMessages({
  source("simulation/mc_driver.R")
  source("helper/jive_pathiv_extensions.R")
})

args <- commandArgs(TRUE)
mode <- if (length(args) >= 1L) args[1] else "full"
workers <- if (length(args) >= 2L) as.integer(args[2]) else 10L

out.dir <- "results/mc_extensions"
dir.create(out.dir, recursive = TRUE, showWarnings = FALSE)
pub <- mc.public.factors()
D   <- mc.load.designs()

# Heterogeneous-timing draw: copied verbatim from run_A1() in mc_extensions.R so
# that het_time_BO draws match A1 exactly.
draw_het_timing <- function(design, seed, public) {
  dr <- mc.draw(design, seed, public)
  cal <- if (!is.null(dr$public)) dr$public else public[public$Date <= design$t.max, ]
  Tlen <- nrow(cal)
  par0 <- c(RF = 1, design$theta0)
  lG <- c(0, cumsum(log(as.numeric(1 + as.matrix(cal[, names(par0)]) %*% par0))))
  vints <- sort(unique(dr$deals$vintage))
  first.row <- setNames(match(as.Date(paste0(vints, "-01-31")), cal$Date), as.character(vints))
  q_shift <- (3L - as.integer(format(cal$Date, "%m")) %% 3L) %% 3L
  set.seed(seed + 900000L)
  is.long <- (dr$deals$vintage %% 2L) == 0L
  inv.m  <- ifelse(is.long, 72L, 24L)
  hold.m <- ifelse(is.long, 168L, 48L)
  f0 <- first.row[as.character(dr$deals$vintage)]
  s.m <- f0 - 1L + ceiling(runif(nrow(dr$deals)) * inv.m)
  e.m <- pmin(s.m + ceiling(runif(nrow(dr$deals)) * hold.m), Tlen)
  a <- pmin(pmin(s.m, Tlen) + q_shift[pmin(s.m, Tlen)], Tlen)
  b <- pmin(e.m + q_shift[e.m], Tlen)
  k <- b - a
  s2 <- log(1 + design$sigma^2)
  z <- rnorm(nrow(dr$deals), -k * s2 / 2, sqrt(k * s2))
  dr$deals$start <- as.integer(a); dr$deals$end <- as.integer(b)
  dr$deals$mult <- exp(lG[b + 1L] - lG[a + 1L] + z)
  dr
}

# New designs with beta0 != 1, so that the fixed reference (0, 1) is not the truth
b15_shared2 <- D$m4_shared2$design
b15_shared2$theta0 <- c(MKT = 1.5)

specs <- list(
  core_BO      = list(design = D$core_BO$design,        reps = 300L, het = FALSE, truth = 1,   group = "no_shared"),
  core_VC      = list(design = D$core_VC$design,        reps = 300L, het = FALSE, truth = 1,   group = "no_shared"),
  het_time_BO  = list(design = D$core_BO$design,        reps = 300L, het = TRUE,  truth = 1,   group = "no_shared"),
  m7_beta2     = list(design = D$m7_beta2$design,       reps = 300L, het = FALSE, truth = 2,   group = "no_shared"),
  m4_shared    = list(design = D$m4_shared$design,      reps = 300L, het = FALSE, truth = 1,   group = "indep_shared"),
  m4_shared2   = list(design = D$m4_shared2$design,     reps = 300L, het = FALSE, truth = 1,   group = "indep_shared"),
  u_vc_shared  = list(design = D$u_vc_shared$design,    reps = 250L, het = FALSE, truth = 1,   group = "indep_shared"),
  b15_shared2  = list(design = b15_shared2,             reps = 300L, het = FALSE, truth = 1.5, group = "indep_shared"),
  m4p_shared2  = list(design = D$m4p_shared2$design,    reps = 300L, het = FALSE, truth = 1,   group = "persist_calendar"),
  cal_R3b_BO   = list(design = D$optH_R3b_iid_BO$design, reps = 250L, het = FALSE, truth = 1,  group = "persist_calendar"),
  pd_V25_2c    = list(design = D$pd_V25_n20_2c$design,  reps = 250L, het = FALSE, truth = 1,   group = "X_fails"),
  pd_V100_2c   = list(design = D$pd_V100_n20_2c$design, reps = 200L, het = FALSE, truth = 1,   group = "X_fails")
)
if (mode == "smoke") {
  specs <- specs[c("core_BO", "m7_beta2", "u_vc_shared")]
  for (nm in names(specs)) specs[[nm]]$reps <- 3L
}

H.MONTHS <- c(H10 = 120L, H125 = 150L, H15 = 180L)

# Wald and null-score tests for two-step \breve{U}_{v,H}, with and without the
# first-step correction. Stacked influence per vintage:
#   c_v = g_v(beta_hat; b0) - (G_b / H0) * g0_v(b0),
# where G_b = d mean_v g_v / d b0 (numerical), g0_v and H0 are the U_{v,0}
# vintage gradients and mean Hessian at the first-step estimate b0.
unorm.tests <- function(bhat, b0, truth, ff, m, db = 1e-3) {
  A0 <- compute.A.ref(ff, m, ref = c(MKT = b0))
  Ap <- compute.A.ref(ff, m, ref = c(MKT = b0 + db))
  Am <- compute.A.ref(ff, m, ref = c(MKT = b0 - db))
  gh   <- u.vintage.grad.hess.1d(bhat,  ff, m, A.ref = A0)
  ghp  <- u.vintage.grad.hess.1d(bhat,  ff, m, A.ref = Ap)
  ghm  <- u.vintage.grad.hess.1d(bhat,  ff, m, A.ref = Am)
  ghN  <- u.vintage.grad.hess.1d(truth, ff, m, A.ref = A0)
  ghNp <- u.vintage.grad.hess.1d(truth, ff, m, A.ref = Ap)
  ghNm <- u.vintage.grad.hess.1d(truth, ff, m, A.ref = Am)
  g0   <- u.vintage.grad.hess.1d(b0,    ff, 0)
  if (any(vapply(list(gh, ghp, ghm, ghN, ghNp, ghNm, g0), is.null, TRUE))) return(NULL)
  V <- gh$V; S <- hac.bandwidth.llsw(V); b.rat <- S / V
  K <- outer(gh$vint, gh$vint, bartlett.weight, bw = S)
  H <- mean(gh$h); H0 <- mean(g0$h)
  if (!is.finite(H) || H <= 0 || !is.finite(H0) || H0 <= 0) return(NULL)
  err <- bhat - truth
  hac <- function(x) { xc <- x - mean(x); max(0, as.numeric(crossprod(xc, K %*% xc)) / V) }
  iid <- function(x) { xc <- x - mean(x); sum(xc^2) / (V - 1) }
  # Uncorrected (first step ignored)
  se.hac <- sqrt(hac(gh$g) / (V * H^2)); se.iid <- sqrt(iid(gh$g) / (V * H^2))
  # Corrected (stacked)
  Gb  <- (mean(ghp$g) - mean(ghm$g)) / (2 * db)
  cv  <- gh$g - (Gb / H0) * g0$g
  se.hac.c <- sqrt(hac(cv) / (V * H^2)); se.iid.c <- sqrt(iid(cv) / (V * H^2))
  # Null-evaluated score at beta = truth, uncorrected and corrected
  GbN <- (mean(ghNp$g) - mean(ghNm$g)) / (2 * db)
  cN  <- ghN$g - (GbN / H0) * g0$g
  t.scr   <- mean(ghN$g) / sqrt(max(1e-18, hac(ghN$g)) / V)
  t.scr.c <- mean(cN)    / sqrt(max(1e-18, hac(cN))    / V)
  c(se.hac = se.hac, se.iid = se.iid, se.hac.c = se.hac.c, se.iid.c = se.iid.c, Gb = Gb,
    p.wald.hac   = fixedb.q1.pvalue((err / se.hac)^2,   b.rat),
    p.wald.hac.c = fixedb.q1.pvalue((err / se.hac.c)^2, b.rat),
    p.wald.iid   = 2 * stats::pt(-abs(err / se.iid),   df = V - 1L),
    p.wald.iid.c = 2 * stats::pt(-abs(err / se.iid.c), df = V - 1L),
    p.scr.hac    = fixedb.q1.pvalue(t.scr^2,   b.rat),
    p.scr.hac.c  = fixedb.q1.pvalue(t.scr.c^2, b.rat))
}

NA.TESTS <- setNames(rep(NA_real_, 11), c("se.hac", "se.iid", "se.hac.c", "se.iid.c", "Gb",
  "p.wald.hac", "p.wald.hac.c", "p.wald.iid", "p.wald.iid.c", "p.scr.hac", "p.scr.hac.c"))

one.draw <- function(s, sp) {
  dr <- if (sp$het) draw_het_timing(sp$design, s, pub) else mc.draw(sp$design, s, pub)
  ff <- mc.as.fast(dr, pub, "fund")
  fv <- mc.as.fast(dr, pub, "vyp")
  tr <- sp$truth
  f.u0 <- fit.u.norm(ff, "MKT", 0, normalize = FALSE)
  b0 <- f.u0$par[["MKT"]]
  row <- list(rep = s, U.0 = b0, U.0.bound = as.numeric(f.u0$at.bound),
              U.125 = fit.u.norm(ff, "MKT", 150, normalize = FALSE)$par[["MKT"]],
              U.15  = fit.u.norm(ff, "MKT", 180, normalize = FALSE)$par[["MKT"]])
  # U_{v,0} reference tests (for comparison)
  t.u0 <- tier1.test.1d(b0, tr, ff, 0, B.wild = 9L, seed = 1L)
  row$U.0.p.wald.hac <- if (is.null(t.u0)) NA_real_ else t.u0[["p.wald.hac"]]
  row$U.0.p.scr.hac  <- if (is.null(t.u0)) NA_real_ else t.u0[["p.score.hac"]]
  for (hn in names(H.MONTHS)) {
    m <- H.MONTHS[[hn]]
    f.fix <- fit.u.norm(ff, "MKT", m, normalize = TRUE, ref = c(MKT = 1))
    f.two <- fit.u.norm(ff, "MKT", m, normalize = TRUE, ref = c(MKT = b0))
    row[[paste0("Ufix.", hn)]] <- f.fix$par[["MKT"]]
    row[[paste0("Ufix.", hn, ".bound")]] <- as.numeric(f.fix$at.bound)
    row[[paste0("Utwo.", hn)]] <- f.two$par[["MKT"]]
    row[[paste0("Utwo.", hn, ".bound")]] <- as.numeric(f.two$at.bound)
    tt <- if (!f.two$at.bound && !f.u0$at.bound) unorm.tests(f.two$par[["MKT"]], b0, tr, ff, m) else NULL
    if (is.null(tt)) tt <- NA.TESTS
    for (nn in names(tt)) row[[paste0("Utwo.", hn, ".", nn)]] <- tt[[nn]]
    if (hn == "H125") {
      tf <- if (!f.fix$at.bound) tier1.test.1d(f.fix$par[["MKT"]], tr, ff, m, A.ref = f.fix$A.ref, B.wild = 9L, seed = 1L) else NULL
      row$Ufix.H125.p.wald.hac <- if (is.null(tf)) NA_real_ else tf[["p.wald.hac"]]
      row$Ufix.H125.p.scr.hac  <- if (is.null(tf)) NA_real_ else tf[["p.score.hac"]]
    }
  }
  # Path-IV (J-curve proxy at reference 1, as in the paper) and inception AR, at the truth
  con <- mc.domain(fv, "MKT"); br <- feasible.interval(con)
  Z <- build.path.instruments(fv, ref = c(MKT = 1))
  piv <- fit.path.iv.1d(fv, Z[, "j_beta"], br, n.grid = 101L)
  row$PathIV <- piv$beta
  row$PathIV.ar.rej <- as.numeric(eval.linear.ar(c(MKT = tr), fv, Z[, "j_beta", drop = FALSE])$p < 0.05)
  row$NaiveAR.rej   <- as.numeric(eval.linear.ar(c(MKT = tr), fv, Z[, "const",  drop = FALSE])$p < 0.05)
  as.data.frame(row)
}

t.all <- proc.time()[["elapsed"]]
draws <- list(); summ <- list()
for (nm in names(specs)) {
  sp <- specs[[nm]]
  t0 <- proc.time()[["elapsed"]]
  res <- parallel::mclapply(seq_len(sp$reps), function(s) {
    out <- tryCatch(one.draw(s, sp), error = function(e) NULL)
    out
  }, mc.cores = workers, mc.preschedule = FALSE)
  failed <- sum(vapply(res, is.null, TRUE))
  res <- do.call(rbind, res[!vapply(res, is.null, TRUE)])
  res$design <- nm; res$truth <- sp$truth; res$group <- sp$group
  draws[[nm]] <- res
  est.cols <- c("U.0", "U.125", "U.15", paste0("Ufix.", names(H.MONTHS)), paste0("Utwo.", names(H.MONTHS)), "PathIV")
  rows <- lapply(est.cols, function(e) {
    x <- res[[e]]; ok <- is.finite(x); err <- x[ok] - sp$truth
    bcol <- paste0(e, ".bound")
    r <- data.frame(design = nm, group = sp$group, truth = sp$truth, estimator = e,
                    reps = sp$reps, failed = failed, n = sum(ok),
                    bias = mean(err), sd = stats::sd(err), rmse = sqrt(mean(err^2)), med.bias = stats::median(err),
                    bound.share = if (bcol %in% names(res)) mean(res[[bcol]], na.rm = TRUE) else NA_real_,
                    stringsAsFactors = FALSE)
    rej <- function(col) if (col %in% names(res)) 100 * mean(res[[col]] < 0.05, na.rm = TRUE) else NA_real_
    ntest <- function(col) if (col %in% names(res)) sum(is.finite(res[[col]])) else NA_integer_
    if (e == "U.0") {
      r$wald.hac <- rej("U.0.p.wald.hac"); r$scr.hac <- rej("U.0.p.scr.hac"); r$n.tested <- ntest("U.0.p.wald.hac")
    } else if (grepl("^Utwo\\.", e)) {
      r$wald.hac <- rej(paste0(e, ".p.wald.hac")); r$wald.hac.c <- rej(paste0(e, ".p.wald.hac.c"))
      r$wald.iid <- rej(paste0(e, ".p.wald.iid")); r$wald.iid.c <- rej(paste0(e, ".p.wald.iid.c"))
      r$scr.hac  <- rej(paste0(e, ".p.scr.hac"));  r$scr.hac.c  <- rej(paste0(e, ".p.scr.hac.c"))
      r$n.tested <- ntest(paste0(e, ".p.wald.hac"))
      r$se.hac.over.sd   <- mean(res[[paste0(e, ".se.hac")]],   na.rm = TRUE) / r$sd
      r$se.hac.c.over.sd <- mean(res[[paste0(e, ".se.hac.c")]], na.rm = TRUE) / r$sd
      r$mean.Gb <- mean(res[[paste0(e, ".Gb")]], na.rm = TRUE)
    } else if (e == "Ufix.H125") {
      r$wald.hac <- rej("Ufix.H125.p.wald.hac"); r$scr.hac <- rej("Ufix.H125.p.scr.hac"); r$n.tested <- ntest("Ufix.H125.p.wald.hac")
    } else if (e == "PathIV") {
      r$ar.rej <- 100 * mean(res$PathIV.ar.rej, na.rm = TRUE)
      r$naive.ar.rej <- 100 * mean(res$NaiveAR.rej, na.rm = TRUE)
    }
    r
  })
  df <- do.call(function(...) {
    l <- list(...); cols <- unique(unlist(lapply(l, names)))
    do.call(rbind, lapply(l, function(z) { for (cc in setdiff(cols, names(z))) z[[cc]] <- NA; z[cols] }))
  }, rows)
  summ[[nm]] <- df
  g <- function(e, col) df[[col]][df$estimator == e]
  cat(sprintf("[%-12s R=%d fail=%d %4.0fs] U0 %+.3f/%.3f | fix12.5 %+.3f/%.3f | two12.5 %+.3f/%.3f | two15 %+.3f/%.3f | Wald two12.5 HAC %.1f%% (corr %.1f%%) scr %.1f%% (corr %.1f%%) | PathIV %+.3f/%.3f\n",
              nm, sp$reps, failed, proc.time()[["elapsed"]] - t0,
              g("U.0", "bias"), g("U.0", "rmse"), g("Ufix.H125", "bias"), g("Ufix.H125", "rmse"),
              g("Utwo.H125", "bias"), g("Utwo.H125", "rmse"), g("Utwo.H15", "bias"), g("Utwo.H15", "rmse"),
              g("Utwo.H125", "wald.hac"), g("Utwo.H125", "wald.hac.c"), g("Utwo.H125", "scr.hac"), g("Utwo.H125", "scr.hac.c"),
              g("PathIV", "bias"), g("PathIV", "rmse")))
}

all.cols <- unique(unlist(lapply(summ, names)))
summ.df <- do.call(rbind, lapply(summ, function(z) { for (cc in setdiff(all.cols, names(z))) z[[cc]] <- NA; z[all.cols] }))
draw.cols <- unique(unlist(lapply(draws, names)))
draws.df <- do.call(rbind, lapply(draws, function(z) { for (cc in setdiff(draw.cols, names(z))) z[[cc]] <- NA; z[draw.cols] }))
suffix <- if (mode == "smoke") "_smoke" else ""
write.csv(summ.df,  file.path(out.dir, paste0("G1_feasible_unorm", suffix, ".csv")), row.names = FALSE)
write.csv(draws.df, file.path(out.dir, paste0("G1_feasible_unorm_draws", suffix, ".csv")), row.names = FALSE)
cat(sprintf("Saved G1 outputs (%s) in %.1f s\n", mode, proc.time()[["elapsed"]] - t.all))
