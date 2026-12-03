######################
### Monte Carlo extension suite (A1-A6)
### Runs Suites A1..A6 in parallel and writes CSV summaries to results/mc_extensions/.
### Run from r_project/:
###   LANG=en_US.UTF-8 Rscript simulation/mc_extensions.R [suite] [workers]
### where suite in {all, A1, A2, A3, A4, A5, A6}
######################
suppressMessages({
  source("simulation/mc_driver.R")
  source("helper/jive_pathiv_extensions.R")
  source("helper/horizon_invariance.R")
})

args <- commandArgs(TRUE)
which.suite <- if (length(args) >= 1L) args[1] else "all"
workers <- if (length(args) >= 2L) as.integer(args[2]) else min(8L, max(1L, parallel::detectCores(logical = FALSE) - 1L))

out.dir <- "results/mc_extensions"
dir.create(out.dir, recursive = TRUE, showWarnings = FALSE)
pub <- mc.public.factors()
D   <- mc.load.designs()

cat(sprintf("Phase A runner: suite=%s, workers=%d\n", which.suite, workers))

# Helper: summary stats for 1D estimator draws
summ.1d <- function(x, truth = 1, b.rat = NA_real_) {
  ok <- is.finite(x)
  err <- x[ok] - truth
  c(n = sum(ok), bias = mean(err), sd = stats::sd(err), rmse = sqrt(mean(err^2)),
    med.bias = stats::median(err), iqr = stats::IQR(err))
}

# ==============================================================================
# SUITE A1 (WS1 + WS2): Horse Race — L2 vs U_{v,0} vs U_{v,H} vs \breve{U}_{v,H}
#                       vs PathIV (z^J) vs PathCUE (1, z^J) vs Naive IV (z=1)
# ==============================================================================
run_A1 <- function() {
  cat("\n=== Running Suite A1: Unified Estimator Horse Race (WS1 + WS2) ===\n")
  t0 <- proc.time()[["elapsed"]]
  # Build a heterogeneous-timing design (vintages alternate short 3/6 vs long 6/13 lives)
  bo.shape <- mc.data.shape("BO")
  specs <- list(
    core_BO      = list(design = D$core_BO$design,      reps = 300L, het = FALSE, truth = 1),
    core_VC      = list(design = D$core_VC$design,      reps = 300L, het = FALSE, truth = 1),
    het_time_BO  = list(design = D$core_BO$design,      reps = 300L, het = TRUE,  truth = 1),
    m4_shared    = list(design = D$m4_shared$design,    reps = 300L, het = FALSE, truth = 1),
    m4_shared2   = list(design = D$m4_shared2$design,   reps = 300L, het = FALSE, truth = 1),
    m4p_shared2  = list(design = D$m4p_shared2$design,  reps = 300L, het = FALSE, truth = 1),
    u_vc_shared  = list(design = D$u_vc_shared$design,  reps = 250L, het = FALSE, truth = 1),
    cal_R3b_BO   = list(design = D$optH_R3b_iid_BO$design, reps = 250L, het = FALSE, truth = 1),
    pd_V25_2c    = list(design = D$pd_V25_n20_2c$design, reps = 250L, het = FALSE, truth = 1),
    pd_V100_2c   = list(design = D$pd_V100_n20_2c$design, reps = 200L, het = FALSE, truth = 1)
  )

  # Draw with vintage-varying deal durations (still exact pricing at beta0 = 1!)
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
    # Odd vintages: short 2yr inv / 4yr hold; even vintages: long 6yr inv / 14yr hold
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

  all.rows <- list()
  for (nm in names(specs)) {
    sp <- specs[[nm]]
    one <- function(s) {
      dr <- if (sp$het) draw_het_timing(sp$design, s, pub) else mc.draw(sp$design, s, pub)
      ff <- mc.as.fast(dr, pub, "fund")
      fv <- mc.as.fast(dr, pub, "vyp")
      con <- mc.domain(fv, "MKT"); br <- feasible.interval(con)
      # L2 VYP at H=0
      f.l2  <- mc.fit(MC.ESTIMATORS$L2.vyp, fv, "MKT", 0)$MKT
      # U_{v,0}, raw U_{v,12.5}, raw U_{v,15}
      f.u0   <- fit.u.norm(ff, "MKT", 0,   normalize = FALSE)$par[["MKT"]]
      f.u125 <- fit.u.norm(ff, "MKT", 150, normalize = FALSE)$par[["MKT"]]
      f.u15  <- fit.u.norm(ff, "MKT", 180, normalize = FALSE)$par[["MKT"]]
      # Scale-normalized \breve{U}_{v,12.5} and \breve{U}_{v,15}
      f.un125 <- fit.u.norm(ff, "MKT", 150, normalize = TRUE)$par[["MKT"]]
      f.un15  <- fit.u.norm(ff, "MKT", 180, normalize = TRUE)$par[["MKT"]]
      # Path instruments z_v^J(1)
      Z <- build.path.instruments(fv, ref = c(MKT = 1))
      piv <- fit.path.iv.1d(fv, Z[, "j_beta"], br, n.grid = 101L)
      cue <- fit.path.cue.1d(fv, Z[, c("const", "j_beta")], br, n.grid = 101L, do.k = FALSE)
      # Test exact null coverage at beta0 = 1 for PathIV AR, PathCUE AR, Kleibergen K, and Naive AR (z=1)
      ev.piv0 <- eval.linear.ar(c(MKT = sp$truth), fv, Z[, "j_beta", drop = FALSE])
      ev.cue0 <- eval.linear.ar(c(MKT = sp$truth), fv, Z[, c("const", "j_beta")])
      ev.k0   <- eval.kleibergen.k.1d(sp$truth, fv, Z[, c("const", "j_beta")])
      ev.ar0  <- eval.linear.ar(c(MKT = sp$truth), fv, Z[, "const", drop = FALSE])
      # Naive z=1 IV root
      iv0 <- mc.fit(MC.ESTIMATORS$IV, fv, "MKT", 0)
      data.frame(
        rep = s, L2.0 = f.l2, U.0 = f.u0, U.125 = f.u125, U.15 = f.u15,
        Unorm.125 = f.un125, Unorm.15 = f.un15,
        PathIV = piv$beta, PathIV.roots = piv$n.roots, PathIV.ar.rej = as.numeric(ev.piv0$p < 0.05),
        PathIV.ar.share = piv$ar.share,
        PathGMM2 = cue$beta.gmm2,
        PathCUE = cue$beta, PathCUE.ar.rej = as.numeric(ev.cue0$p < 0.05),
        PathCUE.k.rej = as.numeric(ev.k0$p < 0.05), PathCUE.ar.share = cue$ar.share,
        NaiveIV = if (iv0$n.roots > 0) iv0$MKT else NA_real_,
        NaiveIV.roots = iv0$n.roots, NaiveAR.rej = as.numeric(ev.ar0$p < 0.05)
      )
    }
    res <- do.call(rbind, parallel::mclapply(seq_len(sp$reps), one, mc.cores = workers, mc.preschedule = FALSE))
    ests <- c("L2.0", "U.0", "U.125", "U.15", "Unorm.125", "Unorm.15", "PathIV", "PathGMM2", "PathCUE", "NaiveIV")
    rows <- lapply(ests, function(e) {
      st <- summ.1d(res[[e]], sp$truth)
      ar.rej <- if (e == "PathIV") mean(res$PathIV.ar.rej, na.rm = TRUE) else
                if (e == "PathCUE") mean(res$PathCUE.ar.rej, na.rm = TRUE) else
                if (e == "NaiveIV") mean(res$NaiveAR.rej, na.rm = TRUE) else NA_real_
      k.rej  <- if (e == "PathCUE") mean(res$PathCUE.k.rej, na.rm = TRUE) else NA_real_
      ar.sh  <- if (e == "PathIV") mean(res$PathIV.ar.share, na.rm = TRUE) else
                if (e == "PathCUE") mean(res$PathCUE.ar.share, na.rm = TRUE) else NA_real_
      nr0    <- if (e == "PathIV") mean(res$PathIV.roots == 0) else
                if (e == "NaiveIV") mean(res$NaiveIV.roots == 0) else NA_real_
      data.frame(design = nm, estimator = e, reps = sp$reps, n = st[["n"]],
                 bias = st[["bias"]], sd = st[["sd"]], rmse = st[["rmse"]],
                 med.bias = st[["med.bias"]], ar.rej5 = ar.rej, k.rej5 = k.rej,
                 ar.share = ar.sh, no.root.share = nr0, stringsAsFactors = FALSE)
    })
    df.nm <- do.call(rbind, rows)
    all.rows[[nm]] <- df.nm
    cat(sprintf("  [%s, R=%d] U0=%.3f/%.3f | Un12.5=%.3f/%.3f | PathIV=%.3f/%.3f (AR=%.1f%%) | PathCUE=%.3f/%.3f (AR=%.1f%%, K=%.1f%%)\n",
                nm, sp$reps,
                df.nm$bias[df.nm$estimator=="U.0"], df.nm$rmse[df.nm$estimator=="U.0"],
                df.nm$bias[df.nm$estimator=="Unorm.125"], df.nm$rmse[df.nm$estimator=="Unorm.125"],
                df.nm$bias[df.nm$estimator=="PathIV"], df.nm$rmse[df.nm$estimator=="PathIV"], 100*df.nm$ar.rej5[df.nm$estimator=="PathIV"],
                df.nm$bias[df.nm$estimator=="PathCUE"], df.nm$rmse[df.nm$estimator=="PathCUE"],
                100*df.nm$ar.rej5[df.nm$estimator=="PathCUE"], 100*df.nm$k.rej5[df.nm$estimator=="PathCUE"]))
  }
  out <- do.call(rbind, all.rows)
  write.csv(out, file.path(out.dir, "A1_horse_race.csv"), row.names = FALSE)
  cat(sprintf("Saved A1_horse_race.csv in %.1f s\n", proc.time()[["elapsed"]] - t0))
}

# ==============================================================================
# SUITE A2 (WS2): Scale-Normalized \breve{U}_{v,15} vs Raw U_{v,15}
#                 Kurtosis, N_eff & Large-V Studentization Ablation (Table AS7)
# ==============================================================================
run_A2 <- function() {
  cat("\n=== Running Suite A2: Raw U_{v,15} vs Scale-Normalized U_breve_{v,15} Kurtosis & Size ===\n")
  t0 <- proc.time()[["elapsed"]]
  src <- pub[pub$Date >= as.Date("1967-01-31") & pub$Date <= as.Date("2021-12-31"), ]
  cells <- list(
    list(V = 25L,  n = 20L, reps = 400L, shock = "lognormal", label = "V=25,  n=20, LN"),
    list(V = 100L, n = 20L, reps = 400L, shock = "lognormal", label = "V=100, n=20, LN"),
    list(V = 400L, n = 20L, reps = 300L, shock = "lognormal", label = "V=400, n=20, LN"),
    list(V = 400L, n = 20L, reps = 300L, shock = "sym_light", label = "V=400, n=20, LightSym")
  )
  out.rows <- list()
  for (cl in cells) {
    vint <- seq(2005L - cl$V + 1L, 2005L)
    des <- mc.design(setNames(rep(cl$n, cl$V), as.character(vint)), theta0 = c(MKT = 1),
                     sigma = 0.130, shared.sd = 0, no.deals = 15, investment.period = 5,
                     max.holding.period = 11.5, t.max = as.Date("2021-12-31"), quarterly = TRUE,
                     path = list(resample = "iid", from = "1967-01-31", to = "2021-12-31"))
    one <- function(s) {
      dr <- mc.draw(des, s, pub)
      if (cl$shock == "sym_light") {
        cal <- dr$public
        lG <- c(0, cumsum(log(1 + cal$RF + cal$MKT)))
        set.seed(s + 777777L)
        dr$deals$mult <- exp(lG[dr$deals$end + 1L] - lG[dr$deals$start + 1L]) * (1 + rnorm(nrow(dr$deals), 0, 0.5))
      }
      ff <- mc.as.fast(dr, pub, "fund")
      con <- mc.domain(ff, "MKT"); br <- feasible.interval(con)
      eval_one <- function(m, norm) {
        A.ref <- if (norm && m > 0) compute.A.ref(ff, m, ref = c(MKT = 1)) else NULL
        fit <- fit.u.norm(ff, "MKT", m, normalize = norm)
        if (fit$at.bound) return(rep(NA_real_, 10))
        bhat <- fit$par[["MKT"]]
        gh0 <- u.vintage.grad.hess.1d(1.0,  ff, m, A.ref = A.ref)
        ghh <- u.vintage.grad.hess.1d(bhat, ff, m, A.ref = A.ref)
        V <- ghh$V; S <- hac.bandwidth.llsw(V); b.rat <- S / V
        K <- outer(ghh$vint, ghh$vint, bartlett.weight, bw = S)
        gh <- ghh$g - mean(ghh$g); Hh <- mean(ghh$h)
        se.hac <- sqrt(as.numeric(crossprod(gh, K %*% gh)) / (V^2 * Hh^2))
        se.iid <- sqrt(sum(gh^2) / ((V - 1) * V * Hh^2))
        p.wald.hac <- fixedb.q1.pvalue(((bhat - 1) / se.hac)^2, b.rat)
        p.wald.iid <- 2 * stats::pt(-abs((bhat - 1) / se.iid), df = V - 1L)
        g0 <- gh0$g; g0c <- g0 - mean(g0)
        p.scr.hac <- fixedb.q1.pvalue((mean(g0)^2) / (as.numeric(crossprod(g0c, K %*% g0c)) / V^2), b.rat)
        p.scr.iid <- 2 * stats::pt(-abs(mean(g0) / sqrt(sum(g0c^2) / (V * (V - 1)))), df = V - 1L)
        neff <- sum(gh^2)^2 / sum(gh^4)
        kurt <- mean(g0^4) / (mean(g0^2)^2)
        c(err = bhat - 1, se.hac = se.hac, se.iid = se.iid,
          rej.wald.hac = as.numeric(p.wald.hac < 0.05), rej.wald.iid = as.numeric(p.wald.iid < 0.05),
          rej.scr.hac  = as.numeric(p.scr.hac  < 0.05), rej.scr.iid  = as.numeric(p.scr.iid  < 0.05),
          neff = neff, kurt = kurt, corr.flag = 1)
      }
      rbind(
        data.frame(mode = "U_0",     t(eval_one(0,   FALSE))),
        data.frame(mode = "U_15",    t(eval_one(180, FALSE))),
        data.frame(mode = "Unorm_15",t(eval_one(180, TRUE)))
      )
    }
    res <- do.call(rbind, parallel::mclapply(seq_len(cl$reps), one, mc.cores = workers, mc.preschedule = FALSE))
    for (md in c("U_0", "U_15", "Unorm_15")) {
      sub <- res[res$mode == md & is.finite(res$err), ]
      row <- data.frame(
        label = cl$label, V = cl$V, n = cl$n, mode = md, reps = nrow(sub),
        sd = stats::sd(sub$err), rmse = sqrt(mean(sub$err^2)),
        se.hac.sd = mean(sub$se.hac) / stats::sd(sub$err),
        se.iid.sd = mean(sub$se.iid) / stats::sd(sub$err),
        wald.hac.pct = 100 * mean(sub$rej.wald.hac),
        wald.iid.pct = 100 * mean(sub$rej.wald.iid),
        scr.hac.pct  = 100 * mean(sub$rej.scr.hac),
        scr.iid.pct  = 100 * mean(sub$rej.scr.iid),
        med.neff = stats::median(sub$neff),
        med.kurt = stats::median(sub$kurt),
        stringsAsFactors = FALSE
      )
      out.rows[[length(out.rows) + 1L]] <- row
      cat(sprintf("  %-22s %-8s | SD=%.4f | WaldHAC=%.1f%% WaldIID=%.1f%% ScrIID=%.1f%% | Neff=%5.1f Kurt=%5.1f\n",
                  cl$label, md, row$sd, row$wald.hac.pct, row$wald.iid.pct, row$scr.iid.pct, row$med.neff, row$med.kurt))
    }
  }
  out <- do.call(rbind, out.rows)
  write.csv(out, file.path(out.dir, "A2_scale_norm_kurtosis.csv"), row.names = FALSE)
  cat(sprintf("Saved A2_scale_norm_kurtosis.csv in %.1f s\n", proc.time()[["elapsed"]] - t0))
}

# ==============================================================================
# SUITE A3 (WS2): Direct c_v = 0 Test (Size/Power) + Empirical Bias Bound & H_0^*
# ==============================================================================
run_A3 <- function() {
  cat("\n=== Running Suite A3: Direct c_v = 0 Test Size/Power & Empirical Bias Bound ===\n")
  t0 <- proc.time()[["elapsed"]]
  specs <- list(
    core_BO     = list(design = D$core_BO$design,     fw = FALSE, reps = 400L),
    core_VC     = list(design = D$core_VC$design,     fw = FALSE, reps = 400L),
    s_core_BO   = list(design = D$s_core_BO$design,   fw = TRUE,  reps = 400L),
    s_core_VC   = list(design = D$s_core_VC$design,   fw = TRUE,  reps = 400L),
    m4_shared   = list(design = D$m4_shared$design,   fw = FALSE, reps = 300L),
    m4_shared2  = list(design = D$m4_shared2$design,  fw = FALSE, reps = 300L),
    m4p_shared2 = list(design = D$m4p_shared2$design, fw = FALSE, reps = 300L),
    u_vc_shared = list(design = D$u_vc_shared$design, fw = FALSE, reps = 250L)
  )
  rows <- list()
  for (nm in names(specs)) {
    sp <- specs[[nm]]
    one <- function(s) {
      dr <- mc.draw(sp$design, s, pub)
      ff <- mc.as.fast(dr, pub, if (sp$fw) "fund.fw" else "fund")
      sz <- if (sp$fw) ff$size else rep(1, ff$n.units)
      fit <- fit.u.norm(ff, "MKT", 0, sizes = sz, normalize = FALSE)
      bhat <- fit$par[["MKT"]]
      dc <- direct.cv.diagnostics(ff, c(MKT = bhat), sizes = sz)
      eh <- if (s <= 50L) empirical.H0.star(ff, c(MKT = bhat), sizes = sz)$H.star else NA_real_
      c(err = bhat - 1, mean.U = dc$mean.U, sqrt.U = dc$sqrt.U,
        rej.iid = as.numeric(dc$p.iid.1s < 0.05), rej.hac = as.numeric(dc$p.hac.1s < 0.05),
        acf.pv1 = dc$acf.pv1, acf.s1 = dc$acf.score1,
        bias.bound = dc$bias.bound.static, bias.avgprod = dc$bias.avgprod, bias.avgprod.pos = dc$bias.avgprod.pos, H0.star = eh)
    }
    mat <- do.call(rbind, parallel::mclapply(seq_len(sp$reps), one, mc.cores = workers, mc.preschedule = FALSE))
    df <- as.data.frame(mat)
    r <- data.frame(
      design = nm, fw = sp$fw, reps = sp$reps,
      true.bias = mean(df$err), mean.bias.bound = mean(df$bias.bound, na.rm = TRUE),
      mean.bias.avgprod = mean(df$bias.avgprod, na.rm = TRUE), mean.bias.avgprod.pos = mean(df$bias.avgprod.pos, na.rm = TRUE),
      rmse.bias.bound = sqrt(mean((df$bias.bound - df$err)^2, na.rm = TRUE)),
      rmse.bias.avgprod = sqrt(mean((df$bias.avgprod - df$err)^2, na.rm = TRUE)),
      rmse.bias.avgprod.pos = sqrt(mean((df$bias.avgprod.pos - df$err)^2, na.rm = TRUE)),
      mean.U = mean(df$mean.U), med.sqrt.U = stats::median(df$sqrt.U),
      rej5.iid.1s = 100 * mean(df$rej.iid, na.rm = TRUE),
      rej5.hac.1s = 100 * mean(df$rej.hac, na.rm = TRUE),
      mean.acf.pv1 = mean(df$acf.pv1, na.rm = TRUE),
      mean.acf.s1  = mean(df$acf.s1,  na.rm = TRUE),
      med.H0.star  = stats::median(df$H0.star, na.rm = TRUE),
      stringsAsFactors = FALSE
    )
    rows[[nm]] <- r
    cat(sprintf("  %-12s | bias=%+.3f vs bound=%+.3f | direct c_v=0 rej: iid=%4.1f%% hac=%4.1f%% | ACF(PV)=%+.2f ACF(s)=%+.2f | H0*=%.1f\n",
                nm, r$true.bias, r$mean.bias.bound, r$rej5.iid.1s, r$rej5.hac.1s, r$mean.acf.pv1, r$mean.acf.s1, r$med.H0.star))
  }
  out <- do.call(rbind, rows)
  write.csv(out, file.path(out.dir, "A3_direct_cv_test.csv"), row.names = FALSE)
  cat(sprintf("Saved A3_direct_cv_test.csv in %.1f s\n", proc.time()[["elapsed"]] - t0))
}

# ==============================================================================
# SUITE A4 (WS3): Tier-1 Inference Size Across ALL 14 Non-Shared-Shock Designs
# ==============================================================================
run_A4 <- function() {
  cat("\n=== Running Suite A4: Tier-1 Inference Calibration Across 14 Non-Shared Designs ===\n")
  t0 <- proc.time()[["elapsed"]]
  specs <- list(
    core_BO     = list(design = D$core_BO$design,     fw = FALSE, truth = 1, reps = 500L),
    core_VC     = list(design = D$core_VC$design,     fw = FALSE, truth = 1, reps = 500L),
    s_core_BO   = list(design = D$s_core_BO$design,   fw = TRUE,  truth = 1, reps = 500L),
    s_core_VC   = list(design = D$s_core_VC$design,   fw = TRUE,  truth = 1, reps = 500L),
    m1_thin     = list(design = D$m1_thin$design,     fw = FALSE, truth = 1, reps = 400L),
    m1_wide     = list(design = D$m1_wide$design,     fw = FALSE, truth = 1, reps = 400L),
    m2_early    = list(design = D$m2_early$design,    fw = FALSE, truth = 1, reps = 400L),
    m2_late     = list(design = D$m2_late$design,     fw = FALSE, truth = 1, reps = 400L),
    m3_sigma    = list(design = D$m3_sigma$design,    fw = FALSE, truth = 1, reps = 400L),
    m5_life_2_2 = list(design = D$m5_life_2_2$design, fw = FALSE, truth = 1, reps = 400L),
    m7_beta2    = list(design = D$m7_beta2$design,    fw = FALSE, truth = 2, reps = 400L),
    w_V25_n15   = list(design = D$w_V25_n15$design,   fw = FALSE, truth = 1, reps = 500L),
    h_V25_n5    = list(design = D$h_V25_n5$design,    fw = FALSE, truth = 1, reps = 500L),
    h_V25_n20   = list(design = D$h_V25_n20$design,   fw = FALSE, truth = 1, reps = 500L)
  )
  rows <- list()
  for (nm in names(specs)) {
    sp <- specs[[nm]]
    one <- function(s) {
      dr <- mc.draw(sp$design, s, pub)
      ff <- mc.as.fast(dr, pub, if (sp$fw) "fund.fw" else "fund")
      sz <- if (sp$fw) ff$size else rep(1, ff$n.units)
      fit <- fit.u.norm(ff, "MKT", 0, sizes = sz, normalize = FALSE)
      if (fit$at.bound) return(NULL)
      tier1.test.1d(fit$par[["MKT"]], sp$truth, ff, 0, sizes = sz, B.wild = 399L, seed = 10000L + s)
    }
    res <- parallel::mclapply(seq_len(sp$reps), one, mc.cores = workers, mc.preschedule = FALSE)
    res <- res[!vapply(res, is.null, TRUE)]
    df  <- as.data.frame(do.call(rbind, res))
    r <- data.frame(
      design = nm, fw = sp$fw, tested = nrow(df),
      wald.hac  = 100 * mean(df$p.wald.hac   < 0.05),
      wald.iid  = 100 * mean(df$p.wald.iid.t < 0.05),
      wald.hc2  = 100 * mean(df$p.wald.hc2.t < 0.05),
      wald.hc3  = 100 * mean(df$p.wald.hc3.t < 0.05),
      scr.iid   = 100 * mean(df$p.score.iid.t < 0.05),
      scr.hac   = 100 * mean(df$p.score.hac   < 0.05),
      wild.rad  = 100 * mean(df$p.wild.rad    < 0.05),
      wild.mam  = 100 * mean(df$p.wild.mam    < 0.05),
      rad.raw   = 100 * mean(df$p.rad.raw     < 0.05),
      stringsAsFactors = FALSE
    )
    rows[[nm]] <- r
    cat(sprintf("  %-12s | WaldHAC=%4.1f IID=%4.1f HC2=%4.1f HC3=%4.1f | ScrIID=%4.1f ScrHAC=%4.1f | WildRad=%4.1f WildMam=%4.1f RadRaw=%4.1f\n",
                nm, r$wald.hac, r$wald.iid, r$wald.hc2, r$wald.hc3, r$scr.iid, r$scr.hac, r$wild.rad, r$wild.mam, r$rad.raw))
  }
  out <- do.call(rbind, rows)
  write.csv(out, file.path(out.dir, "A4_tier1_inference_size.csv"), row.names = FALSE)
  cat(sprintf("Saved A4_tier1_inference_size.csv in %.1f s\n", proc.time()[["elapsed"]] - t0))
}

# ==============================================================================
# SUITE A5 (WS5): Functional-Form Misspecification — Power-Law & Buy-and-Hold
# ==============================================================================
run_A5 <- function() {
  cat("\n=== Running Suite A5: Power-Law & Buy-and-Hold Leverage Misspecification ===\n")
  t0 <- proc.time()[["elapsed"]]
  v25  <- setNames(rep(20L, 25L),  as.character(1981:2005))
  v100 <- setNames(rep(20L, 100L), as.character(1906:2005))
  cells <- list(
    list(label = "BO_pow_raw_b15",  n = mc.data.shape("BO"), b0 = 1.5, mode = "power_raw", path = NULL, reps = 250L),
    list(label = "BO_pow_raw_b20",  n = mc.data.shape("BO"), b0 = 2.0, mode = "power_raw", path = NULL, reps = 250L),
    list(label = "BO_pow_ito_b20",  n = mc.data.shape("BO"), b0 = 2.0, mode = "power_ito", path = NULL, reps = 250L),
    list(label = "BO_buyhold_b15",  n = mc.data.shape("BO"), b0 = 1.5, mode = "buy_hold",  path = NULL, reps = 250L),
    list(label = "BO_buyhold_b20",  n = mc.data.shape("BO"), b0 = 2.0, mode = "buy_hold",  path = NULL, reps = 250L),
    list(label = "V100_pow_raw_b20",n = v100, b0 = 2.0, mode = "power_raw",
         path = list(resample = "iid", from = "1967-01-31", to = "2021-12-31"), reps = 200L),
    list(label = "V100_pow_ito_b20",n = v100, b0 = 2.0, mode = "power_ito",
         path = list(resample = "iid", from = "1967-01-31", to = "2021-12-31"), reps = 200L)
  )
  rows <- list()
  for (cl in cells) {
    des <- mc.design(cl$n, theta0 = c(MKT = cl$b0), sigma = 0.130, shared.sd = 0,
                     no.deals = 15, investment.period = 5, max.holding.period = 11.5,
                     t.max = as.Date("2021-12-31"), quarterly = TRUE, path = cl$path)
    one <- function(s) {
      dr <- mc.draw.nonaffine(des, s, pub, payoff.mode = cl$mode)
      ff <- mc.as.fast(dr, pub, "fund")
      fv <- mc.as.fast(dr, pub, "vyp")
      con <- mc.domain(fv, "MKT"); br <- feasible.interval(con)
      Z <- build.path.instruments(fv, ref = c(MKT = 1))
      b.l2   <- mc.fit(MC.ESTIMATORS$L2.vyp, fv, "MKT", 0)$MKT
      b.u0   <- fit.u.norm(ff, "MKT", 0, normalize = FALSE, loglin = FALSE)$par[["MKT"]]
      b.piv  <- fit.path.iv.1d(fv, Z[, "j_beta"], br, n.grid = 101L, loglin = FALSE)$beta
      b.ulog <- fit.u.norm(ff, "MKT", 0, normalize = FALSE, loglin = TRUE)$par[["MKT"]]
      c(L2.aff = b.l2, U0.aff = b.u0, PathIV.aff = b.piv, U0.loglin = b.ulog)
    }
    mat <- do.call(rbind, parallel::mclapply(seq_len(cl$reps), one, mc.cores = workers, mc.preschedule = FALSE))
    df <- as.data.frame(mat)
    for (e in colnames(df)) {
      st <- summ.1d(df[[e]], cl$b0)
      rows[[length(rows) + 1L]] <- data.frame(
        design = cl$label, mode = cl$mode, beta0 = cl$b0, estimator = e,
        reps = cl$reps, bias = st[["bias"]], sd = st[["sd"]], rmse = st[["rmse"]],
        stringsAsFactors = FALSE
      )
    }
    cat(sprintf("  %-17s (b0=%.1f) | L2.aff=%+.3f | U0.aff=%+.3f (RMSE %.3f) | PathIV.aff=%+.3f | U0.loglin=%+.3f (RMSE %.3f)\n",
                cl$label, cl$b0,
                mean(df$L2.aff - cl$b0), mean(df$U0.aff - cl$b0), sqrt(mean((df$U0.aff - cl$b0)^2)),
                mean(df$PathIV.aff - cl$b0), mean(df$U0.loglin - cl$b0), sqrt(mean((df$U0.loglin - cl$b0)^2))))
  }
  out <- do.call(rbind, rows)
  write.csv(out, file.path(out.dir, "A5_functional_form.csv"), row.names = FALSE)
  cat(sprintf("Saved A5_functional_form.csv in %.1f s\n", proc.time()[["elapsed"]] - t0))
}

# ==============================================================================
# SUITE A6 (WS4): Joint (alpha, beta) Profile-AR Test of H0: alpha = 0
# ==============================================================================
run_A6 <- function() {
  cat("\n=== Running Suite A6: Joint (alpha, beta) Profile-AR Test of H0: alpha = 0 ===\n")
  t0 <- proc.time()[["elapsed"]]
  des.pow <- mc.design(mc.data.shape("BO"), theta0 = c(MKT = 1, Alpha = 0.005), sigma = 0.130,
                       shared.sd = 0, no.deals = 15, investment.period = 5,
                       max.holding.period = 11.5, t.max = as.Date("2021-12-31"), quarterly = TRUE)
  specs <- list(
    core_BO     = list(design = D$core_BO$design,     alpha0 = 0,     reps = 300L),
    core_VC     = list(design = D$core_VC$design,     alpha0 = 0,     reps = 300L),
    m4_shared   = list(design = D$m4_shared$design,   alpha0 = 0,     reps = 250L),
    m4_shared2  = list(design = D$m4_shared2$design,  alpha0 = 0,     reps = 250L),
    u_vc_shared = list(design = D$u_vc_shared$design, alpha0 = 0,     reps = 250L),
    BO_alt_050  = list(design = des.pow,              alpha0 = 0.005, reps = 250L)
  )
  rows <- list()
  for (nm in names(specs)) {
    sp <- specs[[nm]]
    one <- function(s) {
      dr <- mc.draw(sp$design, s, pub)
      fv <- mc.as.fast(dr, pub, "vyp")
      Z <- build.path.instruments(fv, ref = c(MKT = 1))
      con <- mc.domain(fv, "MKT"); br <- feasible.interval(con)
      # Profile AR along alpha = 0 using Z = (1, j_beta) [q = 2]
      Z2 <- Z[, c("const", "j_beta")]
      # Pointwise AR at true (0, 1) and profile AR min_beta W(0, beta)
      ev.true <- eval.linear.ar(c(MKT = 1, Alpha = 0), fv, Z2)
      cue0 <- fit.path.cue.1d(fv, Z2, br, n.grid = 81L)
      c(pt.rej5 = as.numeric(ev.true$p < 0.05),
        prof.rej5 = as.numeric(cue0$p.J < 0.05),
        prof.minW = cue0$W.min)
    }
    mat <- do.call(rbind, parallel::mclapply(seq_len(sp$reps), one, mc.cores = workers, mc.preschedule = FALSE))
    df <- as.data.frame(mat)
    r <- data.frame(
      design = nm, alpha0.pct = 100 * sp$alpha0, reps = sp$reps,
      pt.ar.rej5 = 100 * mean(df$pt.rej5, na.rm = TRUE),
      prof.ar.rej5 = 100 * mean(df$prof.rej5, na.rm = TRUE),
      med.minW = stats::median(df$prof.minW, na.rm = TRUE),
      stringsAsFactors = FALSE
    )
    rows[[nm]] <- r
    cat(sprintf("  %-12s (a0=%.2f%%) | Pointwise AR(0,1) rej=%4.1f%% | Profile AR(a=0) rej=%4.1f%% | med minW=%.2f\n",
                nm, r$alpha0.pct, r$pt.ar.rej5, r$prof.ar.rej5, r$med.minW))
  }
  out <- do.call(rbind, rows)
  write.csv(out, file.path(out.dir, "A6_alpha0_profile_ar.csv"), row.names = FALSE)
  cat(sprintf("Saved A6_alpha0_profile_ar.csv in %.1f s\n", proc.time()[["elapsed"]] - t0))
}

if (which.suite %in% c("all", "A1")) run_A1()
if (which.suite %in% c("all", "A2")) run_A2()
if (which.suite %in% c("all", "A3")) run_A3()
if (which.suite %in% c("all", "A4")) run_A4()
if (which.suite %in% c("all", "A5")) run_A5()
if (which.suite %in% c("all", "A6")) run_A6()
cat("\nPhase A complete.\n")
