######################
### Study G1, empirical part: two-step scale-normalized U
### on Preqin, with SEs that account for the first step and null-score p-values.
### Reference theta_ref = beta_hat_{U,0} as in Table 5 (B2 "U.norm.refU0").
### Run from r_project/:
###   LANG=en_US.UTF-8 Rscript results/empirical_g1_unorm.R [factors]
### factors: "q5" (default; the paper's headline) or "ff5" (Fama-French factor file, Appendix G;
### the single-factor model uses its MKT and RF columns)
### Output: results/figures_bovc_us_g1/extensions/G1_empirical_unorm.csv (q5)
###         results/figures_bovc_us_g1/extensions/G1_empirical_unorm_ff5.csv (ff5)
######################
suppressMessages({
  source("simulation/mc_driver.R")
  source("helper/jive_pathiv_extensions.R")
})
out.dir <- "results/figures_bovc_us_g1/extensions"
factors <- if (length(commandArgs(TRUE))) commandArgs(TRUE)[1] else "q5"
stopifnot(factors %in% c("q5", "ff5"))
pub <- if (factors == "ff5") mc.public.factors("empirical/data_prepared_2026/ff5_factors.csv") else mc.public.factors()
out.file <- if (factors == "ff5") "G1_empirical_unorm_ff5.csv" else "G1_empirical_unorm.csv"
fc  <- unique(c("RF", setdiff(colnames(pub), "Date")))

# Same loader as results/empirical_extensions.R
load.units <- function(w, vyp, type) {
  d <- read.csv(sprintf("empirical/data_prepared_2026_c/preqin_cashflows_%s%s_North America_NAV.csv",
                        w, if (vyp) "_VYP" else ""), stringsAsFactors = FALSE)
  d$Date <- as.Date(d$Date)
  d$Fund.ID <- as.factor(paste(d$Fund.ID, d$type, sep = "_"))
  d <- pad.all.units(d, "first.cf", max(d$Date))
  d <- merge(d, pub, by = "Date", all.x = TRUE)
  d <- d[d$type == type & d$Vintage <= 2010, ]
  d$Fund.ID <- droplevels(as.factor(as.character(d$Fund.ID)))
  prepare.fast(d, fc)
}
est.U <- function(w) if (w == "FW") MC.ESTIMATORS$U.eq.fw else MC.ESTIMATORS$U.eq
u.sz  <- function(w, ff) if (w == "FW") ff$size else rep(1, ff$n.units)

# Two-step tests (same algebra as simulation/mc_g1_feasible_unorm.R, with sizes)
unorm.tests <- function(bhat, b0, beta0, ff, m, sizes, db = 1e-3) {
  A0 <- compute.A.ref(ff, m, ref = c(MKT = b0))
  Ap <- compute.A.ref(ff, m, ref = c(MKT = b0 + db))
  Am <- compute.A.ref(ff, m, ref = c(MKT = b0 - db))
  gh   <- u.vintage.grad.hess.1d(bhat,  ff, m, sizes, A0)
  ghp  <- u.vintage.grad.hess.1d(bhat,  ff, m, sizes, Ap)
  ghm  <- u.vintage.grad.hess.1d(bhat,  ff, m, sizes, Am)
  ghN  <- u.vintage.grad.hess.1d(beta0, ff, m, sizes, A0)
  ghNp <- u.vintage.grad.hess.1d(beta0, ff, m, sizes, Ap)
  ghNm <- u.vintage.grad.hess.1d(beta0, ff, m, sizes, Am)
  g0   <- u.vintage.grad.hess.1d(b0,    ff, 0, sizes)
  V <- gh$V; S <- hac.bandwidth.llsw(V); b.rat <- S / V
  K <- outer(gh$vint, gh$vint, bartlett.weight, bw = S)
  H <- mean(gh$h); H0 <- mean(g0$h)
  hac <- function(x) { xc <- x - mean(x); max(0, as.numeric(crossprod(xc, K %*% xc)) / V) }
  iid <- function(x) { xc <- x - mean(x); sum(xc^2) / (V - 1) }
  Gb  <- (mean(ghp$g) - mean(ghm$g)) / (2 * db)
  cv  <- gh$g - (Gb / H0) * g0$g
  GbN <- (mean(ghNp$g) - mean(ghNm$g)) / (2 * db)
  cN  <- ghN$g - (GbN / H0) * g0$g
  se <- c(hac = sqrt(hac(gh$g) / (V * H^2)), iid = sqrt(iid(gh$g) / (V * H^2)),
          hac.c = sqrt(hac(cv) / (V * H^2)), iid.c = sqrt(iid(cv) / (V * H^2)))
  err <- bhat - beta0
  # Fixed-b two-sided 5% critical value for this b, by inverting the p-value
  crit <- stats::uniroot(function(t) fixedb.q1.pvalue(t^2, b.rat) - 0.05, c(1.5, 6))$root
  acf1 <- function(x) as.numeric(stats::acf(x, lag.max = 1L, plot = FALSE)$acf[2])
  c(V = V, b.rat = b.rat, crit = crit, Gb = Gb,
    se.hac = se[["hac"]], se.iid = se[["iid"]], se.hac.c = se[["hac.c"]], se.iid.c = se[["iid.c"]],
    t.hac = err / se[["hac"]], t.hac.c = err / se[["hac.c"]],
    p.wald.hac   = fixedb.q1.pvalue((err / se[["hac"]])^2,   b.rat),
    p.wald.hac.c = fixedb.q1.pvalue((err / se[["hac.c"]])^2, b.rat),
    p.wald.iid   = 2 * stats::pt(-abs(err / se[["iid"]]),   df = V - 1L),
    p.wald.iid.c = 2 * stats::pt(-abs(err / se[["iid.c"]]), df = V - 1L),
    p.scr.hac    = fixedb.q1.pvalue((mean(ghN$g) / sqrt(max(1e-18, hac(ghN$g)) / V))^2, b.rat),
    p.scr.hac.c  = fixedb.q1.pvalue((mean(cN)    / sqrt(max(1e-18, hac(cN))    / V))^2, b.rat),
    p.scr.iid    = 2 * stats::pt(-abs(mean(ghN$g) / sqrt(iid(ghN$g) / V)), df = V - 1L),
    score.acf1 = acf1(gh$g), corr.acf1 = acf1(cv))
}

cells <- expand.grid(type = c("BO", "VC"), w = c("EW", "FW"), stringsAsFactors = FALSE)
rows <- list()
for (i in seq_len(nrow(cells))) {
  ty <- cells$type[i]; w <- cells$w[i]
  ff <- load.units(w, FALSE, ty); sz <- u.sz(w, ff)
  b0 <- mc.fit(est.U(w), ff, "MKT", 0)$MKT
  for (m in c(120L, 150L, 180L)) {
    f2 <- fit.u.norm(ff, "MKT", m, sizes = sz, normalize = TRUE, ref = c(MKT = b0))
    bh <- f2$par[["MKT"]]
    for (beta0 in c(1, 0)) {
      tt <- unorm.tests(bh, b0, beta0, ff, m, sz)
      rows[[length(rows) + 1L]] <- data.frame(type = ty, weighting = w, H = m / 12, beta0 = beta0,
        U.0 = b0, Unorm.two = bh, at.bound = f2$at.bound, t(tt), stringsAsFactors = FALSE)
    }
    r <- rows[[length(rows) - 1L]]
    cat(sprintf("%s %s H=%4.1f: b0=%.3f Unorm=%.3f | SE hac %.3f -> corr %.3f, iid %.3f -> corr %.3f | beta=1: Wald HAC p=%.3f (corr %.3f), iid p=%.3f, score HAC p=%.3f (corr %.3f)\n",
                ty, w, m / 12, b0, bh, r$se.hac, r$se.hac.c, r$se.iid, r$se.iid.c,
                r$p.wald.hac, r$p.wald.hac.c, r$p.wald.iid, r$p.scr.hac, r$p.scr.hac.c))
  }
}
out <- do.call(rbind, rows)
write.csv(out, file.path(out.dir, out.file), row.names = FALSE)
cat("Saved", out.file, "\n")
