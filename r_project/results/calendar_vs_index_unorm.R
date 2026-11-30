######################
### Remark D.4 extension: calendar-lag versus index-lag Bartlett weighting for the headline
### two-step scale-normalized estimator \breve U_{v,12.5} (reference beta_hat_{U,0}) and its
### first-step-corrected null-evaluated fixed-b score tests (beta = 1 and beta = 0).
### Same data, estimator and test algebra as results/empirical_g1_unorm.R (p.scr.hac.c, p.wald.hac.c);
### only the Bartlett weight matrix changes: K(|y_v - y_w|/S) on calendar vintage years versus
### K(|v - w|/S) on the integer rank of the vintage among the vintages present.
### Run from r_project/:  LANG=en_US.UTF-8 Rscript results/calendar_vs_index_unorm.R
### Output: results/figures_bovc_us_g1/calendar_vs_index_unorm.csv
######################
suppressMessages({
  source("simulation/mc_driver.R")
  source("helper/jive_pathiv_extensions.R")
})
pub <- mc.public.factors()
fc  <- unique(c("RF", setdiff(colnames(pub), "Date")))
load.units <- function(w, type) {
  d <- read.csv(sprintf("empirical/data_prepared_2026_c/preqin_cashflows_%s_North America_NAV.csv", w), stringsAsFactors = FALSE)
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

both.lags <- function(bhat, b0, beta0, ff, m, sizes, db = 1e-3) {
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
  stopifnot(identical(gh$vint, g0$vint), identical(gh$vint, ghN$vint), !is.unsorted(gh$vint))
  V <- gh$V; S <- hac.bandwidth.llsw(V); b.rat <- S / V
  H <- mean(gh$h); H0 <- mean(g0$h)
  cv <- gh$g - ((mean(ghp$g) - mean(ghm$g)) / (2 * db) / H0) * g0$g
  cN <- ghN$g - ((mean(ghNp$g) - mean(ghNm$g)) / (2 * db) / H0) * g0$g
  one <- function(vv) {
    K <- outer(vv, vv, bartlett.weight, bw = S)
    hac <- function(x) { xc <- x - mean(x); max(0, as.numeric(crossprod(xc, K %*% xc)) / V) }
    se <- sqrt(hac(cv) / (V * H^2))
    c(se = se, p.wald = fixedb.q1.pvalue(((bhat - beta0) / se)^2, b.rat),
      p.score = fixedb.q1.pvalue((mean(cN) / sqrt(max(1e-18, hac(cN)) / V))^2, b.rat))
  }
  cal <- one(gh$vint); idx <- one(seq_along(gh$vint))
  c(V = V, S = S, gaps = sum(diff(gh$vint) > 1), se.cal = cal[["se"]], se.idx = idx[["se"]],
    p.wald.cal = cal[["p.wald"]], p.wald.idx = idx[["p.wald"]],
    p.score.cal = cal[["p.score"]], p.score.idx = idx[["p.score"]])
}

rows <- list()
for (ty in c("BO", "VC")) for (w in c("EW", "FW")) {
  ff <- load.units(w, ty); sz <- u.sz(w, ff)
  b0 <- mc.fit(est.U(w), ff, "MKT", 0)$MKT
  m <- 150L
  f2 <- fit.u.norm(ff, "MKT", m, sizes = sz, normalize = TRUE, ref = c(MKT = b0))
  bh <- f2$par[["MKT"]]
  for (beta0 in c(1, 0)) {
    rows[[length(rows) + 1L]] <- data.frame(type = ty, weighting = w, H = m / 12, beta0 = beta0,
      U.0 = b0, Unorm.two = bh, at.bound = f2$at.bound, t(both.lags(bh, b0, beta0, ff, m, sz)))
  }
}
out <- do.call(rbind, rows)
write.csv(out, "results/figures_bovc_us_g1/calendar_vs_index_unorm.csv", row.names = FALSE)
print(out, digits = 4, row.names = FALSE)
