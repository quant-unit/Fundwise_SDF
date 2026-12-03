## Proof check (2026-12-02): break-even score sets under three versions of the null-score test of beta = 1 at alpha.
##  corr   : the paper's first-step-corrected score c_v (reference (0, beta_hat_{U,0}))  -> must reproduce Table 3
##  uncorr : same second-step score s_v without the first-step correction term
##  nullref: no first step; reference fixed at the null point (alpha, 1), score s_v of \breve U at (alpha, 1)
## Also: Bartlett-variance decomposition of corr at the paper's lower endpoint.
## Run from r_project/:  LANG=en_US.UTF-8 Rscript <this file>
source("results/exploratory/common_load.R")
m12 <- 150L; db <- 1e-3
a.grid <- seq(-15, 9, by = 0.25) / 1200
run <- function(ty, w) {
  ff <- load.units(w, FALSE, ty); sz <- u.sz(w, ff)
  b0 <- mc.fit(est.U(w), ff, "MKT", 0)$MKT
  A0 <- compute.A.ref(ff, m12, ref = c(MKT = b0)); Ap <- compute.A.ref(ff, m12, ref = c(MKT = b0 + db))
  Am <- compute.A.ref(ff, m12, ref = c(MKT = b0 - db))
  g0 <- u.vintage.grad.hess.1d(b0, ff, 0, sz); H0 <- mean(g0$h)
  V <- g0$V; S <- hac.bandwidth.llsw(V); b.rat <- S / V
  K <- outer(g0$vint, g0$vint, bartlett.weight, bw = S)
  bq <- function(x, y = x) { xc <- x - mean(x); yc <- y - mean(y); as.numeric(crossprod(xc, K %*% yc)) / V }
  vv <- function(par, Aref) fast.u.vintage.vec(par, ff, m12, sizes = sz, A.ref = Aref)
  gb <- function(beta, a, Aref, d = 1e-4) {
    up <- vv(c(MKT = beta + d, Alpha = a), Aref); um <- vv(c(MKT = beta - d, Alpha = a), Aref)
    (up$u - um$u) / (2 * d)
  }
  # check: reference with Alpha = 0 equals reference without Alpha
  chk <- max(abs(compute.A.ref(ff, m12, ref = c(MKT = 1, Alpha = 0)) - compute.A.ref(ff, m12, ref = c(MKT = 1))))
  pv <- function(x) fixedb.q1.pvalue((mean(x) / sqrt(max(1e-18, bq(x)) / V))^2, b.rat)
  parts <- function(a) {
    s <- gb(1, a, A0); Gb <- (mean(gb(1, a, Ap)) - mean(gb(1, a, Am))) / (2 * db)
    corr.term <- -(Gb / H0) * g0$g
    sn <- gb(1, a, compute.A.ref(ff, m12, ref = c(MKT = 1, Alpha = a)))
    list(s = s, corr.term = corr.term, Gb = Gb, sn = sn)
  }
  rows <- lapply(a.grid, function(a) { p <- parts(a)
    data.frame(type = ty, w = w, alpha.pctyr = 1200 * a, p.corr = pv(p$s + p$corr.term), p.uncorr = pv(p$s), p.nullref = pv(p$sn),
               Gb = p$Gb, sum.g0 = sum(g0$g),
               lam.s = bq(p$s), lam.term = bq(p$corr.term), lam.cross = 2 * bq(p$s, p$corr.term)) })
  d <- do.call(rbind, rows); d$fo.check <- chk; d
}
res <- do.call(rbind, list(run("BO", "EW"), run("BO", "FW"), run("VC", "EW"), run("VC", "FW")))
write.csv(res, file.path(Sys.getenv("OUTDIR", "results/exploratory/ref1202_out"), "restricted_target_check.csv"), row.names = FALSE)
# lower end of the accepted piece that contains the point break-even (from the grid; Table 3 uses root-finding)
abe <- c(BO.EW = 2.34, BO.FW = 3.19, VC.EW = 3.39, VC.FW = 5.58)
for (k in names(abe)) { z <- res[paste(res$type, res$w, sep = ".") == k, ]
  lo <- function(p) { acc <- p >= 0.05; i <- max(which(z$alpha.pctyr <= abe[[k]])); if (!acc[i]) return(NA); while (i > 1 && acc[i - 1]) i <- i - 1; z$alpha.pctyr[i] }
  i0 <- which(abs(z$alpha.pctyr) < 1e-9)
  cat(sprintf("%s: lower end (grid, 0.25%%/yr) corr %s | uncorr %s | nullref %s ; p at alpha=0: corr %.3f uncorr %.3f nullref %.3f ; max|sum g0| %.1e ; ref check %.1e\n",
              k, lo(z$p.corr), lo(z$p.uncorr), lo(z$p.nullref), z$p.corr[i0], z$p.uncorr[i0], z$p.nullref[i0], max(abs(z$sum.g0)), z$fo.check[1]))
}
