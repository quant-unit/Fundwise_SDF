## Referee check (2026-12-02): Buyout two-step \breve U_{v,12.5} at alpha = 0 and the first-step-corrected
## null-score test of beta = 1, on (i) the main panel, (ii) leave-one-vintage-out, (iii) the all-funds and
## NAV-trim-20 panels. Same code path as results/pillar3_exhibits.R (series.fit, alpha = 0 only).
## Run from r_project/:  LANG=en_US.UTF-8 Rscript <this file>
source("results/exploratory/common_load.R")
m12 <- 150L; db <- 1e-3
load.units2 <- function(w, vyp, type, folder, drop.vint = NULL) {
  d <- read.csv(sprintf("empirical/%s/preqin_cashflows_%s%s_North America_NAV.csv", folder, w, if (vyp) "_VYP" else ""), stringsAsFactors = FALSE)
  d$Date <- as.Date(d$Date); d$Fund.ID <- as.factor(paste(d$Fund.ID, d$type, sep = "_"))
  d <- pad.all.units(d, "first.cf", max(d$Date)); d <- merge(d, pub, by = "Date", all.x = TRUE)
  d <- d[d$type == type & d$Vintage <= 2010, ]
  if (!is.null(drop.vint)) d <- d[d$Vintage != drop.vint, ]
  d$Fund.ID <- droplevels(as.factor(as.character(d$Fund.ID))); prepare.fast(d, fc)
}
fit0 <- function(w, folder = "data_prepared_2026_c", drop.vint = NULL, ty = "BO") {
  ff <- load.units2(w, FALSE, ty, folder, drop.vint); sz <- u.sz(w, ff)
  b0 <- mc.fit(est.U(w), ff, "MKT", 0)$MKT
  A0 <- compute.A.ref(ff, m12, ref = c(MKT = b0)); Ap <- compute.A.ref(ff, m12, ref = c(MKT = b0 + db))
  Am <- compute.A.ref(ff, m12, ref = c(MKT = b0 - db))
  g0 <- u.vintage.grad.hess.1d(b0, ff, 0, sz); H0 <- mean(g0$h)
  V <- g0$V; S <- hac.bandwidth.llsw(V); b.rat <- S / V
  K <- outer(g0$vint, g0$vint, bartlett.weight, bw = S)
  hac <- function(x) { xc <- x - mean(x); max(1e-18, as.numeric(crossprod(xc, K %*% xc)) / V) }
  Q <- function(a, b, Aref = A0) fast.u.norm.criterion(c(MKT = b, Alpha = a), ff, m12, sizes = sz, A.ref = Aref)
  prof <- function(a, center) {
    for (it in 1:6) {
      g <- seq(center - 0.75, center + 0.75, by = 0.05); v <- vapply(g, function(b) Q(a, b), 0)
      if (all(v >= 1e9)) return(NA_real_)
      k <- which.min(v); if (k > 1 && k < length(g)) break
      center <- g[k]
    }
    stats::optimize(function(b) Q(a, b), c(g[max(1, k - 1)], g[min(length(g), k + 1)]), tol = 1e-9)$minimum
  }
  vv <- function(par, Aref = A0) fast.u.vintage.vec(par, ff, m12, sizes = sz, A.ref = Aref)
  gb <- function(beta, a, Aref, d = 1e-4) {
    u0 <- vv(c(MKT = beta, Alpha = a), Aref); up <- vv(c(MKT = beta + d, Alpha = a), Aref); um <- vv(c(MKT = beta - d, Alpha = a), Aref)
    list(g = (up$u - um$u) / (2 * d), h = (up$u + um$u - 2 * u0$u) / d^2)
  }
  corr.score <- function(beta, a) {
    gN <- gb(beta, a, A0); gp <- gb(beta, a, Ap); gm <- gb(beta, a, Am)
    Gb <- (mean(gp$g) - mean(gm$g)) / (2 * db)
    list(cv = gN$g - (Gb / H0) * g0$g, H = mean(gN$h))
  }
  p.score1 <- function(a) { t1 <- corr.score(1, a); fixedb.q1.pvalue((mean(t1$cv) / sqrt(hac(t1$cv) / V))^2, b.rat) }
  data.frame(w = w, folder = folder, drop = if (is.null(drop.vint)) NA else drop.vint, V = V,
             b.U0 = b0, beta.at0 = prof(0, b0), p.score.beta1.at0 = p.score1(0))
}
args <- commandArgs(TRUE); mode <- if (length(args)) args[1] else "check"
out <- list()
if (mode %in% c("check", "all")) for (w in c("EW", "FW")) out[[length(out) + 1]] <- fit0(w)
if (mode %in% c("screens", "all")) for (fo in c("data_prepared_2026_c_allfunds", "data_prepared_2026_c_navtrim20")) for (w in c("EW", "FW")) out[[length(out) + 1]] <- fit0(w, fo)
if (mode %in% c("loo", "all")) {
  vints <- sort(unique(read.csv("empirical/data_prepared_2026_c/preqin_cashflows_EW_North America_NAV.csv")$Vintage))
  vints <- vints[vints <= 2010]
  for (y in vints) for (w in c("EW", "FW")) { r <- tryCatch(fit0(w, drop.vint = y), error = function(e) NULL); if (!is.null(r)) out[[length(out) + 1]] <- r }
}
res <- do.call(rbind, out); print(res, digits = 4)
write.csv(res, sprintf("%s/referee_bo_influence_%s.csv", Sys.getenv("OUTDIR", "results/exploratory/ref1202_out"), mode), row.names = FALSE)
