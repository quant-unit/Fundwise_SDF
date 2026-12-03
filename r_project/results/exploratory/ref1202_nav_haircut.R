## Point 5: Buyout headline under terminal-NAV haircuts h (booked NAV multiplied by 1 - h)
source("results/exploratory/common_load.R")
m12 <- 150L; db <- 1e-3
loadh <- function(w, type, h) {
  d <- read.csv(sprintf("empirical/data_prepared_2026_c/preqin_cashflows_%s_North America_NAV.csv", w), stringsAsFactors = FALSE)
  d$Date <- as.Date(d$Date); key <- paste(d$Fund.ID, d$type)
  last <- d$Date == ave(as.numeric(d$Date), key, FUN = max)
  nav.booked <- ifelse(last, d$CF - d$CON - d$DIS, 0); nav.booked[is.na(nav.booked)] <- 0
  if (h == 0) { chk <- d[last & d$type == type & d$Vintage <= 2010, ]; cat(sprintf("  check %s %s: booked NAV vs NAV column max abs diff %.2e; NAV share of value %.3f\n", type, w,
      max(abs((chk$CF - chk$CON - chk$DIS) - chk$NAV), na.rm = TRUE), sum(pmax(chk$CF - chk$CON - chk$DIS, 0)) / sum(pmax(d$DIS[d$type == type & d$Vintage <= 2010], 0), pmax(chk$CF - chk$CON - chk$DIS, 0)))) }
  d$CF <- d$CF - h * nav.booked
  d$Fund.ID <- as.factor(paste(d$Fund.ID, d$type, sep = "_"))
  d <- pad.all.units(d, "first.cf", max(d$Date)); d <- merge(d, pub, by = "Date", all.x = TRUE)
  d <- d[d$type == type & d$Vintage <= 2010, ]; d$Fund.ID <- droplevels(as.factor(as.character(d$Fund.ID))); prepare.fast(d, fc)
}
for (w in c("EW", "FW")) for (h in c(0, 0.25, 0.5, 1)) {
  ff <- loadh(w, "BO", h); sz <- u.sz(w, ff); b0 <- mc.fit(est.U(w), ff, "MKT", 0)$MKT
  A0 <- compute.A.ref(ff, m12, ref = c(MKT = b0)); Ap <- compute.A.ref(ff, m12, ref = c(MKT = b0 + db)); Am <- compute.A.ref(ff, m12, ref = c(MKT = b0 - db))
  g0 <- u.vintage.grad.hess.1d(b0, ff, 0, sz); H0 <- mean(g0$h); V <- g0$V; S <- hac.bandwidth.llsw(V); K <- outer(g0$vint, g0$vint, bartlett.weight, bw = S)
  vv <- function(par, Aref) fast.u.vintage.vec(par, ff, m12, sizes = sz, A.ref = Aref)
  gb <- function(beta, a, Aref, d = 1e-4) (vv(c(MKT = beta + d, Alpha = a), Aref)$u - vv(c(MKT = beta - d, Alpha = a), Aref)$u) / (2 * d)
  pf <- function(a) { s <- gb(1, a, A0); Gb <- (mean(gb(1, a, Ap)) - mean(gb(1, a, Am))) / (2 * db); x <- s - (Gb / H0) * g0$g; xc <- x - mean(x)
    fixedb.q1.pvalue((mean(x) / sqrt(as.numeric(crossprod(xc, K %*% xc)) / V / V))^2, S / V) }
  Q <- function(a, b) fast.u.norm.criterion(c(MKT = b, Alpha = a), ff, m12, sizes = sz, A.ref = A0)
  bh <- function(a) stats::optimize(function(b) Q(a, b), c(0, 3), tol = 1e-9)$minimum
  ab <- tryCatch(stats::uniroot(function(a) bh(a) - 1, c(-2, 12) / 1200, tol = 1e-8)$root * 1200, error = function(e) NA)
  g <- seq(ab / 1200, -15 / 1200, by = -0.0625 / 1200); p <- vapply(g, pf, 0); j <- which(p < 0.05)[1]
  lo <- if (is.na(j)) -Inf else stats::uniroot(function(a) pf(a) - 0.05, c(g[j], g[j - 1]), tol = 1e-9)$root * 1200
  cat(sprintf("BO %s haircut %3.0f%%: beta(0) %.3f | p(beta=1 at 0) %.3f | break-even %.2f %%/yr | set lower end %.2f\n", w, 100 * h, bh(0), pf(0), ab, lo))
}
