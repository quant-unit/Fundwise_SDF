######################
### Buyout robustness of the headline (2026-12-02). Run from r_project/:
###   LANG=en_US.UTF-8 Rscript results/empirical_buyout_robustness.R      (needs the licensed Preqin panels)
### For each weighting (EW, FW) and each check: the two-step \breve U_{v,12.5} loading at zero abnormal return,
### the p-value of the first-step-corrected null-score test of a unit loading at zero abnormal return, the
### break-even abnormal return (root of beta_hat(alpha) = 1) and the lower end of the break-even score set.
### Checks: main sample; all funds (keeps the funds that stop reporting early); the NAV-20 screen (drops early
### stoppers whose final NAV exceeds 20% of total value); booked terminal NAVs written down by 25/50/100%;
### vintage origin at the previous December 31 instead of the vintage's first cash flow; every vintage left out
### in turn. Same code path as results/pillar3_exhibits.R (alpha = 0 and the curve).
### Output: results/figures_bovc_us_g1/extensions/buyout_robustness.csv (Online Supplement table via
### results/jbes_supp_exhibits.R). Built-in check: the main rows reproduce main Tables 2 and 3.
######################
source("results/exploratory/common_load.R")
m12 <- 150L; db <- 1e-3
out <- "results/figures_bovc_us_g1/extensions"
load.bo <- function(w, folder = "data_prepared_2026_c", drop.vint = NULL, haircut = 0, origin = "first.cf") {
  d <- read.csv(sprintf("empirical/%s/preqin_cashflows_%s_North America_NAV.csv", folder, w), stringsAsFactors = FALSE)
  d$Date <- as.Date(d$Date)
  if (haircut > 0) {                                   # write down the booked terminal NAV (last record of each fund)
    key <- paste(d$Fund.ID, d$type); last <- d$Date == ave(as.numeric(d$Date), key, FUN = max)
    con <- d$CON; con[is.na(con)] <- 0; dis <- d$DIS; dis[is.na(dis)] <- 0
    nav <- ifelse(last, d$CF - con - dis, 0); d$CF <- d$CF - haircut * nav
  }
  d$Fund.ID <- as.factor(paste(d$Fund.ID, d$type, sep = "_"))
  d <- pad.all.units(d, origin, max(d$Date)); d <- merge(d, pub, by = "Date", all.x = TRUE)
  d <- d[d$type == "BO" & d$Vintage <= 2010, ]; if (!is.null(drop.vint)) d <- d[d$Vintage != drop.vint, ]
  d$Fund.ID <- droplevels(as.factor(as.character(d$Fund.ID))); prepare.fast(d, fc)
}
check.row <- function(w, ...) {
  ff <- load.bo(w, ...); sz <- u.sz(w, ff); b0 <- mc.fit(est.U(w), ff, "MKT", 0)$MKT
  A0 <- compute.A.ref(ff, m12, ref = c(MKT = b0)); Ap <- compute.A.ref(ff, m12, ref = c(MKT = b0 + db)); Am <- compute.A.ref(ff, m12, ref = c(MKT = b0 - db))
  g0 <- u.vintage.grad.hess.1d(b0, ff, 0, sz); H0 <- mean(g0$h); V <- g0$V; S <- hac.bandwidth.llsw(V)
  K <- outer(g0$vint, g0$vint, bartlett.weight, bw = S)
  vv <- function(par, Aref) fast.u.vintage.vec(par, ff, m12, sizes = sz, A.ref = Aref)
  gb <- function(a, Aref, d = 1e-4) (vv(c(MKT = 1 + d, Alpha = a), Aref)$u - vv(c(MKT = 1 - d, Alpha = a), Aref)$u) / (2 * d)
  pf <- function(a) { s <- gb(a, A0); Gb <- (mean(gb(a, Ap)) - mean(gb(a, Am))) / (2 * db); x <- s - (Gb / H0) * g0$g; xc <- x - mean(x)
    fixedb.q1.pvalue((mean(x) / sqrt(max(1e-18, as.numeric(crossprod(xc, K %*% xc)) / V) / V))^2, S / V) }
  Q <- function(a, b) fast.u.norm.criterion(c(MKT = b, Alpha = a), ff, m12, sizes = sz, A.ref = A0)
  prof <- function(a, center) {
    for (it in 1:6) { g <- seq(center - 0.75, center + 0.75, by = 0.05); v <- vapply(g, function(b) Q(a, b), 0)
      if (all(v >= 1e9)) return(NA_real_); k <- which.min(v); if (k > 1 && k < length(g)) break; center <- g[k] }
    stats::optimize(function(b) Q(a, b), c(g[max(1, k - 1)], g[min(length(g), k + 1)]), tol = 1e-9)$minimum }
  b.at0 <- prof(0, b0)
  ab <- tryCatch(stats::uniroot(function(a) prof(a, b0 - 0.1 * 1200 * a) - 1, c(-2, 12) / 1200, tol = 1e-8)$root, error = function(e) NA_real_)
  lo <- NA_real_
  if (is.finite(ab)) { g <- seq(ab, -15 / 1200, by = -0.0625 / 1200); p <- vapply(g, pf, 0); j <- which(p < 0.05)[1]
    lo <- if (is.na(j)) -Inf else stats::uniroot(function(a) pf(a) - 0.05, c(g[j], g[j - 1]), tol = 1e-9)$root }
  data.frame(weighting = w, V = V, n.funds = ff$n.units, beta.at0 = b.at0, p.beta1.at0 = pf(0), alpha.be.pctyr = 1200 * ab, lower.end.pctyr = 1200 * lo)
}
vints <- sort(unique(read.csv("empirical/data_prepared_2026_c/preqin_cashflows_EW_North America_NAV.csv")$Vintage))
specs <- c(list(list(check = "main", args = list())),
           list(list(check = "all funds", args = list(folder = "data_prepared_2026_c_allfunds"))),
           list(list(check = "NAV-20 screen", args = list(folder = "data_prepared_2026_c_navtrim20"))),
           lapply(c(0.25, 0.5, 1), function(h) list(check = sprintf("NAV haircut %g%%", 100 * h), args = list(haircut = h))),
           list(list(check = "origin Dec 31", args = list(origin = "predetermined"))),
           lapply(vints[vints <= 2010], function(y) list(check = sprintf("drop %d", y), args = list(drop.vint = y))))
rows <- list()
for (sp in specs) for (w in c("EW", "FW")) {
  r <- tryCatch(do.call(check.row, c(list(w), sp$args)), error = function(e) NULL)
  if (is.null(r)) next
  if (grepl("^drop", sp$check) && r$V == 25) next          # vintage not in the Buyout panel
  rows[[length(rows) + 1]] <- cbind(check = sp$check, r)
}
res <- do.call(rbind, rows)
m <- res[res$check == "main", ]
stopifnot(abs(m$beta.at0 - c(1.2488, 1.3537)) < 5e-4, abs(m$p.beta1.at0 - c(0.0231, 0.0153)) < 5e-4,
          abs(m$alpha.be.pctyr - c(2.339, 3.194)) < 0.01, abs(m$lower.end.pctyr - c(0.405, 0.792)) < 0.01)
print(res, digits = 4, row.names = FALSE)
write.csv(res, file.path(out, "buyout_robustness.csv"), row.names = FALSE)
