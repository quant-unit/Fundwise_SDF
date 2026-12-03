## Sensitivity checks of the break-even sets, horizon and Buyout results (2026-12-02), run from r_project/:
##   LANG=en_US.UTF-8 Rscript <this file> [part]   part in {bw, profile, horizon, loo}
## bw      : lower end of the break-even score set and p at alpha = 0 for S in {4, 7, 10, V} (corrected and null-ref)
## profile : 97.5% fixed-b quantile when vintage score variances follow 1/n_v on the actual calendar (vs equal variances)
## horizon : empirical duration match with equal vs (discounted distributions)^2 weights (EW, net flows)
## loo     : Buyout leave-one-vintage-out break-even alpha (root of beta_hat(alpha) = 1) and set lower end
source("results/exploratory/common_load.R")
m12 <- 150L; db <- 1e-3
part <- commandArgs(TRUE)[1]
out <- Sys.getenv("OUTDIR", "results/exploratory/breakeven_checks_out")
load.units2 <- function(w, type, drop.vint = NULL) {
  d <- read.csv(sprintf("empirical/data_prepared_2026_c/preqin_cashflows_%s_North America_NAV.csv", w), stringsAsFactors = FALSE)
  d$Date <- as.Date(d$Date); d$Fund.ID <- as.factor(paste(d$Fund.ID, d$type, sep = "_"))
  d <- pad.all.units(d, "first.cf", max(d$Date)); d <- merge(d, pub, by = "Date", all.x = TRUE)
  d <- d[d$type == type & d$Vintage <= 2010, ]; if (!is.null(drop.vint)) d <- d[d$Vintage != drop.vint, ]
  d$Fund.ID <- droplevels(as.factor(as.character(d$Fund.ID))); prepare.fast(d, fc)
}
setup <- function(ty, w, drop.vint = NULL) {
  ff <- load.units2(w, ty, drop.vint); sz <- u.sz(w, ff)
  b0 <- mc.fit(est.U(w), ff, "MKT", 0)$MKT
  A0 <- compute.A.ref(ff, m12, ref = c(MKT = b0)); Ap <- compute.A.ref(ff, m12, ref = c(MKT = b0 + db)); Am <- compute.A.ref(ff, m12, ref = c(MKT = b0 - db))
  g0 <- u.vintage.grad.hess.1d(b0, ff, 0, sz); H0 <- mean(g0$h)
  vv <- function(par, Aref) fast.u.vintage.vec(par, ff, m12, sizes = sz, A.ref = Aref)
  gb <- function(beta, a, Aref, d = 1e-4) (vv(c(MKT = beta + d, Alpha = a), Aref)$u - vv(c(MKT = beta - d, Alpha = a), Aref)$u) / (2 * d)
  score <- function(a, kind) {
    if (kind == "nullref") return(gb(1, a, compute.A.ref(ff, m12, ref = c(MKT = 1, Alpha = a))))
    s <- gb(1, a, A0); Gb <- (mean(gb(1, a, Ap)) - mean(gb(1, a, Am))) / (2 * db); s - (Gb / H0) * g0$g }
  Q <- function(a, b) fast.u.norm.criterion(c(MKT = b, Alpha = a), ff, m12, sizes = sz, A.ref = A0)
  prof <- function(a, center) {
    for (it in 1:6) { g <- seq(center - 0.75, center + 0.75, by = 0.05); v <- vapply(g, function(b) Q(a, b), 0)
      if (all(v >= 1e9)) return(NA_real_); k <- which.min(v); if (k > 1 && k < length(g)) break; center <- g[k] }
    stats::optimize(function(b) Q(a, b), c(g[max(1, k - 1)], g[min(length(g), k + 1)]), tol = 1e-9)$minimum }
  list(ff = ff, sz = sz, b0 = b0, vint = g0$vint, V = g0$V, score = score, prof = prof)
}
pval <- function(x, vint, S) { V <- length(x); K <- outer(vint, vint, bartlett.weight, bw = S); xc <- x - mean(x)
  fixedb.q1.pvalue((mean(x) / sqrt(max(1e-18, as.numeric(crossprod(xc, K %*% xc)) / V) / V))^2, min(1, S / V)) }
lower.end <- function(pf, a.be, lo = -15 / 1200) {   # last rejection below a.be, refined by uniroot
  g <- seq(a.be, lo, by = -0.0625 / 1200); p <- vapply(g, pf, 0); j <- which(p < 0.05)[1]
  if (is.na(j)) return(-Inf); stats::uniroot(function(a) pf(a) - 0.05, c(g[j], g[j - 1]), tol = 1e-9)$root * 1200 }
abe <- c(BO.EW = 2.3389, BO.FW = 3.1940, VC.EW = 3.3917, VC.FW = 5.5814) / 1200

if (part == "bw") {
  rows <- list()
  for (ty in c("BO", "VC")) for (w in c("EW", "FW")) { st <- setup(ty, w); k <- paste(ty, w, sep = ".")
    for (S in c(4, 7, 10, st$V)) for (kind in c("corr", "nullref")) {
      pf <- function(a) pval(st$score(a, kind), st$vint, S)
      rows[[length(rows) + 1]] <- data.frame(series = k, S = S, b = round(min(1, S / st$V), 3), kind = kind, p.at0 = pf(0), lower.end = lower.end(pf, abe[[k]])) } }
  r <- do.call(rbind, rows); print(r, digits = 3, row.names = FALSE); write.csv(r, file.path(out, "sens_bw.csv"), row.names = FALSE)
}
if (part == "profile") {
  set.seed(1); R <- 200000
  for (ty in c("BO", "VC")) { ff <- load.units("EW", FALSE, ty); g0 <- u.vintage.grad.hess.1d(1, ff, 0)
    nv <- as.numeric(table(ff$vintage[!duplicated(ff$fund.id)])[as.character(g0$vint)]); V <- length(g0$vint); S <- hac.bandwidth.llsw(V)
    K <- outer(g0$vint, g0$vint, bartlett.weight, bw = S)
    sim <- function(lam) { Z <- matrix(rnorm(R * V), V) * sqrt(lam); m <- colMeans(Z); Zc <- sweep(Z, 2, m)
      lamhat <- colSums(Zc * (K %*% Zc)) / V; t <- m / sqrt(lamhat / V); quantile(abs(t), 0.95) }
    cat(sprintf("%s: V %d, n_v %d..%d | 95%% two-sided critical value: equal variances %.3f | variance prop. to 1/n_v %.3f | KV table %.3f\n",
                ty, V, min(nv), max(nv), sim(rep(1, V)), sim(1 / nv), sqrt(stats::uniroot(function(W) fixedb.q1.pvalue(W, S / V) - 0.05, c(2, 30))$root)))
  }
}
if (part == "horizon") {
  div2 <- function(fp, par) {   # copy of empirical.div.sensitivity (arithmetic, param MKT) that also returns den per fund
    par0 <- c(RF = 1, par); X <- fp$X; r0 <- min(fp$grids$k0); Tlen <- nrow(X)
    L <- rep(NA_real_, Tlen + 1L); S.cum <- rep(NA_real_, Tlen + 1L)
    G <- 1 + as.numeric(X[r0:Tlen, names(par0), drop = FALSE] %*% par0)
    L[r0:(Tlen + 1L)] <- c(0, cumsum(log(G))); S.cum[r0:(Tlen + 1L)] <- c(0, cumsum(X[r0:Tlen, "MKT"] / G))
    pos <- fp$cf.val > 0; u.id <- fp$cf.unit[pos]; g.id <- fp$group[u.id]; k0.u <- fp$grids$k0[fp$unit.grid[u.id]]; row.u <- fp$cf.row[pos]
    disc <- exp(-(L[row.u + 1L] - L[k0.u + 1L])); S.t <- S.cum[row.u + 1L] - S.cum[k0.u + 1L]; val.d <- fp$cf.val[pos] * disc
    num <- numeric(fp$n.groups); den <- numeric(fp$n.groups)
    rn <- rowsum(val.d * S.t, g.id, reorder = TRUE); num[as.integer(rownames(rn))] <- rn[, 1]
    rd <- rowsum(val.d, g.id, reorder = TRUE); den[as.integer(rownames(rd))] <- rd[, 1]
    ok <- fp$group.n >= 2L; vint.all <- vapply(seq_len(fp$n.groups), function(k) fp$vintage[fp$group == k][1], 0); ord <- order(vint.all[ok])
    neg <- fp$cf.val < 0; u2 <- fp$cf.unit[neg]; g2 <- fp$group[u2]; k02 <- fp$grids$k0[fp$unit.grid[u2]]
    callv <- rowsum(-fp$cf.val[neg] * exp(-(L[fp$cf.row[neg] + 1L] - L[k02 + 1L])), g2, reorder = TRUE); cal <- numeric(fp$n.groups); cal[as.integer(rownames(callv))] <- callv[, 1]
    list(S = (num[ok] / pmax(den[ok], 1e-12))[ord], den = (den[ok] / fp$group.n[ok])[ord], calls = (cal[ok] / fp$group.n[ok])[ord]) }
  for (ty in c("BO", "VC")) { ff <- load.units("EW", FALSE, ty); par <- c(MKT = if (ty == "BO") 1.249 else 1.323)
    r <- empirical.H0.star(ff, par); x <- div2(ff, par)
    stopifnot(max(abs(x$S - r$S.eff)) < 1e-10)
    w <- x$den^2; w <- w / mean(w)
    d <- 1e-4; ok <- ff$group.n >= 2L; rep.u <- vapply(which(ok), function(k) which(ff$group == k)[1], 0L)
    rep.u <- rep.u[order(ff$vintage[rep.u])]; fp.v <- fast.subset(ff, seq_len(ff$n.units) %in% rep.u); ord2 <- order(fp.v$vintage)
    gap <- vapply(r$H.grid, function(H) { m <- as.integer(round(12 * H))
      Sc <- (log(fast.horizon.scale(par + c(MKT = d), fp.v, m)[ord2]) - log(fast.horizon.scale(par - c(MKT = d), fp.v, m)[ord2])) / (2 * d)
      c(eq = mean(Sc - x$S), wt = mean(w * (Sc - x$S))) }, c(eq = 0, wt = 0))
    root <- function(sc) { ch <- which(sc[-1] * sc[-length(sc)] <= 0); if (!length(ch)) return(c(NA, 0)); i <- ch[1]
      c(r$H.grid[i] + (0 - sc[i]) / (sc[i + 1] - sc[i]) * (r$H.grid[i + 1] - r$H.grid[i]), length(ch)) }
    re <- root(gap["eq", ]); rw <- root(gap["wt", ])
    uv <- fast.u.vintage.vec(par, ff, 0)$u; wu <- pmax(uv, 0); wu <- wu / mean(wu); wc <- x$calls^2; wc <- wc / mean(wc)
    gap2 <- vapply(r$H.grid, function(H) { m <- as.integer(round(12 * H))
      Sc <- (log(fast.horizon.scale(par + c(MKT = d), fp.v, m)[ord2]) - log(fast.horizon.scale(par - c(MKT = d), fp.v, m)[ord2])) / (2 * d)
      c(calls = mean(wc * (Sc - x$S)), u = mean(wu * (Sc - x$S))) }, c(calls = 0, u = 0))
    rc <- root(gap2["calls", ]); ru <- root(gap2["u", ])
    cat(sprintf("   %s: weights (disc. calls)^2 -> %.2f yr (max/min %.2f, CV %.2f; mean disc. calls %.2f) | weights max(U_v0,0) -> %.2f yr (%d of %d vintages positive)\n",
                ty, rc[1], max(wc) / min(wc), sd(wc), mean(x$calls), ru[1], sum(uv > 0), length(uv)))
    cat(sprintf("%s EW at beta %.3f: equal weights %.2f yr (paper fn %.2f; %d sign changes) | weights (disc. distributions)^2 %.2f yr (%d sign changes) | weight max/min %.2f, CV %.2f\n",
                ty, par[["MKT"]], re[1], r$H.star, re[2], rw[1], rw[2], max(w) / min(w), sd(w)))
  }
}
if (part == "loo") {
  vints <- sort(unique(read.csv("empirical/data_prepared_2026_c/preqin_cashflows_EW_North America_NAV.csv")$Vintage)); rows <- list()
  bo.v <- vints[vints <= 2010]
  for (y in c(NA, bo.v)) for (w in c("EW", "FW")) {
    st <- tryCatch(setup("BO", w, if (is.na(y)) NULL else y), error = function(e) NULL); if (is.null(st)) next
    if (!is.na(y) && length(st$vint) == 25) next
    f1 <- function(a) st$prof(a, st$b0 - 0.1 * 1200 * a) - 1
    ab <- tryCatch(stats::uniroot(f1, c(-2, 12) / 1200, tol = 1e-8)$root * 1200, error = function(e) NA_real_)
    pf <- function(a) pval(st$score(a, "corr"), st$vint, hac.bandwidth.llsw(st$V))
    rows[[length(rows) + 1]] <- data.frame(w = w, drop = y, V = st$V, beta.at0 = st$prof(0, st$b0), alpha.be = ab,
                                           lower.end = if (is.finite(ab)) lower.end(pf, ab / 1200) else NA, p.at0 = pf(0))
  }
  r <- do.call(rbind, rows); print(r, digits = 3, row.names = FALSE); write.csv(r, file.path(out, "sens_loo.csv"), row.names = FALSE)
}
