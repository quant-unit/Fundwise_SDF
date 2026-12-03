## Empirical duration match (main Section 3.2) under alternative flow definitions and vintage weights (referee point 3, 2026-12-02).
## Run from r_project/:  LANG=en_US.UTF-8 Rscript results/empirical_horizon_weights.R  (needs the licensed Preqin panels)
## For each series (BO/VC x EW/FW) at the headline two-step estimate (alpha = 0):
##   flows   net   = positive quarterly net cash flows (the paper's rule; reproduces Appendix D.2),
##           gross = gross distributions plus booked terminal NAV (calls set to zero; vintage origins unchanged,
##                   because vintage.origins() uses the earliest record date of the vintage);
##   weights equal (the paper's rule), calls^2 = squared pooled discounted calls (model-consistent under a static
##           multiplicative shock, since E[discounted distributions | path] = E[discounted calls | path] at theta0),
##           U0 = max(U_{v,0}, 0) (direct estimate of the pairwise shared-shock covariance c_v),
##           dist^2 = squared pooled realized discounted distributions (confounded by the shocks themselves).
## Also the two-step loading at each root. Output: results/figures_bovc_us_g1/extensions/horizon_weights.csv (Online Supplement table via results/jbes_supp_exhibits.R)
source("results/exploratory/common_load.R")
out <- "results/figures_bovc_us_g1/extensions"
load.flows <- function(w, type, gross) {
  d <- read.csv(sprintf("empirical/data_prepared_2026_c/preqin_cashflows_%s_North America_NAV.csv", w), stringsAsFactors = FALSE)
  d$Date <- as.Date(d$Date)
  if (gross) { con <- d$CON; con[is.na(con)] <- 0; d$CF <- d$CF - con }
  d$Fund.ID <- as.factor(paste(d$Fund.ID, d$type, sep = "_"))
  d <- pad.all.units(d, "first.cf", max(d$Date)); d <- merge(d, pub, by = "Date", all.x = TRUE)
  d <- d[d$type == type & d$Vintage <= 2010, ]; d$Fund.ID <- droplevels(as.factor(as.character(d$Fund.ID))); prepare.fast(d, fc)
}
pieces <- function(fp, par, sz) {        # per eligible vintage (ordered by vintage): S_div, pooled disc. distributions and calls
  par0 <- c(RF = 1, par); X <- fp$X; r0 <- min(fp$grids$k0); Tl <- nrow(X)
  G <- 1 + as.numeric(X[r0:Tl, names(par0), drop = FALSE] %*% par0)
  L <- rep(NA_real_, Tl + 1L); Sc <- L; L[r0:(Tl + 1L)] <- c(0, cumsum(log(G))); Sc[r0:(Tl + 1L)] <- c(0, cumsum(X[r0:Tl, "MKT"] / G))
  k0 <- fp$grids$k0[fp$unit.grid[fp$cf.unit]]; disc <- exp(-(L[fp$cf.row + 1L] - L[k0 + 1L])); St <- Sc[fp$cf.row + 1L] - Sc[k0 + 1L]
  g <- fp$group[fp$cf.unit]; pos <- fp$cf.val > 0; neg <- fp$cf.val < 0
  agg <- function(x, keep) { r <- numeric(fp$n.groups); s <- rowsum(x[keep], g[keep], reorder = TRUE); r[as.integer(rownames(s))] <- s[, 1]; r }
  num <- agg(fp$cf.val * disc * St, pos); den <- agg(fp$cf.val * disc, pos); cal <- agg(-fp$cf.val * disc, neg)
  szg <- numeric(fp$n.groups); s2 <- rowsum(sz, fp$group, reorder = TRUE); szg[as.integer(rownames(s2))] <- s2[, 1]
  ok <- fp$group.n >= 2L; vint <- vapply(seq_len(fp$n.groups), function(k) fp$vintage[fp$group == k][1], 0); o <- order(vint[ok])
  list(S = (num[ok] / pmax(den[ok], 1e-12))[o], dist = (den[ok] / szg[ok])[o], calls = (cal[ok] / szg[ok])[o])
}
# root = the upward crossing of the score (from negative, upward bias, to positive), as in Proposition 2;
# sign.changes counts all crossings on the grid
root <- function(H, sc) { ch <- which(sc[-1] * sc[-length(sc)] <= 0); up <- ch[sc[ch] < 0]
  if (!length(up)) return(c(NA_real_, length(ch))); i <- up[1]; c(H[i] + (0 - sc[i]) / (sc[i + 1] - sc[i]) * (H[i + 1] - H[i]), length(ch)) }
head.beta <- c(BO.EW = 1.2488, BO.FW = 1.3537, VC.EW = 1.3230, VC.FW = 1.5182)
rows <- list()
for (ty in c("BO", "VC")) for (w in c("EW", "FW")) {
  par <- c(MKT = head.beta[[paste(ty, w, sep = ".")]])
  ffn <- load.units(w, FALSE, ty); sz <- u.sz(w, ffn)
  pn <- pieces(ffn, par, sz); ref <- empirical.H0.star(ffn, par, sizes = sz)
  stopifnot(max(abs(pn$S - ref$S.eff)) < 1e-9)                        # net pieces reproduce the paper's function
  ffg <- load.flows(w, ty, TRUE); pg <- pieces(ffg, par, u.sz(w, ffg))
  stopifnot(identical(ffg$grids$k0[ffg$unit.grid], ffn$grids$k0[ffn$unit.grid]))   # inception dates unchanged
  uv <- fast.u.vintage.vec(par, ffn, 0, sizes = sz)$u
  # compounding sensitivity per eligible vintage on the horizon grid (as empirical.H0.star)
  d <- 1e-4; ok <- ffn$group.n >= 2L; rep.u <- vapply(which(ok), function(k) which(ffn$group == k)[1], 0L)
  rep.u <- rep.u[order(ffn$vintage[rep.u])]; fv <- fast.subset(ffn, seq_len(ffn$n.units) %in% rep.u); o2 <- order(fv$vintage)
  Hg <- ref$H.grid
  Scomp <- sapply(Hg, function(H) { m <- as.integer(round(12 * H))
    (log(fast.horizon.scale(par + c(MKT = d), fv, m)[o2]) - log(fast.horizon.scale(par - c(MKT = d), fv, m)[o2])) / (2 * d) })
  W <- list(equal = rep(1, length(uv)), calls2 = pn$calls^2, U0 = pmax(uv, 0), dist2 = pn$dist^2)
  for (fl in c("net", "gross")) for (wn in names(W)) {
    Sv <- if (fl == "net") pn$S else pg$S; wv <- W[[wn]] / mean(W[[wn]])
    r <- root(Hg, colMeans(wv * (Scomp - Sv)))
    b <- if (is.finite(r[1])) { m <- as.integer(round(12 * r[1])); A0 <- compute.A.ref(ffn, m, ref = c(MKT = mc.fit(est.U(w), ffn, "MKT", 0)$MKT))
      stats::optimize(function(bb) fast.u.norm.criterion(c(MKT = bb, Alpha = 0), ffn, m, sizes = sz, A.ref = A0), c(0, 3), tol = 1e-9)$minimum } else NA
    rows[[length(rows) + 1]] <- data.frame(type = ty, weighting = w, flows = fl, vintage.weights = wn, H.root = r[1], sign.changes = r[2],
                                           weight.max.min = max(W[[wn]]) / max(min(W[[wn]]), 1e-12), beta.two.step.at.root = b)
  }
  cat(sprintf("%s %s: net share of gross distributions netted: %.1f%%\n", ty, w, 100 * (1 - sum(pn$dist) / sum(pg$dist))))
}
res <- do.call(rbind, rows); print(res, digits = 3, row.names = FALSE)
write.csv(res, file.path(out, "horizon_weights.csv"), row.names = FALSE)
