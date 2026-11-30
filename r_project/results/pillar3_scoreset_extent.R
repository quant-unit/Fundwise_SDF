######################
### Extent of the break-even score sets beyond the grid of main Table 3 (A-G3 follow-up, 2026-11-30).
### pillar3_exhibits.R inverts the null-score test of beta = 1 on alpha in [-15%, +9%] a year. This
### script evaluates the same first-step-corrected fixed-b null-score statistic outside that grid,
### over the whole alpha box of Theta (+-24% a year), to document that every set is open above
### (the statistic levels off below the critical value) and whether any series gains a piece below
### the grid. It also records the full-beta score statistic at alpha = 0 for large beta, where the
### same levelling-off leaves full beta score sets unbounded above.
### Same estimator, reference, correction and HAC as pillar3_exhibits.R (corr.score / p.score1).
### Needs the licensed Preqin sample (empirical/data_prepared_2026_c/, from empirical/prep_preqin.R).
### Run from r_project/ (or the replication archive root):  LANG=en_US.UTF-8 Rscript results/pillar3_scoreset_extent.R
### Output: results/figures_bovc_us_g1/pillar3/pillar3_scoreset_extent.csv
######################
source("results/exploratory/common_load.R")
p3.dir <- "results/figures_bovc_us_g1/pillar3"
dir.create(p3.dir, recursive = TRUE, showWarnings = FALSE)
m12 <- 150L; db <- 1e-3
a.hi <- seq(9, 24, by = 0.5)       # % a year, above the grid up to the alpha bound of Theta
a.lo <- seq(-24, -15, by = 0.5)    # % a year, below the grid down to the alpha bound of Theta
b.big <- seq(2, 3.9, by = 0.1)     # full-beta score statistic at alpha = 0, up to near the positivity floor

series.extent <- function(ty, w) {
  ff <- load.units(w, FALSE, ty); sz <- u.sz(w, ff)
  b0 <- mc.fit(est.U(w), ff, "MKT", 0)$MKT
  A0 <- compute.A.ref(ff, m12, ref = c(MKT = b0)); Ap <- compute.A.ref(ff, m12, ref = c(MKT = b0 + db))
  Am <- compute.A.ref(ff, m12, ref = c(MKT = b0 - db))
  g0 <- u.vintage.grad.hess.1d(b0, ff, 0, sz); H0 <- mean(g0$h)
  V <- g0$V; S <- hac.bandwidth.llsw(V); b.rat <- S / V
  K <- outer(g0$vint, g0$vint, bartlett.weight, bw = S)
  hac <- function(x) { xc <- x - mean(x); max(1e-18, as.numeric(crossprod(xc, K %*% xc)) / V) }
  crit <- stats::uniroot(function(t) fixedb.q1.pvalue(t^2, b.rat) - 0.05, c(1.5, 6))$root
  vv <- function(par, Aref) fast.u.vintage.vec(par, ff, m12, sizes = sz, A.ref = Aref)
  gb <- function(beta, a, Aref, d = 1e-4) {
    u0 <- vv(c(MKT = beta, Alpha = a), Aref); up <- vv(c(MKT = beta + d, Alpha = a), Aref); um <- vv(c(MKT = beta - d, Alpha = a), Aref)
    if (is.null(u0) || is.null(up) || is.null(um)) return(NULL)
    (up$u - um$u) / (2 * d)
  }
  # null-evaluated corrected score statistic at (a, beta); also the largest single-vintage share of the
  # centered sum of squares and the number of positive vintage scores (sign split)
  stat <- function(beta, a) {
    gN <- gb(beta, a, A0); gp <- gb(beta, a, Ap); gm <- gb(beta, a, Am)
    if (is.null(gN) || is.null(gp) || is.null(gm)) return(c(t = NA_real_, p = NA_real_, top.share = NA_real_, n.pos = NA_real_))
    cv <- gN - ((mean(gp) - mean(gm)) / (2 * db) / H0) * g0$g
    t <- mean(cv) / sqrt(hac(cv) / V); xc <- cv - mean(cv)
    c(t = t, p = fixedb.q1.pvalue(t^2, b.rat), top.share = max(xc^2) / sum(xc^2), n.pos = sum(cv > 0))
  }
  hi <- vapply(a.hi, function(ay) stat(1, ay / 1200), numeric(4))
  lo <- vapply(a.lo, function(ay) stat(1, ay / 1200), numeric(4))
  bb <- vapply(b.big, function(b) stat(b, 0), numeric(4))
  acc.lo <- a.lo[is.finite(lo["p", ]) & lo["p", ] >= 0.05]
  data.frame(type = ty, weighting = w, V = V, crit = crit,
    hi.alpha.from = min(a.hi), hi.alpha.to = max(a.hi), hi.all.accept = all(is.finite(hi["p", ]) & hi["p", ] >= 0.05),
    hi.max.abs.t = max(abs(hi["t", ])), hi.min.p = min(hi["p", ]), hi.max.top.share = max(hi["top.share", ]),
    hi.min.n.neg = min(V - hi["n.pos", ]),
    lo.alpha.from = min(a.lo), lo.alpha.to = max(a.lo), lo.n.accept = length(acc.lo),
    lo.accept.min = if (length(acc.lo)) min(acc.lo) else NA_real_, lo.accept.max = if (length(acc.lo)) max(acc.lo) else NA_real_,
    lo.max.p = max(lo["p", ]),
    bfull.beta.from = min(b.big), bfull.beta.to = max(b.big), bfull.all.accept = all(is.finite(bb["p", ]) & bb["p", ] >= 0.05),
    bfull.max.abs.t = max(abs(bb["t", ])), bfull.max.top.share = max(bb["top.share", ]), bfull.min.n.neg = min(V - bb["n.pos", ]),
    stringsAsFactors = FALSE)
}

jobs <- expand.grid(w = c("EW", "FW"), ty = c("BO", "VC"), stringsAsFactors = FALSE)
res <- parallel::mclapply(seq_len(nrow(jobs)), function(i) series.extent(jobs$ty[i], jobs$w[i]), mc.cores = 4L)
bad <- !vapply(res, is.data.frame, TRUE); if (any(bad)) stop("failed: ", paste(unlist(res[bad]), collapse = " | "))
out <- do.call(rbind, res)
print(out, digits = 3, row.names = FALSE)
write.csv(out, file.path(p3.dir, "pillar3_scoreset_extent.csv"), row.names = FALSE)
cat("Saved pillar3_scoreset_extent.csv\n")
