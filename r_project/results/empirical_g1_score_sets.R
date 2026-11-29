######################
### Null-score confidence sets for two-step scale-normalized U (revision_plan.md,
### decision D4 / Q7): invert the null-evaluated fixed-b Bartlett HAC score test
### over a beta grid, with and without the first-step correction, and report the
### connected pieces of each 95% set (to detect far-away "islands").
### Run from r_project/:
###   LANG=en_US.UTF-8 Rscript results/empirical_g1_score_sets.R
### Output: results/figures_bovc_us_g1/extensions/G1_score_sets.csv (summary),
###         results/figures_bovc_us_g1/extensions/G1_score_sets_grid.csv (grid)
######################
suppressMessages({
  source("simulation/mc_driver.R")
  source("helper/jive_pathiv_extensions.R")
})
out.dir <- "results/figures_bovc_us_g1/extensions"
pub <- mc.public.factors()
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

pieces <- function(grid, acc) {
  if (!any(acc)) return("empty")
  r <- rle(acc); ends <- cumsum(r$lengths); starts <- ends - r$lengths + 1L
  k <- which(r$values)
  paste(sprintf("[%.3f, %.3f]", grid[starts[k]], grid[ends[k]]), collapse = " U ")
}
n.pieces <- function(acc) sum(rle(acc)$values)

H.SET <- c(0L, 150L)   # H = 0 (U_{v,0}, for comparison) and the headline H = 12.5
db <- 1e-3
cells <- expand.grid(type = c("BO", "VC"), w = c("EW", "FW"), stringsAsFactors = FALSE)
summ <- list(); grid.rows <- list()
for (i in seq_len(nrow(cells))) {
  ty <- cells$type[i]; w <- cells$w[i]
  ff <- load.units(w, FALSE, ty); sz <- u.sz(w, ff)
  b0 <- mc.fit(est.U(w), ff, "MKT", 0)$MKT
  br <- feasible.interval(mc.domain(ff, "MKT"))
  grid <- seq(br[1], br[2], length.out = 401L)
  g0 <- u.vintage.grad.hess.1d(b0, ff, 0, sz)
  H0 <- mean(g0$h)
  for (m in H.SET) {
    A0 <- if (m > 0) compute.A.ref(ff, m, ref = c(MKT = b0)) else NULL
    Ap <- if (m > 0) compute.A.ref(ff, m, ref = c(MKT = b0 + db)) else NULL
    Am <- if (m > 0) compute.A.ref(ff, m, ref = c(MKT = b0 - db)) else NULL
    bh <- if (m > 0) fit.u.norm(ff, "MKT", m, sizes = sz, normalize = TRUE, ref = c(MKT = b0))$par[["MKT"]] else b0
    p.u <- p.c <- rep(NA_real_, length(grid))
    for (j in seq_along(grid)) {
      gN <- u.vintage.grad.hess.1d(grid[j], ff, m, sz, A0)
      if (is.null(gN)) next
      V <- gN$V; S <- hac.bandwidth.llsw(V); b.rat <- S / V
      K <- outer(gN$vint, gN$vint, bartlett.weight, bw = S)
      hac <- function(x) { xc <- x - mean(x); max(1e-18, as.numeric(crossprod(xc, K %*% xc)) / V) }
      p.u[j] <- fixedb.q1.pvalue((mean(gN$g) / sqrt(hac(gN$g) / V))^2, b.rat)
      if (m > 0) {
        gp <- u.vintage.grad.hess.1d(grid[j], ff, m, sz, Ap)
        gm <- u.vintage.grad.hess.1d(grid[j], ff, m, sz, Am)
        if (is.null(gp) || is.null(gm)) next
        Gb <- (mean(gp$g) - mean(gm$g)) / (2 * db)
        cN <- gN$g - (Gb / H0) * g0$g
        p.c[j] <- fixedb.q1.pvalue((mean(cN) / sqrt(hac(cN) / V))^2, b.rat)
      } else p.c[j] <- p.u[j]
    }
    acc.u <- is.finite(p.u) & p.u >= 0.05
    acc.c <- is.finite(p.c) & p.c >= 0.05
    grid.rows[[length(grid.rows) + 1L]] <- data.frame(type = ty, weighting = w, H = m / 12, beta = grid,
                                                      p.score = p.u, p.score.corr = p.c)
    summ[[length(summ) + 1L]] <- data.frame(type = ty, weighting = w, H = m / 12, estimate = bh,
      grid.lo = br[1], grid.hi = br[2],
      set = pieces(grid, acc.u), n.pieces = n.pieces(acc.u),
      set.corr = pieces(grid, acc.c), n.pieces.corr = n.pieces(acc.c),
      p.beta1 = p.u[which.min(abs(grid - 1))], p.beta1.corr = p.c[which.min(abs(grid - 1))],
      stringsAsFactors = FALSE)
    cat(sprintf("%s %s H=%4.1f est=%.3f\n   set:      %s\n   set corr: %s\n", ty, w, m / 12, bh,
                pieces(grid, acc.u), pieces(grid, acc.c)))
  }
}
write.csv(do.call(rbind, summ), file.path(out.dir, "G1_score_sets.csv"), row.names = FALSE)
write.csv(do.call(rbind, grid.rows), file.path(out.dir, "G1_score_sets_grid.csv"), row.names = FALSE)
cat("Saved G1_score_sets.csv and G1_score_sets_grid.csv\n")
