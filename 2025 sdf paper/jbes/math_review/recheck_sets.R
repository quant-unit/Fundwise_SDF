# Run from r_project using LANG=en_US.UTF-8 Rscript '../2025 sdf paper/jbes/math_review/recheck_sets.R'
# No files are modified. Replay the rejected twin targets, checking the opposite
# side for acceptance on the full annual [-24,24] box, including both endpoints.
suppressMessages({
  source("simulation/mc_driver.R")
  source("helper/jive_pathiv_extensions.R")
})
pub <- mc.public.factors()
D <- mc.load.designs()
template <- function(shock) {
  mc.design(setNames(rep(15L, 100), as.character(1906:2005)),
            theta0 = c(MKT = 1.25, Alpha = 0), sigma = 0.130, shared.sd = shock,
            no.deals = 15, investment.period = 5, max.holding.period = 11.5,
            t.max = as.Date("2021-12-31"), quarterly = TRUE,
            path = list(resample = "iid", from = "1967-01-31", to = "2021-12-31"))
}
designs <- list(V25_b125_noshock = D$core_BO$design, V25_b125_2c = D$m4_shared2$design,
                V100_b125_noshock = template(0), V100_b125_2c = template(.306))
designs <- lapply(designs, function(x) { x$theta0 <- c(MKT = 1.25, Alpha = 0); x })
d <- read.csv("results/mc_extensions/AG2b_breakeven_offtruth_draws.csv")
stopifnot(all(is.finite(d$p.score.target)))
total <- with(d, table(cell,horizon))
d <- subset(d, p.score.target < .05)
# Each rejected row here already has a verified accepted point inside the box.
stopifnot(all(is.finite(d$ci.lo)), all(is.finite(d$ci.hi)),
          all(d$ci.lo <= .02 & d$ci.hi >= -.02))
replay <- function(i) {
  r <- d[i, ]
  ff <- mc.as.fast(mc.draw(designs[[r$cell]], r$rep, pub), pub, "fund")
  b <- r$b0
  g0 <- u.vintage.grad.hess.1d(b, ff, 0)
  V <- g0$V
  S <- hac.bandwidth.llsw(V)
  K <- outer(g0$vint, g0$vint, bartlett.weight, bw = S)
  m <- round(12 * r$H.years)
  norm <- function(x) compute.A.ref(ff, m, ref = c(MKT = x))
  A <- norm(b)
  # A refit of the denominator multiplies each vintage's score by the same
  # squared scale ratio as its objective. Use this identity for speed.
  index <- match(g0$vint, ff$vintage)
  diffA <- ((A/norm(b + .001))^2 - (A/norm(b - .001))^2)[index]/.002
  pval <- function(z) {
    u <- function(x) fast.u.vintage.vec(c(MKT = x, Alpha = z/1200), ff, m, A.ref = A)$u
    g <- (u(1.0001) - u(.9999))/.0002
    g <- g - mean(diffA*g)/mean(g0$h)*g0$g
    v <- g - mean(g)
    fixedb.q1.pvalue(sum(g)^2/drop(crossprod(v, K %*% v)), S/V)
  }
  target <- r$target * 1200
  stopifnot(abs(pval(target) - r$p.score.target) < 1e-6)
  above <- r$ci.lo > r$target
  below <- r$ci.hi < r$target
  old <- if (above) "above" else if (below) "below" else "both"
  found <- NA_real_
  if (above || below) {
    dir <- if (above) -1 else 1
    grid <- seq(dir*24, target, by = -dir*.05)
    for (z in grid) {
      if (pval(z) >= .05) { found <- z; break }
    }
  }
  data.frame(cell = r$cell, horizon = r$horizon, seed = r$rep, target = target,
             original.lo = 1200*r$ci.lo, old = old, new = if (is.na(found)) old else "both",
             accepted = found, p = if (is.na(found)) NA_real_ else pval(found))
}
out <- do.call(rbind, parallel::mclapply(seq_len(nrow(d)), replay, mc.cores = 3))
stopifnot(nrow(out) == nrow(d))
print(out[out$old != out$new, ])
print(total)
print(with(out, table(cell, horizon, new)))
