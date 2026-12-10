# ==============================================================================
# Data for Figure R.2 (figure_r_atoms.tex): the black box in three panels
#   A  Inside:  an unrebalanced pool's loading drifts although each atom's is fixed
#               (prop:r_atom_aggregation(c), Section R.4 illustration)
#   B  Outside: the stream pins down only low-order moments of the mix
#               (prop:r_type_count)
#   C  Pricing: one deflator prices the pool on average (P); path by path (X)
#               it takes one benchmark per type (prop:r_one_or_all)
#
# Economy: the Panel A economy of Table R.6 (rf = 3%, mu_F = 7%, sigma = 16%,
# monthly steps, 7 years) in its binomial version: each month the log market
# return is m +/- s with probability 1/2, with m and s matching the monthly
# mean and volatility of the Black-Scholes log return. Every value below
# depends on the path only through the number k of up-months, so all
# quantiles and expectations are exact sums over k ~ Binomial(t, 1/2); no
# Monte Carlo error. Gross benchmark returns stay positive for all loadings
# used here, including the growth-optimal loading.
#
# Run from anywhere:  Rscript generate_figure_r_atoms_data.R
# Then:               xelatex/pdflatex figure_r_atoms.tex  (see that file)
# ==============================================================================

args     <- commandArgs(trailingOnly = FALSE)
this_dir <- dirname(normalizePath(sub("^--file=", "", args[grep("^--file=", args)])))
out_dir  <- file.path(this_dir, "data")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ---------------------------------------------------------------- economy
T_hor <- 7; dt <- 1 / 12; n <- as.integer(round(T_hor / dt))
rf <- 0.03; mu_F <- 0.07; sigma <- 0.16
Rf <- exp(rf * dt)
m  <- (rf + mu_F - 0.5 * sigma^2) * dt
s  <- sigma * sqrt(dt)
Fu <- exp(m + s) - Rf; Fd <- exp(m - s) - Rf          # monthly excess return, up / down
G  <- function(b) c(up = Rf + b * Fu, dn = Rf + b * Fd)  # gross benchmark return

# Conditional growth-optimal loading: 0.5 Fu/(Rf + b Fu) + 0.5 Fd/(Rf + b Fd) = 0
b_star <- -Rf * (Fu + Fd) / (2 * Fu * Fd)

# Value of one dollar in atom b after t months with k up-months
Nk <- function(b, t, k) { g <- G(b); g[["up"]]^k * g[["dn"]]^(t - k) }

# Weighted quantile of a discrete distribution
wq <- function(x, p, probs) { o <- order(x); cp <- cumsum(p[o]); sapply(probs, function(q) x[o][which(cp >= q - 1e-12)[1]]) }

# ---------------------------------------------------------------- pools
box1 <- list(b = c(0.5, 2.0),         w = c(0.5, 0.5))            # the R.4 static pool
box2 <- list(b = c(0.25, 1.25, 2.25), w = c(9, 14, 9) / 32)       # same mean, variance, skewness
atom <- list(b = 1.25,                w = 1)                       # same mean only
pool_val  <- function(P, t, k) Reduce(`+`, Map(function(b, w) w * Nk(b, t, k), P$b, P$w))
pool_beta <- function(P, t, k) Reduce(`+`, Map(function(b, w) w * b * Nk(b, t, k), P$b, P$w)) / pool_val(P, t, k)

mom <- function(P, p) sum(P$w * (P$b - sum(P$w * P$b))^p)
stopifnot(abs(sum(box2$w * box2$b) - 1.25) < 1e-14, abs(mom(box2, 2) - mom(box1, 2)) < 1e-14,
          abs(mom(box2, 3) - mom(box1, 3)) < 1e-14)

# ---------------------------------------------------------------- Panel A and B by month
rows <- lapply(seq(0L, n, by = 2L), function(t) {                     # even months: avoids the binomial odd/even zigzag
  k <- 0:t; p <- dbinom(k, t, 0.5)
  bA <- pool_beta(box1, t, k)
  V1 <- pool_val(box1, t, k)
  g2 <- 100 * (pool_val(box2, t, k) / V1 - 1)
  g3 <- 100 * (pool_val(atom, t, k) / V1 - 1)
  qa <- wq(bA, p, c(0.05, 0.25, 0.50, 0.75, 0.95))
  q2 <- wq(g2, p, c(0.05, 0.50, 0.95)); q3 <- wq(g3, p, c(0.05, 0.50, 0.95))
  data.frame(year = t * dt,
             beta_q05 = qa[1], beta_q25 = qa[2], beta_q50 = qa[3], beta_q75 = qa[4], beta_q95 = qa[5],
             box2_q05 = q2[1], box2_q50 = q2[2], box2_q95 = q2[3],
             atom_q05 = q3[1], atom_q50 = q3[2], atom_q95 = q3[3])
})
AB <- do.call(rbind, rows)
write.csv(AB, file.path(out_dir, "panelA_by_month.csv"), row.names = FALSE, quote = FALSE)

# Three illustrative paths: from 4,000 simulated up/down sequences, the ones whose
# year-7 pool loading lies closest to the 10th, 50th, and 90th percentiles.
set.seed(20261210)
U   <- matrix(rbinom(4000 * n, 1, 0.5), 4000, n)
K   <- cbind(0L, t(apply(U, 1, cumsum)))                   # up-months by month 0..n
b7  <- pool_beta(box1, n, K[, n + 1])
p7  <- dbinom(0:n, n, 0.5)
tgt <- wq(pool_beta(box1, n, 0:n), p7, c(0.10, 0.50, 0.90))
pick <- sapply(tgt, function(x) which.min(abs(b7 - x)))
paths <- data.frame(year = (0:n) * dt,
                    low = pool_beta(box1, 0:n, K[pick[1], ]),
                    mid = pool_beta(box1, 0:n, K[pick[2], ]),
                    high = pool_beta(box1, 0:n, K[pick[3], ]))
write.csv(paths, file.path(out_dir, "panelA_paths.csv"), row.names = FALSE, quote = FALSE)

# ---------------------------------------------------------------- Panel C at year 7
k  <- 0:n; p <- p7
V1 <- pool_val(box1, n, k)
pv_gop  <- V1 / Nk(b_star, n, k)                                         # one deflator for all
pv_type <- Reduce(`+`, Map(function(b, w) w * Nk(b, n, k) / Nk(b, n, k), box1$b, box1$w))  # one per type
pv_own  <- V1 / Nk(sum(box1$w * box1$b), n, k)                          # single benchmark at inception loading
x_k <- k * (m + s) + (n - k) * (m - s) - n * rf * dt                    # year-7 log excess market return log(S/B)
keep <- x_k >= -0.66 - 2 * s & x_k <= 1.46 + 2 * s                     # plotted range plus one point each side
write.csv(data.frame(k = k, x = x_k, prob = p, dens = p / (2 * s),
                     gap_box2 = 100 * (pool_val(box2, n, k) / V1 - 1),
                     gap_atom = 100 * (pool_val(atom, n, k) / V1 - 1),
                     pv_gop = pv_gop, pv_type = pv_type, pv_own = pv_own)[keep, ],
          file.path(out_dir, "panelBC_by_outcome.csv"), row.names = FALSE, quote = FALSE)
# Outcome density as a closed outline over the plotted range [-0.66, 1.46] (zero at both ends)
xin <- x_k >= -0.66 & x_k <= 1.46
write.csv(data.frame(x = c(-0.66, x_k[xin], 1.46), dens = c(0, p[xin] / (2 * s), 0)),
          file.path(out_dir, "panelBC_density.csv"), row.names = FALSE, quote = FALSE)

# ---------------------------------------------------------------- checks and numbers for the text
cat("=== Figure R.2 data (binomial Panel A economy, exact over all 2^84 paths) ===\n")
cat(sprintf("monthly up/down excess return %.5f / %.5f; growth-optimal loading b* = %.4f\n", Fu, Fd, b_star))
cat(sprintf("min gross return over loadings in {0.25,...,2.25, b*}: %.4f (positive)\n",
            min(sapply(c(0.25, 0.5, 1.25, 2, 2.25, b_star), function(b) min(G(b))))))
for (b in c(0.5, 2.0, 0.25, 1.25, 2.25))
  cat(sprintf("  E[N_7(%.2f) / N*_7] = %.15f\n", b, sum(p * Nk(b, n, k) / Nk(b_star, n, k))))
cat(sprintf("Panel A, year-7 pool loading: inception %.2f; median %.3f, p5 %.3f, p95 %.3f\n",
            sum(box1$w * box1$b), tail(AB$beta_q50, 1), tail(AB$beta_q05, 1), tail(AB$beta_q95, 1)))
cat("  (Section R.4 text, Black-Scholes Monte Carlo: median 1.40, p5 1.02, p95 1.71)\n")
cat(sprintf("Panel A, sample paths at year 7: %.3f, %.3f, %.3f (targets %.3f, %.3f, %.3f)\n",
            paths$low[n + 1], paths$mid[n + 1], paths$high[n + 1], tgt[1], tgt[2], tgt[3]))
cat(sprintf("Panel B, year 7, value gap to box 1 (%%): box 2 [p5 %.3f, p50 %.3f, p95 %.3f]; atom 1.25 [p5 %.2f, p50 %.2f, p95 %.2f]\n",
            tail(AB$box2_q05, 1), tail(AB$box2_q50, 1), tail(AB$box2_q95, 1),
            tail(AB$atom_q05, 1), tail(AB$atom_q50, 1), tail(AB$atom_q95, 1)))
cat(sprintf("Panel B, max |gap| over months 0..84 and paths with prob. >= 1e-6: box 2 %.3f%%, atom %.2f%%\n",
            max(sapply(0:n, function(t) { kk <- 0:t; ok <- dbinom(kk, t, .5) >= 1e-6
              max(abs(100 * (pool_val(box2, t, kk) / pool_val(box1, t, kk) - 1))[ok]) })),
            max(sapply(0:n, function(t) { kk <- 0:t; ok <- dbinom(kk, t, .5) >= 1e-6
              max(abs(100 * (pool_val(atom, t, kk) / pool_val(box1, t, kk) - 1))[ok]) }))))
cat(sprintf("Panel C, year 7: one deflator  E = %.15f, SD %.3f, p5 %.3f, p95 %.3f, P(|PV-1| > 0.2) = %.3f\n",
            sum(p * pv_gop), sqrt(sum(p * (pv_gop - 1)^2)), wq(pv_gop, p, .05), wq(pv_gop, p, .95),
            sum(p[abs(pv_gop - 1) > 0.2])))
cat(sprintf("Panel C, year 7: one benchmark per type: min %.15f, max %.15f\n", min(pv_type), max(pv_type)))
cat(sprintf("Panel C, year 7: single benchmark at inception loading 1.25: E = %.4f, SD %.3f\n",
            sum(p * pv_own), sqrt(sum(p * (pv_own - sum(p * pv_own))^2))))
xm <- sum(p * x_k); xs <- sqrt(sum(p * (x_k - xm)^2))
cat(sprintf("year-7 log excess market return: mean %.3f, SD %.3f\n", xm, xs))
inr <- abs(x_k - xm) <= 2.5 * xs
cat(sprintf("within +/-2.5 SD (prob %.4f): box-2 gap in [%.3f, %.3f]%%, atom gap in [%.2f, %.2f]%%, PV(GOP) in [%.3f, %.3f]\n",
            sum(p[inr]), min(AB2 <- 100 * (pool_val(box2, n, k[inr]) / V1[inr] - 1)), max(AB2),
            min(A3 <- 100 * (pool_val(atom, n, k[inr]) / V1[inr] - 1)), max(A3), min(pv_gop[inr]), max(pv_gop[inr])))
