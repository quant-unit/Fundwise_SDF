# Single-unit (unpooled) baseline: Online Supplement Section B.8 (Proposition B.1), the example in
# main Section 2.2.
#
# One unit invests 1 at t = 0 and receives a single payoff R0^T * N at t = T years. The benchmark
# log return is constant, r0 = log(1 + g). The idiosyncratic multiplier N is independent of the
# public path, with log N ~ Normal(-s^2 T / 2, s^2 T), so E[N] = 1 and
# sigma_N^2 = Var(N) = exp(s^2 T) - 1 (a random walk in log value with yearly variance s^2).
# The fitted object is the constant log discount rate x per year; z(x) = exp(-(x - r0) T).
#
# Part 1 (one_unit_criteria.csv): population target minus r0 for
#   sq_pool_n  squared NPV of an equal-weighted pool of n units:  log(1 + sigma_N^2 / n) / T
#   geometric  mean log return (IRR of the single payoff):           E[log N] / T = -s^2 / 2
#   linear     linear pricing moment E[z N - 1] = 0:                  0
#   pair       pair product of two units on the same path:            0
# with a Monte Carlo check of each closed form (sample minimizers, n_draw draws).
#
# Part 2 (one_unit_horizon.csv): squared NPV loss of ONE unit compounded forward over the first
# 12 H monthly valuation dates tau = 0, 1/12, ..., H - 1/12 (the estimator's window, at least one
# date; main Section 2.2, eq. one_deal_gradient):
#   Q_H(x) = A_H(x)^2 [ (z - 1)^2 + z^2 sigma_N^2 ],   A_H(x) = mean_k exp(x k / 12).
# Reports the exact population bias at each H, the zero-bias horizon (linear interpolation
# between months), the bias change per year of horizon at that root, and the first-order root
# tau_month(H; r0) = T of Proposition 2(i) (same formula as optimal_H_theory/discrete_vs_continuous_H0.R)
# and its continuous-time counterpart (Online Supplement Table C, tab:H_star_lookup).
#
# Run from r_project/:  Rscript simulation/one_unit_baseline.R
# Writes results/one_unit_baseline/one_unit_criteria.csv and one_unit_horizon.csv. Runtime < 10 s.

out.dir <- file.path("results", "one_unit_baseline")
dir.create(out.dir, showWarnings = FALSE, recursive = TRUE)

g <- 0.08
r0 <- log1p(g)
T.pay <- 10
n.pool <- c(1, 5, 20)
s.grid <- c(low = 0.10, mid = 0.20,
            deal_BO = sqrt(12 * log1p(0.130^2)),   # deal shocks of the Monte Carlo (main Section 4.1):
            deal_VC = sqrt(12 * log1p(0.154^2)))   # monthly log variance log(1 + sigma^2), see mc_generate.R
n.draw <- 1e6
set.seed(20261201)

# ---- Part 1: four criteria on one-payoff units -------------------------------------------
crit <- list()
for (nm in names(s.grid)) {
  s <- s.grid[[nm]]
  sig2N <- expm1(s^2 * T.pay)
  draw <- function(m) exp(rnorm(m, -s^2 * T.pay / 2, s * sqrt(T.pay)))
  rows <- list()
  for (n in n.pool) {
    Nbar <- rowMeans(matrix(draw(n.draw * n), ncol = n))
    rows[[length(rows) + 1]] <- data.frame(
      criterion = sprintf("sq_pool_%d", n),
      closed = log1p(sig2N / n) / T.pay,
      mc = log(mean(Nbar^2) / mean(Nbar)) / T.pay)       # sample minimizer z = mean(N)/mean(N^2)
  }
  N1 <- draw(n.draw); N2 <- draw(n.draw)
  rows[[length(rows) + 1]] <- data.frame(criterion = "geometric", closed = -s^2 / 2,
                                         mc = mean(log(N1)) / T.pay)
  rows[[length(rows) + 1]] <- data.frame(criterion = "linear", closed = 0,
                                         mc = log(mean(N1)) / T.pay)
  rows[[length(rows) + 1]] <- data.frame(criterion = "pair", closed = 0,
                                         mc = -log((mean(N1) + mean(N2)) / (2 * mean(N1 * N2))) / T.pay)
  crit[[nm]] <- cbind(case = nm, s = s, sigma2_N = sig2N, do.call(rbind, rows))
}
crit <- do.call(rbind, crit)
rownames(crit) <- NULL
crit$abs_err_mc <- abs(crit$mc - crit$closed)
write.csv(crit, file.path(out.dir, "one_unit_criteria.csv"), row.names = FALSE)

# ---- Part 2: duration matching for one unit ----------------------------------------------
tau.cont <- function(H, r) if (r == 0) H / 2 else H - 1 / r + H / expm1(r * H)
tau.month <- function(H, r) {
  avg <- function(K) { k <- 0:(max(1, K) - 1); w <- exp(r / 12 * k); sum(k / 12 * w) / sum(w) }
  K <- 12 * H; K0 <- floor(K)
  avg(K0) + (avg(K0 + 1) - avg(K0)) * (K - K0)
}
H.first.month <- uniroot(function(H) tau.month(H, r0) - T.pay, c(T.pay, 4 * T.pay), tol = 1e-10)$root
H.first.cont <- uniroot(function(H) tau.cont(H, r0) - T.pay, c(T.pay, 4 * T.pay), tol = 1e-10)$root

bias.at <- function(K, sig2N) {          # K = horizon in months = number of valuation dates
  k <- 0:(max(1, K) - 1)
  Q <- function(x) {
    A <- mean(exp(x * k / 12)); z <- exp(-(x - r0) * T.pay)
    A^2 * ((z - 1)^2 + z^2 * sig2N)
  }
  optimize(Q, c(r0 - 1, r0 + 1), tol = 1e-12)$minimum - r0
}
K.grid <- 0:(25 * 12)
hor <- list()
for (nm in names(s.grid)) {
  sig2N <- expm1(s.grid[[nm]]^2 * T.pay)
  b <- vapply(K.grid, bias.at, numeric(1), sig2N = sig2N)
  j <- which(b[-length(b)] > 0 & b[-1] <= 0)[1]                 # first sign change
  K.root <- K.grid[j] + b[j] / (b[j] - b[j + 1])
  slope <- (bias.at(round(K.root) + 12, sig2N) - bias.at(round(K.root) - 12, sig2N)) / 2
  hor[[nm]] <- data.frame(
    case = nm, s = s.grid[[nm]], sigma2_N = sig2N,
    bias_H0 = b[1], bias_H10 = b[K.grid == 120], bias_H15 = b[K.grid == 180],
    bias_H20 = b[K.grid == 240],
    H_zero_bias = K.root / 12, bias_change_per_year_at_root = slope,
    H_first_order_monthly = H.first.month, H_first_order_continuous = H.first.cont)
}
hor <- do.call(rbind, hor)
rownames(hor) <- NULL
write.csv(hor, file.path(out.dir, "one_unit_horizon.csv"), row.names = FALSE)

old <- options(width = 200)
cat(sprintf("g = %.2f, r0 = log(1+g) = %.5f, T = %d years\n\n", g, r0, T.pay))
print(format(crit, digits = 4), row.names = FALSE)
cat("\n")
print(format(hor, digits = 4), row.names = FALSE)
cat(sprintf("\nmax |MC - closed form| = %.5f\n", max(crit$abs_err_mc)))
options(old)
