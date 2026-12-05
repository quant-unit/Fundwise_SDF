# ==============================================================================
# Additional Remarks Section R.4 (Atomic Economic Units Inside the Black Box)
# ==============================================================================
# Sections 1-3 (unchanged since the first R.4 draft):
# 1. prop:r_atom_aggregation on random paths: one-period aggregation, the static
#    drift identity, and rebalancing.
# 2. cor:r_alphabet: segment rule d beta_T / d log S = a b g^2 S^g / Phi^2 and the
#    signed-variance example V = S - K.
# 3. Illustration: 7-year value-weighted loading of a static 50/50 pool of
#    beta = 0.5 and 2.0 units in the Panel A Black-Scholes economy.
# Sections 4-10 (R.4 rewrite, 2026-12-04; each section sets its own seed):
# 4. prop:r_ageless_pool: static pools are ageless over N periods iff
#    m_p = m_1^p for p <= N; nonnegative pools fail at 2; signed J-type pools
#    built from divided differences pass at J-1 and fail at J.
# 5. prop:r_type_count: span dimensions n+1, C(n+2,2), 2^n; Gauss reduction to
#    ceiling((n+1)/2) loadings.
# 6. prop:r_atom_aggregation(b): demographic Price equation (growth x survival,
#    births, transmission).
# 7. prop:r_universal_pool: Cover-Ordentlich (1996, Theorem 2, m = 2) regret
#    bound for the arcsine birth composition; side-information factorization;
#    births as fixed share.
# 8. Pathwise concentration and slow selection on a non-i.i.d. three-regime path.
# 9. prop:r_one_or_all: conditional numeraire in a two-regime Markov market,
#    exact enumeration (n = 6): E[N/N*] = 1 for eight unit kinds; conditional
#    Kelly loadings; horizon drift of the second root of E[N_1/N_c] = 1.
# 10. Remark on alpha and beta at one horizon (constant R_f).
# ==============================================================================

set.seed(20261204)

# ---------------------------------------------------------------- 1. identities
k <- 2L; J <- 5L; n_per <- 60L
betas <- matrix(rnorm(J * k, 1.0, 0.8), nrow = J, ncol = k)
w0    <- rgamma(J, 1); w0 <- w0 / sum(w0)
Rf    <- 1 + runif(n_per, 0, 0.004)
Fmat  <- matrix(rnorm(n_per * k, 0.005, 0.04), nrow = n_per, ncol = k)

vals <- w0
err_return <- 0; err_drift <- 0
for (u in seq_len(n_per)) {
  wt    <- vals / sum(vals)
  bbar  <- as.vector(crossprod(wt, betas))
  dev   <- sweep(betas, 2, bbar)
  covw  <- crossprod(dev * wt, dev)
  G_bar <- Rf[u] + sum(bbar * Fmat[u, ])
  G_j   <- Rf[u] + as.vector(betas %*% Fmat[u, ])
  pred  <- bbar + as.vector(covw %*% Fmat[u, ]) / G_bar
  new_vals   <- vals * G_j
  err_return <- max(err_return, abs(sum(new_vals) / sum(vals) - G_bar))
  vals       <- new_vals
  bbar_new   <- as.vector(crossprod(vals / sum(vals), betas))
  err_drift  <- max(err_drift, max(abs(bbar_new - pred)))
}
N_reb <- 1; N_bar <- 1; b_w <- as.vector(crossprod(w0, betas))
for (u in seq_len(n_per)) {
  N_reb <- N_reb * sum(w0 * (Rf[u] + as.vector(betas %*% Fmat[u, ])))
  N_bar <- N_bar * (Rf[u] + sum(b_w * Fmat[u, ]))
}
cat("=== prop:r_atom_aggregation checks (k = 2 factors, J = 5 atoms, 60 periods) ===\n")
cat(sprintf("(a) max |pool gross return - G(beta_bar)|     = %.2e\n", err_return))
cat(sprintf("(b) max |drift identity error|                = %.2e\n", err_drift))
cat(sprintf("(c) |rebalanced pool - N(sum w_j beta_j)|     = %.2e\n\n", abs(N_reb - N_bar)))

# --------------------------------------------------------- 2. segment-and-kink
beta_T <- function(S, a, b, g) b * g * S^g / (a + b * S^g)
cases  <- list(c(-0.7, 1.0, 1.0), c(0.5, 1.0, 1.0), c(0.3, 2.0, 1.7),
               c(-0.2, 0.5, 2.3), c(1.0, -0.4, 1.0))
err_seg <- 0
for (cs in cases) for (S in c(1.2, 2.0, 3.5)) {
  a <- cs[1]; b <- cs[2]; g <- cs[3]
  if (a + b * S^g <= 0) next
  h   <- 1e-6
  num <- (beta_T(S * exp(h), a, b, g) - beta_T(S * exp(-h), a, b, g)) / (2 * h)
  ana <- a * b * g^2 * S^g / (a + b * S^g)^2
  err_seg <- max(err_seg, abs(num - ana))
}
S <- 2.0; K <- 0.7
wt_sk <- c(S, -K) / (S - K); bj <- c(1, 0); bb <- sum(wt_sk * bj)
cat("=== cor:r_alphabet checks ===\n")
cat(sprintf("segment rule: max |numerical - analytic| = %.2e\n", err_seg))
cat(sprintf("V = S - K (S = 2, K = 0.7): signed variance %.6f, -SK/(S-K)^2 = %.6f\n\n",
            sum(wt_sk * (bj - bb)^2), -S * K / (S - K)^2))

# ------------------------------------------------- 3. sec:r_atoms_def illustration
T_hor   <- 7.0
dt      <- 1.0 / 12.0
n_steps <- as.integer(round(T_hor / dt))
rf      <- 0.03
mu_F    <- 0.07
sigma   <- 0.16
Rf_step <- exp(rf * dt)
M_paths <- 200000L
b_pool  <- c(0.5, 2.0)
w_pool  <- c(0.5, 0.5)

logN <- matrix(0, nrow = M_paths, ncol = 2)
min_G <- Inf
for (s in seq_len(n_steps)) {
  Rm    <- exp((rf + mu_F - 0.5 * sigma^2) * dt + sigma * sqrt(dt) * rnorm(M_paths))
  Fs    <- Rm - Rf_step
  G2    <- Rf_step + b_pool[2] * Fs
  min_G <- min(min_G, G2)
  logN  <- logN + log(cbind(Rf_step + b_pool[1] * Fs, G2))
}
vT     <- sweep(exp(logN), 2, w_pool, "*")
beta_T7 <- as.vector((vT %*% b_pool) / rowSums(vT))
q <- quantile(beta_T7, c(0.05, 0.50, 0.95))
cat("=== sec:r_atoms_def illustration: static 50/50 pool of beta = 0.5 and 2.0 ===\n")
cat(sprintf("Panel A economy: rf = %.0f%%, mu_F = %.0f%%, sigma = %.0f%%, monthly, %d paths\n",
            100 * rf, 100 * mu_F, 100 * sigma, M_paths))
cat(sprintf("inception loading %.2f; 7-year value-weighted loading: mean %.3f, median %.3f, p5 %.3f, p95 %.3f\n",
            sum(w_pool * b_pool), mean(beta_T7), q[2], q[1], q[3]))
cat(sprintf("min monthly gross benchmark at beta = 2: %.3f (positivity holds on all paths)\n", min_G))

# ==============================================================================
# R.4 rewrite checks (2026-12-04)
# ==============================================================================
row_prod  <- function(M) exp(rowSums(log(M)))          # rows of positive matrices
row_prodS <- function(M) apply(M, 1, prod)              # rows of signed matrices
pool_val <- function(w, b, R, Fm) {
  out <- 0
  for (j in seq_along(w)) out <- out + w[j] * row_prodS(R + b[j] * Fm)
  out
}
cocycle_err <- function(w, b, p, q, P = 4000) {
  n  <- p + q
  R  <- matrix(1 + 0.01 * runif(P * n), P, n)
  Fm <- matrix(runif(P * n, -0.3, 0.3), P, n)
  lhs <- pool_val(w, b, R, Fm)
  rhs <- pool_val(w, b, R[, 1:p, drop = FALSE], Fm[, 1:p, drop = FALSE]) *
         pool_val(w, b, R[, (p + 1):n, drop = FALSE], Fm[, (p + 1):n, drop = FALSE])
  max(abs(lhs - rhs))
}
horizon_err <- function(w, b, N) max(sapply(1:(N - 1), function(p) cocycle_err(w, b, p, N - p)))

# ------------------------------------------------- 4. prop:r_ageless_pool
set.seed(41)
cat("\n=== 4. prop:r_ageless_pool: static pools age, atoms do not ===\n")
w_nn <- c(0.5, 0.5); b_nn <- c(0.5, 2.0)
cat(sprintf("nonnegative 50/50 pool of beta 0.5, 2.0: horizon-2 cocycle error %.2e\n",
            horizon_err(w_nn, b_nn, 2)))
dd_pool <- function(z, b) {                 # divided-difference weights, weight -1 at z
  y <- c(z, b)
  c_i <- sapply(seq_along(y), function(i) 1 / prod(y[i] - y[-i]))
  c_i[-1] / (-c_i[1])
}
for (bs in list(c(0, 1, 3), c(0, 0.8, 1.7, 3), c(-0.5, 0.4, 1.1, 2.2, 3.0))) {
  J <- length(bs); z <- 1.3
  w <- dd_pool(z, bs)
  m <- sapply(0:(J + 1), function(p) sum(w * bs^p))
  cat(sprintf("signed pool, J = %d, loadings (%s), weights (%s):\n", J,
              paste(bs, collapse = ", "), paste(sprintf("%.3f", w), collapse = ", ")))
  cat(sprintf("   sum w = %.6f, m1 = %.6f; max_p<=J-1 |m_p - m1^p| = %.1e; |m_J - m1^J| = %.4f\n",
              m[1], m[2], max(abs(m[2:J] - m[2]^(1:(J - 1)))), abs(m[J + 1] - m[2]^J)))
  cat(sprintf("   cocycle error at horizon J-1 = %d: %.2e; at horizon J = %d: %.2e\n",
              J - 1, if (J > 2) horizon_err(w, bs, J - 1) else 0, J, horizon_err(w, bs, J)))
}

# ------------------------------------------------- 5. prop:r_type_count
set.seed(51)
cat("\n=== 5. prop:r_type_count: span dimensions and Gauss reduction ===\n")
numrank <- function(M, tol = 1e-10) { s <- svd(M, nu = 0, nv = 0)$d; sum(s > tol * s[1]) }
for (n in 1:6) {
  P  <- 6 * 2^n + 20
  R  <- matrix(1 + 0.01 * runif(P * n), P, n)
  Fm <- matrix(runif(P * n, -0.3, 0.3), P, n)
  M1 <- sapply(runif(3 * n + 6, -2, 3), function(b) row_prodS(R + b * Fm))
  Bs <- matrix(runif((2^n + 8) * n, -2, 3), ncol = n)
  M2 <- apply(Bs, 1, function(b) row_prodS(R + sweep(Fm, 2, b, "*")))
  F1 <- matrix(runif(P * n, -0.3, 0.3), P, n); F2 <- matrix(runif(P * n, -0.3, 0.3), P, n)
  B2 <- matrix(runif((choose(n + 2, 2) + 8) * 2, -2, 3), ncol = 2)
  M3 <- apply(B2, 1, function(b) row_prodS(R + b[1] * F1 + b[2] * F2))
  cat(sprintf("n = %d: constant k=1 rank %2d (n+1 = %d); calendar k=1 rank %2d (2^n = %d); constant k=2 rank %2d (C(n+2,2) = %d)\n",
              n, numrank(M1), n + 1, numrank(M2), 2^n, numrank(M3), choose(n + 2, 2)))
}
gauss_rule <- function(x, w, q) {            # q-point Gauss rule of a discrete measure (Stieltjes)
  P_prev <- rep(0, length(x)); P_cur <- rep(1, length(x)); a <- numeric(q); b <- numeric(q)
  nrm_prev <- 1
  for (j in 1:q) {
    nrm <- sum(w * P_cur^2)
    a[j] <- sum(w * x * P_cur^2) / nrm
    b[j] <- if (j == 1) sum(w) else nrm / nrm_prev
    P_next <- (x - a[j]) * P_cur - (if (j == 1) 0 else b[j]) * P_prev
    P_prev <- P_cur; P_cur <- P_next; nrm_prev <- nrm
  }
  Jm <- diag(a, q)
  if (q > 1) for (j in 1:(q - 1)) Jm[j, j + 1] <- Jm[j + 1, j] <- sqrt(b[j + 1])
  e <- eigen(Jm, symmetric = TRUE)
  list(nodes = e$values, weights = sum(w) * e$vectors[1, ]^2)
}
bx <- seq(0.2, 2.6, length.out = 9); wx <- runif(9); wx <- wx / sum(wx)
for (n in 2:7) {
  q <- ceiling((n + 1) / 2)
  R  <- matrix(1 + 0.01 * runif(2000 * n), 2000, n)
  Fm <- matrix(runif(2000 * n, -0.3, 0.3), 2000, n)
  v0 <- pool_val(wx, bx, R, Fm)
  gq <- gauss_rule(bx, wx, q); gl <- gauss_rule(bx, wx, q - 1)
  cat(sprintf("n = %d: q = %d Gauss loadings reproduce the 9-loading pool to %.1e; q-1 = %d loadings miss by %.1e (min weight %.3f)\n",
              n, q, max(abs(pool_val(gq$weights, gq$nodes, R, Fm) - v0)), q - 1,
              max(abs(pool_val(gl$weights, gl$nodes, R, Fm) - v0)), min(gq$weights)))
}

# ------------------------------------------------- 6. demographic Price equation
set.seed(61)
cat("\n=== 6. prop:r_atom_aggregation(b): demographic Price equation ===\n")
J <- 7; beta <- runif(J, 0, 3); V <- rgamma(J, 1); mu_b <- runif(J); mu_b <- mu_b / sum(mu_b)
alpha_j <- runif(J, -0.002, 0.002); maxerr <- 0
for (u in 1:120) {
  w <- V / sum(V); bbar <- sum(w * beta); Fu <- runif(1, -0.2, 0.2)
  G <- 1.003 + alpha_j + beta * Fu
  d <- runif(J, 0, 0.05) * (1 + beta)             # loading-dependent deaths
  phi <- G * (1 - d)
  S <- sum(V * phi); B <- 0.02 * S * runif(1)      # births
  dbeta <- rnorm(J, 0, 0.02)                       # transmission
  lam <- B / (S + B)
  sel <- sum(w * (beta - bbar) * (phi - sum(w * phi))) / sum(w * phi)
  trn <- sum(w * phi * dbeta) / sum(w * phi)
  bB  <- sum(mu_b * beta)                          # newborn loading
  pred <- bbar + (1 - lam) * (sel + trn) + lam * (bB - bbar)
  V_surv <- V * phi; newbeta <- beta + dbeta
  actual <- (sum(V_surv * newbeta) + B * bB) / (sum(V_surv) + B)
  maxerr <- max(maxerr, abs(actual - pred))
  V <- V_surv + B * mu_b
  beta <- (V_surv * newbeta + B * mu_b * beta) / V
}
cat(sprintf("max |actual - predicted| loading change over 120 periods: %.2e\n", maxerr))

# ------------------------------------------------- 7. universal pool
set.seed(71)
cat("\n=== 7. prop:r_universal_pool: Cover-Ordentlich bound, side information, fixed share ===\n")
phi_g <- (seq_len(4000) - 0.5) / 4000 * (pi / 2)     # theta = sin^2(phi) has the arcsine law
theta_g <- sin(phi_g)^2
logN_grid <- function(bg, R, Fv, chunk = 2000L) {
  out <- numeric(length(bg)); n <- length(Fv)
  for (s0 in seq(1L, n, by = chunk)) {
    idx <- s0:min(n, s0 + chunk - 1L)
    out <- out + rowSums(log(outer(bg, Fv[idx]) + matrix(R[idx], length(bg), length(idx), byrow = TRUE)))
  }
  out
}
best_const <- function(lo, hi, R, Fv) {
  g <- function(x) sum(Fv / (R + x * Fv))
  if (g(lo) <= 0) return(lo)
  if (g(hi) >= 0) return(hi)
  uniroot(g, c(lo, hi), tol = 1e-12)$root
}
realized_kelly <- function(R, Fv) {
  lo <- max(-R[Fv > 0] / Fv[Fv > 0]); hi <- min(-R[Fv < 0] / Fv[Fv < 0])
  best_const(lo + 1e-9 * (hi - lo), hi - 1e-9 * (hi - lo), R, Fv)
}
pool_stats <- function(lo, hi, R, Fv, th = theta_g) {
  bg <- lo + th * (hi - lo); lN <- logN_grid(bg, R, Fv); mx <- max(lN); wt <- exp(lN - mx)
  bstar <- best_const(lo, hi, R, Fv)
  list(regret = sum(log(R + bstar * Fv)) - (mx + log(mean(wt))),
       bbar = sum(wt * bg) / sum(wt), bstar = bstar,
       sd_curv = 1 / sqrt(sum(Fv^2 / (R + bstar * Fv)^2)))
}
make_path <- function(n, blocks) {
  L <- n %/% length(blocks); Fv <- numeric(n)
  for (i in seq_along(blocks)) {
    idx <- ((i - 1) * L + 1):(if (i == length(blocks)) n else i * L)
    Fv[idx] <- blocks[[i]][1] + blocks[[i]][2] * runif(length(idx), -sqrt(3), sqrt(3))
  }
  list(R = 1.002 + 0.001 * sin(seq_len(n) / 17), F = Fv)
}
blocks3 <- list(c(0.010, 0.04), c(-0.002, 0.06), c(0.008, 0.03))
worst_co <- -Inf; worst_simple <- -Inf; cases <- 0
for (rep in 1:200) {
  n <- sample(12:720, 1); pth <- make_path(n, blocks3)
  if (rep %% 2 == 0) pth$F <- pth$F * sample(c(-1, 1), n, replace = TRUE)
  co_bound <- lgamma(0.5) + lgamma(n + 1) - lgamma(n + 0.5)       # log of Theorem 2 bound, m = 2
  for (iv in list(c(0.5, 2.0), c(0.0, 4.0))) {
    st <- pool_stats(iv[1], iv[2], pth$R, pth$F)
    worst_co <- max(worst_co, st$regret - co_bound)
    worst_simple <- max(worst_simple, st$regret - (0.5 * log(n + 1) + log(2)))
    cases <- cases + 1
  }
}
cat(sprintf("%d path-interval cases (n in 12..720, half sign-scrambled): max(regret - log CO bound) = %.4f; max(regret - [0.5 log(n+1) + log 2]) = %.4f\n",
            cases, worst_co, worst_simple))
# side information: static pool over state-dependent loading maps with product composition
zst <- sample(1:2, 60, replace = TRUE); pth <- make_path(60, blocks3); bgrid <- seq(0, 4, length.out = 41)
v_state <- sapply(1:2, function(z) mean(exp(logN_grid(bgrid, pth$R[zst == z], pth$F[zst == z]))))
maps <- as.matrix(expand.grid(b1 = bgrid, b2 = bgrid))
v_maps <- mean(apply(maps, 1, function(bm) prod(pth$R + bm[zst] * pth$F)))
cat(sprintf("side information: pool over %d loading maps %.10f; product of per-state pools %.10f\n",
            nrow(maps), v_maps, prod(v_state)))
# births as fixed share: exact identity
Vt <- rep(1 / 41, 41); mu_g <- rep(1 / 41, 41); maxfs <- 0
for (u in 1:60) {
  w_prev <- Vt / sum(Vt); G <- pth$R[u] + bgrid * pth$F[u]
  Bt <- 0.03 * sum(Vt * G)
  Vt <- Vt * G + Bt * mu_g
  lam <- Bt / sum(Vt)
  pred <- (1 - lam) * w_prev * G / sum(w_prev * G) + lam * mu_g
  maxfs <- max(maxfs, max(abs(Vt / sum(Vt) - pred)))
}
cat(sprintf("births as fixed share: max |composition - [(1-lam) Bayes + lam mu]| = %.2e\n", maxfs))

# ------------------------------------------------- 8. concentration and slow selection
set.seed(81)
cat("\n=== 8. pathwise concentration on a non-i.i.d. three-regime path ===\n")
base <- make_path(3000, blocks3)
Rl <- rep(base$R, 40); Fl <- rep(base$F, 40) + 0.01 * runif(120000, -1, 1)
th2 <- sin((seq_len(2000) - 0.5) / 2000 * (pi / 2))^2
cat("      n  interval    pool loading  clip(realized Kelly)  realized Kelly  1/sqrt(curvature)\n")
for (n in c(720, 6000, 30000, 120000)) for (iv in list(c(0.5, 2.0), c(0.0, 4.0))) {
  st <- pool_stats(iv[1], iv[2], Rl[1:n], Fl[1:n], th2)
  cat(sprintf("%7d  [%.1f, %.1f]    %7.3f        %7.3f             %7.3f          %6.3f\n",
              n, iv[1], iv[2], st$bbar, st$bstar, realized_kelly(Rl[1:n], Fl[1:n]), st$sd_curv))
}

# ------------------------------------------------- 9. conditional numeraire, exact
cat("\n=== 9. prop:r_one_or_all: two-regime Markov market, exact enumeration ===\n")
Pz <- matrix(c(0.9, 0.1, 0.2, 0.8), 2, 2, byrow = TRUE)
fv <- list(c(-0.08, 0.02, 0.10), c(-0.15, 0.00, 0.12))
fp <- list(c(0.25, 0.45, 0.30), c(0.35, 0.35, 0.30))
Rz <- c(1.004, 1.001)
kelly_z <- sapply(1:2, function(z) {
  g <- function(x) sum(fp[[z]] * fv[[z]] / (Rz[z] + x * fv[[z]]))
  uniroot(g, c(-Rz[z] / max(fv[[z]]) + 1e-9, -Rz[z] / min(fv[[z]]) - 1e-9), tol = 1e-13)$root
})
cat(sprintf("conditional Kelly loading: regime 1 %.4f, regime 2 %.4f\n", kelly_z[1], kelly_z[2]))
enumerate <- function(h) {
  zz <- as.matrix(expand.grid(rep(list(1:2), h))); ii <- as.matrix(expand.grid(rep(list(1:3), h)))
  idx <- expand.grid(a = seq_len(nrow(zz)), b = seq_len(nrow(ii)))
  list(z = zz[idx$a, , drop = FALSE], i = ii[idx$b, , drop = FALSE])
}
E6 <- enumerate(6); np <- nrow(E6$z)
prob <- rep(1, np); zprev <- rep(1L, np); Nstar <- rep(1, np)
vals <- list(c05 = 1, c10 = 1, c20 = 1, state = 1, life = 1)
Vlow <- Vhigh <- rep(1, np); Vass <- rep(1.3, np); Debt <- 0.3; own <- rep(1, np)
age_beta <- c(2.0, 1.8, 1.4, 1.0, 0.7, 0.5)
for (u in 1:6) {
  f <- ifelse(zprev == 1, fv[[1]][E6$i[, u]], fv[[2]][E6$i[, u]])
  p <- ifelse(zprev == 1, fp[[1]][E6$i[, u]], fp[[2]][E6$i[, u]])
  r <- Rz[zprev]
  prob <- prob * p * Pz[cbind(zprev, E6$z[, u])]
  Nstar <- Nstar * (r + kelly_z[zprev] * f)
  vals$c05 <- vals$c05 * (r + 0.5 * f); vals$c10 <- vals$c10 * (r + f); vals$c20 <- vals$c20 * (r + 2 * f)
  vals$state <- vals$state * (r + ifelse(zprev == 1, 1.5, 0.3) * f)
  vals$life <- vals$life * (r + age_beta[u] * f)
  Vlow <- Vlow * (r + 0.5 * f); Vhigh <- Vhigh * (r + 2 * f); Vass <- Vass * (r + f); Debt <- Debt * r
  b_mem <- pmin(pmax(1 + 0.5 * log(own), 0), 3); own <- own * (r + b_mem * f)
  zprev <- E6$z[, u]
}
vals$pool <- 0.5 * Vlow + 0.5 * Vhigh; vals$lev <- Vass - Debt; vals$memory <- own
labels <- c(c05 = "constant loading 0.5", c10 = "constant loading 1.0", c20 = "constant loading 2.0",
            state = "state-dependent loading (1.5, 0.3)", life = "life cycle by age (2.0 ... 0.5)",
            pool = "static 50/50 pool of loadings 0.5 and 2.0", lev = "levered: loading-1 asset minus riskless debt",
            memory = "own-performance memory, 1 + 0.5 log(own value)")
cat(sprintf("%d paths, total probability %.12f\n", np, sum(prob)))
for (nm in names(labels)) cat(sprintf("  E[N/N*] for %-48s = %.12f\n", labels[nm], sum(prob * vals[[nm]] / Nstar)))
ratio_root <- function(h) {
  E <- enumerate(h); n_ <- nrow(E$z)
  fmat <- matrix(0, n_, h); rmat <- matrix(0, n_, h); pr <- rep(1, n_); zp <- rep(1L, n_)
  for (u in 1:h) {
    fmat[, u] <- ifelse(zp == 1, fv[[1]][E$i[, u]], fv[[2]][E$i[, u]])
    rmat[, u] <- Rz[zp]
    pr <- pr * ifelse(zp == 1, fp[[1]][E$i[, u]], fp[[2]][E$i[, u]]) * Pz[cbind(zp, E$z[, u])]
    zp <- E$z[, u]
  }
  N1 <- row_prod(rmat + fmat)
  g <- function(cc) sum(pr * N1 / row_prod(rmat + cc * fmat)) - 1
  cgrid <- seq(1.05, 6.5, by = 0.01); gv <- sapply(cgrid, g)
  k <- which(diff(sign(gv)) != 0)[1]
  uniroot(g, cgrid[c(k, k + 1)], tol = 1e-12)$root
}
cat("second root c (other than c = 1) of E[N_1 / N_c] = 1 by horizon h: ",
    paste(sprintf("%.3f", sapply(1:6, ratio_root)), collapse = ", "), "\n")

# ------------------------------------------------- 10. alpha and beta at one horizon
set.seed(111)
cat("\n=== 10. alpha and beta at one horizon (constant R_f) ===\n")
Rf1 <- 1.003; al <- c(0, 0.004, -0.002); be <- c(0.5, 1.2, 2.0); w3 <- c(0.3, 0.5, 0.2)
cc <- Rf1 + al
for (n in c(5, 3)) {
  w_eff <- w3 * (cc / Rf1)^5; b_eff <- Rf1 * be / cc         # replica built for horizon 5
  Fp <- matrix(runif(5000 * n, -0.3, 0.3), 5000, n)
  lhs <- Reduce(`+`, lapply(1:3, function(j) w3[j] * row_prodS(cc[j] + be[j] * Fp)))
  rhs <- Reduce(`+`, lapply(1:3, function(j) w_eff[j] * row_prodS(Rf1 + b_eff[j] * Fp)))
  cat(sprintf("horizon %d: zero-alpha replica (weights sum %.5f) differs by %.2e\n", n, sum(w_eff), max(abs(lhs - rhs))))
}
