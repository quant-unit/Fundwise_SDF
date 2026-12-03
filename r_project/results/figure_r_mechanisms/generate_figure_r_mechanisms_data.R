# ==============================================================================
# Generate exact numerical curves for Figure R.1 (figure_r_mechanisms.tex)
# Matching the Black-Scholes economy of Table R.6 Panel A (r3_contingent_claims_check.R)
# ==============================================================================

out_dir <- "/Users/christausch/github/Fundwise_SDF/r_project/results/figure_r_mechanisms/data"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

set.seed(20261203)

T_hor   <- 7.0
dt      <- 1.0 / 12.0
n_steps <- as.integer(round(T_hor / dt))
rf      <- 0.03
Rf_step <- exp(rf * dt)
B_T     <- exp(rf * T_hor)
mu_F    <- 0.07
sigma   <- 0.16
M_bs    <- 60000L

dW      <- matrix(rnorm(M_bs * n_steps, 0, sqrt(dt)), nrow = M_bs, ncol = n_steps)
log_Rm  <- (rf + mu_F - 0.5 * sigma^2) * dt + sigma * dW
Rm_step <- exp(log_Rm)
F_step  <- Rm_step - Rf_step
log_S   <- t(apply(log_Rm, 1, cumsum))
S_T     <- exp(log_S[, n_steps])
z_iv    <- log(S_T / B_T)
z_iv_c  <- z_iv - mean(z_iv)

bs_call <- function(S0, K, tau, r, sig) {
  d1    <- (log(S0 / K) + (r + 0.5 * sig^2) * tau) / (sig * sqrt(tau))
  d2    <- d1 - sig * sqrt(tau)
  price <- S0 * pnorm(d1) - K * exp(-r * tau) * pnorm(d2)
  delta <- pnorm(d1)
  list(price = price, delta = delta, beta = S0 * delta / price)
}

# 70%-face levered equity claim (exact Table R.6 Panel A row 4)
K70     <- 0.70 * B_T
c70     <- bs_call(1.0, K70, T_hor, rf, sigma)
payoff  <- pmax(S_T - K70, 0.0) / c70$price

N_arith <- function(alpha, beta) {
  G <- Rf_step + alpha * dt + beta * F_step
  if (any(G <= 1e-4)) return(NULL)
  exp(rowSums(log(G)))
}

U_val <- function(alpha, beta) {
  N <- N_arith(alpha, beta)
  if (is.null(N)) return(NA_real_)
  mean((payoff / N - 1.0)^2)
}

# Exact landmark points
# 1. Fixed-alpha = 0 optimum
opt_a0 <- optimize(function(b) U_val(0.0, b), interval = c(1.0, 3.0), tol = 1e-6)
b_a0   <- opt_a0$minimum
rms_a0 <- sqrt(opt_a0$objective)

# 2. Joint U_0 optimum
opt_j  <- optim(c(0.02, 1.95), function(th) {
  v <- U_val(th[1], th[2]); if (is.na(v)) 1e9 else v
}, method = "Nelder-Mead", control = list(reltol = 1e-9, maxit = 1000))
a_j    <- opt_j$par[1]
b_j    <- opt_j$par[2]
rms_j  <- sqrt(opt_j$value)

# 3. Log-return IV root
iv_obj <- function(th) {
  N <- N_arith(th[1], th[2])
  if (is.null(N)) return(1e9)
  pv <- payoff / N - 1.0
  mean(pv)^2 + mean(pv * z_iv_c)^2
}
opt_iv <- optim(c(0.001, 2.39), iv_obj, method = "Nelder-Mead",
                control = list(reltol = 1e-12, maxit = 2000))
a_iv   <- opt_iv$par[1]
b_iv   <- opt_iv$par[2]
rms_iv <- sqrt(U_val(a_iv, b_iv))

# 4. Fixed-beta = b_iv optimum (Proposition R.2.1 fixed-beta shift!)
opt_fb <- optimize(function(a) U_val(a, b_iv), interval = c(-0.02, 0.05), tol = 1e-6)
a_fb   <- opt_fb$minimum
rms_fb <- sqrt(opt_fb$objective)

cat(sprintf("Fixed alpha=0 : beta = %.4f, alpha = %+.4f%%, sqrt(U0) = %.4f\n", b_a0, 0, rms_a0))
cat(sprintf("Joint U0      : beta = %.4f, alpha = %+.4f%%, sqrt(U0) = %.4f\n", b_j,  100*a_j, rms_j))
cat(sprintf("Log-return IV : beta = %.4f, alpha = %+.4f%%, sqrt(U0) = %.4f\n", b_iv, 100*a_iv, rms_iv))
cat(sprintf("Fixed beta_IV : beta = %.4f, alpha = %+.4f%%, sqrt(U0) = %.4f\n", b_iv, 100*a_fb, rms_fb))

# Trade-off curve beta_dag(alpha) for alpha in [-0.8%, 3.6%]
alpha_seq <- seq(-0.008, 0.036, by = 0.002)
beta_dag  <- sapply(alpha_seq, function(a) {
  optimize(function(b) U_val(a, b), interval = c(1.4, 2.8), tol = 1e-5)$minimum
})
write.csv(data.frame(beta = beta_dag, alpha_pct = 100 * alpha_seq),
          file.path(out_dir, "panelA_tradeoff.csv"), row.names = FALSE, quote = FALSE)

# Contour grid for sqrt(U_0(beta, alpha))
b_grid <- seq(1.50, 2.65, length.out = 25)
a_grid <- seq(-0.012, 0.044, length.out = 25)
Z_rms  <- matrix(NA_real_, nrow = length(b_grid), ncol = length(a_grid))
for (i in seq_along(b_grid)) {
  for (j in seq_along(a_grid)) {
    v <- U_val(a_grid[j], b_grid[i])
    Z_rms[i, j] <- if (is.na(v)) NA_real_ else sqrt(v)
  }
}

# Export 3 clean contour levels of sqrt(U_0)
levels_out <- c(0.276, 0.295, 0.315)
cl <- contourLines(x = b_grid, y = 100 * a_grid, z = Z_rms, levels = levels_out)
# Clean old contour CSVs first
unlink(list.files(out_dir, pattern = "^panelA_contour_.*\\.csv$", full.names = TRUE))
for (k in seq_along(cl)) {
  df_c <- data.frame(beta = cl[[k]]$x, alpha_pct = cl[[k]]$y)
  write.csv(df_c, file.path(out_dir, sprintf("panelA_contour_%d.csv", k)), row.names = FALSE, quote = FALSE)
  cat(sprintf("Contour %d: level=%.3f, n_pts=%d, beta=[%.2f, %.2f], alpha=[%.2f, %.2f]\n",
              k, cl[[k]]$level, nrow(df_c), min(df_c$beta), max(df_c$beta),
              min(df_c$alpha_pct), max(df_c$alpha_pct)))
}

# ==============================================================================
# PANEL B: EXACT CLOSED-FORM BLACK-SCHOLES ELASTICITIES (t = 2.0 yr, tau = 5 yr)
# ==============================================================================
t_mid   <- 2.0
tau_mid <- T_hor - t_mid
B_mid   <- exp(rf * t_mid)
x_seq   <- seq(-0.35, 0.60, length.out = 160) # exact ~+-2 SD physical support of log(S_t/B_t)
S_mid   <- B_mid * exp(x_seq)

d1_mid  <- (log(S_mid / K70) + (rf + 0.5 * sigma^2) * tau_mid) / (sigma * sqrt(tau_mid))
d2_mid  <- d1_mid - sigma * sqrt(tau_mid)
V_eq    <- S_mid * pnorm(d1_mid) - K70 * exp(-rf * tau_mid) * pnorm(d2_mid)
V_debt  <- S_mid - V_eq
beta_eq <- S_mid * pnorm(d1_mid) / V_eq
beta_db <- S_mid * pnorm(-d1_mid) / V_debt
# 50% bond + 50% const-beta VC(2) (Table R.6 Panel A row 11)
r_vc2   <- exp(-sigma^2 * t_mid + 2.0 * x_seq) # N_t(2) / B_t
beta_mx <- 2.0 * r_vc2 / (1.0 + r_vc2)
# Physical density of x = log(S_t / B_t) ~ N((mu_F - 0.5*sigma^2)*t_mid, sigma^2*t_mid)
mu_x    <- (mu_F - 0.5 * sigma^2) * t_mid
sd_x    <- sigma * sqrt(t_mid)
dens_x  <- dnorm(x_seq, mean = mu_x, sd = sd_x)
dens_sc <- 0.35 * dens_x / max(dens_x)

# Verify weighted identity w_E * beta_E + w_L * beta_L == 1 identically
w_E <- V_eq / S_mid; w_L <- V_debt / S_mid
stopifnot(max(abs(w_E * beta_eq + w_L * beta_db - 1.0)) < 1e-12)
# Verify monotonicity: beta_eq & beta_db strictly decreasing, beta_mx strictly increasing
stopifnot(all(diff(beta_eq) < 0))
stopifnot(all(diff(beta_db) < 0))
stopifnot(all(diff(beta_mx) > 0))

cat(sprintf("\nPanel B (t=%.1f yr, tau=%.1f yr, K/B_T=70%%) exact elasticity ranges:\n", t_mid, tau_mid))
cat(sprintf("  x = log(S_t/B_t) in [%.2f, %.2f] (phys mean=%.2f, sd=%.2f)\n",
            min(x_seq), max(x_seq), mu_x, sd_x))
cat(sprintf("  Levered equity beta_E : [%.2f, %.2f]\n", min(beta_eq), max(beta_eq)))
cat(sprintf("  Senior debt    beta_L : [%.2f, %.2f]\n", min(beta_db), max(beta_db)))
cat(sprintf("  50/50 Bond+VC2 beta_m : [%.2f, %.2f]\n", min(beta_mx), max(beta_mx)))

write.csv(data.frame(
  x = x_seq,
  beta_eq = beta_eq,
  beta_debt = beta_db,
  beta_mix = beta_mx,
  dens_scaled = dens_sc
), file.path(out_dir, "panelB_elasticities.csv"), row.names = FALSE, quote = FALSE)

cat("DONE generating Figure R.1 data.\n")
