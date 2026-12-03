# ==============================================================================
# Reproducible Population Calibration for Additional Remarks Section R.3:
# General Contingent-Claim Misspecification, Log-Curvature Sign Theorem,
# Systematic Variance Trap, and Black-Box Portfolio Mixtures
# ==============================================================================
# Generates the exact population numerical integrals reported in Table R.3
# (tab:r_contingent_claims) of additional_remarks.tex.
# ==============================================================================

set.seed(20261203)

T_hor   <- 7.0
dt      <- 1.0 / 12.0
n_steps <- as.integer(round(T_hor / dt))
rf      <- 0.03
Rf_step <- exp(rf * dt)
B_T     <- exp(rf * T_hor)

# ==============================================================================
# PANEL A: BLACK-SCHOLES DIFFUSION ECONOMY
# ==============================================================================
mu_F     <- 0.07
sigma    <- 0.16
beta_gop <- mu_F / (sigma^2)
M_bs     <- 60000L

cat(sprintf("=== PANEL A: Black-Scholes Diffusion Economy (M=%d) ===\n", M_bs))
cat(sprintf("T=%.1fy, rf=%.2f%%, mu_F=%.2f%%, sigma=%.2f%%, beta_GOP=%.3f\n\n",
            T_hor, 100 * rf, 100 * mu_F, 100 * sigma, beta_gop))

dW       <- matrix(rnorm(M_bs * n_steps, 0, sqrt(dt)), nrow = M_bs, ncol = n_steps)
log_Rm   <- (rf + mu_F - 0.5 * sigma^2) * dt + sigma * dW
Rm_step  <- exp(log_Rm)
F_step   <- Rm_step - Rf_step
log_S    <- t(apply(log_Rm, 1, cumsum))
S_path   <- exp(log_S)
S_T      <- S_path[, n_steps]
S_prev   <- cbind(1.0, S_path[, -n_steps])
t_grid   <- (0:(n_steps - 1)) * dt
tau_grid <- T_hor - t_grid
B_prev   <- matrix(exp(rf * t_grid), nrow = M_bs, ncol = n_steps, byrow = TRUE)
tau_mat  <- matrix(tau_grid, nrow = M_bs, ncol = n_steps, byrow = TRUE)

# Path-IV instrument: cumulative benchmark-normalized excess return (at ref beta=1)
# Note: in continuous time, sum_u F_u/(Rf + F_u) tracks log(S_T/B_T); we also verify exact log(S_T)!
z_iv_bs  <- log(S_T / B_T)
z_iv_bsc <- z_iv_bs - mean(z_iv_bs)

bs_call <- function(S0, K, tau, r, sig) {
  d1    <- (log(S0 / K) + (r + 0.5 * sig^2) * tau) / (sig * sqrt(tau))
  d2    <- d1 - sig * sqrt(tau)
  price <- S0 * pnorm(d1) - K * exp(-r * tau) * pnorm(d2)
  delta <- pnorm(d1)
  list(price = price, delta = delta, beta = S0 * delta / price)
}

N_arith_bs <- function(alpha, beta) {
  G <- Rf_step + alpha * dt + beta * F_step
  if (any(G <= 1e-4)) return(NULL)
  exp(rowSums(log(G)))
}

# Exact continuous-time benchmark: N_T(alpha, beta) = B_T * exp((alpha - 0.5*beta*(beta-1)*sigma^2)*T) * (S_T/B_T)^beta
N_ct_bs <- function(alpha, beta) {
  B_T * exp((alpha - 0.5 * beta * (beta - 1.0) * sigma^2) * T_hor) * (S_T / B_T)^beta
}

# Value-weighted life-averaged dynamic beta helpers
vwt_beta_call <- function(K) {
  d1 <- (log(S_prev / K) + (rf + 0.5 * sigma^2) * tau_mat) / (sigma * sqrt(tau_mat))
  d2 <- d1 - sigma * sqrt(tau_mat)
  V  <- S_prev * pnorm(d1) - K * exp(-rf * tau_mat) * pnorm(d2)
  sum(S_prev * pnorm(d1)) / sum(V)
}

vwt_beta_debt <- function(K) {
  d1 <- (log(S_prev / K) + (rf + 0.5 * sigma^2) * tau_mat) / (sigma * sqrt(tau_mat))
  d2 <- d1 - sigma * sqrt(tau_mat)
  V  <- K * exp(-rf * tau_mat) * pnorm(d2) + S_prev * pnorm(-d1)
  sum(S_prev * pnorm(-d1)) / sum(V)
}

N_15_bs  <- N_arith_bs(0.0, 1.5)
N_20_bs  <- N_arith_bs(0.0, 2.0)
Psi_bs   <- 1.0 / N_ct_bs(0.0, beta_gop) # exact continuous-time economy-wide SDF
cat(sprintf("Exact BS SDF check: E[Psi*B_T]=%.4f, E[Psi*S_T]=%.4f\n\n",
            mean(Psi_bs * B_T), mean(Psi_bs * S_T)))

claims_A <- list()

# 1. Constant-beta rebalanced (beta = 1.5)
claims_A[["Const-beta rebal (b=1.5)"]] <- list(payoff = N_15_bs, b0 = 1.50, vwt = 1.50)

# 2. Buy-and-hold levered equity (unfloored, b0 = 1.5)
V_bh15 <- 1.5 * S_prev - 0.5 * B_prev
claims_A[["BH levered equity (b0=1.5)"]] <- list(
  payoff = 1.5 * S_T - 0.5 * B_T,
  b0     = 1.50,
  vwt    = sum(1.5 * S_prev) / sum(V_bh15)
)

# 3. Levered equity (Merton call: LTV = 50% and 70%)
for (ltv in c(0.50, 0.70)) {
  K   <- ltv * B_T
  res <- bs_call(1.0, K, T_hor, rf, sigma)
  claims_A[[sprintf("Levered equity (LTV=%d%%)", as.integer(100 * ltv))]] <- list(
    payoff = pmax(S_T - K, 0.0) / res$price,
    b0     = res$beta,
    vwt    = vwt_beta_call(K)
  )
}

# 4. Risky corporate debt (Merton debt: LTV = 50%, 75%, 95%)
for (spec in list(c(0.50, "IG debt (LTV=50%)"),
                  c(0.75, "HY / private debt (LTV=75%)"),
                  c(0.95, "Mezzanine debt (LTV=95%)"))) {
  ltv <- as.numeric(spec[1]); lbl <- spec[2]
  K   <- ltv * B_T
  res <- bs_call(1.0, K, T_hor, rf, sigma)
  p_d <- 1.0 - res$price
  claims_A[[lbl]] <- list(
    payoff = pmin(S_T, K) / p_d,
    b0     = (1.0 - res$delta) / p_d,
    vwt    = vwt_beta_debt(K)
  )
}

# 5. VC Convertible Preferred (1x liq pref = 0.6*B_T, converts at 2x to 50% equity)
K1    <- 0.6 * B_T
c1    <- bs_call(1.0, K1, T_hor, rf, sigma)
c2    <- bs_call(1.0, 2 * K1, T_hor, rf, sigma)
p_vc  <- 1.0 - c1$price + 0.5 * c2$price
b0_vc <- (1.0 - c1$delta + 0.5 * c2$delta) / p_vc
d1_1  <- (log(S_prev / K1) + (rf + 0.5 * sigma^2) * tau_mat) / (sigma * sqrt(tau_mat))
d2_1  <- d1_1 - sigma * sqrt(tau_mat)
V_c1  <- S_prev * pnorm(d1_1) - K1 * exp(-rf * tau_mat) * pnorm(d2_1)
d1_2  <- (log(S_prev / (2 * K1)) + (rf + 0.5 * sigma^2) * tau_mat) / (sigma * sqrt(tau_mat))
d2_2  <- d1_2 - sigma * sqrt(tau_mat)
V_c2  <- S_prev * pnorm(d1_2) - 2 * K1 * exp(-rf * tau_mat) * pnorm(d2_2)
V_vc  <- S_prev - V_c1 + 0.5 * V_c2
vwt_vc <- sum(S_prev * (1.0 - pnorm(d1_1) + 0.5 * pnorm(d1_2))) / sum(V_vc)
pay_vc <- (S_T - pmax(S_T - K1, 0.0) + 0.5 * pmax(S_T - 2 * K1, 0.0)) / p_vc
claims_A[["VC conv. preferred (1x, 50%)"]] <- list(payoff = pay_vc, b0 = b0_vc, vwt = vwt_vc)

# 6. GP Carried Interest / OTM Call (8% annual hurdle)
K_h   <- exp(0.08 * T_hor)
c_h   <- bs_call(1.0, K_h, T_hor, rf, sigma)
claims_A[["GP carry / OTM call (8%)"]] <- list(
  payoff = pmax(S_T - K_h, 0.0) / c_h$price,
  b0     = c_h$beta,
  vwt    = vwt_beta_call(K_h)
)

# 7a. Un-rebalanced 50% Bond + 50% Equity
V_5050 <- 0.5 * B_prev + 0.5 * S_prev
claims_A[["Mix: 50% bond + 50% equity"]] <- list(
  payoff = 0.5 * B_T + 0.5 * S_T,
  b0     = 0.50,
  vwt    = sum(0.5 * S_prev) / sum(V_5050)
)

# 7b. Un-rebalanced 50% Bond + 50% Const-beta VC (b=2.0)
G20      <- Rf_step + 2.0 * F_step
N20_prev <- cbind(1.0, exp(t(apply(log(G20[, -n_steps]), 1, cumsum))))
V_bar    <- 0.5 * B_prev + 0.5 * N20_prev
claims_A[["Mix: 50% bond + 50% VC(2)"]] <- list(
  payoff = 0.5 * B_T + 0.5 * N_20_bs,
  b0     = 1.00,
  vwt    = sum(0.5 * N20_prev * 2.0) / sum(V_bar)
)

# 7c. Diversified Black-Box Mix: 30% HY Debt + 40% Levered Buyout (LTV=50%) + 30% VC Conv Pref
p_hyd  <- claims_A[["HY / private debt (LTV=75%)"]]$payoff
p_bo50 <- claims_A[["Levered equity (LTV=50%)"]]$payoff
K50    <- 0.50 * B_T; K75 <- 0.75 * B_T
# Compute exact value-weighted life-averaged beta of the 3-asset black-box mix!
d1_50 <- (log(S_prev / K50) + (rf + 0.5 * sigma^2) * tau_mat) / (sigma * sqrt(tau_mat))
d2_50 <- d1_50 - sigma * sqrt(tau_mat)
V_bo50_t <- (S_prev * pnorm(d1_50) - K50 * exp(-rf * tau_mat) * pnorm(d2_50)) / bs_call(1, K50, T_hor, rf, sigma)$price
D_bo50_t <- (S_prev * pnorm(d1_50)) / bs_call(1, K50, T_hor, rf, sigma)$price
d1_75 <- (log(S_prev / K75) + (rf + 0.5 * sigma^2) * tau_mat) / (sigma * sqrt(tau_mat))
d2_75 <- d1_75 - sigma * sqrt(tau_mat)
p_hyd0 <- 1.0 - bs_call(1, K75, T_hor, rf, sigma)$price
V_hyd_t  <- (K75 * exp(-rf * tau_mat) * pnorm(d2_75) + S_prev * pnorm(-d1_75)) / p_hyd0
D_hyd_t  <- (S_prev * pnorm(-d1_75)) / p_hyd0
V_vc_t_n <- V_vc / p_vc
D_vc_t_n <- S_prev * (1.0 - pnorm(d1_1) + 0.5 * pnorm(d1_2)) / p_vc
V_mix_t  <- 0.30 * V_hyd_t + 0.40 * V_bo50_t + 0.30 * V_vc_t_n
D_mix_t  <- 0.30 * D_hyd_t + 0.40 * D_bo50_t + 0.30 * D_vc_t_n

claims_A[["Black-box mix (30D/40BO/30VC)"]] <- list(
  payoff = 0.30 * p_hyd + 0.40 * p_bo50 + 0.30 * pay_vc,
  b0     = 0.30 * claims_A[["HY / private debt (LTV=75%)"]]$b0 +
           0.40 * claims_A[["Levered equity (LTV=50%)"]]$b0 +
           0.30 * b0_vc,
  vwt    = sum(D_mix_t) / sum(V_mix_t)
)

# Safe upper beta bound on BS paths so G_u > 0.05 everywhere
max_b_bs <- min(5.0, floor((-0.90 * Rf_step / min(F_step)) * 100) / 100)

solve_panel_A <- function(pay, b_init) {
  # 1. Fixed alpha = 0: U_{v,0}
  o1 <- optimize(function(b) {
    Nb <- N_arith_bs(0.0, b); if (is.null(Nb)) return(1e9)
    mean((pay / Nb - 1.0)^2)
  }, interval = c(-0.2, max_b_bs), tol = 1e-6)
  b_u0   <- o1$minimum
  rms_u0 <- sqrt(o1$objective)

  Z0     <- pay / N_arith_bs(0.0, b_u0)
  a_warm <- max(min(log(max(mean(Z0) + var(Z0) / max(mean(Z0), 1e-6), 0.1)) / T_hor, 0.25), -0.10)
  a_lin0 <- max(min(log(max(mean(Z0), 0.1)) / T_hor, 0.25), -0.10)

  # 2. Joint (alpha, beta): U_{v,0} with exact analytical gradient
  obj_u0 <- function(p) {
    G <- Rf_step + p[1] * dt + p[2] * F_step
    if (any(G <= 1e-4)) return(1e9)
    Z <- pay * exp(-rowSums(log(G)))
    mean((Z - 1.0)^2)
  }
  gr_u0 <- function(p) {
    G  <- Rf_step + p[1] * dt + p[2] * F_step
    invG <- 1.0 / G
    Z  <- pay * exp(-rowSums(log(G)))
    dZ <- -2.0 * (Z - 1.0) * Z
    c(mean(dZ * (dt * rowSums(invG))), mean(dZ * rowSums(F_step * invG)))
  }
  o_u0 <- optim(c(a_warm, b_u0), obj_u0, gr_u0, method = "L-BFGS-B",
                lower = c(-0.12, -0.3), upper = c(0.30, max_b_bs),
                control = list(factr = 1e3, maxit = 200))

  # 3. Joint (alpha, beta): Linear Path-IV (E[PV]=0 and Cov(PV, log S_T)=0) with exact gradient
  obj_iv <- function(p) {
    G <- Rf_step + p[1] * dt + p[2] * F_step
    if (any(G <= 1e-4)) return(1e9)
    pv <- pay * exp(-rowSums(log(G))) - 1.0
    m1 <- mean(pv); m2 <- mean(pv * z_iv_bsc)
    m1^2 + m2^2
  }
  gr_iv <- function(p) {
    G    <- Rf_step + p[1] * dt + p[2] * F_step
    invG <- 1.0 / G
    Z    <- pay * exp(-rowSums(log(G)))
    pv   <- Z - 1.0
    m1   <- mean(pv); m2 <- mean(pv * z_iv_bsc)
    Sa   <- dt * rowSums(invG); Sb <- rowSums(F_step * invG)
    dm1_a <- -mean(Z * Sa); dm1_b <- -mean(Z * Sb)
    dm2_a <- -mean(Z * z_iv_bsc * Sa); dm2_b <- -mean(Z * z_iv_bsc * Sb)
    c(2 * m1 * dm1_a + 2 * m2 * dm2_a, 2 * m1 * dm1_b + 2 * m2 * dm2_b)
  }
  best_iv <- list(value = 1e9, par = c(NA, NA))
  for (b_start in unique(c(b_u0, min(b_init, max_b_bs - 0.1)))) {
    o_iv <- optim(c(a_lin0, b_start), obj_iv, gr_iv, method = "L-BFGS-B",
                  lower = c(-0.12, -0.3), upper = c(0.30, max_b_bs),
                  control = list(factr = 1e1, pgtol = 1e-12, maxit = 300))
    if (o_iv$value < best_iv$value) best_iv <- o_iv
  }
  iv_ok <- (best_iv$value < 1e-10)

  # 4. Exact economy-wide SDF realized SD
  sd_sdf <- sd(Psi_bs * pay - 1.0)

  # 5. Verify exact systematic-variance-trap formula at b = o_u0$par[2]
  Z_b   <- pay / N_arith_bs(0.0, o_u0$par[2])
  a_vt  <- log(mean(Z_b) + var(Z_b) / mean(Z_b)) / T_hor

  list(b_u0 = b_u0, rms_u0 = rms_u0,
       u0_b = o_u0$par[2], u0_a = o_u0$par[1],
       iv_b = if (iv_ok) best_iv$par[2] else NA,
       iv_a = if (iv_ok) best_iv$par[1] else NA,
       iv_obj = best_iv$value,
       sd_sdf = sd_sdf, a_vt = a_vt)
}

cat(sprintf("%-30s | %5s | %5s | %6s | %6s | %6s %7s | %6s %7s | %6s | %7s\n",
            "Claim (Black-Scholes)", "b0", "Vwt_b", "U0_b0", "rmsU0", "U0_b*", "U0_a*%", "IV_b*", "IV_a*%", "SDF_SD", "VT_chk%"))
cat(paste(rep("-", 116), collapse = ""), "\n")

for (nm in names(claims_A)) {
  cl  <- claims_A[[nm]]
  res <- solve_panel_A(cl$payoff, cl$b0)
  iv_bs <- if (is.na(res$iv_b)) "   n/a" else sprintf("%6.2f", res$iv_b)
  iv_as <- if (is.na(res$iv_a)) "    n/a" else sprintf("%+7.2f", 100 * res$iv_a)
  cat(sprintf("%-30s | %5.2f | %5.2f | %6.2f | %6.3f | %6.2f %+7.2f | %s %s | %6.2f | %+7.2f\n",
              nm, cl$b0, cl$vwt, res$b_u0, res$rms_u0,
              res$u0_b, 100 * res$u0_a, iv_bs, iv_as, res$sd_sdf, 100 * res$a_vt))
}

# ==============================================================================
# PANEL B: 4.8x CRASH-RISK-PREMIUM JUMP-DIFFUSION ECONOMY
# ==============================================================================
cat("\n=== PANEL B: Crash-Risk-Premium Jump-Diffusion Economy ===\n")

p_J     <- 0.008       # 9.6%/yr crash prob under P
J_val   <- -0.20       # -18.1% jump return
sig_d   <- 0.14
gamma_J <- 8.0         # crash-risk aversion -> ~4.8x crash multiplier under Q
target_ERm <- exp((rf + 0.07) * dt)
jump_mgf <- function(a) (1 - p_J) + p_J * exp(a * J_val)
mu_d    <- (log(target_ERm) - log(jump_mgf(1.0))) / dt - 0.5 * sig_d^2
p_J_Q   <- p_J * exp(-gamma_J * J_val) / jump_mgf(-gamma_J)
mu_d_Q  <- (rf * dt - log((1 - p_J_Q) + p_J_Q * exp(J_val))) / dt - 0.5 * sig_d^2
gamma_d <- (mu_d - mu_d_Q) / (sig_d^2)

cat(sprintf("P-crash=%.2f%%/yr, Q-crash=%.2f%%/yr (%.2fx), ann_vol=%.2f%%, gamma_d=%.2f, gamma_J=%.1f\n",
            100 * 12 * p_J, 100 * 12 * p_J_Q, p_J_Q / p_J,
            100 * sqrt(sig_d^2 + 12 * p_J * (1 - p_J) * J_val^2), gamma_d, gamma_J))

M_jp  <- 50000L
Z_d   <- matrix(rnorm(M_jp * n_steps, 0, sqrt(dt)), nrow = M_jp, ncol = n_steps)
J_ind <- matrix(rbinom(M_jp * n_steps, 1, p_J), nrow = M_jp, ncol = n_steps)
r_jp  <- mu_d * dt + sig_d * Z_d + J_ind * J_val
Rm_jp <- exp(r_jp)
F_jp  <- Rm_jp - Rf_step
S_T_jp <- exp(rowSums(r_jp))
z_iv_jpc <- log(S_T_jp / B_T) - mean(log(S_T_jp / B_T))

# Exact Q simulation for arbitrage-free fair prices (M_Q = 300,000)
M_Q   <- 300000L
r_Q   <- mu_d_Q * dt + sig_d * matrix(rnorm(M_Q * n_steps, 0, sqrt(dt)), nrow = M_Q, ncol = n_steps) +
         matrix(rbinom(M_Q * n_steps, 1, p_J_Q), nrow = M_Q, ncol = n_steps) * J_val
S_T_Q <- exp(rowSums(r_Q))
cat(sprintf("Q-pricing verification: E_Q[S_T]/B_T = %.5f\n", mean(S_T_Q) / B_T))
qp    <- function(fn) mean(fn(S_T_Q)) / B_T

# Traded 1-month 10%-OTM short-put excess return factor
put_price_0 <- mean(pmax(0.90 * Rf_step - exp(r_Q[, 1]), 0.0)) / Rf_step
F_sput_jp   <- put_price_0 * Rf_step - pmax(0.90 * Rf_step - Rm_jp, 0.0)
cat(sprintf("1-month 10%%-OTM short-put excess return: E_P=%.2f%%/yr, E_Q=%.6f\n\n",
            100 * 12 * mean(F_sput_jp), mean(put_price_0 * Rf_step - pmax(0.90 * Rf_step - exp(r_Q[, 1]), 0.0))))

N_arith_jp <- function(alpha, beta, beta_p = 0.0) {
  G <- Rf_step + alpha * dt + beta * F_jp + beta_p * F_sput_jp
  if (any(G <= 0.02)) return(NULL)
  exp(rowSums(log(G)))
}

# Building blocks (unit-cost, exact Q-fair pricing)
K50 <- 0.50 * B_T; K75 <- 0.75 * B_T; K95 <- 0.95 * B_T; K1 <- 0.60 * B_T
d_ig   <- pmin(S_T_jp, K50) / qp(function(s) pmin(s, K50))
d_hy   <- pmin(S_T_jp, K75) / qp(function(s) pmin(s, K75))
d_mezz <- pmin(S_T_jp, K95) / qp(function(s) pmin(s, K95))
eq_bo  <- pmax(S_T_jp - K50, 0.0) / qp(function(s) pmax(s - K50, 0.0))
vc_cp  <- (S_T_jp - pmax(S_T_jp - K1, 0.0) + 0.5 * pmax(S_T_jp - 2 * K1, 0.0)) /
          qp(function(s) s - pmax(s - K1, 0.0) + 0.5 * pmax(s - 2 * K1, 0.0))
vc_cb  <- N_arith_jp(0.0, 1.8)

claims_B <- list(
  "Levered equity (LTV=50%)"      = eq_bo,
  "HY / private debt (LTV=75%)"   = d_hy,
  "Mezzanine debt (LTV=95%)"      = d_mezz,
  "Credit fund (50% IG/50% Mezz)" = 0.50 * d_ig + 0.50 * d_mezz,
  "VC conv. preferred (1x, 50%)"  = vc_cp,
  "Aggressive (70% BO/30% HY)"    = 0.70 * eq_bo + 0.30 * d_hy,
  "Balanced PE (50% BO/50% VCcp)" = 0.50 * eq_bo + 0.50 * vc_cp,
  "Black-box mix (30D/40BO/30VC)" = 0.30 * d_hy + 0.40 * eq_bo + 0.30 * vc_cp,
  "Barbell (50% IG/50% VC(1.8))"  = 0.50 * d_ig + 0.50 * vc_cb
)

cat(sprintf("%-30s | %6s | %6s | %6s %7s | %6s %7s | %6s %6s %7s\n",
            "Portfolio (4.8x Crash Econ.)", "U0_b0", "rmsU0", "U0_b*", "U0_a*%", "IV_b*", "IV_a*%", "2F_bm", "2F_bp", "2F_a*%"))
cat(paste(rep("-", 108), collapse = ""), "\n")

max_b_jp <- min(2.5, floor((-0.85 * Rf_step / min(F_jp)) * 100) / 100)

for (nm in names(claims_B)) {
  pay <- claims_B[[nm]]
  o1  <- optimize(function(b) {
    Nb <- N_arith_jp(0.0, b); if (is.null(Nb)) return(1e9)
    mean((pay / Nb - 1.0)^2)
  }, interval = c(-0.2, max_b_jp), tol = 1e-6)
  b_u0 <- o1$minimum; rms_u0 <- sqrt(o1$objective)
  Z0_jp <- pay / N_arith_jp(0.0, b_u0)
  a_w_jp <- max(min(log(max(mean(Z0_jp) + var(Z0_jp) / max(mean(Z0_jp), 1e-6), 0.1)) / T_hor, 0.25), -0.10)

  obj_u0_jp <- function(p) {
    G <- Rf_step + p[1] * dt + p[2] * F_jp
    if (any(G <= 0.02)) return(1e9)
    Z <- pay * exp(-rowSums(log(G)))
    mean((Z - 1.0)^2)
  }
  gr_u0_jp <- function(p) {
    G    <- Rf_step + p[1] * dt + p[2] * F_jp
    invG <- 1.0 / G
    Z    <- pay * exp(-rowSums(log(G)))
    dZ   <- -2.0 * (Z - 1.0) * Z
    c(mean(dZ * (dt * rowSums(invG))), mean(dZ * rowSums(F_jp * invG)))
  }
  o_u0 <- optim(c(a_w_jp, b_u0), obj_u0_jp, gr_u0_jp, method = "L-BFGS-B",
                lower = c(-0.12, -0.3), upper = c(0.25, max_b_jp),
                control = list(factr = 1e3, maxit = 200))

  obj_iv_jp <- function(p) {
    G <- Rf_step + p[1] * dt + p[2] * F_jp
    if (any(G <= 0.02)) return(1e9)
    pv <- pay * exp(-rowSums(log(G))) - 1.0
    mean(pv)^2 + mean(pv * z_iv_jpc)^2
  }
  gr_iv_jp <- function(p) {
    G    <- Rf_step + p[1] * dt + p[2] * F_jp
    invG <- 1.0 / G
    Z    <- pay * exp(-rowSums(log(G)))
    pv   <- Z - 1.0
    m1   <- mean(pv); m2 <- mean(pv * z_iv_jpc)
    Sa   <- dt * rowSums(invG); Sb <- rowSums(F_jp * invG)
    dm1_a <- -mean(Z * Sa); dm1_b <- -mean(Z * Sb)
    dm2_a <- -mean(Z * z_iv_jpc * Sa); dm2_b <- -mean(Z * z_iv_jpc * Sb)
    c(2 * m1 * dm1_a + 2 * m2 * dm2_a, 2 * m1 * dm1_b + 2 * m2 * dm2_b)
  }
  o_iv <- optim(c(log(max(mean(Z0_jp), 0.1)) / T_hor, b_u0), obj_iv_jp, gr_iv_jp, method = "L-BFGS-B",
                lower = c(-0.12, -0.3), upper = c(0.25, max_b_jp),
                control = list(factr = 1e1, pgtol = 1e-12, maxit = 300))

  # 2-factor check adding 1-month 10%-OTM short-put factor
  obj_2f_jp <- function(p) {
    G <- Rf_step + p[1] * dt + p[2] * F_jp + p[3] * F_sput_jp
    if (any(G <= 0.02)) return(1e9)
    Z <- pay * exp(-rowSums(log(G)))
    mean((Z - 1.0)^2)
  }
  gr_2f_jp <- function(p) {
    G    <- Rf_step + p[1] * dt + p[2] * F_jp + p[3] * F_sput_jp
    invG <- 1.0 / G
    Z    <- pay * exp(-rowSums(log(G)))
    dZ   <- -2.0 * (Z - 1.0) * Z
    c(mean(dZ * (dt * rowSums(invG))),
      mean(dZ * rowSums(F_jp * invG)),
      mean(dZ * rowSums(F_sput_jp * invG)))
  }
  o_2f <- optim(c(o_u0$par[1], o_u0$par[2], 0.0), obj_2f_jp, gr_2f_jp, method = "L-BFGS-B",
                lower = c(-0.12, -0.3, -1.0), upper = c(0.25, max_b_jp, 1.0),
                control = list(factr = 1e4, maxit = 200))

  cat(sprintf("%-30s | %6.2f | %6.3f | %6.2f %+7.2f | %6.2f %+7.2f | %6.2f %6.2f %+7.2f\n",
              nm, b_u0, rms_u0, o_u0$par[2], 100 * o_u0$par[1],
              o_iv$par[2], 100 * o_iv$par[1], o_2f$par[2], o_2f$par[3], 100 * o_2f$par[1]))
}
