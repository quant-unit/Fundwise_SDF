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

# ==============================================================================
# PANEL C: BALANCE-SHEET FINANCING, LONG-SHORT DUALITY, SCLs & NAV FACILITIES
# (Reuses Panel A's exact M=60,000 Black-Scholes paths for direct comparability)
# ==============================================================================
cat("\n=== PANEL C: Balance-Sheet Financing, SCLs, NAV Facilities & Long-Short Duality ===\n")

# Exact continuous-time economy-wide SDF on [0, t_idx]
N_ct_idx <- function(t_idx, beta) {
  tau <- t_idx * dt
  Bt  <- exp(rf * tau)
  St  <- S_path[, t_idx]
  Bt * exp(-0.5 * beta * (beta - 1.0) * sigma^2 * tau) * (St / Bt)^beta
}
Psi_0_idx <- function(t_idx) 1.0 / N_ct_idx(t_idx, beta_gop)

# Arithmetic benchmark on month window (a+1 .. b)
N_arith_win <- function(a, b, alpha, beta) {
  if (a >= b) return(rep(1.0, M_bs))
  G <- Rf_step + alpha * dt + beta * F_step[, (a + 1):b, drop = FALSE]
  if (any(G <= 1e-4)) return(NULL)
  exp(rowSums(log(G)))
}

# Analytical-gradient solver for general multi-date cash-flow streams:
#   CF list: list of (t_idx, cf_vec) pairs, evaluated at valuation origin t0_idx
solve_cf_stream <- function(cf_list, t0_idx, z_inst, b_init = 1.2) {
  # Pre-check origin <= all dates; handle t0_idx <= min date
  eval_pv_and_grad <- function(a, b, need_grad = FALSE) {
    G_all <- Rf_step + a * dt + b * F_step
    if (any(G_all <= 1e-4)) return(NULL)
    logG  <- log(G_all)
    invG  <- if (need_grad) 1.0 / G_all else NULL
    # Cumulative sums from t0_idx+1 to t_idx for each cash flow
    pv <- rep(0.0, M_bs)
    dpv_a <- if (need_grad) rep(0.0, M_bs) else NULL
    dpv_b <- if (need_grad) rep(0.0, M_bs) else NULL
    for (item in cf_list) {
      ti <- item$t
      cf <- item$cf
      if (ti == t0_idx) {
        pv <- pv + cf
      } else {
        cols <- (t0_idx + 1L):ti
        disc <- exp(-rowSums(logG[, cols, drop = FALSE]))
        term <- cf * disc
        pv   <- pv + term
        if (need_grad) {
          Sa <- dt * rowSums(invG[, cols, drop = FALSE])
          Sb <- rowSums(F_step[, cols, drop = FALSE] * invG[, cols, drop = FALSE])
          dpv_a <- dpv_a - term * Sa
          dpv_b <- dpv_b - term * Sb
        }
      }
    }
    list(pv = pv, da = dpv_a, db = dpv_b)
  }

  # 1. Fixed alpha = 0: U_{v,0}
  o1 <- optimize(function(b) {
    res <- eval_pv_and_grad(0.0, b, FALSE)
    if (is.null(res)) return(1e9)
    mean(res$pv^2)
  }, interval = c(-0.2, min(3.5, max_b_bs)), tol = 1e-6)
  b_u0   <- o1$minimum
  rms_u0 <- sqrt(o1$objective)

  # 2. Joint (alpha, beta): U_{v,0}
  obj_u0 <- function(p) {
    res <- eval_pv_and_grad(p[1], p[2], FALSE)
    if (is.null(res)) return(1e9)
    mean(res$pv^2)
  }
  gr_u0 <- function(p) {
    res <- eval_pv_and_grad(p[1], p[2], TRUE)
    c(mean(2.0 * res$pv * res$da), mean(2.0 * res$pv * res$db))
  }
  o_u0 <- optim(c(0.0, b_u0), obj_u0, gr_u0, method = "L-BFGS-B",
                lower = c(-0.12, -0.3), upper = c(0.25, min(3.5, max_b_bs)),
                control = list(factr = 1e3, maxit = 200))

  # 3. Joint (alpha, beta): Linear Path-IV (E[PV]=0 and Cov(PV, z_inst)=0)
  obj_iv <- function(p) {
    res <- eval_pv_and_grad(p[1], p[2], FALSE)
    if (is.null(res)) return(1e9)
    m1 <- mean(res$pv); m2 <- mean(res$pv * z_inst)
    m1^2 + m2^2
  }
  gr_iv <- function(p) {
    res <- eval_pv_and_grad(p[1], p[2], TRUE)
    m1 <- mean(res$pv); m2 <- mean(res$pv * z_inst)
    c(2 * m1 * mean(res$da) + 2 * m2 * mean(res$da * z_inst),
      2 * m1 * mean(res$db) + 2 * m2 * mean(res$db * z_inst))
  }
  o_iv <- optim(c(0.0, b_u0), obj_iv, gr_iv, method = "L-BFGS-B",
                lower = c(-0.12, -0.3), upper = c(0.25, min(3.5, max_b_bs)),
                control = list(factr = 1e1, pgtol = 1e-12, maxit = 300))

  list(b_u0 = b_u0, rms_u0 = rms_u0,
       u0_b = o_u0$par[2], u0_a = o_u0$par[1],
       iv_b = o_iv$par[2], iv_a = o_iv$par[1], iv_obj = o_iv$value)
}

# --- Assertion 1: Algebraic sign-invariance (+CF^L vs -CF^L) & zero-sum NPV ---
hy_pay <- claims_A[["HY / private debt (LTV=75%)"]]$payoff
cf_lender   <- list(list(t = 0L, cf = rep(-1.0, M_bs)), list(t = n_steps, cf = hy_pay))
cf_borrower <- list(list(t = 0L, cf = rep(+1.0, M_bs)), list(t = n_steps, cf = -hy_pay))
fit_lend <- solve_cf_stream(cf_lender,   0L, z_iv_bsc, 0.1)
fit_borr <- solve_cf_stream(cf_borrower, 0L, z_iv_bsc, 0.1)
stopifnot(abs(fit_lend$u0_b - fit_borr$u0_b) < 1e-6,
          abs(fit_lend$u0_a - fit_borr$u0_a) < 1e-6,
          abs(fit_lend$iv_b - fit_borr$iv_b) < 1e-6,
          abs(fit_lend$iv_a - fit_borr$iv_a) < 1e-6)
cat(sprintf("Assertion PASS (long-short sign invariance): Lender=(%.4f, %+.2f%%) == Borrower=(%.4f, %+.2f%%)\n",
            fit_lend$u0_b, 100 * fit_lend$u0_a, fit_borr$u0_b, 100 * fit_borr$u0_a))

# --- Underlying constant-beta = 1.20 deal (alpha = 0%, T = 7 yr) ---
b_A    <- 1.20
D_T_A  <- N_arith_win(0L, n_steps, 0.0, b_A)
psi_0_T <- Psi_0_idx(n_steps)

# 1. Unlevered asset
cf_unlev <- list(list(t = 0L, cf = rep(-1.0, M_bs)), list(t = n_steps, cf = D_T_A))
npv_unlev <- mean(-1.0 + psi_0_T * D_T_A)

# 2. 1-yr Subscription Credit Line (borrows $1 at t=0 at r_f, repaid by LP call -B_s at s=12m)
s_idx   <- 12L
B_s     <- exp(rf * s_idx * dt)
psi_0_s <- Psi_0_idx(s_idx)
psi_s_T <- psi_0_T / psi_0_s
npv_scl_t0 <- mean(-psi_0_s * B_s + psi_0_T * D_T_A)
npv_scl_ts <- mean(-1.0 + psi_s_T * (D_T_A / B_s))   # per $1 LP capital call at t=s
irr_unlev  <- mean(D_T_A)^(1 / T_hor) - 1.0
irr_scl    <- (mean(D_T_A) / B_s)^(1 / (T_hor - s_idx * dt)) - 1.0
z_sTc      <- log(S_T / S_path[, s_idx]) - mean(log(S_T / S_path[, s_idx]))
cf_scl_ts  <- list(list(t = s_idx, cf = rep(-1.0, M_bs)), list(t = n_steps, cf = D_T_A / B_s))
cf_scl_t0  <- list(list(t = s_idx, cf = rep(-B_s, M_bs)), list(t = n_steps, cf = D_T_A))

# 3. Fair Non-Recourse NAV Facility (at yr 3, borrow 40% of NAV, repaid at yr 7)
t_nav   <- 36L
tau_nav <- (n_steps - t_nav) * dt
vol_A   <- b_A * sigma
bs_debt_unit <- function(k) {
  d1 <- (log(1.0 / k) + (rf + 0.5 * vol_A^2) * tau_nav) / (vol_A * sqrt(tau_nav))
  d2 <- d1 - vol_A * sqrt(tau_nav)
  k * exp(-rf * tau_nav) * pnorm(d2) + pnorm(-d1)
}
k_fair  <- uniroot(function(k) bs_debt_unit(k) - 0.40, c(0.40, 1.50))$root
y_nav   <- log(k_fair / 0.40) / tau_nav
V_3     <- N_arith_win(0L, t_nav, 0.0, b_A)
L_3     <- 0.40 * V_3
F_7_f   <- k_fair * V_3
psi_0_3 <- Psi_0_idx(t_nav)
npv_nav_lend_f <- mean(-psi_0_3 * L_3 + psi_0_T * pmin(D_T_A, F_7_f))
npv_nav_eq_f   <- mean(-1.0 + psi_0_3 * L_3 + psi_0_T * pmax(D_T_A - F_7_f, 0.0))
cf_nav_fair    <- list(list(t = 0L, cf = rep(-1.0, M_bs)),
                       list(t = t_nav, cf = L_3),
                       list(t = n_steps, cf = pmax(D_T_A - F_7_f, 0.0)))

# 4. Overpriced NAV Facility (+300 bps lender rent above fair yield)
k_rich  <- 0.40 * exp((y_nav + 0.03) * tau_nav)
F_7_r   <- k_rich * V_3
npv_nav_lend_r <- mean(-psi_0_3 * L_3 + psi_0_T * pmin(D_T_A, F_7_r))
npv_nav_eq_r   <- mean(-1.0 + psi_0_3 * L_3 + psi_0_T * pmax(D_T_A - F_7_r, 0.0))
cf_nav_rich    <- list(list(t = 0L, cf = rep(-1.0, M_bs)),
                       list(t = t_nav, cf = L_3),
                       list(t = n_steps, cf = pmax(D_T_A - F_7_r, 0.0)))

# --- Assertion 2: Exact Modigliani-Miller & Zero-Sum Transfer Checks ---
stopifnot(abs(npv_scl_t0) < 0.01,
          abs(npv_nav_lend_f) < 0.01,
          abs(npv_nav_eq_f) < 0.01,
          abs((npv_nav_lend_r + npv_nav_eq_r) - npv_unlev) < 1e-10)
cat(sprintf("Assertion PASS (MM zero NPV): SCL(t=0)=%+.4f, Fair NAV Lender=%+.4f, Fair NAV Eq=%+.4f\n",
            npv_scl_t0, npv_nav_lend_f, npv_nav_eq_f))
cat(sprintf("Assertion PASS (Zero-sum overpriced NAV): Lender=%+.4f, Equity=%+.4f, Sum-Unlev=%.2e\n",
            npv_nav_lend_r, npv_nav_eq_r, (npv_nav_lend_r + npv_nav_eq_r) - npv_unlev))
cat(sprintf("Expected-CF IRR: Unlevered=%.2f%%, 1-yr SCL=%.2f%% (+%.2f%%); Fair NAV yield=%.2f%%\n\n",
            100 * irr_unlev, 100 * irr_scl, 100 * (irr_scl - irr_unlev), 100 * y_nav))

panel_C <- list(
  list(nm = "Unlevered asset (b_A=1.20)",       cf = cf_unlev,    t0 = 0L,    z = z_iv_bsc, sdf = npv_unlev),
  list(nm = "1-yr SCL at r_f (clocked t=1y)",   cf = cf_scl_ts,   t0 = s_idx, z = z_sTc,    sdf = npv_scl_ts),
  list(nm = "1-yr SCL at r_f (clocked t=0)",    cf = cf_scl_t0,   t0 = 0L,    z = z_iv_bsc, sdf = npv_scl_t0),
  list(nm = "Fair NAV facility (40% LTV, y3)",  cf = cf_nav_fair, t0 = 0L,    z = z_iv_bsc, sdf = npv_nav_eq_f),
  list(nm = "Overpriced NAV (+300bp rent)",     cf = cf_nav_rich, t0 = 0L,    z = z_iv_bsc, sdf = npv_nav_eq_r)
)

cat(sprintf("%-32s | %7s | %6s | %6s | %6s %7s | %6s %7s\n",
            "Financing Structure (Panel C)", "SDF_NPV", "U0_b0", "rmsU0", "U0_b*", "U0_a*%", "IV_b*", "IV_a*%"))
cat(paste(rep("-", 92), collapse = ""), "\n")

for (item in panel_C) {
  res <- solve_cf_stream(item$cf, item$t0, item$z)
  cat(sprintf("%-32s | %+7.3f | %6.2f | %6.3f | %6.2f %+7.2f | %6.2f %+7.2f\n",
              item$nm, item$sdf, res$b_u0, res$rms_u0,
              res$u0_b, 100 * res$u0_a, res$iv_b, 100 * res$iv_a))
}
