######################
### Econometric extensions
### Clean standalone module extending helper/objective.R, helper/fixedb.R, and
### simulation/mc_driver.R without altering existing checkpoint spec hashes.
######################
#
# Contents:
#   1. WS1: Optimal-proxy factor-path instruments z_v^J (Chamberlain proxy),
#           PathIV (1-moment root + AR), PathCUE (overidentified CUE + AR +
#           Kleibergen K-test), and 2D (alpha, beta) fixed-b AR test of alpha = 0.
#   2. WS2: Scale-normalized horizon compounding \breve{U}_{v,H} =
#           (A_{v,H}(theta)/A_{v,H}(theta_ref))^2 U_{v,0}(theta), direct c_v = 0
#           test, empirical plug-in duration-matching H_0^*, and calibrated
#           first-order shared-shock bias bound.
#   3. WS3: Tier-1 conditional-on-path inference under T7 (lag-0 EHW, HC2/HC3,
#           null-evaluated lag-0 score test & score CI, Rademacher/Mammen wild
#           score bootstrap, leave-one-vintage-out jackknife) + score ACF.
#   4. WS5: Log-linear / power-law benchmark deflator G_u^{log} =
#           (1 + r_{f,u}) * exp(alpha + beta * log(1 + F_u / (1 + r_{f,u})))
#           and misspecified payoff generators (power-law, Ito-adjusted power-law,
#           and buy-and-hold levered equity).

if (!exists("fast.unit.errors")) source("helper/objective.R")
if (!exists("fixedb.pvalue"))    source("helper/fixedb.R")
if (!exists("bartlett.weight"))  source("helper/inference.R")

# ==============================================================================
# 1. WS1: Optimal-Proxy Factor-Path Instruments (Chamberlain J-curve proxy)
#         & PathIV / PathCUE / Kleibergen-K / 2D AR Inference
# ==============================================================================

# Build purely F^pub-measurable optimal-proxy instruments for every unit in a
# vintage-portfolio fast.units object `fp`.
# At reference parameter `ref = c(MKT = 1)` (with Alpha = 0), for a deal with
# entry offset a in {1..12*inv.years} and holding life h in {1..12*hold.max}
# (quarterly booked if quarterly = TRUE), the exact conditional expected
# derivative of PV_deal(theta) at theta_ref is:
#   E[nabla_theta PV_deal(theta_ref) | G_v, a, b] = -D_{t_v^0, a}(theta_ref) * S_{a,b}(theta_ref).
# Also computes a 7-year realized excess-return variance instrument z_var.
build.path.instruments <- function(fp, ref = c(MKT = 1), inv.years = 5, hold.max = 11.5,
                                   quarterly = TRUE, stride = 3L) {
  X <- fp$X
  Tlen <- nrow(X)
  par0 <- c(RF = 1, ref)
  G <- 1 + as.numeric(X[, names(par0), drop = FALSE] %*% par0)
  if (any(!is.finite(G) | G <= 0)) stop("build.path.instruments: non-positive gross return at ref")
  logG <- c(0, cumsum(log(G)))
  # Cumulative log-return sensitivities S_{0,t}
  s_beta  <- c(0, cumsum(X[, "MKT"] / G))
  s_alpha <- c(0, cumsum(1 / G))
  mkt_sq  <- c(0, cumsum(X[, "MKT"]^2))
  mkt_cum <- c(0, cumsum(X[, "MKT"]))

  # Deterministic deal timing offsets (relative to grid start k0)
  inv.m  <- max(1L, as.integer(12 * inv.years))
  hold.m <- max(1L, as.integer(12 * hold.max))
  a.seq <- seq(stride, inv.m, by = stride)
  h.seq <- seq(stride, hold.m, by = stride)
  pairs <- expand.grid(a = a.seq, h = h.seq)
  a.off <- pairs$a
  b.off <- pairs$a + pairs$h

  n.g <- nrow(fp$grids)
  j.beta.g <- numeric(n.g); j.alpha.g <- numeric(n.g)
  z.ret7.g <- numeric(n.g); z.var7.g <- numeric(n.g)
  for (g in seq_len(n.g)) {
    k0 <- fp$grids$k0[g]
    # Note: in prepare.fast(), grid row 1 is calendar row k0 (first cash flow date).
    # Cumulative log return from k0 to row r is logG[r + 1] - logG[k0 + 1] (k0 undiscounted).
    a.row <- pmin(k0 + a.off - 1L, Tlen)
    b.row <- pmin(k0 + b.off - 1L, Tlen)
    ok <- b.row > a.row
    if (!any(ok)) {
      j.beta.g[g] <- 0; j.alpha.g[g] <- 0
    } else {
      ar <- a.row[ok]; br <- b.row[ok]
      D0a <- exp(-(logG[ar + 1L] - logG[k0 + 1L]))
      j.beta.g[g]  <- -mean(D0a * (s_beta[br + 1L]  - s_beta[ar + 1L]))
      j.alpha.g[g] <- -mean(D0a * (s_alpha[br + 1L] - s_alpha[ar + 1L]))
    }
    r.end7 <- min(k0 + 83L, Tlen)
    z.ret7.g[g] <- mkt_cum[r.end7 + 1L] - mkt_cum[k0]
    z.var7.g[g] <- mkt_sq[r.end7 + 1L]  - mkt_sq[k0]
  }
  idx <- fp$unit.grid
  cbind(
    const   = rep(1, fp$n.units),
    j_beta  = j.beta.g[idx],
    j_alpha = j.alpha.g[idx],
    z_ret7  = z.ret7.g[idx],
    z_var7  = z.var7.g[idx]
  )
}

# Centered Bartlett HAC long-run covariance of V x q moment matrix G
moment.hac.omega <- function(G, vintages, bw = "llsw") {
  G <- as.matrix(G)
  V <- nrow(G)
  S <- if (identical(bw, "llsw")) hac.bandwidth.llsw(V) else as.numeric(bw)
  K <- outer(vintages, vintages, bartlett.weight, bw = S)
  Gc <- sweep(G, 2, colMeans(G))
  list(omega = crossprod(Gc, K %*% Gc) / V, S = S, V = V, b = S / V, K = K)
}

# Evaluate centered fixed-b AR/CUE quadratic form W(theta) = V * gbar' Omega^{-1} gbar
eval.linear.ar <- function(theta, fp, Z, max.month = 0, bw = "llsw", loglin = FALSE) {
  pv <- if (loglin) fast.unit.errors.loglin(theta, fp, max.month) else fast.unit.errors(theta, fp, max.month)
  if (any(!is.finite(pv))) return(list(W = NA_real_, p = NA_real_, gbar = NA, omega = NULL, b = NA_real_))
  Z <- as.matrix(Z)
  G <- Z * pv
  gbar <- colMeans(G)
  h <- moment.hac.omega(G, fp$vintage, bw = bw)
  q <- ncol(Z)
  if (max(abs(gbar)) < 1e-12) {
    return(list(W = 0, p = 1, gbar = gbar, omega = h$omega, b = h$b, S = h$S, V = h$V, G = G, K = h$K))
  }
  W <- tryCatch(as.numeric(h$V * crossprod(gbar, solve(h$omega, gbar))), error = function(e) NA_real_)
  p <- if (is.finite(W)) fixedb.pvalue(W, h$b, q) else NA_real_
  list(W = W, p = p, gbar = gbar, omega = h$omega, b = h$b, S = h$S, V = h$V, G = G, K = h$K)
}

# Kleibergen (2005) K-statistic (1-dof LM/score statistic for overidentified
# single-parameter linear moments E[Z_v * PV_v(beta)] = 0) with centered
# Bartlett HAC covariance of (g_v, d_v).
eval.kleibergen.k.1d <- function(beta, fp, Z, max.month = 0, bw = "llsw", delta = 1e-4, loglin = FALSE) {
  ev0 <- eval.linear.ar(c(MKT = beta), fp, Z, max.month, bw, loglin)
  if (!is.finite(ev0$W)) return(list(Kstat = NA_real_, p = NA_real_, W = NA_real_))
  pv.p <- if (loglin) fast.unit.errors.loglin(c(MKT = beta + delta), fp, max.month) else fast.unit.errors(c(MKT = beta + delta), fp, max.month)
  pv.m <- if (loglin) fast.unit.errors.loglin(c(MKT = beta - delta), fp, max.month) else fast.unit.errors(c(MKT = beta - delta), fp, max.month)
  if (any(!is.finite(pv.p)) || any(!is.finite(pv.m))) return(list(Kstat = NA_real_, p = NA_real_, W = ev0$W))
  dpv <- (pv.p - pv.m) / (2 * delta)
  Z <- as.matrix(Z)
  D <- Z * dpv # V x q
  dbar <- colMeans(D)
  Gc <- sweep(ev0$G, 2, ev0$gbar)
  Dc <- sweep(D, 2, dbar)
  # Cross-covariance between D and G using same Bartlett kernel K
  V <- ev0$V
  Om.dg <- crossprod(Dc, ev0$K %*% Gc) / V # q x q
  Om.inv <- tryCatch(solve(ev0$omega), error = function(e) NULL)
  if (is.null(Om.inv)) return(list(Kstat = NA_real_, p = NA_real_, W = ev0$W))
  # Orthogonalized Jacobian D_tilde = dbar - Om.dg %*% Om.inv %*% gbar
  d.tilde <- as.numeric(dbar - Om.dg %*% (Om.inv %*% ev0$gbar))
  denom <- as.numeric(crossprod(d.tilde, Om.inv %*% d.tilde))
  if (!is.finite(denom) || denom <= 1e-16) return(list(Kstat = NA_real_, p = NA_real_, W = ev0$W))
  num <- as.numeric(crossprod(d.tilde, Om.inv %*% ev0$gbar))
  Kstat <- V * (num^2) / denom
  p <- fixedb.q1.pvalue(Kstat, ev0$b)
  list(Kstat = Kstat, p = p, W = ev0$W, b = ev0$b)
}

# Fit 1-moment PathIV (root of mean(z * PV_v(beta)) = 0) with fixed-b SE & AR set
fit.path.iv.1d <- function(fp, z, br, max.month = 0, bw = "llsw", delta = 1e-4, n.grid = 201L, loglin = FALSE) {
  pv.fn <- function(b) if (loglin) fast.unit.errors.loglin(c(MKT = b), fp, max.month) else fast.unit.errors(c(MKT = b), fp, max.month)
  gbar  <- function(b) { e <- pv.fn(b); if (any(!is.finite(e))) NA_real_ else mean(z * e) }
  grid  <- seq(br[1], br[2], length.out = n.grid)
  gv    <- vapply(grid, gbar, 0)
  ch    <- which(is.finite(gv[-1]) & is.finite(gv[-length(gv)]) & sign(gv[-1]) != sign(gv[-length(gv)]))
  roots <- if (length(ch)) vapply(ch, function(i) {
    if (gv[i] == 0) grid[i] else if (gv[i + 1L] == 0) grid[i + 1L] else stats::uniroot(gbar, grid[c(i, i + 1L)], tol = 1e-11)$root
  }, 0) else numeric(0)
  # Pick root closest to 1 (or smallest if multiple; report n.roots)
  if (length(roots)) {
    b.hat <- roots[which.min(abs(roots - 1))]
    fit.method <- "root"
  } else {
    b.hat <- stats::optimize(function(b) { g <- gbar(b); if (is.finite(g)) g^2 else 1e10 }, br, tol = 1e-9)$minimum
    fit.method <- "min.square"
  }
  V <- fp$n.units
  S <- if (identical(bw, "llsw")) hac.bandwidth.llsw(V) else as.numeric(bw)
  b.rat <- S / V
  se <- NA_real_
  if (length(roots) && b.hat > br[1] + 1e-5 && b.hat < br[2] - 1e-5) {
    G.slope <- (gbar(b.hat + delta) - gbar(b.hat - delta)) / (2 * delta)
    h <- moment.hac.omega(matrix(z * pv.fn(b.hat), ncol = 1), fp$vintage, bw = bw)
    se <- sqrt(as.numeric(h$omega) / (V * G.slope^2))
  }
  # 95% centered fixed-b AR set on grid
  crit1 <- fixedb.crit.t(0.05, b.rat)^2
  w.grid <- vapply(grid, function(b) {
    ev <- eval.linear.ar(c(MKT = b), fp, matrix(z, ncol = 1), max.month, bw, loglin)
    if (is.finite(ev$W)) ev$W else Inf
  }, 0)
  acc <- grid[w.grid <= crit1]
  list(
    beta = b.hat, se = se, n.roots = length(roots), roots = roots, fit.method = fit.method,
    at.bound = (b.hat <= br[1] + 1e-5 || b.hat >= br[2] - 1e-5),
    ar.lo = if (length(acc)) min(acc) else NA_real_,
    ar.hi = if (length(acc)) max(acc) else NA_real_,
    ar.share = mean(w.grid <= crit1),
    hac.b = b.rat, hac.S = S, V = V
  )
}

# Fit overidentified CUE + fixed-b AR set + Kleibergen K set on 1D grid.
# Seeds optimization from BOTH the grid AND the 1-step identity-weighted GMM
# minimizer (so needle-sharp CUE wells at low noise can never be stepped over).
fit.path.cue.1d <- function(fp, Z, br, max.month = 0, bw = "llsw", n.grid = 201L, alpha = 0.05, loglin = FALSE, do.k = FALSE) {
  Z <- as.matrix(Z)
  grid <- seq(br[1], br[2], length.out = n.grid)
  ev.list <- lapply(grid, function(b) eval.linear.ar(c(MKT = b), fp, Z, max.month, bw, loglin))
  w.vec <- vapply(ev.list, function(x) if (is.finite(x$W)) x$W else Inf, 0)
  p.vec <- vapply(ev.list, function(x) if (is.finite(x$p)) x$p else 0, 0)
  # 1-step unweighted GMM minimizer (smooth seed avoiding CUE denominator valleys)
  gmm1.obj <- function(b) {
    pv <- if (loglin) fast.unit.errors.loglin(c(MKT = b), fp, max.month) else fast.unit.errors(c(MKT = b), fp, max.month)
    if (any(!is.finite(pv))) return(1e12)
    sum(colMeans(Z * pv)^2)
  }
  b.gmm1 <- stats::optimize(gmm1.obj, br, tol = 1e-8)$minimum
  # 2-step GMM (fixed weight matrix Omega(b.gmm1)^{-1} -- immune to CUE high-beta variance inflation)
  ev.g1 <- eval.linear.ar(c(MKT = b.gmm1), fp, Z, max.month, bw, loglin)
  W.g1.inv <- if (!is.null(ev.g1$omega)) tryCatch(solve(ev.g1$omega), error = function(e) diag(ncol(Z))) else diag(ncol(Z))
  b.gmm2 <- stats::optimize(function(b) {
    pv <- if (loglin) fast.unit.errors.loglin(c(MKT = b), fp, max.month) else fast.unit.errors(c(MKT = b), fp, max.month)
    if (any(!is.finite(pv))) return(1e12)
    gb <- colMeans(Z * pv)
    as.numeric(crossprod(gb, W.g1.inv %*% gb))
  }, br, tol = 1e-8)$minimum

  # Refine CUE from local grid minima AND around b.gmm1 and b.gmm2
  cue.fn <- function(b) {
    ev <- eval.linear.ar(c(MKT = b), fp, Z, max.month, bw, loglin)
    if (is.finite(ev$W)) ev$W else 1e12
  }
  loc <- which(w.vec[2:(n.grid - 1L)] <= w.vec[1:(n.grid - 2L)] & w.vec[2:(n.grid - 1L)] <= w.vec[3:n.grid]) + 1L
  cand.ix <- unique(c(which.min(w.vec), loc))
  if (length(cand.ix) > 4L) cand.ix <- cand.ix[order(w.vec[cand.ix])[1:4]]
  best.b <- grid[which.min(w.vec)]; best.w <- min(w.vec)
  for (ix in cand.ix) {
    lo <- grid[max(1L, ix - 1L)]; hi <- grid[min(n.grid, ix + 1L)]
    o <- stats::optimize(cue.fn, c(lo, hi), tol = 1e-8)
    if (is.finite(o$objective) && o$objective < best.w) { best.b <- o$minimum; best.w <- o$objective }
  }
  step <- (br[2] - br[1]) / (n.grid - 1L)
  for (b.seed in c(b.gmm1, b.gmm2)) {
    for (rad in c(step, 0.005)) {
      lo <- max(br[1], b.seed - rad); hi <- min(br[2], b.seed + rad)
      if (hi > lo) {
        o <- stats::optimize(cue.fn, c(lo, hi), tol = 1e-9)
        if (is.finite(o$objective) && o$objective < best.w) { best.b <- o$minimum; best.w <- o$objective }
      }
    }
  }
  b.hat <- best.b
  w.min <- best.w
  ev.hat <- eval.linear.ar(c(MKT = b.hat), fp, Z, max.month, bw, loglin)
  acc.ar <- grid[p.vec >= alpha]
  if (is.finite(ev.hat$p) && ev.hat$p >= alpha) acc.ar <- c(acc.ar, b.hat)
  k.res <- if (do.k) {
    kp <- vapply(grid, function(b) {
      kv <- eval.kleibergen.k.1d(b, fp, Z, max.month, bw, loglin = loglin)
      if (is.finite(kv$p)) kv$p else 0
    }, 0)
    acc.k <- grid[kp >= alpha]
    list(k.lo = if (length(acc.k)) min(acc.k) else NA_real_,
         k.hi = if (length(acc.k)) max(acc.k) else NA_real_,
         k.share = mean(kp >= alpha))
  } else list(k.lo = NA_real_, k.hi = NA_real_, k.share = NA_real_)
  list(
    beta = b.hat, beta.gmm2 = b.gmm2, W.min = w.min, p.J = ev.hat$p,
    at.bound = (b.hat <= br[1] + 1e-5 || b.hat >= br[2] - 1e-5),
    ar.lo = if (length(acc.ar)) min(acc.ar) else NA_real_,
    ar.hi = if (length(acc.ar)) max(acc.ar) else NA_real_,
    ar.share = mean(p.vec >= alpha),
    k.lo = k.res$k.lo, k.hi = k.res$k.hi, k.share = k.res$k.share,
    hac.b = ev.hat$b, q = ncol(Z), V = fp$n.units
  )
}

# 2D (alpha, beta) fixed-b AR test & profile-AR test of H0: alpha = 0
eval.path.ar.2d <- function(fp, Z, con = NULL, alpha.grid = seq(-0.015, 0.020, length.out = 71L),
                            beta.grid = seq(-0.5, 3.5, length.out = 81L), max.month = 0, bw = "llsw", loglin = FALSE) {
  grid <- expand.grid(beta = beta.grid, alpha = alpha.grid)
  W <- rep(NA_real_, nrow(grid))
  p <- rep(NA_real_, nrow(grid))
  for (i in seq_len(nrow(grid))) {
    th <- c(MKT = grid$beta[i], Alpha = grid$alpha[i])
    if (!loglin && !is.null(con) && min.gross.return(th, con)$value < MC.SETTINGS$gross.floor) next
    ev <- eval.linear.ar(th, fp, Z, max.month, bw, loglin)
    W[i] <- ev$W; p[i] <- ev$p
  }
  grid$W <- W; grid$p <- p
  # Profile AR along alpha = 0 on fine beta grid
  b.fine <- seq(min(beta.grid), max(beta.grid), length.out = 201L)
  ev0 <- lapply(b.fine, function(b) {
    th <- c(MKT = b, Alpha = 0)
    if (!loglin && !is.null(con) && min.gross.return(th, con)$value < MC.SETTINGS$gross.floor) return(list(W = NA_real_, p = NA_real_))
    eval.linear.ar(th, fp, Z, max.month, bw, loglin)
  })
  W0 <- vapply(ev0, function(x) if (is.finite(x$W)) x$W else Inf, 0)
  p0 <- vapply(ev0, function(x) if (is.finite(x$p)) x$p else 0, 0)
  i0 <- which.min(W0)
  ix <- which.min(replace(W, !is.finite(W), Inf))
  list(
    grid = grid,
    cue.beta = grid$beta[ix], cue.alpha = grid$alpha[ix], cue.W = grid$W[ix], cue.p = grid$p[ix],
    alpha0.minW = W0[i0], alpha0.maxp = p0[i0], alpha0.beta = b.fine[i0],
    alpha0.ar95.lo = if (any(p0 >= 0.05)) min(b.fine[p0 >= 0.05]) else NA_real_,
    alpha0.ar95.hi = if (any(p0 >= 0.05)) max(b.fine[p0 >= 0.05]) else NA_real_,
    set95.share = mean(is.finite(p) & p >= 0.05)
  )
}

# ==============================================================================
# 2. WS2: Scale-Normalized Horizon Compounding \breve{U}_{v,H}, Direct c_v = 0
#         Test, Empirical Plug-In Duration Matching H_0^*, and Bias Bounds
# ==============================================================================

# Per-vintage vector of U_{v,H}(par) or scale-normalized \breve{U}_{v,H}(par).
# Returns a list with vintage years, eligible U_v vector, and unit weights.
fast.u.vintage.vec <- function(par, fp, max.month, sizes = rep(1, fp$n.units),
                               A.ref = NULL, loglin = FALSE) {
  e <- if (loglin) fast.unit.errors.loglin(par, fp, max.month) else fast.unit.errors(par, fp, max.month)
  if (any(!is.finite(e))) return(NULL)
  if (!is.null(A.ref)) e <- e / A.ref
  sum.by <- function(x) {
    out <- numeric(fp$n.groups)
    r <- rowsum(x, fp$group, reorder = TRUE)
    out[as.integer(rownames(r))] <- r[, 1]
    out
  }
  se <- sum.by(e); se2 <- sum.by(e^2)
  ss <- sum.by(sizes); ss2 <- sum.by(sizes^2)
  ok <- fp$group.n >= 2L
  u  <- (se[ok]^2 - se2[ok]) / (ss[ok]^2 - ss2[ok])
  # Vintage year per eligible group, ordered chronologically
  vint.all <- vapply(seq_len(fp$n.groups), function(k) fp$vintage[fp$group == k][1], 0)
  vint <- vint.all[ok]
  ord <- order(vint)
  list(u = u[ord], vint = vint[ord], n = as.integer(fp$group.n[ok])[ord],
       pv.pool = (se[ok] / ss[ok])[ord])
}

# Criterion value for scale-normalized \breve{U}_{v,H}(par) (equal vintage weights)
fast.u.norm.criterion <- function(par, fp, max.month, sizes = rep(1, fp$n.units),
                                  A.ref = NULL, loglin = FALSE) {
  uv <- fast.u.vintage.vec(par, fp, max.month, sizes = sizes, A.ref = A.ref, loglin = loglin)
  if (is.null(uv) || any(!is.finite(uv$u))) return(1e10)
  mean(uv$u)
}

# Precompute reference horizon scale A_{v,H}(theta_ref) per unit (1 at H = 0)
compute.A.ref <- function(fp, max.month, ref = c(MKT = 1), loglin = FALSE) {
  if (max.month == 0) return(rep(1, fp$n.units))
  if (loglin) fast.horizon.scale.loglin(ref, fp, max.month) else fast.horizon.scale(ref, fp, max.month)
}

# Fit 1D or 2D scale-normalized \breve{U}_{v,H} (or standard U_{v,H} when normalize = FALSE)
fit.u.norm <- function(fp, model = "MKT", max.month = 0, sizes = rep(1, fp$n.units),
                       normalize = TRUE, ref = c(MKT = 1), loglin = FALSE) {
  fixed <- if (model == "Alpha.only") c(MKT = 1) else NULL
  par <- if (model == "MKT") c(MKT = 1) else if (model == "Alpha.only") c(Alpha = 0) else setNames(c(1, 0), c("MKT", model))
  full.par <- if (length(fixed)) function(p) c(fixed, p) else identity
  A.ref <- if (normalize && max.month > 0) compute.A.ref(fp, max.month, ref = ref, loglin = loglin) else NULL
  f <- function(p) fast.u.norm.criterion(full.par(p), fp, max.month, sizes = sizes, A.ref = A.ref, loglin = loglin)
  if (loglin) {
    # No gross-return floor needed under log-linear deflator; use clean box bounds
    if (length(par) == 1L) {
      br <- if (names(par) == "Alpha") c(-0.02, 0.02) else c(-1, 4)
      ans <- stats::optim(par, function(p) f(setNames(p, names(par))), method = "Brent", lower = br[1], upper = br[2])
      par[] <- ans$par; val <- ans$value
      at.bound <- (par[[1]] <= br[1] + 1e-6 || par[[1]] >= br[2] - 1e-6)
    } else {
      lo <- ifelse(names(par) == "Alpha", -0.02, -1)
      hi <- ifelse(names(par) == "Alpha",  0.02,  4)
      ans <- stats::optim(par, function(p) f(setNames(p, names(par))), method = "L-BFGS-B",
                          lower = lo, upper = hi, control = list(parscale = optim.parscale(par), factr = 1e7))
      par[] <- ans$par; val <- ans$value
      at.bound <- any(par <= lo + 1e-6 | par >= hi - 1e-6)
    }
  } else {
    con <- mc.domain(fp, names(par), fixed = fixed)
    if (length(par) == 1L) {
      br <- feasible.interval(con)
      ans <- stats::optim(par, function(p) f(setNames(p, names(par))), method = "Brent", lower = br[1], upper = br[2])
      par[] <- ans$par; val <- ans$value
      at.bound <- length(active.constraints(par, con)) > 0
    } else {
      ps <- optim.parscale(par)
      fit <- fit.admissible(f, admissible.starts(par, con, ps), con, ps, smooth = TRUE)
      par <- fit$par; val <- fit$value
      at.bound <- length(active.constraints(par, con)) > 0
    }
  }
  list(par = par, value = val, at.bound = at.bound, A.ref = A.ref, fixed = fixed)
}

# Direct one-sided test of T7 (c_v = 0) via mean(U_{v,0}(theta_hat)) > 0, plus
# vintage PV_v ACF(1), score ACF(1), and empirical first-order shared-shock bias bound.
direct.cv.diagnostics <- function(fp, par, sizes = rep(1, fp$n.units), delta = 1e-4, loglin = FALSE) {
  uv <- fast.u.vintage.vec(par, fp, 0, sizes = sizes, loglin = loglin)
  V <- length(uv$u)
  u.mean <- mean(uv$u)
  u.se.iid <- stats::sd(uv$u) / sqrt(V)
  t.iid <- u.mean / u.se.iid
  p.iid.1s <- 1 - stats::pt(t.iid, df = V - 1L)
  h <- moment.hac.omega(matrix(uv$u, ncol = 1), uv$vint, bw = "llsw")
  u.se.hac <- sqrt(as.numeric(h$omega) / V)
  t.hac <- u.mean / u.se.hac
  # One-sided fixed-b p-value = 0.5 * two-sided when t > 0, else 1 - 0.5 * two-sided
  p2.hac <- fixedb.q1.pvalue(t.hac^2, h$b)
  p.hac.1s <- if (t.hac >= 0) 0.5 * p2.hac else 1 - 0.5 * p2.hac
  # Vintage scores & Hessians at par (for 1D single-factor MKT)
  acf.pv1 <- if (V >= 4L) as.numeric(stats::acf(uv$pv.pool, lag.max = 1L, plot = FALSE)$acf[2]) else NA_real_
  acf.s1 <- NA_real_; bias.bound <- NA_real_; S.div.mean <- NA_real_; bias.avgprod <- NA_real_; bias.avgprod.pos <- NA_real_
  if (length(par) == 1L && names(par) == "MKT") {
    up <- fast.u.vintage.vec(par + delta, fp, 0, sizes = sizes, loglin = loglin)$u
    um <- fast.u.vintage.vec(par - delta, fp, 0, sizes = sizes, loglin = loglin)$u
    sv <- (up - um) / (2 * delta)
    hv <- (up + um - 2 * uv$u) / (delta^2)
    acf.s1 <- if (V >= 4L) as.numeric(stats::acf(sv, lag.max = 1L, plot = FALSE)$acf[2]) else NA_real_
    # Compute distribution-weighted duration sensitivity S_v^{div}(par) for static shared shock
    S.div <- empirical.div.sensitivity(fp, par, sizes = sizes, loglin = loglin)
    S.div.mean <- mean(S.div)
    # First-order bias under static shared shock c_v >= 0:
    # nabla Q_0(theta_0) = -2 * mean(c_v * S_v^eff)  =>  bias = -H^{-1} nabla Q_0 = +2 * mean(c_hat * S_v^div) / H_bar
    c.hat <- max(0, u.mean)
    H.bar <- mean(hv)
    if (is.finite(H.bar) && H.bar > 1e-8) {
      bias.bound <- 2 * c.hat * S.div.mean / H.bar
      # First-order bias itself (referee 2026-12-02): the sample analog of 2 E[c_v S_v^div] / H uses the average of
      # the vintage products, not the product of the averages; U_{v,0} estimates c_v vintage by vintage (vintages are
      # ordered by year in both vectors). The truncated version imposes c_v >= 0 vintage by vintage.
      bias.avgprod <- 2 * mean(uv$u * S.div) / H.bar
      bias.avgprod.pos <- 2 * mean(pmax(uv$u, 0) * S.div) / H.bar
    }
  }
  list(
    V = V, mean.U = u.mean, sqrt.U = sqrt(max(0, u.mean)),
    share.pos = mean(uv$u > 0), n.pos = sum(uv$u > 0),
    se.iid = u.se.iid, t.iid = t.iid, p.iid.1s = p.iid.1s,
    se.hac = u.se.hac, t.hac = t.hac, p.hac.1s = p.hac.1s, hac.b = h$b,
    acf.pv1 = acf.pv1, acf.score1 = acf.s1,
    S.div.mean = S.div.mean, bias.bound.static = bias.bound,
    bias.avgprod = bias.avgprod, bias.avgprod.pos = bias.avgprod.pos
  )
}

# Distribution-weighted cumulative log-return sensitivity S_v^{div}(par) per eligible vintage
# (exact effective duration sensitivity under a static multiplicative vintage shock W_v).
empirical.div.sensitivity <- function(fp, par, sizes = rep(1, fp$n.units), param = "MKT", loglin = FALSE) {
  par0 <- c(RF = 1, par)
  X <- fp$X
  r0 <- min(fp$grids$k0)
  Tlen <- nrow(X)
  L <- rep(NA_real_, Tlen + 1L)
  S.cum <- rep(NA_real_, Tlen + 1L)
  if (loglin) {
    rf <- X[r0:Tlen, "RF"]; mk <- X[r0:Tlen, "MKT"]
    al <- if ("Alpha" %in% names(par)) par[["Alpha"]] else 0
    bt <- if ("MKT" %in% names(par)) par[["MKT"]] else 1
    lex <- log(1 + mk / (1 + rf))
    L[r0:(Tlen + 1L)] <- c(0, cumsum(log(1 + rf) + al + bt * lex))
    step.s <- if (param == "Alpha") rep(1, length(rf)) else lex
    S.cum[r0:(Tlen + 1L)] <- c(0, cumsum(step.s))
  } else {
    G <- 1 + as.numeric(X[r0:Tlen, names(par0), drop = FALSE] %*% par0)
    L[r0:(Tlen + 1L)] <- c(0, cumsum(log(G)))
    step.s <- if (param == "Alpha") 1 / G else X[r0:Tlen, param] / G
    S.cum[r0:(Tlen + 1L)] <- c(0, cumsum(step.s))
  }
  # Keep positive cash flows (distributions + terminal NAV)
  pos <- fp$cf.val > 0
  u.id <- fp$cf.unit[pos]
  g.id <- fp$group[u.id]
  k0.u <- fp$grids$k0[fp$unit.grid[u.id]]
  row.u <- fp$cf.row[pos]
  # Discount factor from row.u to k0.u (k0.u undiscounted)
  disc <- exp(-(L[row.u + 1L] - L[k0.u + 1L]))
  S.t  <- S.cum[row.u + 1L] - S.cum[k0.u + 1L]
  # Weight cash flows per unit commitment: note for FW, cf.val is already Size-scaled
  val.d <- fp$cf.val[pos] * disc
  num <- numeric(fp$n.groups); den <- numeric(fp$n.groups)
  rn <- rowsum(val.d * S.t, g.id, reorder = TRUE); num[as.integer(rownames(rn))] <- rn[, 1]
  rd <- rowsum(val.d, g.id, reorder = TRUE);       den[as.integer(rownames(rd))] <- rd[, 1]
  ok <- fp$group.n >= 2L
  vint.all <- vapply(seq_len(fp$n.groups), function(k) fp$vintage[fp$group == k][1], 0)
  ord <- order(vint.all[ok])
  (num[ok] / pmax(den[ok], 1e-12))[ord]
}

# Empirical plug-in duration-matching root H_0^* solving Proposition 2(i)
# mean_v (S_{v,H}^{comp}(par) - S_v^{eff}(par)) = 0 directly on observed cash flows
# and historical factor path (for both static-W_v and optional calendar-scale inflation).
empirical.H0.star <- function(fp, par, sizes = rep(1, fp$n.units), param = "MKT",
                              H.grid.yr = seq(0.5, 30, by = 0.25), loglin = FALSE) {
  S.eff <- empirical.div.sensitivity(fp, par, sizes = sizes, param = param, loglin = loglin)
  # Per-eligible-vintage compounding sensitivity bar{S}_{v,H}^{comp}(par) = d/d(param) log A_{v,H}(par)
  d <- 1e-4
  p.plus <- p.minus <- par
  if (param %in% names(par)) {
    p.plus[[param]] <- par[[param]] + d; p.minus[[param]] <- par[[param]] - d
  } else {
    p.plus <- c(par, setNames(d, param)); p.minus <- c(par, setNames(-d, param))
  }
  ok <- fp$group.n >= 2L
  # Map one unit per eligible group ordered by vintage
  rep.u <- vapply(which(ok), function(k) which(fp$group == k)[1], 0L)
  ord <- order(fp$vintage[rep.u])
  rep.u <- rep.u[ord]
  fp.v <- fast.subset(fp, seq_len(fp$n.units) %in% rep.u)
  # Ensure same order as S.eff
  ord2 <- order(fp.v$vintage)
  sc.fn <- if (loglin) fast.horizon.scale.loglin else fast.horizon.scale
  scores <- vapply(H.grid.yr, function(H) {
    m <- as.integer(round(12 * H))
    Ap <- sc.fn(p.plus, fp.v, m)[ord2]
    Am <- sc.fn(p.minus, fp.v, m)[ord2]
    S.comp <- (log(Ap) - log(Am)) / (2 * d)
    mean(S.comp - S.eff)
  }, 0)
  ch <- which(scores[-1] * scores[-length(scores)] <= 0)
  H.root <- if (length(ch)) {
    i <- ch[1]
    H.grid.yr[i] + (0 - scores[i]) / (scores[i + 1L] - scores[i]) * (H.grid.yr[i + 1L] - H.grid.yr[i])
  } else NA_real_
  list(H.star = H.root, H.grid = H.grid.yr, score = scores, S.eff.mean = mean(S.eff), S.eff = S.eff)
}

# ==============================================================================
# 3. WS3: Tier-1 Conditional-on-Path Inference under T7 (Independent Vintages)
# ==============================================================================

# Compute per-vintage score g_v(b) and Hessian h_v(b) for 1D U_{v,H} or \breve{U}_{v,H}
u.vintage.grad.hess.1d <- function(beta, fp, max.month, sizes = rep(1, fp$n.units),
                                   A.ref = NULL, delta = 1e-4, loglin = FALSE) {
  u0 <- fast.u.vintage.vec(c(MKT = beta), fp, max.month, sizes, A.ref, loglin)
  up <- fast.u.vintage.vec(c(MKT = beta + delta), fp, max.month, sizes, A.ref, loglin)
  um <- fast.u.vintage.vec(c(MKT = beta - delta), fp, max.month, sizes, A.ref, loglin)
  if (is.null(u0) || is.null(up) || is.null(um)) return(NULL)
  list(g = (up$u - um$u) / (2 * delta),
       h = (up$u + um$u - 2 * u0$u) / (delta^2),
       u = u0$u, vint = u0$vint, V = length(u0$u))
}

# Comprehensive Tier-1 inference battery at null beta0 (for MC size comparison
# and empirical confidence sets under T7 + A3 where Cov(s_v, s_w) = 0).
tier1.test.1d <- function(beta.hat, beta0, fp, max.month, sizes = rep(1, fp$n.units),
                          A.ref = NULL, B.wild = 499L, seed = NULL, delta = 1e-4, loglin = FALSE) {
  gh.hat <- u.vintage.grad.hess.1d(beta.hat, fp, max.month, sizes, A.ref, delta, loglin)
  gh.0   <- u.vintage.grad.hess.1d(beta0,    fp, max.month, sizes, A.ref, delta, loglin)
  if (is.null(gh.hat) || is.null(gh.0)) return(NULL)
  V <- gh.hat$V; S <- hac.bandwidth.llsw(V); b.rat <- S / V
  K <- outer(gh.hat$vint, gh.hat$vint, bartlett.weight, bw = S)
  err <- beta.hat - beta0

  # 1. Plug-in Bartlett fixed-b Wald (current baseline)
  g.h <- gh.hat$g - mean(gh.hat$g)
  H.h <- mean(gh.hat$h)
  psi.hac <- as.numeric(crossprod(g.h, K %*% g.h)) / V
  se.hac  <- sqrt(max(0, psi.hac) / (V * H.h^2))
  p.wald.hac <- fixedb.q1.pvalue((err / se.hac)^2, b.rat)

  # 2. Lag-0 EHW sandwich (t_{V-1})
  psi.iid <- sum(g.h^2) / (V - 1)
  se.iid  <- sqrt(psi.iid / (V * H.h^2))
  p.wald.iid.t <- 2 * stats::pt(-abs(err / se.iid), df = V - 1L)

  # 3. HC2 & HC3 leverage-adjusted lag-0 sandwich (t_{V-1})
  lev <- pmin(pmax(gh.hat$h / sum(gh.hat$h), 0), 0.90)
  se.hc2 <- sqrt((sum((g.h^2) / (1 - lev)) / (V - 1)) / (V * H.h^2))
  se.hc3 <- sqrt((sum((g.h / (1 - lev))^2) / (V - 1)) / (V * H.h^2))
  p.wald.hc2.t <- 2 * stats::pt(-abs(err / se.hc2), df = V - 1L)
  p.wald.hc3.t <- 2 * stats::pt(-abs(err / se.hc3), df = V - 1L)

  # 4. Null-evaluated lag-0 score test (t_{V-1}) -- NO plug-in leverage shrinkage!
  g0 <- gh.0$g
  g0.bar <- mean(g0)
  g0.c <- g0 - g0.bar
  se.g0.iid <- sqrt(sum(g0.c^2) / (V * (V - 1)))
  t.score.iid <- g0.bar / se.g0.iid
  p.score.iid.t <- 2 * stats::pt(-abs(t.score.iid), df = V - 1L)

  # 5. Null-evaluated Bartlett fixed-b score test (valid under cross-vintage dependence too!)
  psi.g0.hac <- as.numeric(crossprod(g0.c, K %*% g0.c)) / V
  t.score.hac <- g0.bar / sqrt(max(1e-18, psi.g0.hac) / V)
  p.score.hac <- fixedb.q1.pvalue(t.score.hac^2, b.rat)

  # 6. Wild score bootstrap (Rademacher and Mammen 2-point) on studentized null score!
  #    Note: under H0: E[g_v(beta0)] = 0 with independent vintages, multiplying
  #    raw g0 (uncentered under H0!) by Rademacher signs flips skewness symmetrically,
  #    while multiplying by Mammen weights matches E[w^3] = 1 for skewed scores.
  if (!is.null(seed)) set.seed(seed)
  # Studentized Rademacher wild score bootstrap (Kline & Santos 2012):
  W.rad <- matrix(sample(c(-1, 1), V * B.wild, replace = TRUE), nrow = V, ncol = B.wild)
  G.rad <- g0 * W.rad
  m.rad <- colMeans(G.rad)
  s.rad <- sqrt(colSums(sweep(G.rad, 2, m.rad)^2) / (V * (V - 1)))
  t.rad <- m.rad / pmax(s.rad, 1e-18)
  p.wild.rad <- (1 + sum(abs(t.rad) >= abs(t.score.iid))) / (B.wild + 1)

  # Studentized Mammen wild score bootstrap (asymmetric 2-point matching E[w]=0, E[w^2]=1, E[w^3]=1):
  p.mam <- (sqrt(5) + 1) / (2 * sqrt(5))
  w1 <- -(sqrt(5) - 1) / 2; w2 <- (sqrt(5) + 1) / 2
  W.mam <- matrix(sample(c(w1, w2), V * B.wild, replace = TRUE, prob = c(p.mam, 1 - p.mam)), nrow = V, ncol = B.wild)
  G.mam <- g0 * W.mam
  m.mam <- colMeans(G.mam)
  s.mam <- sqrt(colSums(sweep(G.mam, 2, m.mam)^2) / (V * (V - 1)))
  t.mam <- m.mam / pmax(s.mam, 1e-18)
  p.wild.mam <- (1 + sum(abs(t.mam) >= abs(t.score.iid))) / (B.wild + 1)

  # 7. Sign-flip / permutation exact-symmetry score test (unstudentized Rademacher on g0):
  #    Valid under symmetric zero-mean errors; compared against studentized Rademacher.
  p.rad.raw <- (1 + sum(abs(m.rad) >= abs(g0.bar))) / (B.wild + 1)

  c(se.hac = se.hac, se.iid = se.iid, se.hc2 = se.hc2, se.hc3 = se.hc3,
    p.wald.hac = p.wald.hac, p.wald.iid.t = p.wald.iid.t,
    p.wald.hc2.t = p.wald.hc2.t, p.wald.hc3.t = p.wald.hc3.t,
    p.score.iid.t = p.score.iid.t, p.score.hac = p.score.hac,
    p.wild.rad = p.wild.rad, p.wild.mam = p.wild.mam, p.rad.raw = p.rad.raw,
    neff.hat = sum(g.h^2)^2 / sum(g.h^4), neff.0 = sum(g0.c^2)^2 / sum(g0.c^4))
}

# Invert null-evaluated score test (lag-0 t_{V-1}, fixed-b HAC, and Rademacher wild)
# on a beta grid to obtain identification-robust score confidence sets for U_{v,H}.
invert.u.score.set <- function(fp, max.month, br, sizes = rep(1, fp$n.units),
                               A.ref = NULL, n.grid = 201L, B.wild = 999L, alpha = 0.05,
                               seed = 20261128L, loglin = FALSE) {
  grid <- seq(br[1], br[2], length.out = n.grid)
  set.seed(seed)
  # Draw common Rademacher weights across the grid for smooth inversion
  V.elig <- sum(fp$group.n >= 2L)
  W.rad <- matrix(sample(c(-1, 1), V.elig * B.wild, replace = TRUE), nrow = V.elig, ncol = B.wild)
  p.iid <- rep(NA_real_, n.grid); p.hac <- rep(NA_real_, n.grid); p.wild <- rep(NA_real_, n.grid)
  S <- hac.bandwidth.llsw(V.elig); b.rat <- S / V.elig
  for (i in seq_len(n.grid)) {
    gh <- u.vintage.grad.hess.1d(grid[i], fp, max.month, sizes, A.ref, loglin = loglin)
    if (is.null(gh)) next
    g0 <- gh$g; g0.bar <- mean(g0); g0.c <- g0 - g0.bar
    se.iid <- sqrt(sum(g0.c^2) / (V.elig * (V.elig - 1)))
    t.iid <- g0.bar / se.iid
    p.iid[i] <- 2 * stats::pt(-abs(t.iid), df = V.elig - 1L)
    K <- outer(gh$vint, gh$vint, bartlett.weight, bw = S)
    psi.hac <- as.numeric(crossprod(g0.c, K %*% g0.c)) / V.elig
    p.hac[i] <- fixedb.q1.pvalue((g0.bar^2) / (max(1e-18, psi.hac) / V.elig), b.rat)
    G.rad <- g0 * W.rad
    m.rad <- colMeans(G.rad)
    s.rad <- sqrt(colSums(sweep(G.rad, 2, m.rad)^2) / (V.elig * (V.elig - 1)))
    p.wild[i] <- (1 + sum(abs(m.rad / pmax(s.rad, 1e-18)) >= abs(t.iid))) / (B.wild + 1)
  }
  rng <- function(pv) {
    acc <- grid[is.finite(pv) & pv >= alpha]
    if (length(acc)) c(min(acc), max(acc)) else c(NA_real_, NA_real_)
  }
  list(grid = grid, p.iid = p.iid, p.hac = p.hac, p.wild = p.wild,
       ci.score.iid = rng(p.iid), ci.score.hac = rng(p.hac), ci.score.wild = rng(p.wild))
}

# ==============================================================================
# 4. WS5: Log-Linear / Power-Law Benchmark Deflator & Misspecified Payoff DGP
# ==============================================================================

# Log-linear / power-law gross benchmark return:
#   G_u^{log}(alpha, beta) = (1 + r_{f,u}) * exp(alpha + sum_k beta_k * log(1 + F_{k,u}/(1 + r_{f,u})))
# Strictly positive for ALL (alpha, beta) in R^p whenever 1 + r_{f,u} + F_{k,u} > 0.
fast.unit.errors.loglin <- function(par, fp, max.month) {
  g <- fp$grids
  r0 <- min(g$k0)
  Tlen <- nrow(fp$X)
  rf <- fp$X[r0:Tlen, "RF"]
  logG <- log(1 + rf)
  if ("Alpha" %in% names(par)) logG <- logG + par[["Alpha"]]
  for (nm in setdiff(names(par), "Alpha")) {
    logG <- logG + par[[nm]] * log(1 + fp$X[r0:Tlen, nm] / (1 + rf))
  }
  if (any(!is.finite(logG))) return(rep(NA_real_, fp$n.units))
  L <- rep(NA_real_, Tlen + 1L)
  L[r0:(Tlen + 1L)] <- c(0, cumsum(logG))
  m <- max(as.integer(max.month), 1L)
  base <- L[g$k0]
  A <- vapply(seq_len(nrow(g)), function(k) {
    j <- min(m, g$n[k])
    sum(exp(L[g$k0[k] + seq_len(j)] - base[k])) / j
  }, 0)
  disc <- exp(L[fp$cf.row + 1L] - base[fp$unit.grid[fp$cf.unit]])
  dcf <- numeric(fp$n.units)
  s <- rowsum(fp$cf.val / disc, fp$cf.unit, reorder = TRUE)
  dcf[as.integer(rownames(s))] <- s[, 1]
  setNames(dcf * A[fp$unit.grid], fp$fund.id)
}

fast.horizon.scale.loglin <- function(par, fp, max.month) {
  g <- fp$grids
  r0 <- min(g$k0)
  Tlen <- nrow(fp$X)
  rf <- fp$X[r0:Tlen, "RF"]
  logG <- log(1 + rf)
  if ("Alpha" %in% names(par)) logG <- logG + par[["Alpha"]]
  for (nm in setdiff(names(par), "Alpha")) {
    logG <- logG + par[[nm]] * log(1 + fp$X[r0:Tlen, nm] / (1 + rf))
  }
  L <- rep(NA_real_, Tlen + 1L)
  L[r0:(Tlen + 1L)] <- c(0, cumsum(logG))
  m <- max(as.integer(max.month), 1L)
  base <- L[g$k0]
  A <- vapply(seq_len(nrow(g)), function(k) sum(exp(L[g$k0[k] + seq_len(min(m, g$n[k]))] - base[k])) / min(m, g$n[k]), 0)
  A1 <- exp(L[g$k0 + 1L] - base)
  setNames((A / A1)[fp$unit.grid], fp$fund.id)
}

# Generate a draw where true deal payoffs follow one of three non-affine structures:
#   - "power_raw" : prod (1+rf)^(1-beta) (1+Rm)^beta * Z  (unadjusted power claim; ~18.7% gap at beta=2)
#   - "power_ito" : prod (1+rf)^(1-beta) (1+Rm)^beta * exp(-0.5*beta*(beta-1)*sigma_m^2*k) * Z
#                   (no-arbitrage Ito convexity-adjusted power claim; mean gap ~0, stochastic vol-drag only)
#   - "buy_hold"  : max(0.01, beta * R_{a,b}^m - (beta - 1) * R_{a,b}^f) * Z
#                   (buy-and-hold levered equity, not monthly rebalanced!)
mc.draw.nonaffine <- function(design, seed, public, payoff.mode = c("power_raw", "power_ito", "buy_hold")) {
  payoff.mode <- match.arg(payoff.mode)
  dr <- mc.draw(design, seed, public)
  cal <- if (!is.null(dr$public)) dr$public else public[public$Date <= design$t.max, ]
  beta0 <- unname(design$theta0[["MKT"]])
  # Strip the affine benchmark return from dr$deals$mult to recover pure noise Z = mult / R_affine
  G.aff <- 1 + cal$RF + beta0 * cal$MKT
  lG.aff <- c(0, cumsum(log(G.aff)))
  a <- dr$deals$start; b <- dr$deals$end; k <- b - a
  Z <- dr$deals$mult / exp(lG.aff[b + 1L] - lG.aff[a + 1L])
  # Compute new benchmark payoff
  lRf <- c(0, cumsum(log(1 + cal$RF)))
  lRm <- c(0, cumsum(log(1 + cal$RF + cal$MKT)))
  if (payoff.mode == "power_raw") {
    lG.pow <- (1 - beta0) * lRf + beta0 * lRm
    R.new <- exp(lG.pow[b + 1L] - lG.pow[a + 1L])
  } else if (payoff.mode == "power_ito") {
    # Subtract sample mean log excess variance drift so average gap is zero (no-arbitrage Ito)
    sig2.m <- mean((log(1 + cal$MKT / (1 + cal$RF)) - mean(log(1 + cal$MKT / (1 + cal$RF))))^2)
    lG.pow <- (1 - beta0) * lRf + beta0 * lRm
    R.new <- exp((lG.pow[b + 1L] - lG.pow[a + 1L]) - 0.5 * beta0 * (beta0 - 1) * sig2.m * k)
  } else if (payoff.mode == "buy_hold") {
    R.m <- exp(lRm[b + 1L] - lRm[a + 1L])
    R.f <- exp(lRf[b + 1L] - lRf[a + 1L])
    R.new <- pmax(0.01, beta0 * R.m - (beta0 - 1) * R.f)
  }
  dr$deals$mult <- R.new * Z
  dr
}
