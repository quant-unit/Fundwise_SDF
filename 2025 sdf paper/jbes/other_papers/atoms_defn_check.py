"""Checks for the R.4 atom definition, type counts and the pool layer (2026-12-04).

A  span ranks: constant-loading atoms on n-period paths span n+1 dims (k=1),
   C(n+k,k) dims (k factors); calendar-varying loadings span 2^n (k=1).
B  agelessness of static pools: ageless over horizon N iff m_p = m_1^p, p<=N;
   nonnegative 2-atom pool fails at N=2; a signed 3-atom pool with m2=m1^2
   passes N=2 and fails N=3.
C  Price equation for a population with growth, type-dependent deaths,
   births and within-unit loading changes (transmission): exact identity.
D  universal pool, pathwise: regret vs best constant loading in [a,b] with
   arcsine birth composition against 0.5 log(n+1) + log 2 (Cover-Ordentlich
   1996, m=2 synthetic assets); pool loading vs clip(realized Kelly loading)
   on non-iid paths.
E  births as forgetting: closed vs open population after a regime change.
F  conditional numeraire in a Markov-regime market (exact enumeration):
   E[N_s/N_*] = 1 for many strategies (constant, state-dependent, static
   pool, levered, life-cycle, own-performance memory); Kelly loading differs
   by regime; second root of the constant-loading (P) equation drifts with n.
G  alpha/beta at one horizon (constant R_f): pool payoff depends on
   b_j = beta_j/(R_f+alpha_j) and weights w_j (R_f+alpha_j)^n only.
"""
import itertools
import math
import numpy as np

rng = np.random.default_rng(20261204)


def header(s):
    print("\n=== " + s + " ===")


# ------------------------------------------------------------------ A. spans
header("A. span ranks of atom characters on n-period paths")


def numrank(M, tol=1e-10):
    s = np.linalg.svd(M, compute_uv=False)
    return int(np.sum(s > tol * s[0]))


for n in range(1, 7):
    P = 6 * 2 ** n + 20
    R = 1.0 + 0.01 * rng.random((P, n))           # time-varying riskless rate
    F = rng.uniform(-0.3, 0.3, (P, n))
    # constant loading, k = 1
    betas = rng.uniform(-2, 3, 3 * n + 6)
    M1 = np.stack([np.prod(R + b * F, axis=1) for b in betas], axis=1)
    # calendar-varying deterministic loadings, k = 1
    Bs = rng.uniform(-2, 3, (2 ** n + 8, n))
    M2 = np.stack([np.prod(R + b * F, axis=1) for b in Bs], axis=1)
    # constant loading, k = 2
    F2 = rng.uniform(-0.3, 0.3, (P, n, 2))
    B2 = rng.uniform(-2, 3, (math.comb(n + 2, 2) + 8, 2))
    M3 = np.stack([np.prod(R + F2 @ b, axis=1) for b in B2], axis=1)
    print(f"n={n}: const k=1 rank {numrank(M1):3d} (n+1={n+1}); "
          f"calendar k=1 rank {numrank(M2):3d} (2^n={2**n}); "
          f"const k=2 rank {numrank(M3):3d} (C(n+2,2)={math.comb(n+2,2)})")

# ------------------------------------------------------------ B. agelessness
header("B. agelessness of static pools (cocycle error over random paths)")


def pool_val(w, b, R, F):
    return sum(wj * np.prod(R + bj * F, axis=-1) for wj, bj in zip(w, b))


def cocycle_err(w, b, a, c, P=4000):
    R = 1.0 + 0.01 * rng.random((P, a + c))
    F = rng.uniform(-0.3, 0.3, (P, a + c))
    lhs = pool_val(w, b, R, F)
    rhs = pool_val(w, b, R[:, :a], F[:, :a]) * pool_val(w, b, R[:, a:], F[:, a:])
    return np.max(np.abs(lhs - rhs))


def moments(w, b, N):
    return [sum(wj * bj ** p for wj, bj in zip(w, b)) for p in range(N + 1)]


w_nn, b_nn = [0.5, 0.5], [0.5, 2.0]
t = 0.1
w2 = (0.4 + math.sqrt(0.16 + 3.24)) / 2          # root of w2^2 - 0.4 w2 - 0.81 = 0
w_sg, b_sg = [1 - w2 - t, w2, t], [0.0, 1.0, 3.0]
for name, w, b in [("nonneg 50/50 of beta 0.5, 2.0", w_nn, b_nn),
                   ("signed (%.3f, %.3f, %.3f) of beta 0, 1, 3" % tuple(w_sg), w_sg, b_sg)]:
    m = moments(w, b, 3)
    print(f"{name}: m1={m[1]:.4f}, m2-m1^2={m[2]-m[1]**2:.2e}, m3-m1^3={m[3]-m[1]**3:.3f}")
    for (a, c) in [(1, 1), (1, 2), (2, 1)]:
        print(f"   split ({a},{c}) horizon {a+c}: max |pool(xy) - pool(x) pool(y)| = {cocycle_err(w, b, a, c):.2e}")

# ----------------------------------------------------------- C. Price equation
header("C. Price equation: selection x survival + births + transmission (exact)")
J = 7
beta = rng.uniform(0, 3, J)
V = rng.gamma(1.0, 1.0, J)
mu = rng.dirichlet(np.ones(J))
maxerr = 0.0
for u in range(120):
    w = V / V.sum()
    bbar = w @ beta
    F = rng.uniform(-0.2, 0.2)
    G = 1.003 + beta * F
    d = rng.uniform(0, 0.05, J) * (1 + beta)          # type-dependent deaths
    phi = G * (1 - d)                                  # fitness = growth x survival
    S = (V * phi).sum()
    c = 0.02 * S * rng.random()                        # births
    dbeta = rng.normal(0, 0.02, J)                     # transmission (within-unit change)
    lam = c / (S + c)
    sel = (w * phi * (beta - bbar)).sum() / (w @ phi)
    trans = (w * phi * dbeta).sum() / (w @ phi)
    pred = bbar + (1 - lam) * (sel + trans) + lam * (mu @ beta - bbar)
    # update the population: survivors with new loadings, newborns enter at mu
    # newborn type j carries the type's current loading after transmission
    newbeta = beta + dbeta
    V_surv = V * phi
    V_new = V_surv + c * mu
    bnew_pop = (V_surv @ newbeta + c * (mu @ beta)) / (V_surv.sum() + c)
    maxerr = max(maxerr, abs(bnew_pop - pred))
    # keep newborn loading convention simple for the next round: types reset
    V = V_new
    beta = (V_surv * newbeta + c * mu * beta) / V_new
print(f"max |Delta beta_bar - (1-lam)(Cov_w(beta,phi)/E_w phi + E_w(phi dbeta)/E_w phi) - lam(beta_mu - beta_bar)| = {maxerr:.2e}")

# ----------------------------------------------------- D. universal pool, pathwise
header("D. universal pool on non-iid paths (arcsine birth composition on [a,b])")


def make_path(n, rng, blocks):
    F = np.empty(n)
    R = np.empty(n)
    L = n // len(blocks)
    for i, (m, s) in enumerate(blocks):
        sl = slice(i * L, n if i == len(blocks) - 1 else (i + 1) * L)
        k = sl.stop - sl.start
        F[sl] = m + s * rng.uniform(-math.sqrt(3), math.sqrt(3), k)
        R[sl] = 1.0 + 0.002 + 0.001 * np.sin(np.arange(sl.start, sl.stop) / 17.0)
    return R, F


def logN(beta_grid, R, F):
    return np.log(R[None, :] + beta_grid[:, None] * F[None, :]).sum(axis=1)


def best_const(a, b, R, F):
    g = lambda x: np.sum(F / (R + x * F))
    if g(a) <= 0:
        return a
    if g(b) >= 0:
        return b
    lo, hi = a, b
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if g(mid) > 0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def realized_kelly(R, F):
    lo = max(-R[F > 0] / F[F > 0]) if np.any(F > 0) else -1e9
    hi = min(-R[F < 0] / F[F < 0]) if np.any(F < 0) else 1e9
    return best_const(lo + 1e-12, hi - 1e-12, R, F)


phi = (np.arange(4000) + 0.5) / 4000 * (math.pi / 2)    # theta = sin^2(phi): arcsine prior
theta = np.sin(phi) ** 2


def pool_stats(a, b, R, F):
    bg = a + theta * (b - a)
    lN = logN(bg, R, F)
    mx = lN.max()
    wts = np.exp(lN - mx)
    log_pool = mx + math.log(wts.mean())
    bbar = (wts * bg).sum() / wts.sum()
    bstar = best_const(a, b, R, F)
    regret = logN(np.array([bstar]), R, F)[0] - log_pool
    return regret, bbar, bstar


blocks = [(0.010, 0.04), (-0.002, 0.06), (0.008, 0.03)]
worst = -1e9
for rep in range(200):
    n = int(rng.integers(12, 720))
    R, F = make_path(n, rng, blocks)
    if rep % 2:                                   # also scramble into an adversarial-looking path
        F = F * np.where(rng.random(n) < 0.5, -1, 1)
    for (a, b) in [(0.5, 2.0), (0.0, 4.0)]:
        reg, _, _ = pool_stats(a, b, R, F)
        worst = max(worst, reg - (0.5 * math.log(n + 1) + math.log(2)))
print(f"200 paths x 2 intervals: max(regret - [0.5 log(n+1) + log 2]) = {worst:.4f}  (<= 0 means the bound holds)")

R, F = make_path(720, rng, blocks)
print("     n  interval   pool loading  clip(real. Kelly)  real. Kelly  1/sqrt(curv)  regret  bound")
def curv_sd(R, F, b):
    return 1.0 / math.sqrt(np.sum(F**2 / (R + b * F)**2))
for n in [36, 120, 240, 480, 720]:
    for (a, b) in [(0.5, 2.0), (0.0, 4.0)]:
        reg, bbar, bstar = pool_stats(a, b, R[:n], F[:n])
        print(f"{n:6d}  [{a:.1f},{b:.1f}]   {bbar:8.3f}      {bstar:8.3f}        {realized_kelly(R[:n], F[:n]):8.3f}     "
              f"{curv_sd(R[:n], F[:n], bstar):8.3f}   {reg:6.3f}  {0.5*math.log(n+1)+math.log(2):6.3f}")
print("asymptotic (synthetic non-iid path: 3 regimes repeated, monthly-like scale):")
Rl, Fl = make_path(3000, rng, blocks)
Rl = np.tile(Rl, 40); Fl = np.tile(Fl, 40) * np.where(rng.random(120000) < 0.0, -1, 1)
Fl = Fl + 0.01 * rng.uniform(-1, 1, 120000)
for n in [720, 6000, 30000, 120000]:
    for (a, b) in [(0.5, 2.0), (0.0, 4.0)]:
        reg, bbar, bstar = pool_stats(a, b, Rl[:n], Fl[:n])
        print(f"{n:6d}  [{a:.1f},{b:.1f}]   {bbar:8.3f}      {bstar:8.3f}        {realized_kelly(Rl[:n], Fl[:n]):8.3f}     "
              f"{curv_sd(Rl[:n], Fl[:n], bstar):8.3f}   {reg:6.3f}  {0.5*math.log(n+1)+math.log(2):6.3f}")

# --------------------------------------------- E. births as forgetting
header("E. closed vs open population after a regime change (types on [0,4])")
grid = np.linspace(0, 4, 401)
mu_g = np.ones_like(grid) / len(grid)
R1, F1 = make_path(240, rng, [(0.012, 0.035)])
R2, F2 = make_path(240, rng, [(-0.004, 0.06)])
R = np.concatenate([R1, R2]); F = np.concatenate([F1, F2])
Vc = mu_g.copy(); Vo = mu_g.copy()
for u in range(len(F)):
    G = R[u] + grid * F[u]
    Vc = Vc * G
    Vo = Vo * G
    Vo = Vo + 0.02 * Vo.sum() * mu_g        # births: 2% of population value per month, composition mu
bc = (Vc @ grid) / Vc.sum()
bo = (Vo @ grid) / Vo.sum()
clip = lambda x: min(max(x, 0.0), 4.0)
print(f"closed pool loading {bc:.3f}; open pool loading {bo:.3f}")
print(f"clip(realized Kelly): full 480m {clip(realized_kelly(R, F)):.3f}; first 240m {clip(realized_kelly(R1, F1)):.3f}; "
      f"last 240m {clip(realized_kelly(R2, F2)):.3f}; last 60m {clip(realized_kelly(R2[-60:], F2[-60:])):.3f}")

# --------------------------------------- F. conditional numeraire, exact enumeration
header("F. conditional numeraire in a two-regime Markov market (exact, n = 6)")
Pz = np.array([[0.9, 0.1], [0.2, 0.8]])
fvals = [np.array([-0.08, 0.02, 0.10]), np.array([-0.15, 0.00, 0.12])]
fprob = [np.array([0.25, 0.45, 0.30]), np.array([0.35, 0.35, 0.30])]
Rz = [1.004, 1.001]


def kelly(z):
    f, p, r = fvals[z], fprob[z], Rz[z]
    g = lambda x: np.sum(p * f / (r + x * f))
    lo, hi = -r / f.max() + 1e-9, -r / f.min() - 1e-9
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if g(mid) > 0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


bstar = [kelly(0), kelly(1)]
print(f"conditional Kelly loading: regime 0 {bstar[0]:.4f}, regime 1 {bstar[1]:.4f}")
n = 6
z0 = 0
age_beta = [2.0, 1.8, 1.4, 1.0, 0.7, 0.5]
strategies = ["const 0.5", "const 1.0", "const 2.0", "state (1.5,0.3)", "static 50/50 pool 0.5/2.0",
              "levered: equity of V(beta=1) minus riskless debt", "life cycle by age", "own-performance memory"]
acc = {s: 0.0 for s in strategies}
const_c = np.linspace(0.0, 5.0, 501)
paths = 0
for zs in itertools.product([0, 1], repeat=n):
    for fi in itertools.product(range(3), repeat=n):
        prob = 1.0
        zprev = z0
        Nstar = 1.0
        vals = {s: 1.0 for s in strategies}
        Vlow, Vhigh = 1.0, 1.0
        Vass, Debt = 1.3, 0.3
        own = 1.0
        for u in range(n):
            f = fvals[zprev][fi[u]]
            p = fprob[zprev][fi[u]]
            r = Rz[zprev]
            prob *= p * Pz[zprev, zs[u]]
            Nstar *= r + bstar[zprev] * f
            vals["const 0.5"] *= r + 0.5 * f
            vals["const 1.0"] *= r + 1.0 * f
            vals["const 2.0"] *= r + 2.0 * f
            vals["state (1.5,0.3)"] *= r + (1.5 if zprev == 0 else 0.3) * f
            Vlow *= r + 0.5 * f
            Vhigh *= r + 2.0 * f
            Vass *= r + 1.0 * f
            Debt *= r
            vals["life cycle by age"] *= r + age_beta[u] * f
            b_mem = min(max(1.0 + 0.5 * math.log(own), 0.0), 3.0)
            own *= r + b_mem * f
            zprev = zs[u]
        vals["static 50/50 pool 0.5/2.0"] = 0.5 * Vlow + 0.5 * Vhigh
        vals["levered: equity of V(beta=1) minus riskless debt"] = Vass - Debt
        vals["own-performance memory"] = own
        for s in strategies:
            acc[s] += prob * vals[s] / Nstar
        paths += 1
print(f"paths enumerated: {paths}")
for s in strategies:
    print(f"  E[N/N*] for {s:50s} = {acc[s]:.12f}")


# second root of the constant-loading (P) equation E[N_1 / N_c] = 1, by horizon
def ratio_by_horizon(h):
    tot = np.zeros_like(const_c)
    for zs in itertools.product([0, 1], repeat=h):
        for fi in itertools.product(range(3), repeat=h):
            prob = 1.0; zprev = z0; N1 = 1.0; Nc = np.ones_like(const_c)
            for u in range(h):
                f = fvals[zprev][fi[u]]; r = Rz[zprev]
                prob *= fprob[zprev][fi[u]] * Pz[zprev, zs[u]]
                N1 *= r + f
                Nc = Nc * (r + const_c * f)
                zprev = zs[u]
            tot += prob * N1 / Nc
    return tot


print("roots c of E[N_1.0 / N_c] = 1 (constant-loading deflators pricing a beta = 1 atom):")
for h in range(1, n + 1):
    tot = ratio_by_horizon(h) - 1.0
    roots = []
    for i in range(len(const_c) - 1):
        if tot[i] == 0 or tot[i] * tot[i + 1] < 0:
            x0, x1, y0, y1 = const_c[i], const_c[i + 1], tot[i], tot[i + 1]
            x = x0 if y0 == 0 else x0 - y0 * (x1 - x0) / (y1 - y0)
            if not roots or abs(x - roots[-1]) > 1e-6:
                roots.append(x)
    print(f"  horizon {h}: roots " + ", ".join(f"{x:.4f}" for x in roots))

# -------------------------------------------------- G. alpha/beta at one horizon
header("G. alpha/beta at one horizon, constant R_f")
Rf, n = 1.003, 5
al = np.array([0.000, 0.004, -0.002]); be = np.array([0.5, 1.2, 2.0]); w = np.array([0.3, 0.5, 0.2])
c = Rf + al
b_rel = be / c
w_eff = w * c ** n / Rf ** n
Fp = rng.uniform(-0.3, 0.3, (5000, n))
lhs = sum(w[j] * np.prod(c[j] + be[j] * Fp, axis=1) for j in range(3))
rhs = sum(w_eff[j] * np.prod(Rf + (Rf * b_rel[j]) * Fp, axis=1) for j in range(3))
print(f"pool with alphas {al} == zero-alpha pool with loadings {np.round(Rf*b_rel,4)} and weights {np.round(w_eff,4)}: "
      f"max diff {np.max(np.abs(lhs-rhs)):.2e}; weights sum {w_eff.sum():.5f}")
lhs1 = sum(w[j] * np.prod(c[j] + be[j] * Fp[:, :3], axis=1) for j in range(3))
rhs1 = sum(w_eff[j] * np.prod(Rf + (Rf * b_rel[j]) * Fp[:, :3], axis=1) for j in range(3))
print(f"same two pools at horizon 3: max diff {np.max(np.abs(lhs1-rhs1)):.2e} (equivalence is horizon-specific)")
