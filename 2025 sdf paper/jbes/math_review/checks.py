"""Read-only checks of the 12 December manuscripts. Run from r_project with
LANG=en_US.UTF-8 python3 '../2025 sdf paper/jbes/math_review/checks.py'
Requires numpy and pandas. The empirical part needs the licensed prepared file.
"""
from pathlib import Path
from functools import lru_cache
import numpy as np
import pandas as pd

def crossings(f, grid):
    """Refine sign changes. This scan cannot exclude tangencies."""
    z = np.array([f(x) for x in grid])
    out = list(grid[z == 0])
    for i in np.where(z[:-1] * z[1:] < 0)[0]:
        lo, hi = grid[i:i+2]
        for _ in range(32):
            mid = (lo + hi) / 2
            if f(mid) * z[i] > 0:
                lo = mid
            else:
                hi = mid
        out.append((lo + hi) / 2)
    return sorted(out)

@lru_cache(None)
def gaussian_calibration(v):
    """Deterministic check of the paper's 1000-period Gaussian approximation.
    For independent standard normals, the centered HAC quadratic form is
    sum(lambda_i * chi2_i(1)), independent of sqrt(n) times the sample mean.
    Average the normal tail integral over those chi-squares analytically.
    """
    n = 1000
    lag = round(n * 7 / v)
    j = np.arange(n)
    k = np.maximum(0, 1 - abs(j[:, None] - j) / lag)
    k -= k.mean(axis=0)
    k -= k.mean(axis=1)[:, None]
    lam = np.linalg.eigvalsh(k / n).clip(min=0)
    angle = (np.arange(96) + 0.5) * np.pi / 192
    q = lam / np.sin(angle[:, None])**2
    def p_two(t):
        return np.exp(-0.5 * np.log1p(t**2 * q).sum(axis=1)).mean()
    return p_two, crossings(lambda t: p_two(t)-0.05, np.array([2., 4.]))[0]

def check_panel(d, factors, weight, previous_december=False):
    # Work with the EW per-commitment file for both designs. Apply sizes here.
    funds = d.groupby('Fund.ID', sort=True).first()
    i = funds.index.get_indexer(d['Fund.ID'])
    years, group, counts = np.unique(funds.Vintage, return_inverse=True, return_counts=True)
    by_v = lambda x: np.bincount(group, weights=x)
    elig = counts >= 2
    y = years[elig]
    size = funds.Size.to_numpy() if weight == 'FW' else np.ones(len(funds))
    w = size / by_v(size)[group]
    denom = (1 - by_v(w*w))[elig]
    t = factors.index.get_indexer(d.Date)
    assert min(t) >= 0
    origin = factors.index.get_indexer(d.groupby('Vintage').Date.min().loc[years])
    if previous_december:
        origin = factors.index.get_indexer([f"{y-1}-12-31" for y in years])
    assert min(origin) >= 0
    start = origin[group[i]]
    cf = d.CF.to_numpy()
    rf = factors.RF.to_numpy()
    mkt = factors.MKT.to_numpy()
    K = np.maximum(0, 1-abs(y[:,None]-y)/7)
    p_two, independent_crit = gaussian_calibration(len(y))
    # Use the manuscript's simulated cutoff for the endpoints themselves.
    crit = {25: 2.78994027932998, 23: 2.86668639264087}[len(y)]
    assert abs(independent_crit - crit) < .004
    def tstat(x,kernel=K):
        z = x - x.mean()
        return x.sum()/np.sqrt(z @ kernel @ z)
    def path(beta, a=0):
        gross = 1 + rf + beta*mkt + a
        f = mkt / gross
        return np.log(gross).cumsum(), f.cumsum(), (f*f).cumsum()
    def scale(p, m):
        L, S, _ = p
        o = origin[elig, None]
        ix = o + np.arange(m)
        in_sample = ix < len(L)
        ix = ix.clip(max=len(L)-1)
        R = np.exp(L[ix] - L[o]) * in_sample
        return R.sum(1)/in_sample.sum(1), (R * (S[ix]-S[o])).sum(1)/R.sum(1)
    def pair(x,z):
        return (by_v(x)*by_v(z)-by_v(x*z))[elig]/denom
    def pv(p, second=False):
        L, S, SS = p
        x = cf * np.exp(L[start]-L[t])
        s = S[start] - S[t]
        bundle = [x, x*s]
        if second:
            bundle.append(x*(s*s+SS[t]-SS[start]))
        return [w*np.bincount(i, weights=r) for r in bundle]
    def u0_score(b):
        return 2*pair(*pv(path(b))).mean()
    def feasible_grid(annual):
        hi = min(4., np.min((.92+rf[mkt<0]+annual/1200)/(-mkt[mkt<0])))
        return np.linspace(-1,hi,151)
    bgrid = feasible_grid(0.)
    b0_roots = crossings(u0_score, bgrid)
    def u0(b):
        x = pv(path(b))[0]
        return pair(x,x).mean()
    b0 = min(b0_roots + [bgrid[0], bgrid[-1]], key=u0)
    ref = path(b0)
    x, dx, ddx = pv(ref, True)
    direct = tstat(pair(x,x))
    s0 = 2*pair(x, dx)
    h0 = 2*(pair(dx,dx)+pair(x,ddx)).mean()
    later = np.sum(funds.Date.to_numpy() > factors.index.to_numpy()[origin[group]])
    print(d.type.iloc[0], weight, 'prior December' if previous_december else 'first record',
          'later starts',later,'of',len(funds),
          'U0 stationary points',np.round(b0_roots,5),'minimum',round(b0,5),
          'direct t, one-sided p',np.round([direct,p_two(direct)/2],5))
    # Reconstruct the proxy on its actual quarterly offset grid.
    L,S,_ = path(1.)
    a = origin[:,None,None] + np.arange(3,61,3)[None,:,None]-1
    b = (a + np.arange(3,139,3)).clip(max=len(L)-1)
    z = -(np.exp(L[origin,None,None]-L[a])*(S[b]-S[a])).mean(axis=(1,2))
    iv = crossings(lambda beta: (z*by_v(pv(path(beta))[0])).mean(), bgrid)
    full_kernel = np.maximum(0, 1-abs(years[:,None]-years)/7)
    p_full, _ = gaussian_calibration(len(years))
    print('  Path-IV sign changes',np.round(iv,5),
          'AR p at one',round(p_full(tstat(z*by_v(pv(path(1))[0]),full_kernel)),5))
    for m in ((150,) if previous_december else (150,151)):
        a0, dlog = scale(ref, m)
        def criterion(beta, annual=0):
            p = path(beta,annual/1200)
            x, dx = pv(p)
            a, d = scale(p,m)
            u = pair(x,x)
            return (a/a0)**2*u, 2*(a/a0)**2*(pair(dx,x)+d*u)
        def score(annual):
            s = criterion(1.,annual)[1]
            return s + 2*(s*dlog).mean()/h0*s0
        def stationary(annual):
            grid = feasible_grid(annual)
            roots = crossings(lambda beta: criterion(beta,annual)[1].mean(), grid)
            return min(roots+[grid[0], grid[-1]], key=lambda beta: criterion(beta,annual)[0].mean())
        bh = stationary(0.)
        annual_grid = np.linspace(-24,24,481)
        roots = crossings(lambda annual: score(annual).mean(), annual_grid)
        bounds = crossings(lambda annual: abs(tstat(score(annual)))-crit, annual_grid)
        flag = [bool(abs(stationary(r)-1)<1e-5) for r in roots]
        print(' ',m,'dates, beta, t, p', np.round([bh,tstat(score(0)),p_two(tstat(score(0)))],6),
              'score roots (%/yr)',np.round(roots,5),'profile crossings',flag,
              'set edges inside box (%/yr)',np.round(bounds,5))

def main():
    # Two equally likely paths. The differential instrument can be exact.
    loss = np.array([.08,1/13])
    gross = lambda beta: (1+.1*beta)*(1-loss*beta)
    z = -(.1/1.1-loss/(1-loss))
    moment = lambda beta: np.mean(z*(gross(1)/gross(beta)-1))
    print('Two-path IV roots',crossings(moment,np.linspace(-1,4,101)))
    for v in (25,23,27):
        print('fixed-b critical value',v,gaussian_calibration(v)[1])
    for sigma in (.130,.154):
        s2 = 12*np.log1p(sigma**2)
        print('simulation calibration',sigma,'annual log variance',s2,
              '20-deal bias (pp)',10*np.log1p(np.expm1(10*s2)/20))
    factors = pd.read_csv("empirical/data_prepared_2026/q_factors.csv",index_col="Date").loc[:'2021-12-31']
    true = 1+factors.RF+factors.MKT
    ratio = lambda b: (true**1.615/(1+factors.RF+b*factors.MKT)).mean()/(true**.615).mean()-1
    print("Design A' one-month expected ratio roots",crossings(ratio,np.linspace(-1,3.99,101)))
    f = Path("empirical/data_prepared_2026_c/preqin_cashflows_EW_North America_NAV.csv")
    if not f.exists():
        print('No prepared Preqin file. Skipping empirical checks.')
        return
    data = pd.read_csv(f)
    for strategy in ('BO','VC'):
        d = data[(data.type==strategy) & (data.Vintage<=2010)].sort_values('Date')
        for weight in ('EW','FW'):
            check_panel(d,factors,weight)
            if strategy=='BO':
                check_panel(d,factors,weight,previous_december=True)

if __name__ == '__main__':
    main()
