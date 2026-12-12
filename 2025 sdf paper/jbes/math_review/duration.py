"""Historical-path expected scores for the static vintage shock designs.
Run from r_project using LANG=en_US.UTF-8 python3 -B '../2025 sdf paper/jbes/math_review/duration.py'
Uses public factors and the aggregate sample funnel. Does not use fund records.
"""
import numpy as np
import pandas as pd
from checks import crossings

def design(factors, funnel, strategy, shock, investment, hold, beta0=1.):
    """Integrate over the exact monthly entry/hold laws and over payoff noise.
    Return units are per unit outlay per deal. Multiplying U by 15^2 is immaterial.
    """
    rf = factors.RF.to_numpy()
    f = factors.MKT.to_numpy()
    T = len(rf)
    def path(beta):
        g = 1+rf+beta*f
        return np.log(g).cumsum(), (f/g).cumsum()
    L0,S0 = path(beta0)
    var_w = np.expm1(shock**2)
    sub = funnel[(funnel.type==strategy)&(funnel.Vintage<=2010)&(funnel['N.complete']>=2)]
    n = sub['N.complete'].to_numpy()
    assert n.size == {'BO':25,'VC':23}[strategy]
    # Joint booked entry and exit, including coincident dates and the end cap.
    months = 12*investment
    first = factors.index.get_indexer(sub.Vintage.astype(str)+'-01-31')
    assert min(first)>=0
    start = first[:,None]+np.arange(months)
    a = (start//3)*3+2
    b = ((start[:,:,None]+np.arange(1,int(12*hold)+1))//3)*3+2
    b = np.minimum(b,T-1)
    # Condition on all 15*n entries falling on or after quarter j. For each
    # such event, the two distinct funds remain independent given W.
    # Subtract the next tail while keeping the same valuation date.
    q = months//3
    o = a[:,::3]
    survival = (1-np.arange(q)/q)**(15*n[:,None])
    def tail(x):
        x = x.reshape(len(n),q,3).mean(2)
        return x[:,::-1].cumsum(1)[:,::-1]/np.arange(q,0,-1)
    def exact_min(x):
        v = x * survival
        return v-np.pad(v[:,1:],((0,0),(0,1)))
    # Cash flows discounted from the start of the public factor series.
    # Rebase only after taking differences between adjacent tail events.
    payoff = np.exp(L0[b]-L0[a[:,:,None]])
    def expected(beta):
        L,S = path(beta)
        d = np.exp(-L)
        exit_value = payoff*d[b]
        dist = tail(exit_value.mean(2))
        cost = tail(d[a])
        ddist = -tail((exit_value*S[b]).mean(2))
        dcost = -tail(d[a]*S[a])
        u = exact_min((dist-cost)**2+var_w*dist**2)*np.exp(2*L[o])
        du = 2*exact_min((dist-cost)*(ddist-dcost)+var_w*dist*ddist)*np.exp(2*L[o])+2*S[o]*u
        return u,du
    # Inception expected criterion, over all schedules, conditional on path.
    def first_score(beta):
        return expected(beta)[1].sum()
    upper = min(4.,np.min((.92+rf[f<0])/(-f[f<0])))
    grid = np.linspace(-1,upper,81)
    candidates = crossings(first_score,grid)+[grid[0],grid[-1]]
    bdag = min(candidates,key=lambda x: expected(x)[0].sum())
    u,du = expected(beta0)
    # Scale products and beta derivatives, for m = 1,...,360 dates.
    idx = o[:,:,None]+np.arange(360)
    valid = idx<T
    ix = idx.clip(max=T-1)
    def scales(beta):
        L,S = path(beta)
        r = np.exp(L[ix]-L[o][:,:,None])*valid
        total = r.cumsum(2)
        return total/valid.cumsum(2), (r*(S[ix]-S[o][:,:,None])).cumsum(2)/total
    A, dlog = scales(beta0)
    def score_grid(ref):
        Ar = scales(ref)[0]
        return ((A/Ar)**2*(du[:,:,None]+2*dlog*u[:,:,None])).sum(axis=(0,1))/len(n)
    def roots(scores):
        j = np.flatnonzero(scores[1:]*scores[:-1]<0)
        return (j+1-scores[j]/(scores[j+1]-scores[j]))/12
    def q_m(beta,m,ref):
        return ((scales(beta)[0][:,:,m-1]/scales(ref)[0][:,:,m-1])**2*expected(beta)[0]).sum()/len(n)
    oracle = score_grid(beta0)
    twostep = score_grid(bdag)
    step = 1e-5
    check = (q_m(beta0+step,150,bdag)-q_m(beta0-step,150,bdag))/(2*step)
    assert abs(check-twostep[149])<1e-8
    Ar = scales(bdag)[0][:,:,149]
    def fixed_score(beta):
        x,dx = expected(beta)
        a,s = scales(beta)
        return ((a[:,:,149]/Ar)**2*(dx+2*s[:,:,149]*x)).sum()/len(n)
    roots_fixed = crossings(fixed_score,grid)
    target = min(roots_fixed+[grid[0],grid[-1]],key=lambda b:q_m(b,150,bdag))
    print(strategy,shock,investment,hold,'beta0',beta0,'first step',round(bdag,5),
          'roots (years) with truth ref',np.round(roots(oracle),4),
          'with first-step ref',np.round(roots(twostep),4),
          'score at 12.5',round(twostep[149],6),'beta target at 12.5',round(target,5))

if __name__ == '__main__':
    f = pd.read_csv("empirical/data_prepared_2026/q_factors.csv",index_col="Date").loc[:'2021-12-31']
    shape = pd.read_csv("empirical/data_prepared_2026_c/preqin_sample_funnel_North America.csv")
    for args in [('BO',.306,5,11.5),('VC',.5,5,11.5),('BO',.306,3,8),('VC',.5,3,8),
                 ('BO',.306,6,14),('BO',.306,5,11.5,1.5)]:
        design(f,shape,*args)
