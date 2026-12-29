"""cmp2.py FILE: tables of `cmp fits` with five versions (main, #823, old = first version of the rule, new, third = new with exponent 1/3).
L1: percent against main; KL: 1e-3 nats against main; mean over the copulas and methods (standard error)"""
import sys, pandas as pd, numpy as np
D = pd.read_csv(sys.argv[1], sep=';', names=['case', 'cop', 'n', 'r', 'me', 'v', 'l1', 'f', 'kl']); V = ['main', 'pr', 'old', 'new', 'third']; D['v'] = D.v.map(dict(enumerate(V)))
STD = ['indep', 'gauss(0.50)', 'clayton(1)', 't(0,4)', 'bb7(1.6,1)', 'tawn(.3,.95,3)']; D['g'] = np.where(D.cop.isin(STD), 'std', 'oth'); print('not finite', (~np.isfinite(D.l1)).sum())
pd.set_option('display.width', 250)
for q in ('l1', 'kl', 'f'):
    P = D.pivot_table(index=['case', 'g', 'n', 'cop', 'me', 'r'], columns='v', values=q)[V]; 
    if not len(P): continue
    if q == 'f': print('mean factor'); print(P.groupby(level=[0, 1, 2]).mean().round(3).to_string()); continue
    m = P.groupby(level=[0, 1, 2, 3, 4]).mean(); d = P.sub(P['main'], axis=0); se = d.groupby(level=[0, 1, 2, 3, 4]).sem()
    if q == 'l1': x = (m.div(m['main'], axis=0) - 1) * 100; se = se.div(m['main'], axis=0) * 100
    else: x = m.sub(m['main'], axis=0) * 1e3; se = se * 1e3
    k = [0, 1, 2]; a = x.groupby(level=k).mean(); b = np.sqrt(3 * (se**2).groupby(level=k).sum()) / x.groupby(level=k).size().values[:, None]
    t = pd.DataFrame({v: ['%+7.1f (%.1f)' % (i, j) for i, j in zip(a[v], b[v])] for v in V[1:]}, index=a.index); print(q); print(t.to_string())
    if q == 'l1': y = x.groupby(level=[0, 1, 2, 3]).mean(); print('worst for new:', y['new'].nlargest(8).round(1).to_dict()); print('worst for third:', y['third'].nlargest(8).round(1).to_dict())
