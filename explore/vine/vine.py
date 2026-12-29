"""vine.py FILE...: out-of-sample log-likelihood per observation of vines against #823 as it is, 1e-3 nats, mean over the designs or data sets (standard error from the replicates).
File names end in _c<TLLCOUNT>.csv; a version is a letter of api.cpp and that number: N1 is the working tree with count 1. The base is P0."""
import sys, re, pandas as pd, numpy as np
c = ['mode', 'ds', 'd', 'n', 'r', 'fs', 'me', 'cr', 'v', 'lt', 'out', 'worst', 'in', 'np', 'ntll', 'nind', 'npair']; L = []
files = [f for f in sys.argv[1:] if f[0] != '-']
for f in files:
    x = pd.read_csv(f, names=c); x['v'] = x.v.astype(str) + re.search(r'_c(\d)', f).group(1); L.append(x)
D = pd.concat(L); exc = D[D['mode'] == 'EXC']; D = D[D['mode'] != 'EXC'].copy(); D['cfg'] = D.fs + ':' + D.me + ':' + D.cr
if len(exc): print('exceptions', len(exc))
for a in ('out', 'n', 'd', 'r', 'np', 'ntll', 'in'): D[a] = D[a].astype(float)
D['d'] = np.where(D['mode'] == 'real', 0, D.d)  # real data: all dimensions together
print('not finite', (~np.isfinite(D.out)).sum())
P = D.pivot_table(index=['mode', 'd', 'n', 'cfg', 'ds', 'r'], columns='v', values='out'); T = D.pivot_table(index=['mode', 'd', 'n', 'cfg', 'ds'], columns='v', values='ntll'); O = D.assign(o=D.n * (D['in'] - D.out)).pivot_table(index=['mode', 'd', 'n', 'cfg', 'ds'], columns='v', values=['o', 'np'])
rows = []
for k, g in P.groupby(level=[0, 1, 2, 3]):
    r = {'case': '%s d=%d n=%d %s' % k}
    for v in P.columns:
        if v == 'P0' or 'P0' not in P: continue
        x = ((g[v] - g['P0']) * 1e3).dropna(); 
        if not len(x): continue
        y = x.groupby('ds'); m = y.mean().mean(); s = (y.var() / y.count()).sum()**.5 / y.ngroups; r[v] = '%+6.1f(%.1f)%s' % (m, s, '!' if m < -5 and m < -2 * s else '')
        r['reps'] = '%d/%d' % (y.count().min(), y.ngroups)
    r['tll ' + '/'.join(P.columns)] = '/'.join('%.2f' % T[v].loc[k].mean() if v in T else '' for v in P.columns); rows.append(r)
pd.set_option('display.width', 300, 'display.max_columns', 50, 'display.max_colwidth', 80); print(pd.DataFrame(rows).fillna('').to_string(index=False)); print('! loses more than 5e-3 nats and two standard errors')
if '-ds' in sys.argv:
    for k, g in P.groupby(level=[0, 1, 2, 3, 4]): print('%s d=%d n=%d %s %s' % k, ' '.join('%s %+.1f(%.1f)' % (v, ((g[v] - g['P0']) * 1e3).mean(), ((g[v] - g['P0']) * 1e3).sem()) for v in P.columns if v != 'P0'))
