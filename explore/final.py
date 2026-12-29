"""final.py FILE...: tables of final.cpp; the first 12 copulas are parametric ("standard")"""
import sys, pandas as pd, numpy as np
D = pd.concat([pd.read_csv(f, sep=';', names=['c', 'cop', 'n', 'r', 'me', 'v', 'l1', 'kl', 'f', 'np', 'opt']) for f in sys.argv[1:]]); D['g'] = np.where(D.c < 12, 'a standard', 'b others'); D['kl'] *= 1e3; V = {0: 'main', 1: '#823', 2: 'new'}; D['v'] = D.v.map(V); print('not finite', (~np.isfinite(D[['l1', 'kl', 'np']])).sum().sum())
k = ['g', 'cop', 'me', 'n']; pd.set_option('display.width', 250)
def table(q, base, by):
    P = D.pivot_table(index=k + ['r'], columns='v', values=q); m = P.groupby(level=k).mean(); d = P.sub(P[base], axis=0).groupby(level=k); e = d.sem(); x = d.mean()
    if q == 'l1': x = 100 * x.div(m[base], axis=0); e = 100 * e.div(m[base], axis=0)
    a = x.groupby(level=by).mean(); s = np.sqrt((e**2).groupby(level=by).sum() * (3 if 'me' not in by else 1)).div(x.groupby(level=by).size(), axis=0)
    return x, pd.DataFrame({v: ['%+7.1f (%.1f)' % z for z in zip(a[v], s[v])] for v in V.values() if v != base}, index=a.index)
for q, t in (('l1', 'L1, percent'), ('kl', 'loss of log-likelihood, 1e-3 nats')):
    for base in ('main', '#823'):
        x, a = table(q, base, ['g', 'n']); print(f'== {t}, against {base}'); print(a.unstack('n').to_string()); _, a = table(q, base, ['g', 'me', 'n']); print(a[['new']].unstack('n').to_string())
        if q == 'l1': y = x['new'].groupby(level=['cop', 'n']).mean(); y = y[y.index.get_level_values('n') >= 200]; print('worst, n >= 200:', ', '.join('%s %d %+.1f' % (*i, z) for i, z in y.nlargest(6).items()), '; copulas over +4%:', y[y > 4].index.get_level_values('cop').nunique())
m = D.groupby(['me', 'n', 'cop', 'v'])[['np', 'opt']].mean().groupby(level=['me', 'n', 'v']).mean(); m['ratio'] = m.opt / m.np; print('== number of parameters, optimism and their ratio'); print(m.unstack('v').round(2).to_string())
