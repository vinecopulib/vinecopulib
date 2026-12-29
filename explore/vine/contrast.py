"""contrast.py A-B[,C-D...] FILE...: differences of the out-of-sample log-likelihood of two versions, 1e-3 nats, mean over the designs or data sets (standard error); versions as in vine.py"""
import sys, re, pandas as pd, numpy as np
c = ['mode', 'ds', 'd', 'n', 'r', 'fs', 'me', 'cr', 'v', 'lt', 'out', 'worst', 'in', 'np', 'ntll', 'nind', 'npair']
D = pd.concat([pd.read_csv(f, names=c).assign(q=re.search(r'_c(\d)', f).group(1)) for f in sys.argv[2:]]); D = D[D['mode'] != 'EXC']; D['v'] = D.v.astype(str) + D.q; D['out'] = D.out.astype(float) * 1e3
P = D.pivot_table(index=['mode', 'n', 'fs', 'me', 'cr', 'ds', 'r'], columns='v', values='out'); R = {}
for s in sys.argv[1].split(','):
    a, b = s.split('-'); x = (P[a] - P[b]).dropna().groupby(level=list(range(6))); m, e = x.mean(), x.sem(); k = list(range(5)); g = m.groupby(level=k)
    R[s] = g.mean().map('{:+.1f}'.format) + (np.sqrt((e**2).groupby(level=k).sum()) / g.size()).map(' ({:.1f})'.format) + g.min().map(' worst {:+.0f}'.format)
print(pd.DataFrame(R).to_string())
