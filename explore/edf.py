"""edf.py FILE...: candidates for the effective number of parameters against the optimism"""
import sys, pandas as pd, numpy as np
c = ['cop', 'n', 'r', 'me', 'rule', 'scale', 'npars', 'own', 'margins', 'exact', 'loo', 'loox', 'opt', 'in', 'loss', 'l1', 'l2', 'opt2']
D = pd.concat([pd.read_csv(f, sep=';', names=c) for f in sys.argv[1:]]); D['me'] = D.me.map({0: 'constant', 1: 'linear', 2: 'quadratic'})
D['sub'] = D.own - D.margins + 1
X = ['npars', 'own', 'exact', 'loo', 'l1', 'l2', 'opt2', 'opt']
g = D.groupby(['me', 'rule', 'n', 'cop'])[X].mean(); m = g.groupby(level=[0, 1, 2]).mean(); s = D.groupby(['me', 'rule', 'n', 'cop']).opt.sem().pow(2).groupby(level=[0, 1, 2]).sum()**.5 / g.groupby(level=[0, 1, 2]).size()
m['se'] = s
for k in X[:-2]: m['o/' + k] = m.opt / m[k]
pd.set_option('display.width', 250); print('means over the copulas; optimism with its standard error; ratios of the means'); print(m.round(2).to_string())
g['e'] = g.exact - g.opt; g['e0'] = g.npars - g.opt; print('\nmean absolute difference to the optimism, relative to the mean optimism'); 
for k in X[:-2]: m['d ' + k] = (g[k] - g.opt).abs().groupby(level=[0, 1, 2]).mean() / m.opt
print(m[[c for c in m if c[:2] == 'd ']].round(2).to_string())
