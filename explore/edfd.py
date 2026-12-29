"""edfd.py FILE: the number of parameters, the optimism (standard error) and their ratio by case, mean over copulas and methods; columns of edfd.cpp"""
import sys, pandas as pd, numpy as np
D = pd.read_csv(sys.argv[1], sep=';', names=['case', 'cop', 'n', 'me', 'v', 'np', 'opt']); D = D[D.v != 'old']; k = ['case', 'n', 'v']; print('not finite', (~np.isfinite(D[['np', 'opt']])).sum().sum())
g = D.groupby(k + ['cop', 'me']).opt; e = np.sqrt((g.sem()**2).groupby(level=k).sum() * 3) / g.size().groupby(level=k).size(); m = D.groupby(k)[['np', 'opt']].mean(); m['se'] = e; m['ratio'] = m.opt / m.np; print(m.round(2).unstack('v').to_string())
