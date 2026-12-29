"""cmp.py FILE: tables of `cmp fits`: change of the mean L1 error against main in percent (standard error), #823 / new"""
import sys, collections, numpy as np
F = collections.defaultdict(dict); bad = collections.Counter()
for l in open(sys.argv[1]):
    f = l.rstrip().split(';'); v = float(f[6]); F[f[0], f[1], int(f[2]), f[4]].setdefault(int(f[3]), [np.nan] * 3)[int(f[5])] = v; bad[int(f[5])] += not np.isfinite(v)
print('fits that are not finite: main, #823, new', [bad[i] for i in range(3)]); K = list(dict.fromkeys(k[0] for k in F)); C = list(dict.fromkeys(k[1] for k in F)); N = sorted({k[2] for k in F}); STD = ['indep', 'gauss(0.50)', 'clayton(1)', 't(0,4)', 'bb7(1.6,1)', 'tawn(.3,.95,3)']
def rel(k, c, n, m, v): X = np.array(list(F[k, c, n, m].values())); X = X[np.isfinite(X).all(1)]; d = X[:, v] - X[:, 0]; b = X[:, 0].mean() / 100; return d.mean() / b, d.std(ddof=1) / np.sqrt(len(d)) / b, len(d)
M = ['constant', 'linear', 'quadratic']; worst = []
for g, cs in (('parametric', [c for c in C if c in STD]), ('others', [c for c in C if c not in STD])):
    print('==', g, *cs)
    for k in K:
        s = f'{k:16}'
        for n in N:
            t = {v: np.array([rel(k, c, n, m, v) for c in cs for m in M]) for v in (1, 2)}; s += f' | n={n} ' + ' / '.join('%+5.1f(%.1f)' % (t[v][:, 0].mean(), np.sqrt(3 * (t[v][:, 1]**2).sum()) / len(t[v])) for v in (1, 2))
        print(s)
for k in K:
    for c in C:
        for n in N: x = [rel(k, c, n, m, 2) for m in M]; worst.append((np.mean([y[0] for y in x]), k, c, n, np.mean([rel(k, c, n, m, 1)[0] for m in M])))
worst.sort(reverse=True); print('worst for the new rule (#823 in brackets):', ', '.join('%+.1f %s %s %d (%+.1f)' % w for w in worst[:12]))
print('smallest number of samples in a cell', min(rel(k, c, n, M[0], 1)[2] for k in K for c in C for n in N))
