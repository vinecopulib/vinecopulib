"""tables.py DATA...: the final comparison: main against #823 (A), the new rule and its neighbors, on the records of sim.cpp and four.cpp."""
import sys
from rules import *
D = Data(*sys.argv[1:]); A = rule(D.cor, D.varA(5, .01), D.n); R = Power(D, *sys.argv[1:]).curvature(); N = 'new'; F = {'#823': A, N: new(R), 'max(1, R/1.5)^-.4': new(R / 1.5, 1), '1.3 max(1, R)^-.4': new(R, 1.3), 'max(1, R)^-1/3': new(R, 1, 1 / 3), 'phi2': ridge(D), 'no scaling': np.ones(len(A))}
D.oth = [c for c in D.oth if D.names[c] != 'board(2,-0.70)'] # its sampler ignores a negative parameter
bad = ~np.isfinite(D.main[:, :, 0]).all(1); print('records', len(D.n), 'of them not finite for main', bad.sum(), '; interpolation against the exact fit at the factor of main: mean relative error %.1e' % np.nanmean(np.abs(D.loss(D.fmain) / D.main[:, :, 0] - 1)))
print('== mean change of the L1 error against main, percent (standard error)'); summary(D, F, by_method=True)
print('== the same for the out-of-sample log-likelihood loss, 1e-3 nats'); summary(D, F, q=1, by_method=True)
for q, t in ((0, 'L1 percent'), (1, 'loss of log-likelihood, 1e-3')):
    o, e = D.rel(F[N], q); a, _ = D.rel(A, q); print('== by copula, mean over the methods: #823 / new,', t, '; n =', *D.ns)
    for c in D.std + D.oth: print(f'{D.names[c]:>18}  ' + ' | '.join('%+6.1f / %+6.1f' % (a[i, c].mean(), o[i, c].mean()) for i in range(len(D.ns))) + '   factor main, #823, new at the largest n: ' + ' '.join('%.2f' % np.median(x[(D.n == D.ns[-1]) & (D.c == c)]) for x in (D.fmain, A, F[N])))
o, e = D.rel(F[N]); w = sorted(((o[i, c, m], e[i, c, m], D.names[c], n, ME[m]) for i, n in enumerate(D.ns) for c in D.std + D.oth for m in range(3) if n >= 200), reverse=True); v = sorted(((o[i, c].mean(), D.names[c], n) for i, n in enumerate(D.ns) for c in D.std + D.oth if n >= 200), reverse=True); print('== worst copulas, mean over the methods, n >= 200:', ', '.join('%+.1f %s %d' % x for x in v[:8]))
print('== worst single cases, n >= 200:', ', '.join('%+.1f(%.1f) %s %d %s' % x for x in w[:12]))
t = D.truth; C = D.std + D.oth; P = [(a, b) for a in C for b in C if t[a] > t[b] + .1]
def share(x, n): X = {c: np.sort(np.abs(x[(D.n == n) & (D.c == c)])) for c in C}; return np.mean([np.searchsorted(X[b], X[a], 'left').mean() / len(X[b]) for a, b in P])
print('== tree criterion: share of', len(P), 'ordered pairs, n =', *D.ns)
for k, v in {'main': D.old, '#823': D.varA(5, .01), 'eigenvalue .001': D.cancor(5, .001)[0][:, 0], 'eigenvalue .0001': D.cancor(5, .0001)[0][:, 0], 'phi2': phi2(D)}.items(): print(f'{k:18}', ' '.join('%.4f' % share(v, n) for n in D.ns))
