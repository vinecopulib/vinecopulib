"""strong.py DATA RAW: correlations beyond 0.95, whitened with the clamped (the rule) or the raw correlation"""
import sys
from rules import *
import rules
D = Data(sys.argv[1]); R = Power(D, sys.argv[1]).curvature(); cor, D.raw = D.raw, D.raw
U = Power(D, sys.argv[2]).curvature(); f, g = new(R), new(U)
for q, t in ((0, 'L1 percent'), (1, 'loss of log-likelihood, 1e-3')):
    a, _ = D.rel(f, q); b, _ = D.rel(g, q); print(t, 'constant linear quadratic: rule / raw correlation; best factor on the grid | factors main, rule, raw')
    for i, n in enumerate(D.ns):
        for c, m in enumerate(D.names):
            k = (D.n == n) & (D.c == c); L = D.L[k][:, :, :-1, q].mean(0); print(f'{n:6} {m:12}', '  '.join('%+6.1f / %+6.1f (%.2f)' % (a[i, c, j], b[i, c, j], D.fac[L[j].argmin()]) for j in range(3)), ' | %.2f %.2f %.2f' % tuple(np.median(x[k]) for x in (D.fmain, f, g)))
