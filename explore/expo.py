"""expo.py: exponent 0.4 against 1/3 on the four sets of copulas used so far (records of sim.cpp and four.cpp)"""
import os, numpy as np
from rules import Data, Power, new
R = os.path.expanduser('~/rx-results/workstation/vinecopulib/wt-tll-bandwidth/'); SETS = {'known': ['k_tiny', 'k_small', 'k_big'], 'set 1': ['h_small', 'h_big'], 'set 2': ['h2_small', 'h2_big'], 'set 3': ['h3_small', 'h3_big']}
rules = {'.4': (1.15, .4), '1/3': (1.15, 1 / 3), '1/3, 1.0': (1., 1 / 3), '1/3, 1.3': (1.3, 1 / 3)}; res = {}
for s, p in SETS.items():
    D = Data(*[R + x for x in p]); Rc = Power(D, *[R + x for x in p]).curvature()
    for k, (a, q) in rules.items():
        for m in (0, 1):
            o, e = D.rel(new(Rc, a, q), m); keep = [c for c in range(len(D.names)) if D.names[c] != 'board(2,-0.70)']
            for i, n in enumerate(D.ns):
                for g, cs in (('std', D.std), ('oth', D.oth)):
                    for c in cs:
                        if c in keep: res.setdefault((k, m, n, g), []).append((o[i, c], e[i, c], s + ' ' + D.names[c]))
for m, t in ((0, 'L1, % against main'), (1, 'out-of-sample loss of log-likelihood, 1e-3 nats, against main')):
    for me in (None, 0, 1, 2):
        print(t, 'mean of the methods' if me is None else ('constant', 'linear', 'quadratic')[me])
        for k in rules:
            print(f'{k:10}', ' | '.join(g + ' ' + ' '.join('%d: %+.1f(%.1f)' % (n, np.mean([x[0].mean() if me is None else x[0][me] for x in res[k, m, n, g]]), np.sqrt(sum((3 * (x[1]**2).sum() / 9 * 1.0) if me is None else x[1][me]**2 for x in res[k, m, n, g])) / len(res[k, m, n, g])) for n in (20, 50, 100, 200, 1000, 10000) if (k, m, n, g) in res) for g in ('std', 'oth')))
for k in rules:
    w = sorted(((x[0].mean(), x[2], n) for n in (200, 1000, 10000) for g in ('std', 'oth') for x in res[k, 0, n, g]), reverse=True); print(k, 'copulas over +4%:', len({x[1] for x in w if x[0] > 4}), 'of', len({x[1] for x in w}), ';', ', '.join('%+.1f %s %d' % x for x in w[:7]))
