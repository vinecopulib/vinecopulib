"""sensitivity.py DATA+DATA...: the rule with one constant changed at a time, averaged over sets of copulas (files of one set joined by +)"""
import sys
from rules import *
S = []
for a in sys.argv[1:]: p = a.split('+'); D = Data(*p); D.oth = [c for c in D.oth if D.names[c] != 'board(2,-0.70)']; S.append((D, Power(D, *p)))
base = dict(noise=2, freq=10, a=1.15, p=.4); N = [20, 100, 200, 1000, 10000]; print(f"{'':12} standard, n = {N}{'':20} others{'':36} copulas over +4% (n >= 200), worst")
for k in [{}, {'noise': 1.5}, {'noise': 3}, {'freq': 7}, {'freq': 14}, {'a': 1.}, {'a': 1.1}, {'a': 1.2}, {'a': 1.3}, {'a': 1.5}, {'p': 1 / 3}, {'p': .36}, {'p': .45}, {'p': .5}]:
    q = {**base, **k}; st, ot, w = [], [], []
    for D, P in S:
        o = D.rel(new(P.curvature(q['noise'], q['freq']), q['a'], q['p']))[0]; i = [D.ns.index(n) for n in N]; st.append(o[i][:, D.std].mean(2)); ot.append(o[i][:, D.oth].mean(2)); w += [(o[D.ns.index(n), c].mean(), D.names[c], n) for n in N[2:] for c in D.std + D.oth]
    f = lambda x: ' '.join('%+7.2f' % v for v in np.concatenate(x, 1).mean(1)); w.sort(reverse=True); print(f"{' '.join('%s %.4g' % x for x in k.items()) or 'the rule':12}", f(st), ' | ', f(ot), ' | ', sum(x[0] > 4 for x in w), '%+.1f %s %d' % w[0])
