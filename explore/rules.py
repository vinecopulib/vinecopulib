"""Bandwidth rules on the records of sim.cpp: loads the loss curves, evaluates any factor by interpolation, prints tables."""
import numpy as np
from scipy.interpolate import CubicSpline
ME = ['constant', 'linear', 'quadratic']
class Data:
    def __init__(s, *paths):
        A = []; s.K = 8;
        for p in paths:
            h = open(p + '.txt').read().split('\n'); L, K, s.H, s.nf = map(int, h[0].split()); s.fac = np.array(h[1].split(), float)
            s.names = [l.split(';')[0] for l in h[2:] if l]; s.truth = np.array([float(l.split(';')[1]) for l in h[2:] if l]); R = np.fromfile(p + '.bin').reshape(-1, L)
            C = R[:, 5:5 + K * K].reshape(-1, K, K); k = 5 + K * K; A.append((R[:, 0].astype(int), R[:, 1].astype(int), R[:, 3], R[:, 4], C[:, :8, :8], R[:, k:k + s.H**2].reshape(-1, s.H, s.H), R[:, k + s.H**2:].reshape(-1, 3, s.nf, 4)))
        s.c, s.n, s.raw, s.old, s.C, s.He, s.L = [np.concatenate(x) for x in zip(*A)]; s.cor = np.clip(s.raw, -.95, .95)
        with np.errstate(all='ignore'): f = np.abs(s.cor / s.old)**(.5 * s.old)
        s.fmain = np.maximum(np.where(np.isfinite(f), f, 1), 1e-4); s.main = s.L[:, :, -1, :]
        s.x = np.log(s.fac); s.spl = {q: CubicSpline(s.x, s.L[:, :, :-1, q], axis=2) for q in (0, 1)}
        s.ns = sorted(set(s.n)); k = 15 if 'indep' in s.names else 12; s.std = list(range(k)); s.oth = list(range(k, len(s.names)))
    def loss(s, f, q=0):
        """loss at one factor per sample, or one per sample and method"""
        f = np.asarray(f, float); f = np.repeat(f[:, None], 3, 1) if f.ndim == 1 else f; x = np.clip(np.log(f), s.x[0], s.x[-1])
        i = np.clip(np.searchsorted(s.x, x, 'right') - 1, 0, len(s.x) - 2); d = x - s.x[i]; c = s.spl[q].c; a = np.arange(len(x))[:, None]; m = np.arange(3)[None]
        return ((c[0][i, a, m] * d + c[1][i, a, m]) * d + c[2][i, a, m]) * d + c[3][i, a, m]
    def rel(s, f, q=0, base=None):
        """percent change of the mean L1 against main (q = 0), or the change of the log-likelihood loss in 1e-3 (q = 1): array n x copula x method, and its standard error"""
        l = s.loss(f, q); b = s.main[:, :, q] if base is None else s.loss(base, q); o = np.full((len(s.ns), len(s.names), 3), np.nan); e = o.copy()
        for i, n in enumerate(s.ns):
            for c in range(len(s.names)):
                k = (s.n == n) & (s.c == c)
                if not k.any(): continue
                d = l[k] - b[k]; u = b[k].mean(0) / 100 if q == 0 else 1e-3; o[i, c] = d.mean(0) / u; e[i, c] = d.std(0, ddof=1) / np.sqrt(k.sum()) / u
        return o, e
    def cancor(s, K, lam):
        """penalized canonical correlations, all of them (sorted), as in ace_transforms(); no ties"""
        out = np.zeros((len(s.n), K)); T = np.zeros((len(s.n), K, K))
        for n in s.ns:
            k = s.n == n; W = whiten(n, K, lam); M = W.T @ s.C[k][:, :K, :K] @ W; T[k] = M; out[k] = np.linalg.svd(M, compute_uv=False)
        return out, T
    def varA(s, K, lam):
        """variant A: the correlation of the leading pair of transforms"""
        out = np.zeros(len(s.n))
        for n in s.ns:
            k = s.n == n; W = whiten(n, K, lam); G = gram(n, K); C = s.C[k][:, :K, :K]; P, _, Q = np.linalg.svd(W.T @ C @ W); p = P[:, :, 0] @ W.T; q = Q[:, 0, :] @ W.T
            out[k] = np.einsum('ni,nij,nj->n', p, C, q) / np.sqrt(np.einsum('ni,ij,nj->n', p, G, p) * np.einsum('ni,ij,nj->n', q, G, q))
        return out
def phi2(D, K=5):
    """the estimate of pseudo_obs_phi2(), for ranks without ties"""
    return 4 * (D.C[:, :K, :K]**2).sum((1, 2)) - K * K / D.n
def ridge(D, K=5, p=5 / 3): return np.maximum((1 + phi2(D, K)) * (1 - D.cor**2), 1)**-p
def gram(n, K):
    u = (np.arange(n) + .5) / n; A = np.cos(np.pi * np.outer(u, np.arange(1, K + 1))); A -= A.mean(0); return A.T @ A / n
def whiten(n, K, lam):
    a, U = np.linalg.eigh(gram(n, K) + lam * np.diag(np.arange(1, K + 1)**4.)); return U / np.sqrt(np.maximum(a, 1e-12)) @ U.T
def rule(cor, m, n, floor=.25): return (np.maximum(np.abs(cor), floor / np.sqrt(n)) / m)**(.5 * m)
def summary(D, F, q=0, sets=None, by_method=False):
    sets = sets or {'standard': D.std, 'others': D.oth}; print(f"{'':26}" + ''.join(f'| {g:>8} ' + ' '.join(f'{n:>11}' for n in D.ns) for g in sets) + ' | worst at n >= 200')
    for name, f in F.items():
        o, e = D.rel(f, q); s = f'{name:26}'
        for g, cs in sets.items(): s += '|          ' + ' '.join('%+6.2f(%.2f)' % (o[i, cs].mean(), np.sqrt(3 * (e[i, cs]**2).sum()) / o[i, cs].size) for i in range(len(D.ns)))
        big = [i for i, n in enumerate(D.ns) if n >= 200]; w = sorted(((o[i, c].mean(), D.names[c], D.ns[i]) for i in big for c in D.std + D.oth), reverse=True)[:3]; s += ' | ' + ', '.join('%+.1f %s %d' % x for x in w); print(s)
        if by_method:
            for m in range(3): print(f'{"  " + ME[m]:26}' + ''.join('|          ' + ' '.join('%+6.2f(%.2f)' % (o[i, cs, m].mean(), np.sqrt((e[i, cs, m]**2).sum()) / len(cs)) for i in range(len(D.ns))) for cs in sets.values()))
W = 14
class Power:
    """|phi|^2 summed over the integer frequencies of each squared length, from four.cpp, for the samples of a Data"""
    def __init__(s, D, *paths):
        R = np.concatenate([np.fromfile(p + '.four').reshape(-1, 5 + W * W) for p in paths]); s.q = np.arange(W * W + 1.); s.n = D.n.astype(float)
        s.count = np.zeros(W * W + 1); [np.add.at(s.count, a * a + b * b, 1) for a in range(-W, W + 1) for b in range(-W, W + 1) if a * a + b * b <= W * W]
        o = np.lexsort((R[:, 3], R[:, 0], R[:, 1])); i = np.lexsort((D.raw, D.c, D.n)); k = np.empty(len(i), int); k[i] = o; R = R[k]; assert (R[:, 0] == D.c).all() and (R[:, 1] == D.n).all() and np.nanmax(np.abs(R[:, 3] - D.raw)) < 1e-12; s.P = R[:, 4:]
    def curvature(s, noise=2, freq=10):
        """relative_curvature() of the library"""
        return np.cumsum((s.P - noise * s.count / s.n[:, None]) * s.q**2, 1)[:, :freq * freq + 1].max(1).clip(0) / (2 * np.pi * (1 - 1 / s.n))
def new(R, a=1.15, p=.4): return a * np.maximum(R, 1)**-p
