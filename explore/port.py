"""the rule in a few lines of numpy, as a template for a port (the same operations exist in torch)"""
import numpy as np
def scale(z, cor, w):
    """z: n x 2 normal scores, cor: their correlation within +-0.95, w: weights with sum one"""
    s, d = (z[:, 0] + z[:, 1]) / np.sqrt(2 * (1 + cor)), (z[:, 0] - z[:, 1]) / np.sqrt(2 * (1 - cor)); k = np.arange(11)
    E = lambda t: np.concatenate([np.cos(np.outer(t, k)), np.sin(np.outer(t, k))], 1); noise = (w**2).sum()
    P = (E(s).T @ (w[:, None] * E(d)))**2; P = P[:11, :11] + P[:11, 11:] + P[11:, :11] + P[11:, 11:]     # |phi|^2, averaged over the signs of the frequencies
    count = np.where(k > 0, 2, 1); q = k[:, None]**2 + k**2; t = q**2 * np.outer(count, count) * (P - 2 * noise); keep = q <= 100
    R = np.cumsum(np.bincount(q[keep], t[keep])).max() / (2 * np.pi * (1 - noise)); return 1.15 * max(1, R)**-.4
if __name__ == '__main__': import sys; X = np.loadtxt(sys.argv[1]); w = np.arange(300) % 7.; print(scale(X[1:], X[0, 0], w / w.sum()), 'library', X[0, 1])
