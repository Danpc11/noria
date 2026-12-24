#!/usr/bin/env python3
"""Second derivatives used in the proof against finite differences.
    python3 src/check_proof.py"""
import numpy as np

rng = np.random.default_rng(5)


def solve(x, e, n, F, g):
    """g: nodes with prescribed pressure -> pressure in each load."""
    b = np.zeros((len(e), n))
    b[np.arange(len(e)), e[:, 0]], b[np.arange(len(e)), e[:, 1]] = 1, -1
    w = np.exp(x)
    L = b.T @ (w[:, None] * b)
    gi, fr = sorted(g), [i for i in range(n) if i not in g]
    ph, G = np.zeros((n, F.shape[1])), np.zeros((n, n))
    ph[gi] = [g[i] for i in gi]
    G[np.ix_(fr, fr)] = np.linalg.inv(L[np.ix_(fr, fr)])
    ph[fr] = (G @ (F - L[:, gi] @ ph[gi]))[fr]
    return w, b @ ph, b @ G @ b.T


err = {}
for t in range(200):
    n = int(rng.integers(4, 12))
    e = [(i, int(rng.integers(0, i))) for i in range(1, n)]
    e += [tuple(map(int, rng.choice(n, 2, replace=False))) for _ in range(int(rng.integers(1, 8)))]
    e, m = np.array(e), len(e)
    F = rng.standard_normal((n, 3))
    F -= F.mean(0)
    x = rng.standard_normal(m)
    for kind in ("flow", "pressure"):
        g = {0: np.zeros(3)} if kind == "flow" else {i: rng.standard_normal(3) for i in range(3)}
        p = lambda y: (lambda w, D, R: w * (D ** 2).mean(1))(*solve(y, e, n, F, g))
        w, D, R = solve(x, e, n, F, g)
        M = np.outer(w, w) * (D @ D.T / 3) * R
        J = np.array([(p(x + h) - p(x - h)) / 2e-5 for h in np.eye(m) * 1e-5]).T
        q = dict(hessian=abs(-J - (2 * M - np.diag(p(x)))).max() / p(x).max(),
                 foster=abs((np.diag(R) * w).sum() - (n - len(g))))
        if kind == "flow":
            q["row_sum"] = abs(M.sum(1) - p(x)).max()
        for k, v in q.items():
            err[kind, k] = max(err.get((kind, k), 0), float(v))
for k, v in err.items():
    print(*k, "%.1e" % v)
