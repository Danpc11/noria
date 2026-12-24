#!/usr/bin/env python3
"""Networks held by a saturating signal: which vessels close when it is removed?
    python3 src/run_removal.py results/bound/removal.json"""
import json, os, sys                                              # noqa: E401
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np                                                # noqa: E402
from scipy.stats import rankdata                                  # noqa: E402
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import bound as B                                                 # noqa: E402
from run_bound import graph                                       # noqa: E402


def auc(x, y):
    n1, n0 = y.sum(), (~y).sum()
    return float((rankdata(x)[y].sum() - n1 * (n1 + 1) / 2) / (n1 * n0)) if n1 and n0 else np.nan


out = []
for g in (0.35, 0.5, 0.65, 0.8):
    for seed in range(12):
        n, e, l = graph("lattice", seed, 8)
        rng = np.random.default_rng(seed)
        F = B.fluct(n, 3)
        k0 = np.exp(0.5 * rng.standard_normal(len(l)))
        k, T, s, G, R, res = B.relax(n, e, l, g, F, k0)
        a = k > 0
        sig, ks = 10 * np.median(G[a]), 0.03 * np.median(k[a])
        x, T, s, G, R, r1 = B.relax(n, e, l, g, F, k0, tol=1e-7, sig=sig, eta=2, ks=ks)
        y, *_, r2 = B.relax(n, e, l, g, F, x, tol=1e-7)
        o = x > 0
        dead, low = y[o] == 0, T[o] < (1 - g) / 2
        flow = np.sqrt(G[o]) * x[o]
        out.append(dict(g=g, seed=seed, res=max(r1, r2), open=int(o.sum()), dead=int(dead.sum()),
                        low=int(low.sum()), low_dead=int((low & dead).sum()),
                        T=auc(-T[o], dead), flow=auc(-flow, dead), size=auc(-x[o], dead),
                        shear=auc(-G[o] * x[o] ** (1 - g), dead)))
json.dump(out, open(sys.argv[1], "w"))
for g in (0.35, 0.5, 0.65, 0.8):
    z = [r for r in out if r["g"] == g]
    print(g, {q: round(float(np.nanmean([r[q] for r in z])), 3) for q in z[0] if q not in ("g", "seed")},
          "AUC T range", round(min(r["T"] for r in z), 3), round(max(r["T"] for r in z), 3))
