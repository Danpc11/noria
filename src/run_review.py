#!/usr/bin/env python3
"""Numbers added in the revision of the manuscript, from the stored results.

    python3 src/run_review.py

1. Unequal sprouts (results/bound/hetero.jsonl): area under the curve for closure
   of T, caliber and flow, pooled over all states and within each state.
2. Measured networks (real.json, reanimate.json): fraction of loop vessels below
   the limit when the in vivo viscosity law gives each vessel its own exponent,
   alpha_e = 1 + dlnC'/dlnw = 2/(4-k) + k'/(4-k)^2, k = dln(mu)/dln(d).
"""
import json
import os
import sys

import numpy as np
from scipy.stats import rankdata, spearmanr

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from real_networks import viscosity                                       # noqa: E402

RES = os.path.join(HERE, "..", "results", "bound")


def auc(score, y):
    """Probability that a closing vessel has the lower score (ties averaged)."""
    y = np.asarray(y, bool)
    n1, n0 = y.sum(), (~y).sum()
    if n1 == 0 or n0 == 0:
        return np.nan
    r = rankdata(-np.asarray(score, float))
    return (r[y].sum() - n1 * (n1 + 1) / 2) / (n1 * n0)


def local_alpha(d):
    d = np.asarray(d, float)
    x, h = np.log(np.maximum(d, 2.5)), 1e-3
    lm = lambda z: np.log(viscosity(np.exp(z)))                           # noqa: E731
    k = (lm(x + h) - lm(x - h)) / (2 * h)
    k2 = (lm(x + h) - 2 * lm(x) + lm(x - h)) / h ** 2
    k, k2 = np.where(d <= 2.5, 0.0, k), np.where(d <= 2.5, 0.0, k2)
    return 2 / (4 - k) + k2 / (4 - k) ** 2


def main():
    R = [json.loads(x) for x in open(os.path.join(RES, "hetero.jsonl"))]
    T = np.concatenate([r["T"] for r in R])
    S = np.concatenate([r["size"] for r in R])
    Q = np.concatenate([r["flow"] for r in R])
    C = np.concatenate([r["cut"] for r in R]).astype(bool)
    print("unequal sprouts: %d states, %d vessels" % (len(R), len(T)))
    print("  pooled AUC: T %.3f, caliber %.3f, flow %.3f" % (auc(T, C), auc(S, C), auc(Q, C)))
    for g in sorted({r["g"] for r in R}):
        print("  alpha %.2f: median conductance %.2f" % (g, np.median(np.concatenate([r["size"] for r in R if r["g"] == g]))))
    W, W5, rho, span = [], [], [], []
    for r in R:
        c = np.asarray(r["cut"], bool)
        t, s, q = (np.asarray(r[k]) for k in ("T", "size", "flow"))
        span.append(np.log10(s.max() / s.min()))
        if c.any() and (~c).any():
            W.append((auc(t, c), auc(s, c), auc(q, c)))
            rho.append(spearmanr(t, s)[0])
            if c.sum() >= 5 and (~c).sum() >= 5:
                W5.append(W[-1])
    W, W5 = np.array(W), np.array(W5)
    print("  within state (%d states with both outcomes): mean AUC T %.3f, caliber %.3f, flow %.3f" % (len(W), *W.mean(0)))
    print("  at least 5 of each (%d states): T %.3f, caliber %.3f, flow %.3f" % (len(W5), *W5.mean(0)))
    print("  median Spearman of T and caliber within those states: %.2f" % np.median(rho))
    print("  span of conductance within a state, orders of magnitude: median %.1f, quartiles %.1f to %.1f"
          % (np.median(span), *np.percentile(span, [25, 75])))

    print("limit with the in vivo viscosity law (volume cost)")
    for d in (4, 5, 10, 15, 30):
        a = float(local_alpha([d])[0])
        print("  d = %2d um: alpha_e %.3f, limit %.3f" % (d, a, (1 - a) / 2))
    n = b = b0 = 0
    for r in json.load(open(os.path.join(RES, "real.json"))):
        t, d = np.array(r["T"]), np.array(r["d"])
        lo = t < (1 - local_alpha(d)) / 2
        n, b, b0 = n + len(t), b + lo.sum(), b0 + (t < 0.25).sum()
        print("  %-15s %5d in loops, below 1/4 %5.1f %%, below the local limit %5.1f %%" % (r["name"], len(t), 100 * (t < 0.25).mean(), 100 * lo.mean()))
    print("  seven networks: %d of %d (%.1f %%) against %d (%.1f %%)" % (b, n, 100 * b / n, b0, 100 * b0 / n))
    r = json.load(open(os.path.join(RES, "reanimate.json")))
    t, d = np.array(r["T"]), np.array(r["d"])
    print("  whole tumor: below 1/4 %.1f %%, below the local limit %.1f %%" % (100 * (t < 0.25).mean(), 100 * (t < (1 - local_alpha(d)) / 2).mean()))


if __name__ == "__main__":
    main()
