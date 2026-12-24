#!/usr/bin/env python3
"""Tumor angiogenesis under a metabolic signal, then blockade of the signal.

    python3 src/run_tumor.py --procs 2 --reps 12 --out results/bound/tumor.jsonl

A host network relaxed under shear alone receives a tumor (disc) whose vessels feel
S = S0 ln(1 + D/Q). Sprouts open in every closed position of the tumor and the network
relaxes, until a round adds no vessel. The signal is then lowered to a fraction of S0.
Vessels are bought at the price of the host, up to CAP times its cost.
"""
import argparse
import json
import multiprocessing as mp
import os
import sys

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np                                                # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import tumor as Z                                                 # noqa: E402

DS = np.geomspace(0.002, 2, 21)
CAP = 2.0
DOSE = (0.5, 0.2, 0.0)


def grow(A, D, S0, rounds=10):
    A.demand(D)
    k, V, n = A.host.copy(), CAP * A.V0, -1
    for q in range(rounds):
        k[(k == 0) & A.te] = 0.3 * A.k0
        k, G, S, res = A.relax(k, S0 * A.G0, A.price, V=V)
        if q and (k > 0).sum() <= n:
            break
        n = (k > 0).sum()
    return k, G, S, res


def job(j):
    A = Z.Tissue(j["seed"], j["g"])
    g, out = j["g"], []
    for D in DS:
        k, G, S, res = grow(A, D, j["S0"])
        T, s = A.T(k)
        o = k > 0
        eta, t = A.eta(k, G, T), o & A.te
        phi = np.where(o, S / np.where(o, G + S, 1), 0)
        r = dict(j, D=float(D), res=res, host=int((A.host > 0).sum()), host_t=int(((A.host > 0) & A.te).sum()),
                 open=int(o.sum()), open_t=int(t.sum()), pos_t=int(A.te.sum()), V=float((A.l[o] * k[o] ** g).sum() / A.V0),
                 smax=float(s.max()), smax_t=bool(A.te[s.argmax()]), low=int((o & (T < (1 - g) / 2)).sum()))
        for q, z in (("T", T), ("eta", eta), ("phi", phi), ("flow", k * np.sqrt(G)), ("size", k / A.l * A.l), ("s", s)):
            r[q] = [float("%.4g" % x) for x in z[t]]
        r["new"] = (A.host[t] == 0).astype(int).tolist()
        r["shut"], r["bres"], r["shut_out"] = {}, [], {}
        for f in DOSE:
            y, *_, b = A.relax(k, f * j["S0"] * A.G0, A.price, V=CAP * A.V0)
            r["shut"][str(f)] = (y[t] == 0).astype(int).tolist()
            r["shut_out"][str(f)] = int((o & ~A.te & (y == 0)).sum())
            r["bres"].append(b)
        out.append(r)
    return out


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--procs", type=int, default=2)
    p.add_argument("--reps", type=int, default=12)
    p.add_argument("--out", required=True)
    a = p.parse_args()
    J = [dict(g=g, S0=S, seed=q) for q in range(a.reps) for g, S in ((0.5, 10), (0.37, 10), (0.65, 10), (0.5, 3))]
    old = [json.loads(x) for x in open(a.out)] if os.path.exists(a.out) else []
    done = {(x["g"], x["S0"], x["seed"]) for x in old}
    J = [j for j in J if (j["g"], j["S0"], j["seed"]) not in done]
    with mp.Pool(a.procs) as pool, open(a.out, "a") as f:
        for i, x in enumerate(pool.imap_unordered(job, J)):
            for r in x:
                f.write(json.dumps(r) + "\n")
            f.flush()
            print(i + 1, "of", len(J), flush=True)
