#!/usr/bin/env python3
"""Which vessel takes over when the demand of the tumor rises, and maps for the figure.
    python3 src/run_collapse.py results/bound/collapse.json results/bound/tumor_snap.json"""
import json
import multiprocessing as mp
import os
import sys

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np                                                # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import tumor as Z                                                 # noqa: E402
from run_tumor import CAP, grow                                   # noqa: E402


def job(j):
    g, S, seed = j
    A = Z.Tissue(seed, g)
    D = 0.01
    k = grow(A, D, S)[0]
    last = None
    while D < 2:
        A.demand(D)
        y, G, Si, res = A.relax(k, S * A.G0, A.price, V=CAP * A.V0)
        T, s = A.T(y)
        if s.max() > 0.3:
            break
        o = y > 0
        eta, phi = A.eta(y, G, T), np.where(o, Si / np.where(o, G + Si, 1), 0)
        last = (D, y, T, eta, phi)
        k, D = y, D * 1.02
    q = int(s.argmax())
    D, y, T, eta, phi = last
    return dict(g=g, S0=S, seed=seed, D=D, T=float(T[q]), eta=float(eta[q]), phi=float(phi[q]), in_tumor=bool(A.te[q]),
                size=float(y[q] / A.k0), margin=float(2 * T[q] * (1 - phi[q]) + eta[q] * phi[q] - (1 - g)))


if __name__ == "__main__":
    A = Z.Tissue(3, 0.5)
    out = dict(pos=A.pos.tolist(), edges=A.e.tolist(), Ly=float(A.Ly), tum=A.tum.tolist(), maps=[])
    add = lambda name, k: out["maps"].append(dict(name=name, k=k.tolist(), T=A.T(k)[0].tolist()))
    add("host", A.host)
    k = grow(A, 0.016, 10)[0]
    add("grown", k)
    add("blocked", A.relax(k, 0.0, A.price, V=CAP * A.V0)[0])
    add("high", grow(A, 0.2, 10)[0])
    json.dump(out, open(sys.argv[2], "w"))
    for m in out["maps"]:
        k, T = np.array(m["k"]), np.array(m["T"])
        print(m["name"], "tumor vessels", int((A.te & (k > 0)).sum()), "T < 1/4", int(((k > 0) & (T < 0.25)).sum()))
    J = [(g, 10, s) for s in range(12) for g in (0.37, 0.5)]
    with mp.Pool(2) as p:
        r = p.map(job, J, chunksize=1)
    json.dump(r, open(sys.argv[1], "w"))
    for g in (0.37, 0.5):
        z = [x for x in r if x["g"] == g]
        print(g, {q: np.round(np.percentile([x[q] for x in z], [0, 50, 100]), 3).tolist() for q in ("D", "T", "eta", "phi", "size", "margin")},
              "in tumor", sum(x["in_tumor"] for x in z))
