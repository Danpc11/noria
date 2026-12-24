#!/usr/bin/env python3
"""Does loop participation tell early which vessels persist?

    python3 src/run_fate.py --repo ../vascular-shear-setpoint --out results/bound/fate.json

Protocol of github.com/Danpc11/vascular-shear-setpoint (dense adaptation, steady demand),
with T = C R read at the same iterations as flow and shear. AUC over the vessels alive."""
import argparse, json, os, sys                                    # noqa: E401
from multiprocessing import Pool
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
import numpy as np                                                # noqa: E402

p = argparse.ArgumentParser(description=__doc__)
p.add_argument("--repo", required=True)
p.add_argument("--out", required=True)
p.add_argument("--N", type=int, default=400)
p.add_argument("--reps", type=int, default=10)
p.add_argument("--procs", type=int, default=2)
A = p.parse_args()
sys.path.insert(0, os.path.join(A.repo, "src"))
from ensembles import auc, rng_for                                # noqa: E402
from replicas import Net, make_graph                              # noqa: E402
SNAPS = (0, 10, 25, 50, 100, 200, 300, 400)


def run(j):
    b, dom, k = j
    P, E, L = make_graph(A.N, dom)
    net = Net(P, E, L, b)
    lr = np.log(0.05) + 0.1 * rng_for(dom, 100, 100 * b, 9, k).standard_normal(net.m)
    alive, S = np.ones(net.m, bool), {}
    for it in range(20000):
        r = np.exp(lr)
        f, dp, w, _ = net.solve(r, alive)
        z = np.abs(f) / r ** 3 / net.tauset(r)
        if it in SNAPS:
            Q = np.zeros((net.n, net.n))
            c = np.where(alive, w, 0)
            np.add.at(Q, (E[:, 0], E[:, 1]), -c)
            Q = Q + Q.T
            Q[np.diag_indices(net.n)] = -Q.sum(1)
            Z = np.zeros_like(Q)
            Z[1:, 1:] = np.linalg.inv(Q[1:, 1:])
            u, v = E.T
            T = c * (Z[u, u] + Z[v, v] - 2 * Z[u, v])
            S[it] = dict(alive=alive.copy(), flow=np.abs(f), z=z, T=T, r=r,
                         zT=z * z * (2 * T - 1) + b / 2)
        dz = np.where(alive, z - 1, 0)
        if np.abs(dz).max() < 1e-5:
            break
        lr = lr + np.clip(0.2 * dz, -0.02, 0.02)
        alive &= lr > lr[alive].max() + np.log(1e-3)
    out = dict(b=b, dom=dom, k=k, steps=it, auc={}, dead_T=[])
    for t, s in S.items():
        a = s["alive"]
        th = s["T"][a] < (2 - b) / 4
        d = ~alive[a]
        out["auc"][t] = {q: float(auc(s[q][a], alive[a])) for q in ("flow", "z", "T", "r", "zT")}
        out["auc"][t].update(n=int(a.sum()), below=int(th.sum()), below_dead=int((th & d).sum()),
                             dead=int(d.sum()))
    return out


if __name__ == "__main__":
    J = [(b, d, k) for b in (0.5, 0.75, 1.0) for d in (1, 2, 3) for k in range(A.reps)]
    with Pool(A.procs) as pool:
        R = pool.map(run, J, chunksize=1)
    json.dump(R, open(A.out, "w"))
    for b in (0.5, 0.75, 1.0):
        for t in SNAPS:
            x = [r["auc"][t] for r in R if r["b"] == b and t in r["auc"]]
            if x:
                m = {q: round(float(np.nanmean([y[q] for y in x])), 3) for q in x[0]}
                print(b, t, m)
