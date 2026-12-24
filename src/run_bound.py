#!/usr/bin/env python3
"""
Runs behind the loop-bound article. Resumable, one JSON line per job.

    python3 src/run_bound.py --procs 2 --reps 12 --out results/bound
    python3 src/run_bound.py --procs 50 --reps 48 --out results/bound     # cluster

  check   relax to rest on three graph families, three loads, seven exponents;
          store T_e and s_e of every open edge
  death   lower the demand fluctuation in small steps; store T_e and s_e of each
          vessel at the last rest state before it closes; then raise it again
  sprout  seed closed edges just below and just above the predicted critical size
  rescue  local signal falling as kappa^-eta: which exponents hold vessels below the
          bound
  sat     the same with a signal that saturates in thin vessels
"""
import argparse
import json
import os
import sys
import time

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
           "VECLIB_MAXIMUM_THREADS"):
    os.environ.setdefault(_v, "1")
import multiprocessing as mp                          # noqa: E402

import numpy as np                                    # noqa: E402
from scipy.spatial import Delaunay                    # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import bound as B                                     # noqa: E402
from nucleation import make_net                       # noqa: E402

GS = (0.2, 0.35, 0.5, 0.65, 0.8, 0.9, 0.95)
LOADS = ("moving sink", "random pairs", "white")


def graph(kind, seed, size):
    rng = np.random.default_rng(100 + seed)
    if kind == "lattice":
        net = make_net(size, seed)
        p = np.r_[net.inlet, np.delete(np.arange(net.N), net.inlet)]   # inlet -> 0
        inv = np.argsort(p)
        return net.N, inv[net.edges], net.l
    x = rng.random((size, 2))
    if kind == "delaunay":
        t = Delaunay(x).simplices
        e = np.unique(np.sort(np.r_[t[:, [0, 1]], t[:, [1, 2]], t[:, [0, 2]]], 1), axis=0)
    else:
        e = np.array([(i, j) for i in range(size) for j in range(i)])
    return size, e, np.linalg.norm(x[e[:, 0]] - x[e[:, 1]], axis=1)


def do_check(j):
    n, e, l = graph(j["graph"], j["seed"], j["size"])
    rng = np.random.default_rng(j["seed"])
    k0 = np.exp(0.5 * rng.standard_normal(len(l)))
    k, T, s, G, R, res = B.relax(n, e, l, j["g"], B.loads(j["load"], n, rng), k0, tol=1e-8)
    a = k > 0
    return dict(n=n, E=int(a.sum()), Eall=len(l), res=res, foster=float(T[a].sum() - n + 1),
                T=np.round(T[a], 6).tolist(), s=np.round(s[a], 7).tolist())


def do_death(j):
    g = j["g"]
    n, e, l = graph("lattice", j["seed"], j["size"])
    rng = np.random.default_rng(j["seed"])
    k = np.exp(0.5 * rng.standard_normal(len(l)))
    # fluctuation amplitude lowered geometrically; a step in which a vessel closes
    # is halved until it is 1e-4 of the amplitude, so T is read next to the fold
    amp, step, deaths, down = 30.0, 0.05, [], []
    k, T, s, G, R, res = B.relax(n, e, l, g, B.fluct(n, amp), k, tol=1e-7)
    while amp > 0.05:
        new = amp * (1 - step)
        x, T2, s2, *_, r2 = B.relax(n, e, l, g, B.fluct(n, new), k, tol=1e-7)
        gone = np.where((k > 0) & (x == 0))[0]
        if len(gone) and step > 1e-3:
            step /= 4
            continue
        for i in gone:
            deaths.append((float(amp), float(T[i]), float(s[i]), len(gone),
                           float((k[i] / np.median(k[k > 0])) ** 0.25)))
        k, T, s, amp, step = x, T2, s2, new, min(0.05, step * 2)
        down.append((float(amp), int((k > 0).sum() - n + 1), r2))
        if (k > 0).sum() == n - 1:
            break
    up = []
    for amp in np.geomspace(max(amp, 0.05), 30, 25):
        k, T, s, *_, r2 = B.relax(n, e, l, g, B.fluct(n, amp), k, tol=1e-7)
        up.append((float(amp), int((k > 0).sum() - n + 1), r2))
    return dict(n=n, deaths=deaths, down=down[::3] + down[-1:], up=up)


def do_sprout(j):
    """Closed edge i, parent at rest: the critical size solves
    <dphi0^2>/(l + k R0)^2 = mu gamma k^(gamma-1)."""
    g = j["g"]
    n, e, l = graph("lattice", j["seed"], j["size"])
    rng = np.random.default_rng(j["seed"])
    F = B.fluct(n, j["amp"])
    k, T, s, G, R, res = B.relax(n, e, l, g, F, np.exp(0.5 * rng.standard_normal(len(l))))
    # the parent is taken from a quieter past, then the demand becomes noisier
    F = B.fluct(n, 3 * j["amp"])
    k, T, s, G, R, res = B.relax(n, e, l, g, F, k)
    a = k > 0
    w = g * k[a] ** (g - 1)
    mu = np.sum(l[a] * w * G[a]) / np.sum(l[a] * w * w)
    c = np.where(~a)[0]
    x = np.geomspace(1e-8, 1e3, 4000)[:, None] * np.median(k[a])
    f = G[c] / (1 + x * R[c] / l[c]) ** 2 - mu * g * x ** (g - 1)
    ok = (f > 0).any(0)
    rows = []
    med = np.median(k[a])
    for i in rng.permutation(np.where(ok)[0])[:6]:
        h = np.argmax(f[:, i] > 0)
        lo, hi = x[h - 1, 0], x[h, 0]
        for _ in range(60):
            m = np.sqrt(lo * hi)
            if G[c[i]] / (1 + m * R[c[i]] / l[c[i]]) ** 2 > mu * g * m ** (g - 1):
                hi = m
            else:
                lo = m
        ed = c[i]
        for q in (0.5, 0.8, 0.9, 0.95, 1.05, 1.1, 1.25, 2.0):
            y = k.copy()
            y[ed] = q * hi
            z = B.relax(n, e, l, g, F, y, watch=(ed, max(3, 1.5 * q) * hi))[0]
            rows.append((int(ed), float((hi / med) ** 0.25), q, float(z[ed] / hi)))
    return dict(res=res, closed=len(c), openable=int(ok.sum()), rows=rows)


def do_rescue(j):
    """Local signal S = A Gm (kappa / km)^-eta added to shear, from a dense start."""
    g, eta = j["g"], j["eta"]
    n, e, l = graph("lattice", j["seed"], j["size"])
    rng = np.random.default_rng(j["seed"])
    F = B.fluct(n, 3)
    k0 = np.exp(0.5 * rng.standard_normal(len(l)))
    k, T, s, G, R, res = B.relax(n, e, l, g, F, k0)
    a = k > 0
    sig = j["A"] * np.median(G[a]) * np.median(k[a]) ** eta
    x, *_, res = B.relax(n, e, l, g, F, k0, tol=1e-7, sig=sig, eta=eta)
    T, s, phi, m = B.margin(n, e, l, g, x, F, sig, eta)
    return dict(n=n, E0=int(a.sum()), E=int((x > 0).sum()), res=res, T=np.round(T, 6).tolist(),
                s=np.round(s, 7).tolist(), phi=np.round(phi, 6).tolist(), mmin=float(m.min()))


def do_sat(j):
    """Signal S0 / (1 + (kappa/ks)^h): bounded in a closing vessel."""
    g = j["g"]
    n, e, l = graph("lattice", j["seed"], j["size"])
    rng = np.random.default_rng(j["seed"])
    F = B.fluct(n, 3)
    k0 = np.exp(0.5 * rng.standard_normal(len(l)))
    k, T, s, G, R, res = B.relax(n, e, l, g, F, k0)
    a = k > 0
    sig, ks = j["A"] * np.median(G[a]), j["ks"] * np.median(k[a])
    x, *_, res = B.relax(n, e, l, g, F, k0, tol=1e-7, sig=sig, eta=j["h"], ks=ks)
    T, s, phi, m = B.margin(n, e, l, g, x, F, sig, j["h"], ks)
    et = B.signal(x[x > 0], sig, j["h"], ks)[1]
    return dict(n=n, E0=int(a.sum()), E=int((x > 0).sum()), res=res, T=np.round(T, 6).tolist(),
                s=np.round(s, 7).tolist(), phi=np.round(phi, 6).tolist(),
                eta=np.round(et, 6).tolist(), mmin=float(m.min()))


DO = dict(check=do_check, death=do_death, sprout=do_sprout, rescue=do_rescue, sat=do_sat)


def jobs(reps):
    J = []
    for s in range(reps):
        for g in GS:
            for ld in LOADS:
                J.append(dict(fam="check", graph="lattice", size=8, seed=s, g=g, load=ld))
                J.append(dict(fam="check", graph="delaunay", size=80, seed=s, g=g, load=ld))
                J.append(dict(fam="check", graph="complete", size=24, seed=s, g=g, load=ld))
        J += [dict(fam="death", size=6, seed=s, g=g) for g in (0.35, 0.5, 0.65, 0.8)]
        J += [dict(fam="sprout", size=8, seed=s, g=g, amp=3) for g in (0.35, 0.5, 0.65, 0.8)]
        J += [dict(fam="rescue", size=8, seed=s, g=g, eta=h, A=A) for g in (0.35, 0.5, 0.65, 0.8)
              for h in (0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 1, 1.5) for A in (0.3, 1, 3)]
        J += [dict(fam="sat", size=8, seed=s, g=g, h=h, A=A, ks=q) for g in (0.35, 0.5, 0.65, 0.8)
              for h in (1, 2) for A in (1, 10) for q in (0.001, 0.003, 0.01, 0.03, 0.1, 0.3, 1, 3)]
    return J


def run(j):
    t = time.time()
    try:
        out = DO[j["fam"]](j)
    except Exception as ex:
        out = dict(error=repr(ex))
    return dict(job=j, sec=round(time.time() - t, 2), **out)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--procs", type=int, default=2)
    p.add_argument("--reps", type=int, default=12)
    p.add_argument("--only", nargs="*")
    p.add_argument("--out", default="results/bound")
    a = p.parse_args()
    os.makedirs(a.out, exist_ok=True)
    f = os.path.join(a.out, "runs.jsonl")
    done = set()
    if os.path.exists(f):
        for x in open(f):
            r = json.loads(x)
            if "error" not in r:
                done.add(json.dumps(r["job"], sort_keys=True))
    J = [j for j in jobs(a.reps) if (not a.only or j["fam"] in a.only)
         and json.dumps(j, sort_keys=True) not in done]
    print(len(J), "jobs", flush=True)
    t0 = time.time()
    with mp.Pool(a.procs) as P, open(f, "a") as fh:
        for i, r in enumerate(P.imap_unordered(run, J), 1):
            fh.write(json.dumps(r) + "\n")
            fh.flush()
            if i % 50 == 0 or i == len(J):
                print("%d/%d %.1f min" % (i, len(J), (time.time() - t0) / 60), flush=True)
