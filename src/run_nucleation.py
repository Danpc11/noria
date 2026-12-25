#!/usr/bin/env python3
"""
Campaign behind the nucleation article. One JSON line per job, resumable.

    python3 src/run_nucleation.py --procs 2 --out results/nucleation
    python3 src/run_nucleation.py --procs 50 --reps 48 --out results/nucleation   # cluster

Families
  scan   closed-edge viability versus tumour consumption c and signal gain Lam,
         on the frozen network (signal just switched on) and on the adapted one
  uni    a spatially uniform signal: which closed edges it helps or harms
  fate   single edges seeded below and above the predicted critical calibre,
         integrated with the unscaled law
  time   five sprouts seeded when the signal is switched on (early) or after the
         network has adapted to it (late), under three choice rules
  size   scan at one operating point for larger lattices
  graph  scan with the graph Laplacian instead of finite elements
  mult   scan with a signal that multiplies the shear term instead of adding to it
  convex scan with gamma = 1.2, where the marginal cost of a new vessel vanishes
"""
import argparse
import itertools
import json
import os
import sys
import time

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
           "VECLIB_MAXIMUM_THREADS"):
    os.environ.setdefault(_v, "1")
import multiprocessing as mp            # noqa: E402

import numpy as np                      # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from nucleation import Model, healthy, make_net      # noqa: E402

CS = (1, 1.5, 2, 4, 8, 16)
_cache = {}


def base(g, seed, nx, tissue):
    key = (g, seed, nx, tissue)
    if key not in _cache:
        _cache.clear()
        net = make_net(nx, seed)
        k0, res, _ = healthy(net, g, seed, tissue=tissue)
        H = Model(net, g, tissue=tissue)
        st = H.state(k0)
        _cache[key] = (net, k0, res, 0.9 * float(st["O"].min()),
                       float(np.median(st["G"][k0 > 0])))
    return _cache[key]


def prep(j):
    g, seed, nx, tissue = j["g"], j["seed"], j.get("nx", 12), j.get("tissue", "fem")
    net, k0, res, Ost, dbar = base(g, seed, nx, tissue)
    M = Model(net, g, lam=j.get("Lam", 0) * dbar / Ost, Ostar=Ost,
              cons=j.get("c", 1), tissue=tissue, coupling=j.get("cpl", "add"))
    if j.get('cpl') == 'mult':
        M.lam = j.get('Lam', 0) / Ost
    M.med0 = float(np.median(k0[k0 > 0]))
    return M, k0, res, Ost, dbar


def hyp(M, st):
    """Hypoxic fraction and mean relative oxygen deficit of tumour nodes."""
    h = st["h"][M.tum]
    return float((h > 0).mean()), float(h.mean() / M.Ostar)


KS = (0.05, 0.1, 0.2, 0.5, 1.0)           # trial calibres / healthy median


def view(M, k):
    st = M.state(k)
    cl = M.closed(k, st)
    kc, kst = M.barrier(cl)
    e = cl["e"]
    tum = M.tum[M.u[e]] & M.tum[M.v[e]]
    a = k > 0
    f, d = hyp(M, st)
    share = M.l[a] * k[a] ** M.gamma / M.V0
    fpos = [float((M.f_theory(cl, x * M.med0)[tum] > 0).mean()) if tum.any() else None
            for x in KS]
    return dict(open=int(a.sum()), closed=len(e), closed_tum=int(tum.sum()),
                kc_tum=[None if not np.isfinite(x) else float("%.4g" % x)
                        for x in kc[tum] / M.med0],
                stable_tum=int(np.isfinite(kst[tum]).sum()), fpos=fpos,
                kc_all_min=float(np.nanmin(kc) / M.med0) if np.isfinite(kc).any() else None,
                mu=cl["mu0"], hyp=f, deficit=d, share=float(share.max()),
                neff=float(1 / np.sum(share ** 2)),
                D=float(np.sum(M.l * k * st["G"]))), st, cl, kc, kst


def do_scan(j):
    M, k0, res0, *_ = prep(j)
    fr = view(M, k0)[0]
    k1, res, n = M.rest(k0)
    ad = view(M, k1)[0]
    ad.update(res=res, cfl=M.cfl_used, died=int(((k0 > 0) & (k1 == 0)).sum()),
              born=int(((k0 == 0) & (k1 > 0)).sum()))
    return dict(res0=res0, frozen=fr, adapted=ad)


def do_uni(j):
    """Sign of the change of f on closed edges when lam*m0 is the same everywhere."""
    M, k0, res0, Ost, dbar = prep(j)
    st = M.state(k0)
    a = k0 > 0
    g = M.gamma
    w = g * k0[a] ** (g - 1)
    A, B = np.sum(M.l[a] * w), np.sum(M.l[a] * w * w)
    kstar = float((B / A / g) ** (1 / (g - 1))) if g != 1 else None
    med = float(np.median(k0[a]))
    cl = M.closed(k0, st)
    out = []
    # a closed edge where there is one, else (convex cost) the thinnest edge
    e = int(cl["e"][np.argmax(cl["G0"])]) if len(cl["e"]) else int(np.argmin(k0))
    for x in np.geomspace(1e-2, 30, 25):
        ks = x * med
        k = k0.copy()
        k[e] = ks
        s = M.state(k)
        df = []
        for U in (0.0, dbar):
            d = s["G"] + U
            df.append(d[e] - M.mu(k, d) * g * ks ** (g - 1))
        out.append((float(x), float((df[1] - df[0]) / dbar)))
    return dict(kstar=kstar / med, rows=out)


def do_fate(j):
    M, k0, *_ = prep(j)
    kp, res, _ = M.rest(k0, tol=1e-9, max_steps=12000)
    if res > 1e-7:
        return dict(res=res, rows=[])
    st = M.state(kp)
    cl = M.closed(kp, st)
    kc, S = M.barrier(cl)
    v = np.where(kc < M.med0)[0]
    rng = np.random.default_rng(j["seed"])
    pick = rng.choice(v, min(4, len(v)), replace=False) if len(v) else []
    rows = []
    for i in pick:
        e = int(cl["e"][i])
        for q in (0.5, 0.8, 0.9, 0.97, 1.03, 1.1, 1.25, 2.0):
            ks = kp.copy()
            ks[e] = q * kc[i]
            kk, T, n = M.integrate(ks, max_steps=20000,
                                   watch=lambda t, k: k[e] == 0 or
                                   k[e] > max(3.0, 1.5 * q) * kc[i])
            x = float(kk[e] / kc[i])
            rows.append(dict(e=e, stable=bool(np.isfinite(S[i])), kc=float(kc[i] / M.med0), q=q,
                             end=x, fate=0 if x == 0 else (1 if x > q else -1)))
    return dict(res=res, rows=rows)


def do_time(j):
    M, k0, *_ = prep(j)
    ad, res_ad, _ = M.rest(k0)
    ref = view(M, ad)[0]
    start = k0 if j["when"] == "early" else ad
    v, st, cl, kc, _ = view(M, start)
    e = cl["e"]
    tum = np.where(M.tum[M.u[e]] & M.tum[M.v[e]])[0]
    rng = np.random.default_rng(7000 + j["seed"])
    score = dict(signal=cl["m"], best=-np.where(np.isfinite(kc), kc, np.inf), random=rng.random(len(e)))[j["rule"]]
    pick = e[tum[np.argsort(score[tum])[::-1][:5]]]
    k = start.copy()
    med = M.med0
    k[pick] = j["ks"] * med
    k, res, _ = M.rest(k)
    fin = view(M, k)[0]
    return dict(n=len(pick), took=int((k[pick] > 0).sum()),
                size=[round(float(x / med), 4) for x in k[pick]], res=res,
                res_ad=res_ad, D=fin["D"], share=fin["share"], share_ref=ref["share"], hyp=fin["hyp"], deficit=fin["deficit"],
                D_ref=ref["D"], hyp_ref=ref["hyp"], deficit_ref=ref["deficit"])


DO = dict(scan=do_scan, size=do_scan, graph=do_scan, mult=do_scan, convex=do_scan, uni=do_uni, fate=do_fate,
          time=do_time)


LS = (0.1, 0.3, 1, 3, 10)


def jobs(reps, sizes):
    J = []
    for s in range(reps):                    # whole replicates finish in order
        for g in (0.5, 0.8):
            J += [dict(fam="scan", g=g, seed=s, c=c, Lam=L) for L in LS for c in CS]
            J.append(dict(fam="uni", g=g, seed=s))
            J += [dict(fam="fate", g=g, seed=s, c=4, Lam=L) for L in (0, 0.3, 1)]
            J += [dict(fam="time", g=g, seed=s, c=4, Lam=L, when=w, rule=r, ks=x)
                  for L in (0.3, 1, 3) for w in ("early", "late")
                  for r in ("signal", "random") for x in (0.1, 0.5)]
            J += [dict(fam="mult", g=g, seed=s, c=4, Lam=L, cpl="mult") for L in LS]
        J += [dict(fam="convex", g=1.2, seed=s, c=4, Lam=L) for L in LS]
        J.append(dict(fam="uni", g=1.2, seed=s))
        J += [dict(fam="graph", g=0.8, seed=s, c=4, Lam=L, tissue="graph") for L in LS]
    for nx in sizes:
        J += [dict(fam="size", g=0.8, seed=s, c=4, Lam=L, nx=nx)
              for s in range(min(reps, 6)) for L in (0.3, 1, 3)]
    return J


def run(j):
    t = time.time()
    try:
        out = DO[j["fam"]](j)
    except Exception as ex:                      # recorded, never silent
        out = dict(error=repr(ex))
    return dict(job=j, sec=round(time.time() - t, 2), **out)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--procs", type=int, default=2)
    p.add_argument("--reps", type=int, default=12)
    p.add_argument("--sizes", type=int, nargs="*", default=[16, 20])
    p.add_argument("--only", nargs="*", default=None)
    p.add_argument("--out", default="results/nucleation")
    a = p.parse_args()
    os.makedirs(a.out, exist_ok=True)
    f = os.path.join(a.out, "campaign.jsonl")
    done = set()
    if os.path.exists(f):
        for line in open(f):
            try:
                r = json.loads(line)
                if "error" not in r:
                    done.add(json.dumps(r["job"], sort_keys=True))
            except ValueError:
                pass
    J = [j for j in jobs(a.reps, a.sizes) if (a.only is None or j["fam"] in a.only)
         and json.dumps(j, sort_keys=True) not in done]
    print(len(J), "jobs to run,", len(done), "done", flush=True)
    t0 = time.time()
    with mp.Pool(a.procs) as P, open(f, "a") as fh:
        for i, r in enumerate(P.imap(run, J, chunksize=4), 1):
            fh.write(json.dumps(r) + "\n")
            fh.flush()
            if i % 50 == 0 or i == len(J):
                print("%d/%d  %.1f min" % (i, len(J), (time.time() - t0) / 60), flush=True)
