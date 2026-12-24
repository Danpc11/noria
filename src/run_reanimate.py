#!/usr/bin/env python3
"""Bypass limit in the tumor network of the REANIMATE project (OSF ZH9EU, spatialGraph_RIN.am).

    python3 src/run_reanimate.py spatialGraph_RIN.am results/bound/reanimate.json [results/bound/reanimate_map.npz]

18 093 nodes and 26 118 vessels traced by optical tomography with voxels of 10.5 micron.
Controls: diameter error, diameters exchanged at random, small loops that the tracing
can create, and viscosity.
"""
import json
import multiprocessing as mp
import os
import re
import sys

import numpy as np
from scipy.sparse import coo_matrix, csc_matrix
from scipy.sparse.csgraph import connected_components
from scipy.sparse.linalg import splu

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from real_networks import viscosity                                # noqa: E402

VOX = 10.5


def read_am(p):
    """Amira spatial graph in ASCII -> dict of arrays."""
    L = open(p).read().replace("\r", "").split("\n")
    n, defs, out = {}, {}, {}
    for i, x in enumerate(L):
        m = re.match(r"define (\w+) (\d+)", x.strip())
        if m:
            n[m[1]] = int(m[2])
        m = re.match(r"(\w+) \{ (\w+)(?:\[(\d+)\])? (\w+) \} @(\d+)", x.strip())
        if m:
            defs[m[5]] = (m[4], n[m[1]], int(m[3] or 1))
        m = re.match(r"^@(\d+)\s*$", x)
        if m:
            q, N, k = defs[m[1]]
            out[q] = np.array(" ".join(L[i + 1:i + 1 + N]).split(), float).reshape(N, k).squeeze()
    return out


def particip(a, b, R):
    """T = C R_eff with a sparse factorization; nan for closed rings."""
    T = np.full(len(a), np.nan)
    ok = a != b
    ids, inv = np.unique(np.r_[a[ok], b[ok]], return_inverse=True)
    n, m = len(ids), ok.sum()
    u, v, C = inv[:m], inv[m:], 1 / R[ok]
    C = C / np.median(C)
    nc, lab = connected_components(coo_matrix((C, (u, v)), (n, n)), directed=False)
    g = np.zeros(n)                                     # one grounded node per component
    g[np.unique(lab, return_index=True)[1]] = 1
    L = csc_matrix((np.r_[C, C, -C, -C, g], (np.r_[u, v, u, v, np.arange(n)], np.r_[u, v, v, u, np.arange(n)])), (n, n))
    F = splu(L, permc_spec="MMD_AT_PLUS_A", options=dict(SymmetricMode=True), diag_pivot_thresh=0.0)
    t = np.empty(m)
    for i in range(0, m, 256):
        j = np.arange(i, min(i + 256, m))
        B = np.zeros((n, len(j)))
        B[u[j], j - i], B[v[j], j - i] = 1, -1
        X = F.solve(B)
        t[j] = C[j] * (X[u[j], j - i] - X[v[j], j - i])
    T[ok] = t
    return T


if __name__ == "__main__":
    d = read_am(sys.argv[1])
    e, npt = d["EdgeConnectivity"].astype(int), d["NumEdgePoints"].astype(int)
    P, r = d["EdgePointCoordinates"], d["Radii"]
    own = np.repeat(np.arange(len(npt)), npt)
    s = np.r_[np.linalg.norm(np.diff(P, axis=0), axis=1), 0]
    s[np.r_[own[1:] != own[:-1], True]] = 0             # length of the step that starts at each point
    nx = np.minimum(np.arange(len(r)) + 1, len(r) - 1)
    ln = np.bincount(own, s)
    a, b, m = e[:, 0], e[:, 1], len(e)

    def res(rad, visc=True):
        D = rad + rad[nx]                               # diameter of each step
        return np.bincount(own, s * (viscosity(np.maximum(D, 2.5)) if visc else 1) / D ** 4)

    R = res(r)
    dm = 2 * np.sqrt(np.bincount(own, s * ((r + r[nx]) / 2) ** 2) / ln)
    T = particip(a, b, R)
    loop = T < 1 - 1e-6
    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    fr = lambda T, w=None, c=0.25: float((T[loop if w is None else w] < c).mean())
    print("vessels", m, "in loops", loop.sum(), "rings", np.isnan(T).sum(), "Foster", np.nansum(T), len(np.unique(e)) - 1)
    out = dict(vessels=m, inloop=int(loop.sum()), below=int((T[loop] < 0.25).sum()), frac=fr(T), frac37=fr(T, None, 0.315),
               frac_surface=fr(T, None, 0.375), Tmin=float(np.nanmin(T)), frac_poiseuille=fr(particip(a, b, res(r, False))),
               nodes=len(d["VertexCoordinates"]))
    print({k: v for k, v in out.items()})
    if len(sys.argv) > 3:                               # traces for the figure, in voxels
        np.savez_compressed(sys.argv[3], xyz=np.round(P / VOX).astype(np.int16), n=npt.astype(np.int16),
                            d=dm.astype(np.float32), T=T.astype(np.float32))
        if os.environ.get("MAP_ONLY"):
            sys.exit()
    # loops that the tracing can create: parallel vessels, vessels shorter than their width, small triangles
    key = np.sort(e, 1)[:, 0] * 10 ** 6 + np.sort(e, 1)[:, 1]
    _, inv, cnt = np.unique(key, return_inverse=True, return_counts=True)
    ctl = {}
    keep = a != b
    # keep one vessel (the most conductive) of each parallel group
    o = np.lexsort((R, inv))
    first = np.zeros(m, bool)
    first[o[np.r_[True, inv[o][1:] != inv[o][:-1]]]] = True
    k1 = keep & first
    for name, k in (("one of each parallel group", k1), ("also without vessels shorter than 2 diameters", k1 & (ln > 2 * dm))):
        aa, bb, RR = a.copy(), b.copy(), R
        if name.startswith("also"):                     # contract the short vessels
            c = k1 & ~k
            lab = connected_components(coo_matrix((np.ones(c.sum()), (a[c], b[c])), (e.max() + 1,) * 2), directed=False)[1]
            aa, bb = lab[a], lab[b]
        t = particip(aa[k], bb[k], RR[k])
        w = t < 1 - 1e-6
        ctl[name] = dict(inloop=int(w.sum()), frac=float((t[w] < 0.25).mean()))
        print(name, ctl[name])
    out["tracing"] = ctl
    print("parallel among the vessels below", float((cnt[inv][loop & (T < 0.25)] > 1).mean()), "all", float((cnt[inv][loop] > 1).mean()))
    w = loop & (dm > 2.5 * VOX)
    out["wide"] = dict(n=int(w.sum()), frac=fr(T, w))
    print("vessels wider than 2.5 voxels", out["wide"])
    i, kk = np.where(loop)[0], ln / R

    def one(job):
        name, seed = job
        g = np.random.default_rng([seed, len(name)])
        if name == "err10":                             # independent error of 10 per cent
            return fr(particip(a, b, res(r * np.exp(0.1 * g.standard_normal(m))[own])))
        if name == "voxel":                             # error of half a voxel in each radius
            return fr(particip(a, b, res(np.maximum(r + g.uniform(-VOX / 2, VOX / 2, m)[own], 2.6))))
        q = kk.copy()                                   # exchange of conductance per length
        q[i] = kk[g.permutation(i)]
        return fr(particip(a, b, ln / q))

    J = [("err10", q) for q in range(10)] + [("voxel", q) for q in range(10)] + [("exchange", q) for q in range(40)]
    with mp.get_context("fork").Pool(int(os.environ.get("PROCS", 2))) as pool:
        y = pool.map(one, J, chunksize=1)
    x = {n: np.percentile([z for z, q in zip(y, J) if q[0] == n], [2.5, 50, 97.5]).tolist() for n in ("err10", "voxel")}
    nul = np.array([z for z, q in zip(y, J) if q[0] == "exchange"])
    P2 = 2 * min((1 + (nul <= out["frac"]).sum()), (1 + (nul >= out["frac"]).sum())) / 41
    print(x, "exchange", np.percentile(nul, [2.5, 50, 97.5]).round(4), nul.min(), nul.max(), "P", min(1, P2))
    out.update(x, null=np.percentile(nul, [2.5, 50, 97.5]).tolist(), P=min(1, P2), nnull=40,
               T=np.round(T[loop], 5).tolist(), d=np.round(dm[loop], 2).tolist())
    from scipy.stats import rankdata
    lo, dd = T[loop] < 0.25, dm[loop]
    q = dd <= np.percentile(dd, 25)
    out["diam"] = dict(auc=float((rankdata(-dd)[lo].sum() - lo.sum() * (lo.sum() + 1) / 2) / (lo.sum() * (~lo).sum())),
                       thin_quartile_below=float((T[loop][q] < 0.25).mean()), below_not_thin=float((~q[lo]).mean()))
    print("diameter alone", out["diam"])
    print("median diameter below/other", np.median(dm[loop & (T < .25)]), np.median(dm[loop & (T >= .25)]))
    json.dump(out, open(sys.argv[2], "w"))
