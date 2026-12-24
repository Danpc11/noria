#!/usr/bin/env python3
"""Loop participation in measured microvascular networks against the bound.

    python3 src/run_real.py --data ~/data --out results/bound/real.json

--data holds clones of github.com/secomb/{NetFlowV2,FlowEstimateV1} (in secomb/),
GreensTD19_GPU and GreensV4. Cutting a network out of the tissue can only raise T
(Rayleigh), so the vessels below the bound are counted from below.
"""
import argparse
import json
import os
import sys

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
import numpy as np                                                       # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from real_networks import participation, read_network, vessels           # noqa: E402

NETS = [("Rat mesentery", "secomb/NetFlowV2/network.dat"),
        ("Mouse cortex", "secomb/FlowEstimateV1/Network.dat"),
        ("Coronary", "secomb/FlowEstimateV1/Current/Network.dat"),
        ("Cremaster", "GreensTD19_GPU/CremasterWashout/Network.dat"),
        ("Rat cortex", "GreensV4/Brain/network.dat"),
        ("Tumour FaDu", "GreensV4/Tumor_FaDu1012/network.dat"),
        ("Tumour R3230Ac", "GreensV4/Tumor1998/network.dat")]

p = argparse.ArgumentParser(description=__doc__)
p.add_argument("--data", required=True)
p.add_argument("--out", required=True)
p.add_argument("--nboot", type=int, default=200)
A = p.parse_args()
rng = np.random.default_rng(1)
out = []
for name, f in NETS:
    u, v, d, ln, hd = read_network(os.path.join(A.data, f))
    a, b, R, le, dm = vessels(u, v, d, ln)
    T, n, c = participation(a, b, R)
    lp = T < 1 - 1e-6
    T0 = participation(a, b, vessels(u, v, d, ln, visc=False)[2])[0]
    big = len(a) > 2000
    nb = A.nboot // 5 if big else A.nboot
    fr = lambda t: float((t[lp] < 0.25).mean())
    err = {}
    for sd in (0.1, 0.2):                      # independent error of each diameter
        x = [fr(participation(a, b, vessels(u, v, d * np.exp(sd * rng.standard_normal(len(d))),
                                            ln)[2])[0]) for _ in range(nb)]
        err[str(sd)] = np.percentile(x, [2.5, 50, 97.5]).tolist()
    # null: conductance per length permuted among the vessels that lie in loops
    k = R / le
    i = np.where(lp)[0]
    nul, nT = [], []
    for _ in range(nb):
        q = k.copy()
        q[i] = k[rng.permutation(i)]
        t = participation(a, b, q * le)[0]
        nul.append(fr(t))
        nT.append(np.sort(t[lp]))
    nul = np.array(nul)
    o = fr(T)
    P = 2 * min((1 + (nul <= o).sum()), (1 + (nul >= o).sum())) / (nb + 1)
    r = dict(name=name, segments=len(d), vessels=len(a), nodes=n, comps=c, loops=len(a) - n + c,
             inloop=int(lp.sum()), frac=o, frac_poiseuille=fr(T0), below=int((T[lp] < 0.25).sum()),
             below_g0=float((T[lp] < 0.5).mean()), Tmin=float(T.min()), err=err,
             null=np.percentile(nul, [2.5, 50, 97.5]).tolist(), P=min(1, P), nnull=nb,
             T=np.round(T[lp], 5).tolist(), d=np.round(dm[lp], 3).tolist(),
             l=np.round(le[lp], 2).tolist(), Tnull=np.round(np.mean(nT, 0), 5).tolist())
    out.append(r)
    lo = T[lp] < 0.25
    print("%-15s ves %4d loops %4d in-loop %4d  T<1/4: %3d = %.3f (Pois. %.3f)  err10%% %s err20%% %s"
          "  null %s P=%.3f  Tmin %.4f  median d low/other %.1f/%.1f l %.0f/%.0f" %
          (name, len(a), r["loops"], lp.sum(), r["below"], o, r["frac_poiseuille"],
           np.round(err["0.1"], 3), np.round(err["0.2"], 3), np.round(r["null"], 3), r["P"], r["Tmin"],
           np.median(dm[lp][lo]) if lo.any() else np.nan, np.median(dm[lp][~lo]),
           np.median(le[lp][lo]) if lo.any() else np.nan, np.median(le[lp][~lo])), flush=True)
json.dump(out, open(A.out, "w"))
