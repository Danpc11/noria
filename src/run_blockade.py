#!/usr/bin/env python3
"""Loops per vessel in two published sets of tumors treated against the VEGF pathway.

    python3 src/run_blockade.py --data ~/data/TDA-Tumour-Vasculature --out results/bound/blockade.json

--data is a clone of github.com/stolzbernadette/TDA-Tumour-Vasculature (Stolz et al. 2022).
MC38: the same tumors on days 0 to 4, control or DC101 (antibody against VEGFR2).
KPL-4: one tumor per point, control or bevacizumab (Dobosz et al. 2014).
"""
import argparse
import csv
import itertools
import json
import os

import numpy as np

p = argparse.ArgumentParser(description=__doc__)
p.add_argument("--data", required=True)
p.add_argument("--out", required=True)
q = p.parse_args()
D = os.path.join(q.data, "5_Statistical Analysis of Results")
f = lambda x: np.nan if x in ("NA", "") else float(x)


def exact(a, b):
    """Two-sided exact Mann-Whitney test without ties."""
    z = np.r_[a, b]
    r = np.argsort(np.argsort(z)) + 1
    m = len(a) * (len(z) + 1) / 2
    o = abs(r[:len(a)].sum() - m)
    return float(np.mean([abs(sum(c) - m) >= o - 1e-9 for c in itertools.combinations(r, len(a))]))


S = {}
for r in csv.DictReader(open(os.path.join(D, "MC38Data.csv"))):
    if r["Category"] in ("Control", "DC101"):
        S.setdefault((r["Category"], r["Name"]), []).append(
            (int(r["Day"]), f(r["NrOfLoops"]) / f(r["NrOfSegments(Russ)"]), f(r["NrOfSegments(Russ)"])))
mc = []
for (g, n), z in S.items():
    z = [x for x in sorted(z) if np.isfinite(x[1])]
    mc.append(dict(group=g, name=n, day=[x[0] for x in z], loops_per_vessel=[x[1] for x in z], vessels=[x[2] for x in z]))
sel = lambda fn, g: np.array([fn(r) for r in mc if r["group"] == g])
P = {}
for name, key in (("loops_per_vessel", "loops_per_vessel"), ("vessels", "vessels")):
    for t, fn in (("ratio", lambda r: r[key][-1] / r[key][0]), ("first", lambda r: r[key][0]), ("last", lambda r: r[key][-1])):
        a, b = sel(fn, "Control"), sel(fn, "DC101")
        P[name + "_" + t] = exact(a, b)
        print("MC38 %s %s: control %s DC101 %s P = %.4f" % (name, t, np.round(np.sort(a), 3), np.round(np.sort(b), 3), P[name + "_" + t]))
kp = [dict(day=int(r["Day"]), treated=int(r["Category"] == "Treated"), loops_per_vessel=f(r["NrOfLoops"]) / f(r["NrOfSegments(Russ)"]))
      for r in csv.DictReader(open(os.path.join(D, "RocheDataForR.csv"))) if r["NrOfLoops"] != "NA"]
d, t, y = [np.array([r[k] for r in kp]) for k in ("day", "treated", "loops_per_vessel")]
Pd = {}
for k in (1, 3, 7, 14):
    Pd[str(k)] = "%.2g" % exact(y[(d == k) & (t == 1)], y[(d == k) & (t == 0)])
rng, N = np.random.default_rng(1), 200000
stat = lambda t: sum(y[(d == k) & (t == 1)].mean() - y[(d == k) & (t == 0)].mean() for k in (1, 3, 7, 14))
o, c = abs(stat(t)), 0
for _ in range(N):
    u = t.copy()
    for k in (1, 3, 7, 14):
        i = np.where(d == k)[0]
        u[i] = t[rng.permutation(i)]
    c += abs(stat(u)) >= o - 1e-12
print("KPL-4 per day", Pd, "all days, permutation within day: P =", (c + 1) / (N + 1), "n", (t == 0).sum(), (t == 1).sum())
json.dump(dict(mc38=mc, mc38_P=P["loops_per_vessel_ratio"], mc38_tests=P, kpl4=kp, kpl4_P=Pd, kpl4_P_all=(c + 1) / (N + 1)), open(q.out, "w"))
