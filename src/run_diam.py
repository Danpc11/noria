#!/usr/bin/env python3
"""Would the diameter alone identify the vessels beyond the bypass limit?

    python3 src/run_diam.py results/bound/real.json results/bound/reanimate.json results/bound/diam.json
"""
import json
import sys

import numpy as np
from scipy.stats import rankdata

N = json.load(open(sys.argv[1]))
W = json.load(open(sys.argv[2]))
N.append(dict(name="Whole tumor", T=W["T"], d=W["d"]))
out = []
for r in N:
    T, d = np.array(r["T"]), np.array(r["d"])
    lo = T < 0.25
    if lo.sum() < 3:
        continue
    q = d <= np.percentile(d, 25)
    out.append(dict(name=r["name"], n=len(T), below=int(lo.sum()),
                    auc=float((rankdata(-d)[lo].sum() - lo.sum() * (lo.sum() + 1) / 2) / (lo.sum() * (~lo).sum())),
                    thin_quartile_below=float(T[q].min() * 0 + (T[q] < 0.25).mean()),
                    below_not_thin=float((~q[lo]).mean())))
    print("%-16s n %5d below %4d  AUC(-d) %.3f  thinnest quartile beyond the limit %4.1f%%  beyond the limit and not thin %4.1f%%"
          % (out[-1]["name"], out[-1]["n"], out[-1]["below"], out[-1]["auc"],
             100 * out[-1]["thin_quartile_below"], 100 * out[-1]["below_not_thin"]))
json.dump(out, open(sys.argv[3], "w"))
