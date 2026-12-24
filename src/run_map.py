#!/usr/bin/env python3
"""Coordinates and loop participation of two measured networks, for the maps.
    python3 src/run_map.py ~/data results/bound/maps.json"""
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from real_networks import participation, read_network, vessels

out = {}
for name, f in (("Rat mesentery", "secomb/NetFlowV2/network.dat"),
                ("Tumor FaDu", "GreensV4/Tumor_FaDu1012/network.dat")):
    u, v, d, ln, pos = read_network(os.path.join(sys.argv[1], f), coords=True)
    a, b, R, mem = vessels(u, v, d, ln, members=True)
    T = participation(a, b, R)[0]
    out[name] = [dict(xy=[pos[u[e]][:3].tolist() + pos[v[e]][:3].tolist() for e in m],
                      d=[float(d[e]) for e in m], T=float(t)) for m, t in zip(mem, T)]
    print(name, len(T), int((T < 0.25).sum()), "extent", np.ptp(np.array(list(pos.values())), 0))
json.dump(out, open(sys.argv[2], "w"))
