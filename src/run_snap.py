#!/usr/bin/env python3
"""Networks drawn in the diagrams: loss of loops, and the example of the workflow.
    python3 src/run_snap.py results/bound/snaps.json"""
import json
import os
import sys

import numpy as np
from scipy.spatial import Delaunay

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import bound as B
from nucleation import make_net

out = {}
net = make_net(6, 2)                                    # one of the networks of the loss runs
p = np.r_[net.inlet, np.delete(np.arange(net.N), net.inlet)]
e, l, n, g = np.argsort(p)[net.edges], net.l, net.N, 0.5
pos = np.array(net.X if hasattr(net, "X") else net.pos)[p]
k = np.exp(0.5 * np.random.default_rng(2).standard_normal(len(l)))
amps = np.r_[np.geomspace(30, 0.5, 90), np.geomspace(0.5, 30, 40)]
snap = []
for i, a in enumerate(amps):
    k, T, s, *_ = B.relax(n, e, l, g, B.fluct(n, a), k, tol=1e-7)
    if i in (0, 45, 89, 129):
        snap.append(dict(a=float(a), k=k.tolist(), loops=int((k > 0).sum() - n + 1)))
        print("a = %.2f loops %d" % (a, snap[-1]["loops"]))
out["loss"] = dict(pos=pos.tolist(), edges=e.tolist(), snaps=snap)
json.dump(out, open(sys.argv[1], "w"))
