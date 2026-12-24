#!/usr/bin/env python3
"""
bypass_test.py: which vessels of a network lie below the bypass limit.

    python3 src/bypass_test.py network.csv [--alpha 0.5] [--out result.csv]

network.csv has a header with the columns  from, to, diameter, length  (any units, one
row per vessel). A network.dat file of T. W. Secomb is read too; its segments are first
merged into unbranched vessels, which --merge also does for a csv. For each vessel:

    T    share of a unit current between its two ends that goes through it
    rho  its resistance divided by the resistance of its bypass, 1/T - 1
    below = 1  if T < (1 - alpha)/2: shear stress alone cannot hold it at steady state

alpha is the cost exponent: 0.5 for a cost proportional to blood volume (rho > 3),
0.25 for wall surface (rho > 5/3). Resistances use the in vivo viscosity law when
--viscosity is given (diameters in micron).
"""
import argparse
import csv
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from real_networks import participation, read_network, vessels, viscosity      # noqa: E402


def bypass_test(a, b, d, l, alpha=0.5, visc=False, merge=False):
    """Arrays (from, to, diameter, length) -> T, rho, below for every input segment."""
    a, b, d, l = np.asarray(a), np.asarray(b), np.asarray(d, float), np.asarray(l, float)
    if merge:
        A, B, R, mem = vessels(a, b, d, l, visc=visc, members=True)
        T = np.full(len(d), np.nan)                      # nan: closed ring or zero length
        for q, m in zip(participation(A, B, R)[0], mem):
            T[m] = q
    else:
        T = participation(a, b, l * (viscosity(np.maximum(d, 2.5)) if visc else 1.0) / d ** 4)[0]
    return T, np.maximum(1 / T - 1, 0), T < (1 - alpha) / 2 - 1e-12


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("network")
    p.add_argument("--alpha", type=float, default=0.5)
    p.add_argument("--viscosity", action="store_true")
    p.add_argument("--merge", action="store_true")
    p.add_argument("--out")
    q = p.parse_args()
    if q.network.endswith(".dat"):
        a, b, d, l = read_network(q.network)[:4]
    else:
        r = list(csv.DictReader(open(q.network)))
        a, b = [np.array([x[c].strip() for x in r]) for c in ("from", "to")]
        d, l = [np.array([float(x[c]) for x in r]) for c in ("diameter", "length")]
    T, rho, low = bypass_test(a, b, d, l, q.alpha, q.viscosity, q.merge or q.network.endswith(".dat"))
    f = open(q.out, "w") if q.out else sys.stdout
    f.write("from,to,diameter,length,T,rho,below\n")
    for z in zip(a, b, d, l, T, rho, low):
        f.write("%s,%s,%g,%g,%.5f,%.4g,%d\n" % z)
    print("%d segments, %d below the bypass limit T = %.3f" % (len(T), low.sum(), (1 - q.alpha) / 2), file=sys.stderr)
