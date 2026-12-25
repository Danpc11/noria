#!/usr/bin/env python3
"""
collect.py - joins the per-experiment tables into results/summary.tsv.

    python3 src/collect.py --out results

It adds two derived columns that it is useful to have rebased:

  D_ratio   dissipation of the cell divided by that of the HEALTHY state of the same
            (nx, b, seed). It is the analogue of the excess dissipation.
  usable    1 only if the row converged (trustworthy) AND the state is not
            on the boundary of the hypoxic set (hyp_margin > 1e-6). Rows
            with usable = 0 must NOT enter any figure or conclusion:
            away from the fixed point the tangent restriction is not legitimate and Theta
            has no content (docs/FORMALISM.md section 2).
"""
import argparse
import os


def read_tsv(p):
    with open(p) as fh:
        head = fh.readline().rstrip("\n").split("\t")
        return [dict(zip(head, ln.rstrip("\n").split("\t"))) for ln in fh if ln.strip()]


def f(x, d=float("nan")):
    try:
        return float(x)
    except (TypeError, ValueError):
        return d


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="results")
    a = ap.parse_args()

    refs = {}
    rp = os.path.join(a.out, "ref.tsv")
    if os.path.exists(rp):
        for r in read_tsv(rp):
            refs[(r.get("nx"), r.get("b"), r.get("domain_seed"))] = r

    rows = []
    for fn in sorted(os.listdir(a.out)):
        if not fn.endswith(".tsv") or fn in ("summary.tsv", "checks.tsv"):
            continue
        for r in read_tsv(os.path.join(a.out, fn)):
            r.setdefault("exp", fn[:-4])
            key = (r.get("nx"), r.get("b"), r.get("domain_seed"))
            Dref = f(refs.get(key, {}).get("D"))
            r["D_ratio"] = (f(r.get("D")) / Dref) if Dref == Dref and Dref else ""
            tw = f(r.get("trustworthy"), 0.0) == 1.0
            hm = f(r.get("hyp_margin"), 1.0)
            r["usable"] = int(tw and hm > 1e-6)
            rows.append(r)

    if not rows:
        print("nothing to join in %s" % a.out)
        return
    cols = []
    for r in rows:
        for c in r:
            if c not in cols:
                cols.append(c)
    first = ["exp", "nx", "N", "b", "O_frac", "lam", "domain_seed", "usable",
             "trustworthy", "kkt"]
    cols = [c for c in first if c in cols] + [c for c in cols if c not in first]
    p = os.path.join(a.out, "summary.tsv")
    with open(p, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(str(r.get(c, "")) for c in cols) + "\n")
    nu = sum(int(r["usable"]) for r in rows)
    print("%d filas (%d utilizables) -> %s" % (len(rows), nu, p))


if __name__ == "__main__":
    main()
