#!/usr/bin/env python3
"""Does the limit say more than the caliber once sprouts are not all alike?

    python3 src/run_hetero.py --procs 2 --reps 12 --out results/bound/hetero.jsonl

Same campaign as run_tumor.py with one change: a sprout is seeded with a caliber
drawn from a lognormal instead of the single value 0.3 k0 that every sprout had.
With identical seeding, a vessel below the limit is also the thinnest and the one
with the least flow, so the three cannot be told apart (Sec. VI of the paper).
Here they can, and the question is whether T still separates the vessels that
close from those that stay once caliber and flow are free to disagree with it.
"""
import argparse
import json
import multiprocessing as mp
import os
import sys

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np                                                # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import tumor as Z                                                 # noqa: E402

DS = np.geomspace(0.002, 2, 21)
CAP = 2.0


def auc(score, lab):
    """Area under the ROC curve of `score` for the positives `lab`, ties averaged."""
    score = np.asarray(score, float)
    lab = np.asarray(lab, bool)
    if lab.all() or not lab.any():
        return float("nan")
    r = np.empty(len(score))
    order = np.argsort(score, kind="mergesort")
    s = score[order]
    i = 0
    while i < len(s):                       # average the ranks of tied scores
        j = i
        while j + 1 < len(s) and s[j + 1] == s[i]:
            j += 1
        r[order[i:j + 1]] = (i + j) / 2.0 + 1.0
        i = j + 1
    n1 = int(lab.sum())
    n0 = len(lab) - n1
    return float((r[lab].sum() - n1 * (n1 + 1) / 2.0) / (n1 * n0))


def grow(A, D, S0, sigma, rng, rounds=10):
    A.demand(D)
    k, V, n = A.host.copy(), CAP * A.V0, -1
    for q in range(rounds):
        m = (k == 0) & A.te
        if m.any():
            k[m] = 0.3 * A.k0 * np.exp(sigma * rng.standard_normal(int(m.sum())))
        k, G, S, res = A.relax(k, S0 * A.G0, A.price, V=V)
        if q and (k > 0).sum() <= n:
            break
        n = (k > 0).sum()
    return k, G, S, res


def job(j):
    A = Z.Tissue(j["seed"], j["g"])
    rng = np.random.default_rng(10000 + j["seed"])
    g, out = j["g"], []
    for D in DS:
        k, G, S, res = grow(A, D, j["S0"], j["sigma"], rng)
        T, _ = A.T(k)
        o = k > 0
        t = o & A.te
        size = k[t]                                  # conductance, the caliber of a vessel
        flow = (k * np.sqrt(G))[t]
        Tt = T[t]
        low = Tt < (1 - g) / 2
        y, *_ = A.relax(k, 0.0, A.price, V=CAP * A.V0)   # full blockade of the signal
        shut = (y[t] == 0)
        r = dict(j, D=float(D), res=float(res), open_t=int(t.sum()), low=int(low.sum()),
                 shut=int(shut.sum()),
                 auc_T=auc(-Tt, shut), auc_size=auc(-size, shut), auc_flow=auc(-flow, shut),
                 # the vessels themselves, so that states can be pooled afterwards
                 T=[float("%.5g" % x) for x in Tt],
                 size=[float("%.5g" % x) for x in size],
                 flow=[float("%.5g" % x) for x in flow],
                 ln=[float("%.5g" % x) for x in A.l[t]],
                 cut=[int(x) for x in shut],
                 # spread actually realized, so the reader can see the degeneracy is broken
                 size_iqr=float(np.subtract(*np.percentile(size, [75, 25]))) if t.sum() else float("nan"),
                 size_ratio=float(size.max() / size.min()) if t.sum() else float("nan"),
                 len_ratio=float(A.l[t].max() / A.l[t].min()) if t.sum() else float("nan"),
                 spear_T_size=float(np.corrcoef(np.argsort(np.argsort(Tt)),
                                                np.argsort(np.argsort(size)))[0, 1]) if t.sum() > 2 else float("nan"))
        # T within strata of caliber: the question the reviewer actually asked
        if t.sum() >= 12:
            q3 = np.percentile(size, [33.3, 66.7])
            band = np.digitize(size, q3)
            a = [auc(-Tt[band == b], shut[band == b]) for b in (0, 1, 2)]
            r["auc_T_by_size"] = [None if np.isnan(x) else x for x in a]
            # and the converse: caliber within strata of T
            q3t = np.percentile(Tt, [33.3, 66.7])
            bt = np.digitize(Tt, q3t)
            a = [auc(-size[bt == b], shut[bt == b]) for b in (0, 1, 2)]
            r["auc_size_by_T"] = [None if np.isnan(x) else x for x in a]
        out.append(r)
    return out


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--procs", type=int, default=2)
    p.add_argument("--reps", type=int, default=12)
    p.add_argument("--sigmas", type=float, nargs="+", default=[1.2, 0.6])
    p.add_argument("--gs", type=float, nargs="+", default=[0.5, 0.37, 0.65])
    p.add_argument("--S0", type=float, default=10.0)
    p.add_argument("--out", required=True)
    a = p.parse_args()

    done = set()
    if os.path.exists(a.out):
        with open(a.out) as fh:
            for line in fh:
                q = json.loads(line)
                done.add((q["g"], q["sigma"], q["seed"]))
    jobs = [dict(g=g, S0=a.S0, sigma=s, seed=i)
            for g in a.gs for s in a.sigmas for i in range(a.reps)
            if (g, s, i) not in done]
    print("%d jobs, %d already done" % (len(jobs), len(done)), flush=True)
    os.makedirs(os.path.dirname(a.out) or ".", exist_ok=True)
    with open(a.out, "a") as fh:
        with mp.Pool(a.procs) as pool:
            for n, rows in enumerate(pool.imap_unordered(job, jobs), 1):
                for r in rows:
                    fh.write(json.dumps(r) + "\n")
                fh.flush()
                print("  %d/%d" % (n, len(jobs)), flush=True)
