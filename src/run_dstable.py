#!/usr/bin/env python3
"""Every-rate stability of the states of the tumour campaign (theorem of dstable.py).

    python3 src/run_dstable.py --procs 2 --reps 12 --out results/bound/dstable.jsonl

Regrows every state of `run_tumor.py` (same seeds, same demands, no blockade),
builds the Jacobian of the adaptation field at the price of the state,
A = diag(d) + diag(theta) M, and applies the criterion

    N_PP <= 0  and  N_QQ >= 0,     N = diag(d/theta) + M,
    P = {theta > 0},  Q = {theta < 0}.

Reported per state, in units of the clock of the relaxation (rate
Gamma_e = 1 / 2(p_e + w_e S_e), the linearisation of the mobility of tumor.c):

    margin   smallest eigenvalue of R = diag(-s N_PP s, s N_QQ s),
             s = |Gamma theta|^(1/2); the state is stable for every rate when
             margin > 0 and unstable for some rate when margin < 0
    re_used  largest real part of the spectrum of Gamma A
    fd       relative error of A against finite differences of the field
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
from run_tumor import CAP, DS, grow                               # noqa: E402


def pieces(A, k, S0c, w=None):
    """Field and factors on the open vessels, in power units (x = ln w)."""
    o = k > 0
    e, l, D, g = A.e[o], A.l[o], A.D[o], A.g
    w = k[o] / l if w is None else w
    B = np.zeros((len(l), A.n))
    B[np.arange(len(l)), e[:, 0]], B[np.arange(len(l)), e[:, 1]] = -1.0, 1.0
    Lp = np.zeros((A.n, A.n))                        # node 0 grounded, as in tumor.c
    Lp[1:, 1:] = np.linalg.inv((B.T @ (w[:, None] * B))[1:, 1:])
    delta = B @ (Lp @ A.F)
    K = B @ Lp @ B.T
    G2 = (delta ** 2).sum(1)                         # <Delta^2>, summed over loads as in tumor.c
    p, T = w * G2, w * np.diag(K)
    M = np.outer(w, w) * (delta @ delta.T) * K
    x = D / (w * np.sqrt(G2))
    S = S0c * l ** 2 * np.log1p(x)                   # signal in the units of <Delta^2>
    h = w * S0c * l ** 2 * x / (1.0 + x)
    return dict(w=w, p=p, T=T, M=M, S=S, h=h, drive=p + w * S, l=l, o=o)


def analyse(A, k, S0c):
    g = A.g
    q = pieces(A, k, S0c)
    w, p, M, h, drive = q["w"], q["p"], q["M"], q["h"], q["drive"]
    theta = h / p - 2.0
    d = (1.0 - g) * drive - h
    J = np.diag(d) + theta[:, None] * M

    def field(y):                                    # price term fixed by stationarity
        z = pieces(A, k, S0c, np.exp(y))
        return z["drive"] - drive * (np.exp(y) / w) ** g

    y0, eps = np.log(w), 1e-6
    fd = np.array([(field(y0 + eps * u) - field(y0 - eps * u)) / (2 * eps) for u in np.eye(len(w))]).T
    gam = 1.0 / (2.0 * drive)
    s = np.sqrt(np.abs(gam * theta))
    N = np.diag(d / theta) + M
    P, Q = theta > 0, theta < 0
    R = s[:, None] * N * s[None, :]
    evP = np.linalg.eigvalsh(-R[np.ix_(P, P)]) if P.any() else np.array([np.inf])
    evQ = np.linalg.eigvalsh(R[np.ix_(Q, Q)]) if Q.any() else np.array([np.inf])
    evN = np.linalg.eigvalsh(N)
    low = q["T"] < (1 - g) / 2
    te = A.te[q["o"]]
    phi = w * q["S"] / drive
    xr = h / (w * S0c * q["l"] ** 2 - h + 1e-300)    # x = D/Q recovered from h
    eta = np.where(q["S"] > 0, (1 - q["T"]) * h / np.where(q["S"] > 0, w * q["S"], 1), 0)
    rescue = 2 * q["T"] * (1 - phi) + eta * phi - (1 - g)
    return dict(E=int(len(w)), nP=int(P.sum()), nQ=int(Q.sum()), low=int(low.sum()),
                low_P=int((low & P).sum()), P_low=int((P & low).sum()), P_t=int((P & te).sum()), low_t=int((low & te).sum()),
                marginP=float(evP.min()), marginQ=float(evQ.min()),
                margin=float(min(evP.min(), evQ.min())),
                N_definite=bool((evN > 0).all() or (evN < 0).all()),
                re_used=float(np.linalg.eigvals(gam[:, None] * J).real.max()),
                diag_max=float((gam * np.diag(J)).max()),
                rescue_min=float(rescue.min()),
                rescue_vs_diag=float(np.abs(np.diag(J) + drive * rescue).max() / np.abs(np.diag(J)).max()),
                fd=float(np.abs(J - fd).max() / np.abs(fd).max()),
                theta_min_abs=float(np.abs(theta).min()))


def job(j):
    A = Z.Tissue(j["seed"], j["g"])
    out = []
    for D in DS:
        k, G, S, res = grow(A, D, j["S0"])
        o = k > 0
        V = float((A.l[o] * k[o] ** j["g"]).sum() / A.V0)
        r = dict(j, D=float(D), res=res, V=V, capped=bool(V > CAP * (1 - 1e-6)))
        r.update(analyse(A, k, j["S0"] * A.G0))
        out.append(r)
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--procs", type=int, default=2)
    ap.add_argument("--reps", type=int, default=12)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    J = [dict(g=g, S0=S, seed=q) for q in range(a.reps) for g, S in ((0.5, 10), (0.37, 10), (0.65, 10), (0.5, 3))]
    old = [json.loads(x) for x in open(a.out)] if os.path.exists(a.out) else []
    done = {(x["g"], x["S0"], x["seed"]) for x in old}
    J = [j for j in J if (j["g"], j["S0"], j["seed"]) not in done]
    with mp.Pool(a.procs) as pool, open(a.out, "a") as f:
        for i, x in enumerate(pool.imap_unordered(job, J)):
            for r in x:
                f.write(json.dumps(r) + "\n")
            f.flush()
            print(i + 1, "of", len(J), flush=True)
