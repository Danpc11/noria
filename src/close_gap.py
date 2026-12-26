"""Classify a relaxed state into the four cases of the factorisation.

This is the one measurement that settles what is left open. Everything in
`factor.py` is proved or checked on stationary states built by choosing the
cost, which are saddles; the question it cannot answer is whether the open case,
mixed signs of c with N indefinite, is ever occupied by a state that is stable
for every adaptation rate. That needs states from the tumour campaign, with
their incidence kept.

What to dump, once, from the campaign
-------------------------------------
In the loop of `run_tumor.py`, at the relaxed state and before the vessels are
closed, save

    np.savez(path,
             edges=e,        # (E, 2) int, the node pair of each vessel
             length=l,       # (E,) float
             k=k,            # (E,) float, the relaxed conductance variable
             F=F,            # (N, L) float, the loads, columns summing to zero
             D=D,            # (E,) float or scalar, the demand of Eq. (16)
             S0=S0, alpha=g, n=n)

for a few dozen states, choosing states that hold at least one vessel below the
limit, since those are the ones the open case is about. Then

    python src/close_gap.py state_*.npz

Reading the output
------------------
Each state falls in one of the four cases. The row that matters is
"mixed, N indefinite": if some of those states survive every rate vector, the
open case is real and occupied, and the signal condition is not necessary
there. If none does, the open case is empty in practice and the bound can be
stated without the caveat.
"""

import sys

import numpy as np


def incidence(n, edges):
    E = len(edges)
    B = np.zeros((E, n))
    B[np.arange(E), edges[:, 0]] = -1.0
    B[np.arange(E), edges[:, 1]] = 1.0
    return B


def pieces(n, edges, length, k, F, D, S0, alpha):
    """Power, loop participation, M, and the factorisation A = diag(c) N."""
    B = incidence(n, edges)
    w = k / length                                   # conductance of the vessel
    L = B.T @ (w[:, None] * B)
    Lp = np.linalg.pinv(L)
    delta = B @ (Lp @ F)                             # potential drop per load
    K = B @ Lp @ B.T
    nl = delta.shape[1]
    p = w * (delta ** 2).mean(1)
    T = w * np.diag(K)
    M = np.outer(w, w) * ((delta @ delta.T) / nl) * K
    Q = np.sqrt(((w[:, None] * delta) ** 2).mean(1))
    x = np.asarray(D, float) / np.maximum(Q, 1e-300)
    S = S0 * np.log1p(x)
    h = w * S0 * x / (1.0 + x)
    c = h / p - 2.0
    d = (1.0 - alpha) * (p + w * S) - h
    A = np.diag(d) + c[:, None] * M
    with np.errstate(divide="ignore", invalid="ignore"):
        N = np.diag(d / c) + M
    return dict(A=A, N=N, M=M, c=c, p=p, T=T, w=w)


def signed_minors_ok(A, kmax=3, tol=1e-9):
    import itertools
    n = len(A)
    for kk in range(1, min(kmax, n) + 1):
        for I in itertools.combinations(range(n), kk):
            if np.linalg.det(-A[np.ix_(I, I)]) < -tol:
                return False
    return True


def worst_over_rates(A, tries=3000, seed=0, scale=5.0):
    rng = np.random.default_rng(seed)
    n = len(A)
    worst = np.linalg.eigvals(A).real.max()
    for _ in range(tries):
        g = np.exp(rng.uniform(-scale, scale, n))
        worst = max(worst, np.linalg.eigvals(g[:, None] * A).real.max())
    return worst


def classify(st, alpha, minors_kmax=3, tries=3000, seed=0):
    c, N, A, T = st["c"], st["N"], st["A"], st["T"]
    if not np.all(np.isfinite(N)):
        return "c has a zero", None, None, None
    ev = np.linalg.eigvalsh((N + N.T) / 2)
    pos, neg = (ev > 1e-12).all(), (ev < -1e-12).all()
    uniform = (c > 0).all() or (c < 0).all()
    if uniform:
        case = "uniform, N definite" if (pos or neg) else "uniform, N indefinite"
    else:
        case = "mixed, N definite" if (pos or neg) else "mixed, N indefinite"
    low = int((T < (1 - alpha) / 2).sum())
    return case, worst_over_rates(A, tries, seed) <= 1e-9, signed_minors_ok(A, minors_kmax), low


def main(paths):
    print("%-26s %-7s %-6s %-11s %-11s %s"
          % ("case", "below", "E", "stable all", "minors ok", "file"))
    tally = {}
    for i, path in enumerate(paths):
        z = np.load(path)
        st = pieces(int(z["n"]), z["edges"], z["length"], z["k"], z["F"],
                    z["D"], float(z["S0"]), float(z["alpha"]))
        case, stable, minors, low = classify(st, float(z["alpha"]), seed=i)
        print("%-26s %-7s %-6d %-11s %-11s %s"
              % (case, low, len(st["c"]), stable, minors, path.split("/")[-1]))
        key = (case, stable)
        tally[key] = tally.get(key, 0) + 1
    print("\nsummary")
    for (case, stable), cnt in sorted(tally.items(), key=lambda r: str(r[0])):
        print("  %-26s stable for every rate: %-6s %d" % (case, stable, cnt))
    occupied = sum(cnt for (case, stable), cnt in tally.items()
                   if case == "mixed, N indefinite" and stable)
    print("\nstates in the open case that survive every rate tried: %d" % occupied)
    print("  >0 : the open case is real; the signal condition is not necessary there")
    print("  =0 : the open case is empty in these states")


if __name__ == "__main__":
    if len(sys.argv) < 2:
        print(__doc__)
    else:
        main(sys.argv[1:])
