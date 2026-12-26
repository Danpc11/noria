"""Evidence for the conjecture that closes the open case.

The open case of `factor.py` is: theta of mixed sign and N indefinite, where
A = diag(theta) N is Sigma-self-adjoint with Sigma = diag(sign theta), that is
Sigma A is symmetric. For such matrices the P0+ conditions of Cross,

    (-1)^|I| det A[I,I] >= 0   for every index set I,

are necessary for D-stability, as they are for any matrix. The conjecture is
that on this class they are also **sufficient**, which is false for general
matrices and would close the theory.

What this program does: draw matrices in the class, cross-tabulate "every signed
principal minor non-negative" against "stable for every rate vector tried", and
report any disagreement. A single entry in the (minors ok, not D-stable) cell
would refute the conjecture.

The search is run twice, once with the structure the vascular model produces
(N = diag(delta) + M with M positive semidefinite) and once with N an arbitrary
symmetric matrix, and once more restricted to matrices near the boundary, where
a counterexample would be hardest to find.

Run: python src/conjecture.py
"""

import itertools

import numpy as np


def signed_minors_ok(A, tol=0.0):
    n = len(A)
    for k in range(1, n + 1):
        for I in itertools.combinations(range(n), k):
            if np.linalg.det(-A[np.ix_(I, I)]) < -tol:
                return False
    return True


def smallest_signed_minor(A):
    n = len(A)
    vals = [np.linalg.det(-A[np.ix_(I, I)])
            for k in range(1, n + 1) for I in itertools.combinations(range(n), k)]
    return min(vals), max(abs(v) for v in vals)


def d_stable(A, tries=2500, seed=0, scale=7.0):
    """Survives every rate vector tried. Not a proof."""
    rng = np.random.default_rng(seed)
    n = len(A)
    if np.linalg.eigvals(A).real.max() > -1e-12:
        return False
    for _ in range(tries):
        g = np.exp(rng.uniform(-scale, scale, n))
        if np.linalg.eigvals(g[:, None] * A).real.max() > 1e-9:
            return False
    return True


def draw(rng, n, structured=True):
    """A member of the open case, or None."""
    theta = rng.standard_normal(n)
    if (theta > 0).all() or (theta < 0).all():
        return None
    G = rng.standard_normal((n, n))
    if structured:
        N = G @ G.T / n + np.diag(rng.standard_normal(n) * rng.uniform(0.2, 3.0))
    else:
        N = (G + G.T) / 2
    ev = np.linalg.eigvalsh(N)
    if (ev > 0).all() or (ev < 0).all():
        return None
    return theta[:, None] * N


def sweep(n, structured, want=4000, seed=0, tries=2500):
    rng = np.random.default_rng(seed)
    tab = {}
    seen = 0
    for t in range(400000):
        A = draw(rng, n, structured)
        if A is None:
            continue
        seen += 1
        key = (signed_minors_ok(A), d_stable(A, tries, t))
        tab[key] = tab.get(key, 0) + 1
        if seen >= want:
            break
    return seen, tab


def boundary_sweep(n, want=250, seed=0, ratio=0.05, tries=6000):
    """Only matrices that pass the minors but sit close to failing them."""
    rng = np.random.default_rng(seed)
    found = bad = 0
    for t in range(400000):
        A = draw(rng, n, True)
        if A is None or not signed_minors_ok(A):
            continue
        lo, hi = smallest_signed_minor(A)
        if lo > ratio * hi:
            continue
        found += 1
        if not d_stable(A, tries, t, scale=8.0):
            bad += 1
        if found >= want:
            break
    return found, bad


def main():
    print("Evidence for: on Sigma-self-adjoint matrices, P0+ implies D-stability")
    print("=" * 70)
    total_bad = 0

    for structured in (True, False):
        label = "N = diag + PSD" if structured else "N arbitrary symmetric"
        print("\n%s" % label)
        print("  %-4s %-8s %-16s %-18s %s" % ("n", "drawn", "minors ok & stable", "minors ok, NOT", "stable, minor fails"))
        for n in (5, 6, 7):
            seen, tab = sweep(n, structured, seed=n + (0 if structured else 100))
            bad = tab.get((True, False), 0)
            nec = tab.get((False, True), 0)
            total_bad += bad + nec
            print("  %-4d %-8d %-16d %-18d %d"
                  % (n, seen, tab.get((True, True), 0), bad, nec))

    print("\nnear the boundary, where a counterexample would hide")
    print("  %-4s %-28s %s" % ("n", "pass the minors, near zero", "destabilised"))
    for n in (5, 6):
        found, bad = boundary_sweep(n, seed=50 + n)
        total_bad += bad
        print("  %-4d %-28d %d" % (n, found, bad))

    print("\ndisagreements of any kind: %d" % total_bad)
    if total_bad == 0:
        print("no counterexample found. The conjecture stands on this evidence,")
        print("which is a search and not a proof.")
    else:
        print("a counterexample exists; the conjecture is false as stated.")


if __name__ == "__main__":
    main()
