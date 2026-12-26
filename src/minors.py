"""Higher-order necessary conditions, from the principal minors of the Jacobian.

At fixed price the Jacobian of the adaptation field in x = ln w is

    J_Gamma = diag(Gamma) A,

with A free of the rates, so asking for stability under every positive diagonal
Gamma is exactly D-stability of A. Equation (14) of the manuscript says that
every diagonal entry of A is negative, which is the order-one case of a larger
family: a D-stable matrix is a P0+ matrix, so every signed principal minor must
be non-negative (Cross 1978). Writing the conditions on -A,

    order 1:  -A_ee >= 0                          (Eq. 14)
    order 2:   A_ee A_ff - A_ef A_fe >= 0         for every pair
    order k:   det( (-A)[S,S] ) >= 0              for every S of size k

Orders two and up are necessary conditions that the manuscript does not use.

Two things to keep apart. Against Eq. (14) they are strictly stronger in every
regime: of 774 shear-only states here that satisfy Eq. (14) in every vessel, 715
fail an order-two condition, and they are right to, because those states are
unstable. Against the theory the manuscript already has they add nothing in the
shear-only case, where diag(w)A is symmetric and the signed minors are positive
exactly when the second variation is, so the minors are a repackaging of H >= 0.

They are new information only once the signal couples the vessels, where the
second variation stops deciding stability. Whether they bite on relaxed states
of that kind is untested here: with the metabolic signal, Eq. (14) failed
somewhere in all 1200 constructed states, so the premise of the test was never
met. Settling it needs relaxed states with their incidence matrix kept.

Run: python src/minors.py
"""

import itertools

import numpy as np


# --------------------------------------------------------------------------
# the conditions
# --------------------------------------------------------------------------

def signed_minors(A, kmax=3):
    """Signed principal minors of A, as det((-A)[S,S]) by order.

    Returns {k: [(indices, value), ...]} for k = 1 .. min(kmax, n).
    A necessary condition for D-stability is that every value is >= 0.
    """
    B = -np.asarray(A, float)
    n = B.shape[0]
    out = {}
    for k in range(1, min(kmax, n) + 1):
        out[k] = [(idx, float(np.linalg.det(B[np.ix_(idx, idx)])))
                  for idx in itertools.combinations(range(n), k)]
    return out


def violations(A, kmax=3, tol=0.0):
    """Principal submatrices whose signed minor is negative, worst first."""
    bad = []
    for k, items in signed_minors(A, kmax).items():
        for idx, val in items:
            if val < -abs(tol):
                bad.append((k, idx, val))
    return sorted(bad, key=lambda r: r[2])


def report(A, kmax=3, tol=1e-12):
    """One line per order: how many conditions, and the smallest value."""
    rows = []
    for k, items in signed_minors(A, kmax).items():
        vals = np.array([v for _, v in items])
        rows.append((k, len(vals), vals.min(), int((vals < -tol).sum())))
    return rows


# --------------------------------------------------------------------------
# the Jacobian of the manuscript's field
# --------------------------------------------------------------------------

def network(seed, n_node=6, n_edge=10, n_load=3):
    rng = np.random.default_rng(seed)
    edges = []
    while len(edges) < n_edge:
        a, b = rng.integers(0, n_node, 2)
        if a != b and (a, b) not in edges and (b, a) not in edges:
            edges.append((int(a), int(b)))
    B = np.zeros((n_edge, n_node))
    for i, (a, b) in enumerate(edges):
        B[i, a], B[i, b] = -1.0, 1.0
    F = rng.standard_normal((n_node, n_load))
    F -= F.mean(0)
    return B, F, np.exp(0.5 * rng.standard_normal(n_edge)), np.exp(rng.uniform(-2, 1, n_edge))


def field_parts(B, F, D, S0, w, signal):
    """Shear drive, loop participation and the metabolic signal at w."""
    L = B.T @ (w[:, None] * B)
    Lp = np.linalg.pinv(L)
    delta = B @ (Lp @ F)
    G = (delta ** 2).mean(1)                       # <Delta_e^2>
    T = w * np.diag(B @ Lp @ B.T)
    Q2 = (w[:, None] * delta) ** 2
    x = D / np.sqrt(Q2.mean(1))
    S = S0 * np.log1p(x) if signal else np.zeros_like(w)
    return G, T, x, S


def jacobian_fixed_price(B, F, D, S0, w0, alpha, signal, h=1e-6):
    """A = d/dx [ <Delta^2> + S - alpha c w^(alpha-1) ] at a stationary w0.

    The coefficients c are chosen so that w0 is stationary with the multiplier
    equal to one, which fixes the state without changing the structure.
    """
    G0, _, _, S0v = field_parts(B, F, D, S0, w0, signal)
    c = (G0 + S0v) / (alpha * w0 ** (alpha - 1))

    def f(y):
        w = np.exp(y)
        G, _, _, S = field_parts(B, F, D, S0, w, signal)
        return G + S - alpha * c * w ** (alpha - 1)

    y0 = np.log(w0)
    return np.array([(f(y0 + h * e) - f(y0 - h * e)) / (2 * h) for e in np.eye(len(w0))]).T


# --------------------------------------------------------------------------
# checks
# --------------------------------------------------------------------------

def check_order_two_is_necessary(want=30, tries=3000, n=5):
    """Matrices that satisfy Eq. (14) but fail an order-two condition.

    If the condition is necessary, every one of them is destabilised by some
    positive diagonal rate vector.
    """
    found = unstable = 0
    worst_re = []
    for seed in range(20000):
        rng = np.random.default_rng(seed)
        A = rng.standard_normal((n, n))
        A -= np.diag(np.diag(A))
        A += np.diag(-np.abs(rng.standard_normal(n)) - 0.3)
        if np.linalg.eigvals(A).real.max() > -1e-9:
            continue                                  # keep A itself stable
        m = signed_minors(A, 2)
        if min(v for _, v in m[2]) >= 0:
            continue                                  # want an order-two failure
        found += 1
        wr = np.linalg.eigvals(A).real.max()
        rg = np.random.default_rng(seed)
        for _ in range(tries):
            G = np.exp(rg.uniform(-5, 5, n))
            wr = max(wr, np.linalg.eigvals(G[:, None] * A).real.max())
        unstable += wr > 1e-9
        worst_re.append(wr)
        if found >= want:
            break
    return found, unstable, max(worst_re) if worst_re else float("nan")


def check_shear_only_adds_nothing(seeds=10, alphas=(0.37, 0.5, 0.65)):
    """Without a signal the minors carry no information beyond stability.

    diag(w)A is symmetric there, so A = diag(1/w) S with S symmetric, and a
    principal submatrix of A factors as diag(1/w_S) S[S,S]. Every signed minor
    of A is then positive exactly when S is negative definite, which is exactly
    stability. So "A stable" and "every signed minor positive" must agree state
    by state, whether the state happens to be stable or not.
    """
    agree = total = 0
    worst_asym = 0.0
    for seed in range(seeds):
        B, F, w0, D = network(seed)
        for alpha in alphas:
            A = jacobian_fixed_price(B, F, D, 0.0, w0, alpha, signal=False)
            M = w0[:, None] * A
            worst_asym = max(worst_asym, np.abs(M - M.T).max() / np.abs(M).max())
            stable = np.linalg.eigvals(A).real.max() < 0
            clean = not violations(A, len(w0), tol=1e-9)
            total += 1
            agree += stable == clean
    return worst_asym, agree, total


def check_strength_against_eq14(seeds=400, alphas=(0.37, 0.5, 0.65), S0=20.0):
    """How often Eq. (14) holds, and how often the higher orders then also hold.

    The gap between the two columns is what the extra conditions catch. The row
    for the signal also says whether the premise is ever met at all.
    """
    rows = []
    for sig, s0 in ((False, 0.0), (True, S0)):
        tot = eq14 = ok2 = ok3 = 0
        for seed in range(seeds):
            B, F, w0, D = network(seed)
            for alpha in alphas:
                A = jacobian_fixed_price(B, F, D, s0, w0, alpha, signal=sig)
                m = signed_minors(A, 3)
                tot += 1
                if min(v for _, v in m[1]) <= 0:
                    continue
                eq14 += 1
                if min(v for _, v in m[2]) > 0:
                    ok2 += 1
                    if min(v for _, v in m[3]) > 0:
                        ok3 += 1
        rows.append((sig, tot, eq14, ok2, ok3))
    return rows


def check_signal_adds_conditions(seeds=400, alphas=(0.37, 0.5, 0.65), S0=20.0):
    """With the signal, states where Eq. (14) holds but a higher order fails.

    These are states the manuscript's condition passes and D-stability rejects,
    so they are exactly what the extra conditions buy.
    """
    hits = []
    for seed in range(seeds):
        B, F, w0, D = network(seed)
        for alpha in alphas:
            A = jacobian_fixed_price(B, F, D, S0, w0, alpha, signal=True)
            m = signed_minors(A, 3)
            if min(v for _, v in m[1]) <= 0:
                continue                          # Eq. (14) already fails
            bad = [(k, idx, v) for k in (2, 3) for idx, v in m[k] if v < -1e-9]
            if bad:
                k, idx, v = min(bad, key=lambda r: r[2])
                hits.append((seed, alpha, len(bad), k, idx, v))
    return hits


def main():
    print("Higher-order necessary conditions from the principal minors")
    print("=" * 66)

    print("\n(1) is the order-two condition necessary?")
    found, unstable, worst = check_order_two_is_necessary()
    print("    matrices satisfying Eq. (14) with an order-two failure: %d" % found)
    print("    of those, destabilised by some rate vector:             %d" % unstable)
    print("    largest real part found:                                %+.1f" % worst)
    print("    -> %s" % ("necessary" if unstable == found else "not confirmed"))

    print("\n(2) do they add anything without a signal?")
    asym, agree, total = check_shear_only_adds_nothing()
    print("    worst |diag(w)A - (diag(w)A)^T| / |diag(w)A| : %.2e" % asym)
    print("    'A stable' agrees with 'every signed minor positive' in %d of %d states"
          % (agree, total))
    print("    -> no information beyond stability, as the symmetry requires")

    print("\n(3) how much stronger than Eq. (14)?")
    print("    %-9s %-8s %-13s %-16s %s"
          % ("signal", "states", "Eq.14 holds", "then order 2 ok", "then order 3 ok"))
    for sig, tot, eq14, ok2, ok3 in check_strength_against_eq14():
        print("    %-9s %-8d %-13d %-16d %d"
              % ("none" if not sig else "metab", tot, eq14, ok2, ok3))
    print("    shear only: Eq. (14) passes states the higher orders reject, and")
    print("    those states are indeed unstable, so the minors are the stronger")
    print("    test. They are not new theory there: they repackage H >= 0.")

    print("\n(4) do they bite with the signal?")
    hits = check_signal_adds_conditions()
    print("    states where Eq. (14) holds but a higher order fails: %d" % len(hits))
    print("    UNTESTED: with the signal Eq. (14) failed somewhere in every state")
    print("    built here, so the premise was never met. These are stationary")
    print("    states made by choosing the cost, not relaxed ones; the question")
    print("    needs bound.py to relax a network and keep its incidence matrix.")

    print("\nnote")
    print("  These are necessary conditions for stability under every adaptation")
    print("  rate at FIXED PRICE, where the Jacobian is diag(Gamma) A. At fixed")
    print("  budget the multiplier is weighted by the same rates, so the matrix")
    print("  itself depends on Gamma and the D-stability theory does not apply")
    print("  unchanged; see robust_budget.py.")


if __name__ == "__main__":
    main()
