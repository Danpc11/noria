"""The Jacobian with a metabolic signal factors as a diagonal times a symmetric
matrix, and that decides when the bound is necessary.

Write the adaptation field of Eq. (1) in x = ln w and in power units, so that
r_e = p_e + w_e S_e - lambda v_e with p_e = w_e <Delta_e^2> the dissipated power
and v_e = alpha c_e w_e^alpha the budget weight. At a stationary state the
Jacobian A = dr/dx is, exactly,

    A = diag(d) + diag(c) M,                                            (F1)

    d_e = (1 - alpha)(p_e + w_e S_e) - h_e,
    c_e = h_e / p_e - 2,          h_e = w_e S0 x_e / (1 + x_e),

with M the matrix of the proof, M_ef = w_e w_f <Delta_e Delta_f> b_e^T L^+ b_f.
M is symmetric and positive semidefinite: it is the Hadamard product of the Gram
matrix <Delta_e Delta_f> with B L^+ B^T, both positive semidefinite, so the
Schur product theorem applies.

Two things follow.

**The coefficient is the manuscript's own criterion.** In the notation of the
Methods, with phi = S/(G+S), eta = -dlnS/dlnw and T the loop participation,

    c_e = [phi_e / (1 - phi_e)] * eta_e / (1 - T_e) - 2,                (F2)

so c_e < 0 is exactly the condition written there. The criterion was withdrawn
in v1.2.0 on the ground that symmetrizability "is not what the argument needs".
That was wrong in one direction: it is not needed for the Lyapunov sufficiency,
but it is exactly what makes the condition necessary.

**Everything reduces to a signature times a symmetric matrix.** Where no c_e
vanishes, (F1) is

    A = diag(c) N,     N = diag(d / c) + M,   N symmetric,              (F3)

so for any positive diagonal rate Gamma, with Sigma = diag(sign(c)),

    |Gamma c|^(-1/2) (Gamma A) |Gamma c|^(1/2) = Sigma N',
    N' = |Gamma c|^(1/2) N |Gamma c|^(1/2),                             (F4)

and N' is a positive-diagonal congruence of N, so by Sylvester's law it has the
inertia of N for every Gamma. Hence:

  (i)   all c_e < 0: Gamma A is similar to -N', stable for every Gamma exactly
        when N is positive definite. Stability, D-stability and the Lyapunov
        condition coincide, and Eqs. (14) and (15) are necessary.
  (ii)  all c_e > 0: the same with N negative definite.
  (iii) c of mixed sign and N definite: Sigma N' is similar to a symmetric
        matrix with the inertia of Sigma (or of -Sigma), so it has a positive
        eigenvalue. The state is unstable for EVERY Gamma.
  (iv)  c of mixed sign and N indefinite: open. The question is reduced to the
        stability of Sigma N' over the positive-diagonal congruences of N.

Cases (i) and (ii) are the statement that A is D-symmetrizable, for which the
equivalence of the three notions is known in the Lotka-Volterra literature.

Run: python src/factor.py
"""

import numpy as np

ALPHA = 0.5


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


def state(B, F, D, S0, w):
    """Power, shear, loop participation, M, demand ratio and signal."""
    L = B.T @ (w[:, None] * B)
    Lp = np.linalg.pinv(L)
    delta = B @ (Lp @ F)
    K = B @ Lp @ B.T
    p = w * (delta ** 2).mean(1)
    G = (delta ** 2).mean(1)
    T = w * np.diag(K)
    M = np.outer(w, w) * ((delta @ delta.T) / delta.shape[1]) * K
    x = D / np.sqrt(((w[:, None] * delta) ** 2).mean(1))
    S = S0 * np.log1p(x)
    return p, G, T, M, x, S


def jacobian(B, F, D, S0, w, alpha=ALPHA):
    """A of (F1), with d, c, N, and the manuscript's criterion."""
    p, G, T, M, x, S = state(B, F, D, S0, w)
    h = w * S0 * x / (1.0 + x)
    c = h / p - 2.0
    d = (1.0 - alpha) * (p + w * S) - h
    A = np.diag(d) + c[:, None] * M
    N = np.diag(d / c) + M
    phi = S / (G + S)
    eta = (1.0 - T) * x / ((1.0 + x) * np.log1p(x))
    crit = (phi / (1.0 - phi)) * eta / (1.0 - T)
    return dict(A=A, N=N, M=M, c=c, d=d, p=p, T=T, phi=phi, eta=eta, crit=crit)


def verdict(c, N, tol=1e-9):
    """Which of the four cases a state falls in, and what it implies."""
    ev = np.linalg.eigvalsh(N)
    pos_def, neg_def = (ev > tol).all(), (ev < -tol).all()
    if (c < 0).all():
        return "all c<0", "stable for every rate" if pos_def else "unstable for some rate"
    if (c > 0).all():
        return "all c>0", "stable for every rate" if neg_def else "unstable for some rate"
    if pos_def or neg_def:
        return "mixed c, N definite", "unstable for EVERY rate"
    return "mixed c, N indefinite", "open"


def worst_over_rates(A, tries=2000, seed=0, scale=5.0):
    rng = np.random.default_rng(seed)
    n = len(A)
    worst = np.linalg.eigvals(A).real.max()
    for _ in range(tries):
        g = np.exp(rng.uniform(-scale, scale, n))
        worst = max(worst, np.linalg.eigvals(g[:, None] * A).real.max())
    return worst


def main():
    print("The Jacobian with a metabolic signal: factorisation and consequences")
    print("=" * 70)

    print("\n(1) A = diag(d) + diag(c) M, against finite differences of the field")
    print("    %-5s %-12s %-12s %-12s %s" % ("seed", "|A-fd|/|fd|", "|M-M^T|", "min eig M", "c sign"))
    for seed in range(5):
        B, F, w0, D = network(seed)
        S0, alpha = 20.0, ALPHA
        j = jacobian(B, F, D, S0, w0)
        lam_v = j["p"] + w0 * state(B, F, D, S0, w0)[5]      # lambda v at stationarity

        def field(y):
            w = np.exp(y)
            p, G, T, M, x, S = state(B, F, D, S0, w)
            return p + w * S - lam_v * (w / w0) ** alpha

        h = 1e-6
        y0 = np.log(w0)
        fd = np.array([(field(y0 + h * e) - field(y0 - h * e)) / (2 * h)
                       for e in np.eye(len(w0))]).T
        print("    %-5d %-12.1e %-12.1e %-12.3e %s"
              % (seed, np.abs(j["A"] - fd).max() / np.abs(fd).max(),
                 np.abs(j["M"] - j["M"].T).max() / np.abs(j["M"]).max(),
                 np.linalg.eigvalsh(j["M"]).min(),
                 "uniform" if (j["c"] > 0).all() or (j["c"] < 0).all() else "mixed"))

    print("\n(2) c is the manuscript's criterion minus two")
    worst = 0.0
    for seed in range(8):
        B, F, w0, D = network(seed)
        j = jacobian(B, F, D, 20.0, w0)
        ok = np.isfinite(j["crit"])
        worst = max(worst, np.abs(j["c"][ok] - (j["crit"][ok] - 2.0)).max())
    print("    worst |c - (crit - 2)| over 8 networks: %.2e" % worst)

    print("\n(3) Gamma A is similar to Sigma N', N' a congruence of N")
    worst_spec = 0.0
    inertia_ok = 0
    total = 0
    for seed in range(8):
        B, F, w0, D = network(seed)
        j = jacobian(B, F, D, 20.0, w0)
        A, N, c = j["A"], j["N"], j["c"]
        rng = np.random.default_rng(seed)
        for _ in range(5):
            Gam = np.exp(rng.uniform(-4, 4, len(A)))
            g = Gam * c
            s = np.sqrt(np.abs(g))
            Np = s[:, None] * N * s[None, :]
            lhs = np.sort(np.linalg.eigvals(Gam[:, None] * A).real)
            rhs = np.sort(np.linalg.eigvals(np.sign(g)[:, None] * Np).real)
            worst_spec = max(worst_spec, np.abs(lhs - rhs).max() / max(np.abs(lhs).max(), 1e-30))
            total += 1
            inertia_ok += (np.sign(np.linalg.eigvalsh(Np)) == np.sign(np.linalg.eigvalsh(N))).all()
    print("    spectra agree to %.2e; inertia preserved in %d of %d" % (worst_spec, inertia_ok, total))

    print("\n(4) the four cases, on networks spanning a range of signal strength")
    seen = {}
    for seed in range(80):
        for S0 in (0.2, 1.0, 5.0, 20.0, 100.0):
            B, F, w0, D = network(seed)
            j = jacobian(B, F, D, S0, w0)
            if not np.all(np.isfinite(j["A"])):
                continue
            case, implied = verdict(j["c"], j["N"])
            unstable = worst_over_rates(j["A"], 600, seed) > 1e-9
            k = (case, implied)
            r = seen.setdefault(k, [0, 0])
            r[0] += 1
            r[1] += unstable
    print("    %-24s %-26s %-8s %s" % ("case", "implied", "states", "unstable for some rate"))
    for (case, implied), (n, u) in sorted(seen.items()):
        print("    %-24s %-26s %-8d %d" % (case, implied, n, u))
    print("\n    'open' is the only row where the implication is not decided here.")


if __name__ == "__main__":
    main()
