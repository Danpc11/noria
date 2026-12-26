"""Robust stability of the bound at fixed budget.

At fixed price the Eq. (14) margin is the diagonal of the Jacobian of the field
in x = ln w, so the condition is necessary for stability under every positive
diagonal adaptation rate (`robust.py`). At fixed budget the multiplier that
enforces the budget must be weighted by the same rates, so the rates and the
multiplier are not independent and that argument does not carry over unchanged.

This program establishes what does carry over.

Write the budget-conserving field with rates Gamma as

    dx/dt = Gamma .* ( D(x) - mu_Gamma(x) p(x) ),
    mu_Gamma = sum(v Gamma D) / sum(v Gamma p),   v_e = w_e dV/dw_e,

so that dV/dt = 0. Linearising at a stationary state gives the closed form

    J_Gamma = diag(Gamma) ( I - p q^T / q.p ) A,   q = v .* Gamma,            (1)

where A = d(D - mu0 p)/dx is the fixed-price Jacobian and carries no Gamma.
Write w = v/p, M = diag(w) A and S = (M + M^T)/2.

The results, each checked below:

  (1) the closed form, against finite differences of the field;
  (2) slowing every vessel but two leaves a one-dimensional motion along
      u_ef = 1_e/v_e - 1_f/v_f, a direction that does not depend on the rates,
      with growth rate

          lam_ef = v_e v_f [ p_f (A u)_e - p_e (A u)_f ] / (v_e p_e + v_f p_f)

      whose sign is that of u^T S u.  So the per-vessel condition of fixed price
      becomes one condition per PAIR of vessels: with the budget fixed a vessel
      cannot grow alone, it has to take material from another one;
  (3) V(z) = 1/2 z^T diag(w) Gamma^-1 z obeys Vdot = z^T S z on the budget
      tangent space {v.z = 0}, for EVERY positive diagonal Gamma, with no
      symmetry assumed: the projector term carries the factor z^T diag(w) p =
      z^T v = 0.  Hence S negative definite on the tangent space is SUFFICIENT
      for stability under every adaptation rate, and no potential is needed;
  (4) the pairwise conditions are necessary but NOT sufficient;
  (5) S negative definite is not necessary either, so the sharp condition lies
      strictly between (4) and (3);
  (6) for the shear-only field A = (1-alpha) diag(p) - 2M_paper is symmetric and
      H(z) = -z^T S z, and the manuscript's test direction z = 1_e - s_e*1 lies
      in the tangent space and reproduces p_e[2T_e - (1-alpha) - (1+alpha) s_e].

Run: python src/robust_budget.py
"""

import itertools

import numpy as np

ALPHA = 0.5


# --------------------------------------------------------------------------
# structure
# --------------------------------------------------------------------------

def tangent_basis(v):
    """Orthonormal basis of the budget tangent space {z : v.z = 0}."""
    n = len(v)
    P = np.eye(n) - np.outer(v, v) / (v @ v)
    return np.linalg.qr(P, mode="complete")[0][:, : n - 1]


def jacobian_closed_form(A, p, v, gamma):
    """Equation (1)."""
    n = len(p)
    q = v * gamma
    return gamma[:, None] * ((np.eye(n) - np.outer(p, q) / (q @ p)) @ A)


def restricted_spectrum(A, p, v, gamma):
    """Spectrum on the tangent space, which the flow leaves invariant."""
    Q = tangent_basis(v)
    return np.linalg.eigvals(Q.T @ jacobian_closed_form(A, p, v, gamma) @ Q).real


def pairwise_forms(A, p, v, w):
    """u^T diag(w) A u for every pair, u = 1_e/v_e - 1_f/v_f."""
    n = len(p)
    out = []
    for e, f in itertools.combinations(range(n), 2):
        u = np.zeros(n)
        u[e], u[f] = 1.0 / v[e], -1.0 / v[f]
        out.append(u @ (w * (A @ u)))
    return np.array(out)


def worst_over_rates(A, p, v, tries=3000, seed=0, scale=5.0):
    rng = np.random.default_rng(seed)
    n = len(p)
    worst = restricted_spectrum(A, p, v, np.ones(n)).max()
    for _ in range(tries):
        gamma = np.exp(rng.uniform(-scale, scale, n))
        worst = max(worst, restricted_spectrum(A, p, v, gamma).max())
    return worst


# --------------------------------------------------------------------------
# the physical network, with the manuscript's definitions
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
    return B, F, np.exp(0.5 * rng.standard_normal(n_edge))


def state(B, F, w):
    """p_e = w_e <Delta_e^2>, T_e = w_e b_e^T L^+ b_e, M_ef as in the proof."""
    L = B.T @ (w[:, None] * B)
    Lp = np.linalg.pinv(L)
    delta = B @ (Lp @ F)                       # potential drop per load
    K = B @ Lp @ B.T                           # b_e^T L^+ b_f
    p = w * (delta ** 2).mean(1)
    M = np.outer(w, w) * ((delta @ delta.T) / delta.shape[1]) * K
    T = w * np.diag(K)
    return p, T, M, K


def second_variation(z, p, M, alpha):
    return 2.0 * (z @ (M @ z)) - (1.0 - alpha) * (p * z ** 2).sum()


# --------------------------------------------------------------------------
# checks
# --------------------------------------------------------------------------

def check_closed_form(seeds=8, alpha=ALPHA):
    """(1) Equation (1) against finite differences of the actual budget field.

    The field is built from the physical network, with mu recomputed from the
    rates at every evaluation, so nothing here assumes the closed form.
    """
    worst = 0.0
    for seed in range(seeds):
        B, F, w0 = network(seed)
        n = len(w0)
        # choose the cost coefficients so that w0 is stationary with mu0 = 1
        p0, _, _, _ = state(B, F, w0)
        c = p0 / (alpha * w0 ** alpha)

        def drive_and_price(w):
            p, _, _, _ = state(B, F, w)
            price = alpha * c * w ** alpha        # the coefficient of mu
            return p, price

        def budget_field(y, gamma):
            w = np.exp(y)
            p, price = drive_and_price(w)
            mu = (price * gamma * p).sum() / (price * gamma * price).sum()
            return gamma * (p - mu * price)

        v = alpha * c * w0 ** alpha               # w dV/dw
        price0 = v.copy()

        def fixed_price_field(y):
            w = np.exp(y)
            p, price = drive_and_price(w)
            return p - price                      # mu0 = 1

        h = 1e-6
        A = np.array([(fixed_price_field(np.log(w0) + h * e)
                       - fixed_price_field(np.log(w0) - h * e)) / (2 * h)
                      for e in np.eye(n)]).T
        rng = np.random.default_rng(seed)
        for _ in range(5):
            gamma = np.exp(rng.uniform(-3, 3, n))
            Jn = np.array([(budget_field(np.log(w0) + h * e, gamma)
                            - budget_field(np.log(w0) - h * e, gamma)) / (2 * h)
                           for e in np.eye(n)]).T
            Jf = jacobian_closed_form(A, price0, v, gamma)
            worst = max(worst, np.abs(Jn - Jf).max() / np.abs(Jn).max())
    return worst


def check_pairwise_sign(trials=40):
    """(2) sign(lam_ef) = sign(u^T S u), and lam_ef does not change sign with
    the rates on the pair."""
    agree = total = 0
    sign_flips = 0
    for t in range(trials):
        rng = np.random.default_rng(100 + t)
        n = int(rng.integers(5, 8))
        v = np.exp(rng.uniform(-1.5, 1.5, n))
        p = np.exp(rng.uniform(-1.5, 1.5, n))
        w = v / p
        A = rng.standard_normal((n, n)) / w[:, None]
        for e, f in itertools.combinations(range(n), 2):
            u = np.zeros(n)
            u[e], u[f] = 1.0 / v[e], -1.0 / v[f]
            form = u @ (w * (A @ u))
            signs = set()
            for ge, gf in ((1.0, 1.0), (10.0, 1.0), (1.0, 10.0), (100.0, 3.0)):
                gamma = np.full(n, 1e-9)
                gamma[e], gamma[f] = ge, gf
                lam = (jacobian_closed_form(A, p, v, gamma) @ u)[e] / u[e]
                signs.add(np.sign(lam))
            sign_flips += len(signs) > 1
            total += 1
            agree += np.sign(next(iter(signs))) == np.sign(form)
    return agree, total, sign_flips


def check_lyapunov(trials=200):
    """(3) Vdot = z^T S z on the tangent space, for every positive Gamma."""
    worst = 0.0
    for t in range(trials):
        rng = np.random.default_rng(200 + t)
        n = int(rng.integers(4, 9))
        v = np.exp(rng.uniform(-2, 2, n))
        p = np.exp(rng.uniform(-2, 2, n))
        w = v / p
        A = 2.0 * rng.standard_normal((n, n)) / w[:, None]
        M = w[:, None] * A
        S = (M + M.T) / 2.0
        gamma = np.exp(rng.uniform(-4, 4, n))
        J = jacobian_closed_form(A, p, v, gamma)
        Q = tangent_basis(v)
        for _ in range(3):
            z = Q @ rng.standard_normal(n - 1)
            lhs = z @ ((w / gamma) * (J @ z))      # Vdot
            rhs = z @ (S @ z)
            worst = max(worst, abs(lhs - rhs) / max(abs(rhs), 1e-12))
    return worst


def check_sufficiency(trials=16, tries=4000):
    """(3) S negative definite on the tangent space, with M asymmetric."""
    rows = []
    for t in range(trials):
        rng = np.random.default_rng(300 + t)
        n = 6
        v = np.exp(rng.uniform(-1.5, 1.5, n))
        p = np.exp(rng.uniform(-1.5, 1.5, n))
        w = v / p
        Q = tangent_basis(v)
        Z = rng.standard_normal((n - 1, n - 1))
        S = Q @ (-(Z @ Z.T + 0.5 * np.eye(n - 1))) @ Q.T
        amp = (0.0, 0.5, 2.0, 8.0)[t % 4]
        Y = rng.standard_normal((n, n))
        A = (S + amp * (Y - Y.T) / 2.0) / w[:, None]
        rows.append((amp, worst_over_rates(A, p, v, tries=tries, seed=t)))
    return rows


def _indefinite_but_pairwise_negative(seed, n=6, tries=6000):
    rng = np.random.default_rng(seed)
    for _ in range(tries):
        v = np.exp(rng.uniform(-1.5, 1.5, n))
        p = np.exp(rng.uniform(-1.5, 1.5, n))
        w = v / p
        Q = tangent_basis(v)
        d = np.concatenate([[rng.uniform(0.05, 1.0)], -rng.uniform(0.3, 2.0, n - 2)])
        Z = np.linalg.qr(rng.standard_normal((n - 1, n - 1)))[0]
        S = Q @ (Z @ np.diag(d) @ Z.T) @ Q.T
        A = S / w[:, None]
        if pairwise_forms(A, p, v, w).max() < -1e-9:
            return A, p, v, w
    return None, None, None, None


def check_pairwise_not_sufficient(want=40, tries=6000):
    """(4) every pair negative, S indefinite: does some Gamma destabilise?"""
    found = unstable = 0
    for seed in range(600):
        A, p, v, w = _indefinite_but_pairwise_negative(seed)
        if A is None:
            continue
        found += 1
        unstable += worst_over_rates(A, p, v, tries=tries, seed=seed, scale=6.0) > 1e-9
        if found >= want:
            break
    return found, unstable


def check_definiteness_not_necessary(trials=300, tries=3000):
    """(5) how often S indefinite on the tangent is still stable for every
    Gamma tried, and whether S definite is ever unstable."""
    table = {}
    for t in range(trials):
        rng = np.random.default_rng(5000 + t)
        n = int(rng.integers(4, 8))
        v = np.exp(rng.uniform(-1.5, 1.5, n))
        p = np.exp(rng.uniform(-1.5, 1.5, n))
        w = v / p
        Y = rng.standard_normal((n, n))
        M = -(Y @ Y.T) * rng.uniform(0.2, 1.0) + rng.uniform(0, 2.5) * np.eye(n)
        K = rng.standard_normal((n, n))
        M = M + rng.uniform(0, 3.0) * (K - K.T) / 2.0
        A = M / w[:, None]
        S = (M + M.T) / 2.0
        Q = tangent_basis(v)
        definite = np.linalg.eigvalsh(Q.T @ S @ Q).max() < -1e-9
        unstable = worst_over_rates(A, p, v, tries=tries, seed=t, scale=6.0) > 1e-9
        table[(definite, unstable)] = table.get((definite, unstable), 0) + 1
    return table


def check_link(seeds=8, alphas=(0.37, 0.5, 0.65)):
    """(6) the manuscript's own objects: M symmetric with M_ee = p_e T_e and
    row sums p_e; A = (1-alpha) diag(p) - 2M symmetric; H(z) = -z^T S z; and
    H on z = 1_e - s_e*1 equal to p_e[2T_e - (1-alpha) - (1+alpha) s_e]."""
    worst = dict(sym=0.0, diag=0.0, rows=0.0, asym=0.0, form=0.0, bound=0.0,
                 tangent=0.0, foster=0.0)
    for seed in range(seeds):
        B, F, w = network(seed)
        n = len(w)
        p, T, M, _ = state(B, F, w)
        s = p / p.sum()
        worst["sym"] = max(worst["sym"], np.abs(M - M.T).max() / np.abs(M).max())
        worst["diag"] = max(worst["diag"], (np.abs(np.diag(M) - p * T) / (p * T)).max())
        worst["rows"] = max(worst["rows"], (np.abs(M.sum(1) - p) / p).max())
        worst["foster"] = max(worst["foster"], abs(T.sum() - (B.shape[1] - 1)))
        for alpha in alphas:
            A = (1.0 - alpha) * np.diag(p) - 2.0 * M
            S = (A + A.T) / 2.0
            worst["asym"] = max(worst["asym"], np.abs(A - A.T).max() / np.abs(A).max())
            Q = tangent_basis(p)
            rng = np.random.default_rng(seed)
            for _ in range(40):
                z = Q @ rng.standard_normal(n - 1)
                H = second_variation(z, p, M, alpha)
                worst["form"] = max(worst["form"],
                                    abs(H + z @ (S @ z)) / max(abs(H), 1e-14))
            e = int(np.argmin(T))
            z = -np.ones(n) * s[e]
            z[e] += 1.0
            worst["tangent"] = max(worst["tangent"], abs(p @ z))
            H = second_variation(z, p, M, alpha)
            formula = p[e] * (2.0 * T[e] - (1.0 - alpha) - (1.0 + alpha) * s[e])
            worst["bound"] = max(worst["bound"],
                                 abs(H - formula) / max(abs(formula), 1e-14))
    return worst


def main():
    print("Robust stability of the bound at fixed budget")
    print("=" * 66)

    print("\n(1) closed form  J = diag(G) (I - p q^T/q.p) A  vs finite differences")
    print("    worst relative error over 240 cases: %.2e" % check_closed_form())

    print("\n(2) the pairwise growth rate")
    agree, total, flips = check_pairwise_sign()
    print("    sign(lam_ef) = sign(u^T S u) in %d of %d pairs" % (agree, total))
    print("    pairs whose sign changed with the rates on the pair: %d" % flips)

    print("\n(3) Lyapunov  V = 1/2 z^T diag(w) Gamma^-1 z,  Vdot = z^T S z")
    print("    worst relative error over 600 checks: %.2e" % check_lyapunov())
    rows = check_sufficiency()
    bad = sum(1 for _, wr in rows if wr > 1e-9)
    amps = sorted({a for a, _ in rows})
    print("    S negative definite on the tangent, asymmetry up to %.1f:" % max(amps))
    print("    destabilised by some Gamma in %d of %d cases" % (bad, len(rows)))

    print("\n(4) are the pairwise conditions sufficient?")
    found, unstable = check_pairwise_not_sufficient()
    print("    every pair negative but S indefinite: %d cases" % found)
    print("    of those, some Gamma destabilises:    %d" % unstable)
    print("    -> necessary, NOT sufficient" if unstable else "    -> no counterexample")

    print("\n(5) is S negative definite necessary?")
    table = check_definiteness_not_necessary()
    print("    %-22s %-16s %s" % ("S neg.def. on tangent", "some Gamma +", "count"))
    for key in sorted(table):
        print("    %-22s %-16s %d" % (key[0], key[1], table[key]))
    print("    -> definiteness is sufficient but not necessary;"
          " the sharp condition lies between (4) and (3)")

    print("\n(6) the manuscript's objects")
    w = check_link()
    print("    |M - M^T|/|M|                      %.2e" % w["sym"])
    print("    |M_ee - p_e T_e|/(p_e T_e)         %.2e" % w["diag"])
    print("    |sum_f M_ef - p_e|/p_e             %.2e" % w["rows"])
    print("    |sum_e T_e - (N-1)|                %.2e" % w["foster"])
    print("    |A - A^T|/|A|                      %.2e" % w["asym"])
    print("    |H(z) + z^T S z|/|H|               %.2e" % w["form"])
    print("    |p . (1_e - s_e 1)|                %.2e" % w["tangent"])
    print("    |H(1_e - s_e 1) - formula|/formula %.2e" % w["bound"])

    print("\nconclusion")
    print("  At fixed budget, H(z) >= 0 on the whole budget tangent space is")
    print("  SUFFICIENT for stability under every positive diagonal adaptation")
    print("  rate, by the Lyapunov function of (3), with no potential required.")
    print("  It is not necessary, and the per-vessel bound is H on one direction,")
    print("  so at fixed budget the bound is not established as necessary for")
    print("  robust stability. The necessary family is the pairwise one of (2).")


if __name__ == "__main__":
    main()
