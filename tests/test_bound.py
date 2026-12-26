"""Fast checks of the bypass limit. Run with: python -m pytest tests -q"""
import numpy as np
import pytest

import bound as B
from bypass_test import bypass_test


def ring(n, seed=0):
    """A ring of n nodes with random conductances, plus a few chords."""
    g = np.random.default_rng(seed)
    e = np.array([(i, (i + 1) % n) for i in range(n)] + [(0, n // 2), (1, n // 2 + 1)])
    return n, e, np.ones(len(e)), np.exp(g.standard_normal(len(e)))


def test_foster():
    """Foster's theorem: the loop participations of any connected network add to n - 1."""
    for seed in range(5):
        n, e, l, k = ring(9, seed)
        F = np.zeros((n, 1))
        F[0], F[-1] = 1, -1
        R = B.solve(n, e, l, k, F)[1]
        assert np.isclose((k / l * R).sum(), n - 1, atol=1e-10)


def test_T_of_a_single_vessel_with_a_fixed_bypass():
    """T = r/(1+r) for one vessel in parallel with a fixed resistance r times smaller.

    At r = 1/3 this is T = 1/4, the limit at alpha = 1/2 and the condition of
    Pries, Secomb and Gaehtgens (1998) for a segment fed through a fixed resistance.
    """
    for r in (0.1, 1 / 3, 1.0, 5.0):                # r = R0 / R_e
        n, e, l = 2, np.array([[0, 1], [0, 1]]), np.ones(2)
        k = np.array([1.0, 1.0 / r])                # the vessel, and a bypass of resistance r
        F = np.array([[1.0], [-1.0]])
        T = (k / l * B.solve(n, e, l, k, F)[1])[0]
        assert np.isclose(T, r / (1 + r), atol=1e-12)
    assert np.isclose((1 / 3) / (1 + 1 / 3), 0.25, atol=1e-15)


@pytest.mark.parametrize("g", [0.3, 0.5, 0.7])
def test_relaxed_networks_obey_the_limit(g):
    """Every open vessel of a relaxed network satisfies the fixed-budget limit."""
    n, e, l = 24, None, None
    rng = np.random.default_rng(1)
    x = rng.random((n, 2))
    e = np.array([(i, j) for i in range(n) for j in range(i)])
    l = np.linalg.norm(x[e[:, 0]] - x[e[:, 1]], axis=1)
    k, T, s, G, R, res = B.relax(n, e, l, g, B.loads("random pairs", n, rng),
                                 np.exp(0.5 * rng.standard_normal(len(l))), tol=1e-8)
    a = k > 0
    assert res < 1e-7
    assert (T[a] >= B.rhs(T[a], s[a], g) - 1e-9).all()


def test_margin_is_non_negative():
    """The second variation used in the proof is non-negative at a relaxed state."""
    rng = np.random.default_rng(3)
    n = 16
    x = rng.random((n, 2))
    e = np.array([(i, j) for i in range(n) for j in range(i)])
    l = np.linalg.norm(x[e[:, 0]] - x[e[:, 1]], axis=1)
    F = B.loads("white", n, rng)
    k = B.relax(n, e, l, 0.5, F, np.exp(0.5 * rng.standard_normal(len(l))), tol=1e-9)[0]
    m = B.margin(n, e, l, 0.5, k, F)[3]
    assert m.min() > -1e-7


def test_bypass_test_on_a_toy_network():
    """Two vessels in parallel: the thin one is below the limit, the wide one is not."""
    a, b = np.array(["A", "A"]), np.array(["B", "B"])
    d, l = np.array([10.0, 5.0]), np.array([100.0, 100.0])
    T, rho, low = bypass_test(a, b, d, l, alpha=0.5)
    assert low[1] and not low[0]
    assert np.isclose(T[0] + T[1], 1.0, atol=1e-12)


def test_loop_limit_of_the_corollary():
    """The number of loops of a relaxed network stays under the corollary's bound."""
    rng = np.random.default_rng(5)
    n = 20
    x = rng.random((n, 2))
    e = np.array([(i, j) for i in range(n) for j in range(i)])
    l = np.linalg.norm(x[e[:, 0]] - x[e[:, 1]], axis=1)
    for g in (0.4, 0.6):
        k = B.relax(n, e, l, g, B.loads("moving sink", n, rng),
                    np.exp(0.5 * rng.standard_normal(len(l))), tol=1e-8)[0]
        m = int((k > 0).sum())
        assert m - n + 1 <= (1 + g) / (1 - g) * (n - 2) + 1e-9


def test_coupled_signal_counterexample():
    """Eqs. (14) and (15) are sufficient, not necessary, for a flow-coupled signal.

    The state below violates Eq. (14) in one vessel and is stable under the
    mobility of Methods, and unstable under the bare field: with such a signal
    stability is not a property of the state alone.
    """
    B = np.array([[-1., 1., 0., 0.], [-1., 0., 1., 0.],
                  [0., 0., -1., 1.], [0., 0., -1., 1.]])
    F = np.array([[0.432665284839135, 0.5242323989236589, -0.2074733142009002, -0.32528278737624905],
                  [0.171169217774585, 0.1169715376165199, 0.630943667014258, -0.3418362159731766],
                  [-0.745855675277665, -0.3296792575476012, -0.2270822375110867, 0.18953283578590763],
                  [0.14202117266394504, -0.3115246789925778, -0.19638811530227107, 0.4775861675635181]])
    w0 = np.array([0.06779641608601472, 0.0744344503693359, 0.03245986297894321, 0.2554300473588905])
    D = np.array([0.775590415587647, 1.8244910813189337, 0.1181908214556762, 0.00324226316335151])
    S0, al = 75.4391383302293, 0.5

    def st(w):
        P = np.linalg.pinv(B.T @ (w[:, None] * B))
        G = ((B @ P @ F) ** 2).mean(1)
        T = w * np.einsum("ij,jk,ik->i", B, P, B)
        x = D / (w * np.sqrt(G))
        return G, T, x, S0 * np.log1p(x)

    G, T, x, S = st(w0)
    c = (G + S) / (al * w0 ** (al - 1))
    eta, phi = (1 - T) * x / ((1 + x) * np.log1p(x)), S / (G + S)

    def bare(y):
        w = np.exp(y)
        G, _, _, S = st(w)
        return G + S - al * c * w ** (al - 1)

    def mob(y):
        w = np.exp(y)
        G, _, _, S = st(w)
        p = al * c * w ** (al - 1)
        return (G + S - p) / (G + S + p)

    def jac(f):
        return np.array([(f(np.log(w0) + 1e-6 * e) - f(np.log(w0) - 1e-6 * e)) / 2e-6
                         for e in np.eye(4)]).T

    assert np.abs(bare(np.log(w0))).max() < 1e-12            # it is a steady state
    assert np.isclose(T.sum(), 3.0, atol=1e-9)               # Foster, N - 1 = 3
    low = T < (1 - al) / 2
    assert low.sum() == 1 and np.isclose(T[low][0], 0.1128, atol=5e-4)
    margin = 2 * T * (1 - phi) + eta * phi - (1 - al)
    assert margin[low][0] < 0                                # Eq. (14) violated
    assert eta[low][0] < 1 - al                              # and Eq. (15) too
    assert np.linalg.eigvals(jac(mob)).real.max() < 0        # stable under the mobility
    assert np.linalg.eigvals(jac(bare)).real.max() > 0       # unstable without it


def test_closed_form_of_the_budget_jacobian():
    """J_Gamma = diag(Gamma) (I - p q^T/q.p) A with q = v*Gamma, against the field."""
    from robust_budget import (network, state, jacobian_closed_form)
    al = 0.5
    Bm, F, w0 = network(3)
    n = len(w0)
    p0, _, _, _ = state(Bm, F, w0)
    c = p0 / (al * w0 ** al)
    v = al * c * w0 ** al

    def field(y, gamma):
        w = np.exp(y)
        p, _, _, _ = state(Bm, F, w)
        price = al * c * w ** al
        mu = (price * gamma * p).sum() / (price * gamma * price).sum()
        return gamma * (p - mu * price)

    def fixed_price(y):
        w = np.exp(y)
        p, _, _, _ = state(Bm, F, w)
        return p - al * c * w ** al

    h = 1e-6
    A = np.array([(fixed_price(np.log(w0) + h * e) - fixed_price(np.log(w0) - h * e)) / (2 * h)
                  for e in np.eye(n)]).T
    rng = np.random.default_rng(0)
    for _ in range(3):
        gamma = np.exp(rng.uniform(-3, 3, n))
        Jn = np.array([(field(np.log(w0) + h * e, gamma) - field(np.log(w0) - h * e, gamma)) / (2 * h)
                       for e in np.eye(n)]).T
        Jf = jacobian_closed_form(A, v, v, gamma)
        assert np.abs(Jn - Jf).max() / np.abs(Jn).max() < 1e-6


def test_pairwise_growth_rate_does_not_depend_on_the_rates():
    """With the budget fixed, the sign along u_ef = 1_e/v_e - 1_f/v_f is rate free."""
    from robust_budget import jacobian_closed_form
    rng = np.random.default_rng(7)
    n = 6
    v = np.exp(rng.uniform(-1.5, 1.5, n))
    p = np.exp(rng.uniform(-1.5, 1.5, n))
    w = v / p
    A = rng.standard_normal((n, n)) / w[:, None]
    for e in range(n):
        for f in range(e + 1, n):
            u = np.zeros(n)
            u[e], u[f] = 1.0 / v[e], -1.0 / v[f]
            form = u @ (w * (A @ u))
            signs = set()
            for ge, gf in ((1.0, 1.0), (10.0, 1.0), (1.0, 10.0), (100.0, 3.0)):
                gamma = np.full(n, 1e-9)
                gamma[e], gamma[f] = ge, gf
                signs.add(np.sign((jacobian_closed_form(A, p, v, gamma) @ u)[e] / u[e]))
            assert len(signs) == 1
            assert next(iter(signs)) == np.sign(form)


def test_lyapunov_gives_the_second_variation():
    """V = z^T Gamma^-1 z / 2 obeys Vdot = -H(z) on the budget tangent space."""
    from robust_budget import (network, state, tangent_basis,
                               jacobian_closed_form, second_variation)
    al = 0.5
    Bm, F, w0 = network(2)
    n = len(w0)
    p, T, M, _ = state(Bm, F, w0)
    A = (1 - al) * np.diag(p) - 2 * M
    S = (A + A.T) / 2
    assert np.abs(A - A.T).max() / np.abs(A).max() < 1e-10
    Q = tangent_basis(p)
    rng = np.random.default_rng(1)
    for _ in range(10):
        gamma = np.exp(rng.uniform(-4, 4, n))
        J = jacobian_closed_form(A, p, p, gamma)
        z = Q @ rng.standard_normal(n - 1)
        assert abs(p @ z) < 1e-10 * np.abs(p).max()
        H = second_variation(z, p, M, al)
        assert abs(z @ ((1.0 / gamma) * (J @ z)) - z @ (S @ z)) < 1e-9 * max(abs(H), 1e-12)
        assert abs(H + z @ (S @ z)) < 1e-9 * max(abs(H), 1e-12)


@pytest.mark.parametrize("al", [0.37, 0.5, 0.65])
def test_fixed_budget_bound_is_H_on_one_direction(al):
    """H(1_e - s_e 1) = p_e[2T_e - (1-a) - (1+a) s_e], and that direction is
    in the budget tangent space."""
    from robust_budget import network, state, second_variation
    for seed in range(4):
        Bm, F, w0 = network(seed)
        n = len(w0)
        p, T, M, _ = state(Bm, F, w0)
        s = p / p.sum()
        e = int(np.argmin(T))
        z = -np.ones(n) * s[e]
        z[e] += 1.0
        assert abs(p @ z) < 1e-12 * np.abs(p).max()
        H = second_variation(z, p, M, al)
        formula = p[e] * (2 * T[e] - (1 - al) - (1 + al) * s[e])
        assert abs(H - formula) < 1e-10 * max(abs(formula), 1e-12)


def test_signed_minors_match_a_direct_determinant():
    """Order 1 and 2 of the P0+ family, against det of -A on each submatrix."""
    from minors import signed_minors
    rng = np.random.default_rng(3)
    A = rng.standard_normal((5, 5))
    m = signed_minors(A, 2)
    for idx, val in m[1]:
        assert abs(val - (-A[idx[0], idx[0]])) < 1e-12
    for idx, val in m[2]:
        e, f = idx
        assert abs(val - (A[e, e]*A[f, f] - A[e, f]*A[f, e])) < 1e-12


def test_order_two_failure_implies_some_rate_destabilises():
    """A stable matrix with Eq. (14) satisfied but an order-two minor negative
    is destabilised by some positive diagonal rate vector."""
    from minors import signed_minors
    n = 5
    for seed in range(400):
        rng = np.random.default_rng(seed)
        A = rng.standard_normal((n, n))
        A -= np.diag(np.diag(A))
        A += np.diag(-np.abs(rng.standard_normal(n)) - 0.3)
        if np.linalg.eigvals(A).real.max() > -1e-9:
            continue
        m = signed_minors(A, 2)
        if min(v for _, v in m[2]) >= 0:
            continue
        worst = np.linalg.eigvals(A).real.max()
        rg = np.random.default_rng(seed)
        for _ in range(400):
            G = np.exp(rg.uniform(-5, 5, n))
            worst = max(worst, np.linalg.eigvals(G[:, None]*A).real.max())
        assert worst > 1e-9
        return
    raise AssertionError("no matrix with an order-two failure was found")


def test_shear_only_minors_carry_no_extra_information():
    """Without a signal diag(w)A is symmetric, so 'stable' and 'every signed
    minor positive' agree state by state."""
    from minors import network, jacobian_fixed_price, violations
    for seed in range(4):
        Bm, F, w0, D = network(seed)
        for al in (0.37, 0.5):
            A = jacobian_fixed_price(Bm, F, D, 0.0, w0, al, signal=False)
            M = w0[:, None]*A
            assert np.abs(M - M.T).max()/np.abs(M).max() < 1e-6
            stable = np.linalg.eigvals(A).real.max() < 0
            clean = not violations(A, len(w0), tol=1e-9)
            assert stable == clean


def test_jacobian_factorises_with_the_signal():
    """A = diag(d) + diag(c) M against finite differences, M symmetric PSD, and
    c equal to the Methods criterion minus two."""
    from factor import network, state, jacobian, ALPHA
    for seed in (0, 3, 5):
        Bm, F, w0, D = network(seed)
        S0 = 20.0
        j = jacobian(Bm, F, D, S0, w0)
        lam_v = j["p"] + w0*state(Bm, F, D, S0, w0)[5]

        def field(y):
            w = np.exp(y)
            p, G, T, M, x, S = state(Bm, F, D, S0, w)
            return p + w*S - lam_v*(w/w0)**ALPHA

        h = 1e-6
        y0 = np.log(w0)
        fd = np.array([(field(y0+h*e) - field(y0-h*e))/(2*h) for e in np.eye(len(w0))]).T
        assert np.abs(j["A"] - fd).max()/np.abs(fd).max() < 1e-6
        assert np.abs(j["M"] - j["M"].T).max()/np.abs(j["M"]).max() < 1e-10
        assert np.linalg.eigvalsh(j["M"]).min() > -1e-10
        ok = np.isfinite(j["crit"])
        assert np.abs(j["c"][ok] - (j["crit"][ok] - 2.0)).max() < 1e-8


def test_similarity_to_signature_times_symmetric():
    """Gamma A ~ Sigma N', and N' carries the inertia of N for every Gamma."""
    from factor import network, jacobian
    rng = np.random.default_rng(0)
    for seed in (1, 4):
        Bm, F, w0, D = network(seed)
        j = jacobian(Bm, F, D, 20.0, w0)
        A, N, c = j["A"], j["N"], j["c"]
        for _ in range(4):
            Gam = np.exp(rng.uniform(-4, 4, len(A)))
            g = Gam*c
            s = np.sqrt(np.abs(g))
            Np = s[:, None]*N*s[None, :]
            lhs = np.sort(np.linalg.eigvals(Gam[:, None]*A).real)
            rhs = np.sort(np.linalg.eigvals(np.sign(g)[:, None]*Np).real)
            assert np.abs(lhs - rhs).max()/max(np.abs(lhs).max(), 1e-30) < 1e-8
            assert (np.sign(np.linalg.eigvalsh(Np)) == np.sign(np.linalg.eigvalsh(N))).all()
