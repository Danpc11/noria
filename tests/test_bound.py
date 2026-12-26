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
