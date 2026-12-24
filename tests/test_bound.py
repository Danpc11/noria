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
