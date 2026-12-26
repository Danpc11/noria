"""Fast checks of the every-rate stability criterion. Run with: python -m pytest tests -q"""
import numpy as np

import dstable as S


def test_criterion_against_rates():
    """(D1) strict: no rate destabilises. (D1) violated: the built rate does."""
    rng = np.random.default_rng(0)
    seen = dict(stable=0, unstable=0)
    for i in range(300):
        theta, N = S.draw(rng, 5, biased=i % 2 == 0)
        A = theta[:, None] * N
        v = S.d_stable(theta, N)
        if v == "stable":
            assert S.worst_over_rates(A, 60, i) < 0
            assert S.lyapunov_rate(theta, N, np.exp(rng.uniform(-5, 5, 5))) < 0
        elif v == "unstable":
            g = S.destabilising_rates(theta, N)
            assert np.linalg.eigvals(g[:, None] * A).real.max() > 0
        seen[v] = seen.get(v, 0) + 1
    assert seen["stable"] > 30 and seen["unstable"] > 30


def test_minors_are_the_block_conditions():
    rng = np.random.default_rng(1)
    for i in range(200):
        theta, N = S.draw(rng, 5, biased=i % 2 == 0)
        v = S.d_stable(theta, N)
        if v != "marginal":
            assert S.p0(theta[:, None] * N) == (v == "stable")


def test_null_set():
    """Signed minors all pass, yet the matrix has imaginary eigenvalues."""
    theta = np.array([1.0, 1.0, -1.0])
    N = np.array([[-1.0, -1.0, 1.0], [-1.0, -1.0, -1.0], [1.0, -1.0, 0.0]])
    A = theta[:, None] * N
    assert S.p0(A) and S.d_stable(theta, N) == "marginal"
    ev = np.linalg.eigvals(A)
    assert np.isclose(np.abs(ev.real).min(), 0, atol=1e-12)
    assert np.isclose(np.abs(ev.imag).max(), np.sqrt(2))
