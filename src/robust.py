#!/usr/bin/env python3
"""The signal condition is the diagonal of the Jacobian, hence necessary for robust stability.

    python3 src/robust.py

Equations (14) and (15) of the manuscript are derived from a second variation,
which decides stability only where the field descends a potential. The metabolic
signal depends on the flow and couples the vessels, so there is no potential and
the derivation does not apply. This script shows that the conditions survive
anyway, under a reading of stability that does not depend on the adaptation rates.

Write the law of Eq. (1) in x = ln w as  dx_e/dt = Gamma_e f_e(x),  Gamma_e > 0.
At fixed price, and for any signal S_e, the diagonal of the Jacobian of f is

    df_e/dx_e = -(<Delta_e^2> + S_e) [ 2 T_e (1 - phi_e) + eta_e phi_e - (1 - alpha) ]

exactly, the bracket being the margin of Eq. (14). The prefactor is the total
drive and is positive, so the margin is negative exactly when the diagonal entry
is positive. And a positive diagonal entry is enough to destabilize: take
Gamma_e = 1 and Gamma_f = epsilon for f != e; as epsilon -> 0 the spectrum of
Gamma Df tends to {df_e/dx_e} together with n-1 zeros, so for small epsilon one
eigenvalue sits near df_e/dx_e > 0.

Hence the condition is necessary for stability that holds whatever the adaptation
rates are, with no potential and for any signal. A state that violates it is
stable only for a restricted set of rates.
"""
import itertools

import numpy as np


def network(n_node=6, n_edge=10, seed=0, S0=20.0):
    """A random connected network with loads, weights and demands."""
    r = np.random.default_rng(seed)
    E = []
    while len(E) < n_edge:
        a, b = r.integers(0, n_node, 2)
        if a != b and (a, b) not in E and (b, a) not in E:
            E.append((int(a), int(b)))
    B = np.zeros((n_edge, n_node))
    for i, (a, b) in enumerate(E):
        B[i, a], B[i, b] = -1, 1
    F = r.standard_normal((n_node, 3))
    F -= F.mean(0)                                  # loads must sum to zero
    w = np.exp(0.6 * r.standard_normal(n_edge))
    D = np.exp(r.uniform(-3, 1, n_edge))
    return B, F, w, D, S0


def state(B, F, D, S0, w):
    """Shear drive, loop participation, D/Q and the metabolic signal."""
    P = np.linalg.pinv(B.T @ (w[:, None] * B))
    G = ((B @ P @ F) ** 2).mean(1)
    T = w * np.einsum("ij,jk,ik->i", B, P, B)
    x = D / (w * np.sqrt(G))
    return G, T, x, S0 * np.log1p(x)


def field_and_margin(B, F, D, S0, w0, al):
    """The field in ln w that holds w0 stationary, and the margin of Eq. (14)."""
    G, T, x, S = state(B, F, D, S0, w0)
    c = (G + S) / (al * w0 ** (al - 1))             # prices that make w0 stationary
    eta = (1 - T) * x / ((1 + x) * np.log1p(x))
    phi = S / (G + S)
    margin = 2 * T * (1 - phi) + eta * phi - (1 - al)

    def f(y):
        w = np.exp(y)
        G, _, _, S = state(B, F, D, S0, w)
        return G + S - al * c * w ** (al - 1)

    return f, margin, G + S, T


def jacobian(f, y0, h=1e-6):
    return np.array([(f(y0 + h * e) - f(y0 - h * e)) / (2 * h)
                     for e in np.eye(len(y0))]).T


def check_identity(n=40, al=0.5):
    worst, agree, tot = 0.0, 0, 0
    for seed in range(n):
        B, F, w0, D, S0 = network(seed=seed)
        f, margin, drive, _ = field_and_margin(B, F, D, S0, w0, al)
        d = np.diag(jacobian(f, np.log(w0)))
        pred = -drive * margin
        worst = max(worst, np.abs(d - pred).max() / max(np.abs(pred).max(), 1e-30))
        agree += int((np.sign(d) == np.sign(pred)).sum())
        tot += len(d)
    return worst, agree, tot


def destabilize(Df, e, eps):
    """Spectrum of Gamma Df with Gamma_e = 1 and eps elsewhere."""
    M = np.full(len(Df), eps)
    M[e] = 1.0
    return np.linalg.eigvals(M[:, None] * Df).real.max()


if __name__ == "__main__":
    worst, agree, tot = check_identity()
    print("IDENTITY   df_e/dx_e = -(<Delta^2> + S) * margin_e")
    print("  40 random networks, %d vessels: worst relative error %.1e, signs agree %d/%d"
          % (tot, worst, agree, tot))

    print("\nNECESSITY  a vessel with a negative margin admits a destabilizing Gamma")
    shown = 0
    for seed in range(200):
        B, F, w0, D, S0 = network(seed=seed)
        f, margin, drive, T = field_and_margin(B, F, D, S0, w0, 0.5)
        if margin.min() >= 0:
            continue
        Df = jacobian(f, np.log(w0))
        e = int(np.argmin(margin))
        print("  network %d, vessel %d: T=%.3f margin=%+.4f, diagonal=%+.3f"
              % (seed, e, T[e], margin[e], np.diag(Df)[e]))
        for eps in (1.0, 1e-1, 1e-2, 1e-3):
            print("      Gamma = 1 on it, %-6g elsewhere -> max Re = %+.4f"
                  % (eps, destabilize(Df, e, eps)))
        shown += 1
        if shown == 3:
            break
    print("\n  the eigenvalue converges to the diagonal entry, as the argument says.")
