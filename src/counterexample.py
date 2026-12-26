#!/usr/bin/env python3
"""Eqs. (14) and (15) are sufficient, not necessary, when the signal couples the vessels.

    python3 src/counterexample.py

Those conditions come from a second variation, and a second variation decides
stability only where the field descends a potential. It does when the signal of a
vessel is a function of its own weight. The metabolic signal of Eq. (16),
S = S0 ln(1 + D/Q), is a function of the flow, hence of every weight, and then the
field is not a gradient: its Jacobian is not symmetrizable by any positive diagonal.

This four-node network shows both consequences at alpha = 1/2. One vessel has
T = 0.113 and eta = 0.463, so Eq. (14) fails by 0.039, and the state is stable
under the mobility used in the paper. And stability is no longer a property of the
state: the same state is unstable under the bare difference between drive and
price, and under most positive mobilities.

Requires numpy and scipy.
"""
import numpy as np
from scipy.integrate import solve_ivp

B = np.array([[-1.,  1.,  0.,  0.],
              [-1.,  0.,  1.,  0.],
              [ 0.,  0., -1.,  1.],
              [ 0.,  0., -1.,  1.]])                  # vessel x node
F = np.array([[ 0.432665284839135  ,  0.5242323989236589 , -0.2074733142009002 , -0.32528278737624905],
              [ 0.171169217774585  ,  0.1169715376165199 ,  0.630943667014258  , -0.3418362159731766 ],
              [-0.745855675277665  , -0.3296792575476012 , -0.2270822375110867 ,  0.18953283578590763],
              [ 0.14202117266394504, -0.3115246789925778 , -0.19638811530227107,  0.4775861675635181 ]])
w0 = np.array([0.06779641608601472, 0.0744344503693359, 0.03245986297894321, 0.2554300473588905])
D  = np.array([0.775590415587647, 1.8244910813189337, 0.1181908214556762, 0.00324226316335151])
S0, al = 75.4391383302293, 0.5


def state(w):
    """Shear drive, loop participation, D/Q and the signal, at the weights w."""
    P = np.linalg.pinv(B.T @ (w[:, None] * B))
    G = ((B @ P @ F) ** 2).mean(1)                     # <Delta^2>
    T = w * np.einsum("ij,jk,ik->i", B, P, B)
    x = D / (w * np.sqrt(G))
    return G, T, x, S0 * np.log1p(x)


G, T, x, S = state(w0)
c = (G + S) / (al * w0 ** (al - 1))                    # prices that make w0 stationary
eta = (1 - T) * x / ((1 + x) * np.log1p(x))
phi = S / (G + S)


def drive_minus_price(y):
    """The field of Eq. (1) in ln w, with no mobility factor."""
    w = np.exp(y)
    G, _, _, S = state(w)
    return G + S - al * c * w ** (al - 1)


def rhs(t, y):
    """The same field under the mobility used in Methods."""
    w = np.exp(y)
    G, _, _, S = state(w)
    price = al * c * w ** (al - 1)
    return (G + S - price) / (G + S + price)


def jac(f):
    return np.array([(f(np.log(w0) + 1e-6 * e) - f(np.log(w0) - 1e-6 * e)) / 2e-6
                     for e in np.eye(len(w0))]).T


print("stationary to %.1e" % np.abs(drive_minus_price(np.log(w0))).max())
print("T                ", T.round(4), "  (Foster: sum = %.4f, N-1 = 3)" % T.sum())
print("eta              ", eta.round(4), "  1 - alpha =", 1 - al)
print("phi              ", phi.round(4))
print("Eq. (14) margin  ", (2 * T * (1 - phi) + eta * phi - (1 - al)).round(4), " (negative = violated)")
print("below the limit  ", T < (1 - al) / 2)

print("\nunder the mobility of Methods:")
ev = np.linalg.eigvals(jac(lambda y: rhs(0, y)))
print("  eigenvalues", np.sort(ev.real).round(5), " max Re = %+.4g -> stable" % ev.real.max())
for s in range(6):
    y0 = np.log(w0) + 0.02 * np.random.default_rng(s).standard_normal(len(w0))
    z = solve_ivp(rhs, (0, 8000), y0, method="LSODA", rtol=1e-10, atol=1e-12)
    print("  perturbation %.3f -> final deviation %.1e" % (np.abs(y0 - np.log(w0)).max(),
                                                           np.abs(z.y[:, -1] - np.log(w0)).max()))

print("\nunder the bare field, and under random positive mobilities:")
Df = jac(drive_minus_price)
ev = np.linalg.eigvals(Df)
print("  eigenvalues", np.sort(ev.real).round(4), " max Re = %+.4g -> unstable" % ev.real.max())
print("  asymmetry ||Df - Df^T|| / ||Df|| = %.3f" % (np.linalg.norm(Df - Df.T) / np.linalg.norm(Df)))
tol = 1e-9 * np.abs(Df).max()            # entries below this are numerical zeros
pairs = [(i, j) for i in range(4) for j in range(i)
         if Df[i, j] * Df[j, i] < 0 and min(abs(Df[i, j]), abs(Df[j, i])) > tol]
print("  pairs with Df_ij Df_ji < 0:", pairs, "-> no positive diagonal symmetrizes it")
rng = np.random.default_rng(0)
flip = sum(np.linalg.eigvals(np.exp(rng.uniform(-3, 3, 4))[:, None] * Df).real.max() > 0
           for _ in range(2000))
print("  %d of 2000 random positive mobilities make this state unstable" % flip)
