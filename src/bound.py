"""
bound.py: loop-participation bound for adapting flow networks.

Any stable state of  min D = sum_e l_e <Q_e^2>/kappa_e  at fixed
V = sum_e l_e kappa_e^gamma, 0 < gamma < 1, obeys for every open edge

    T_e = C_e R_e  >=  (1-gamma)/2 + (1+gamma)/2 * s_e                      (1)

with C = kappa/l, R_e the two-point resistance between the ends of e in the whole
network and s_e = l_e kappa_e^gamma / V its share of the budget. With Foster's
theorem, sum_e T_e = N - 1, the number of open edges obeys

    E <= [2 (N-1) - (1+gamma)] / (1-gamma).                                (2)

The load enters neither (1) nor (2).
"""
import ctypes
import os
import subprocess

import numpy as np

_D = os.path.dirname(os.path.abspath(__file__))


def _load():
    """Compiled loop (relax.c), built on first use; None without a C compiler."""
    so = os.path.join(_D, "_relax.so")
    try:
        if not os.path.exists(so) or os.path.getmtime(so) < os.path.getmtime(_D + "/relax.c"):
            tmp = so + ".%d" % os.getpid()
            subprocess.run(["gcc", "-O3", "-march=native", "-ffast-math", "-shared", "-fPIC",
                            _D + "/relax.c", "-o", tmp, "-lm"], check=True)
            os.replace(tmp, so)
        f = ctypes.CDLL(so).relax
    except (OSError, subprocess.CalledProcessError):
        return None
    d, i = ctypes.c_double, ctypes.c_int
    a = np.ctypeslib.ndpointer
    I, X = a(np.int32, flags="C"), a(np.float64, flags="C")
    f.argtypes = [i, i, I, I, X, d, i, X, X, d, d, d, d, i, d, i, d, d, d, d, ctypes.POINTER(d)]
    return f


_C = _load()


def solve(n, e, l, k, F):
    u, v = e[:, 0], e[:, 1]
    C = k / l
    L = np.bincount(u * n + v, -C, n * n).reshape(n, n)
    L = L + L.T
    L[np.diag_indices(n)] = -L.sum(1)
    Z = np.zeros((n, n))
    Z[1:, 1:] = np.linalg.inv(L[1:, 1:])
    P = Z @ F
    G = ((P[u] - P[v]) ** 2).sum(1) / l ** 2
    R = Z[u, u] + Z[v, v] - 2 * Z[u, v]
    return G, R


def signal(k, sig, eta, ks=0.0):
    """Local signal and its relief exponent -dlnS/dlnk."""
    if ks > 0:
        x = (k / ks) ** eta
        return sig / (1 + x), eta * x / (1 + x)
    return sig * k ** -float(eta), eta * np.ones_like(k)


def relax_py(n, e, l, g, F, k, tol=1e-9, ns=40000, kclose=1e-9, mu=None, watch=None, sig=0.0, eta=0.0, ks=0.0):
    """Descent on ln kappa, local clock. mu=None: fixed budget (the budget of k);
    a number: fixed price, budget free."""
    V0 = np.sum(l * k ** g)
    for cfl in (0.25, 0.05, 0.01):
        x = k.copy()
        for it in range(ns):
            G, R = solve(n, e, l, x, F)
            a = x > 0
            G[a] += signal(x[a], sig, eta, ks)[0]
            w = g * x[a] ** (g - 1)
            m = np.sum(l[a] * w * G[a]) / np.sum(l[a] * w * w) if mu is None else mu
            r = (G[a] - m * w) / (G[a] + m * w)
            res = np.abs(r).max()
            if res < tol:
                break
            x[a] *= np.exp(2 * cfl * r)
            x[x < kclose * x.max()] = 0
            if mu is None:
                a = x > 0
                x[a] *= (V0 / np.sum(l[a] * x[a] ** g)) ** (1 / g)
            if watch is not None and (x[watch[0]] == 0 or x[watch[0]] > watch[1]):
                break
        if res < tol or watch is not None:
            break
    s = np.where(x > 0, l * np.where(x > 0, x, 1.0) ** g, 0) / np.sum(l[x > 0] * x[x > 0] ** g)
    return x, x / l * R, s, G, R, res


def relax(n, e, l, g, F, k, tol=1e-9, ns=40000, kclose=1e-9, mu=None, watch=None, sig=0.0, eta=0.0, ks=0.0):
    """watch=(edge, size): stop when that edge closes or outgrows the size."""
    if _C is None:
        return relax_py(n, e, l, g, F, k, tol, ns, kclose, mu, watch, sig, eta, ks)
    if F.shape[1] > n:                       # same second moments, fewer columns
        w, U = np.linalg.eigh(F @ F.T)
        F = (U * np.sqrt(np.maximum(w, 0)))[:, 1:]
    F, l = np.ascontiguousarray(F, float), np.ascontiguousarray(l, float)
    u, v = e[:, 0].astype(np.int32), e[:, 1].astype(np.int32)
    V0, r = np.sum(l * k ** g), ctypes.c_double()
    for cfl in (0.25, 0.05, 0.01):
        x = np.array(k, float)
        it = _C(n, len(l), u, v, l, g, F.shape[1], F, x, V0, -1.0 if mu is None else mu, cfl,
                tol, ns, kclose, -1 if watch is None else int(watch[0]),
                0.0 if watch is None else float(watch[1]), float(sig), float(eta), float(ks), ctypes.byref(r))
        if r.value < tol or it < 0:
            break
    G, R = solve(n, e, l, x, F)
    o = x > 0
    s = np.where(o, l * np.where(o, x, 1.0) ** g, 0) / np.sum(l[o] * x[o] ** g)
    return x, x / l * R, s, G, R, r.value


def loads(kind, n, rng):
    """Columns f_m with <I I^T> = F F^T; every column sums to zero."""
    if kind == "moving sink":
        F = np.zeros((n, n - 1))
        F[0] = 1
        F[np.arange(1, n), np.arange(n - 1)] = -1
    elif kind == "random pairs":
        F = np.zeros((n, 3 * n))
        for j in range(F.shape[1]):
            a, b = rng.choice(n, 2, replace=False)
            if j < n and j not in (a, b):    # every node carries a load at least once
                a = j
            F[a, j], F[b, j] = 1, -1
    elif kind == "white":
        F = rng.standard_normal((n, 3 * n))
        F -= F.mean(0)
    else:
        raise ValueError(kind)
    return F / np.sqrt(F.shape[1])


def fluct(n, a):
    """Steady distributed demand plus independent sink fluctuations of relative
    amplitude a; the inlet (node 0) balances both."""
    q = np.full(n, -1.0 / (n - 1))
    q[0] = 1.0
    F = np.zeros((n, n))
    F[:, 0] = q
    F[0, 1:] = a / (n - 1)
    F[np.arange(1, n), np.arange(1, n)] = -a / (n - 1)
    return F


def margin(n, e, l, g, k, F, sig=0.0, eta=0.0, ks=0.0):
    """z^T H z / q_i for z = e_i - s_i 1: non-negative at every stable state under a
    fixed budget, with a local signal sig * kappa^-eta. Returns T, s, phi, margin."""
    G, R = solve(n, e, l, k, F)
    o = k > 0
    sg, eta = signal(k[o], sig, eta, ks)
    p, S = l[o] * k[o] * G[o], l[o] * k[o] * sg
    q = p + S
    T, s = k[o] / l[o] * R[o], q / q.sum()
    c = (1 - g) * q - eta * S
    z2 = c * (1 - 2 * s) + s ** 2 * c.sum()
    m = 2 * (p * T - 2 * s * p + s ** 2 * p.sum()) - z2
    return T, s, S / q, m / q


def rhs(T, s, g):
    return (1 - g) / 2 + (1 + g) / 2 * s


def emax(n, g):
    return (2 * (n - 1) - (1 + g)) / (1 - g)
