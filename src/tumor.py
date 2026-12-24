"""
tumor.py: angiogenesis in a tissue with a tumor, and withdrawal of its signal (tumor.c).

Signal of a vessel: S = S0 ln(1 + x), x = D/Q. Its relief exponent follows from Q ~ w^(1-T):
    eta = (1 - T) x / [(1 + x) ln(1 + x)]
so it falls below 1 - alpha when the demand D exceeds the flow Q by a finite factor.
"""
import ctypes
import os
import subprocess

import numpy as np

import bound as B
from nucleation import make_net

_D = os.path.dirname(os.path.abspath(__file__))
_so = os.path.join(_D, "_tumor.so")
if not os.path.exists(_so) or os.path.getmtime(_so) < os.path.getmtime(_D + "/tumor.c"):
    subprocess.run(["gcc", "-O3", "-march=native", "-ffast-math", "-shared", "-fPIC", _D + "/tumor.c",
                    "-o", _so + ".%d" % os.getpid(), "-lm"], check=True)
    os.replace(_so + ".%d" % os.getpid(), _so)
_f = ctypes.CDLL(_so).tumor
_d, _i, _a = ctypes.c_double, ctypes.c_int, np.ctypeslib.ndpointer
_I, _X = _a(np.int32, flags="C"), _a(np.float64, flags="C")
_f.argtypes = [_i, _i, _I, _I, _X, _d, _i, _X, _X, _d, _X, _d, _d, _d, _d, _i, _d, _X, _X,
               ctypes.POINTER(_d)]


class Tissue:
    """Disordered periodic lattice; the inlet is node 0 and the tumor a disc."""

    def __init__(self, seed, g, size=10, r_tum=0.3, amp=3.0):
        net = make_net(size, seed)
        p = np.r_[net.inlet, np.delete(np.arange(net.N), net.inlet)]
        n = net.N
        self.e, self.l, self.n, self.g = np.argsort(p)[net.edges], np.ascontiguousarray(net.l, float), net.N, g
        self.pos, self.Ly = net.pos[p], net.Ly
        self.u, self.v = self.e[:, 0].astype(np.int32), self.e[:, 1].astype(np.int32)
        F = B.fluct(self.n, amp)
        w, U = np.linalg.eigh(F @ F.T)
        self.F = np.ascontiguousarray((U * np.sqrt(np.maximum(w, 0)))[:, 1:])
        c = self.pos.mean(0)
        x = self.pos - c
        x[:, 1] -= self.Ly * np.round(x[:, 1] / self.Ly)
        self.tum = np.hypot(*x.T) < r_tum * (size - 1)
        self.te = self.tum[self.u] | self.tum[self.v]          # vessels of the tumor
        # host: shear alone, normoxic
        k0 = np.exp(0.5 * np.random.default_rng(seed).standard_normal(len(self.l)))
        self.V0 = float(np.sum(self.l * k0 ** g))
        self.D, self.kmin = np.zeros(len(self.l)), 1e-9 * k0.max()
        k, G = self.relax(k0, 0.0)[:2]
        o = k > 0
        self.host = k
        self.G0, self.k0 = float(np.median(G[o])), float(np.median(k[o]))
        self.Q0 = float(np.median(k[o] * np.sqrt(G[o])))
        self.price = float(np.sum(self.l[o] * k[o] ** (g - 1) * G[o]) / np.sum(self.l[o] * g * k[o] ** (2 * g - 2)))

    def demand(self, tumor, host=0.0):
        """Flow demanded around each vessel, in units of the median flow of the host."""
        self.D = np.where(self.te, tumor, host) * self.Q0

    def relax(self, k, S0, mu=None, tol=1e-6, ns=20000, V=None):
        m, r = len(self.l), ctypes.c_double()
        G, S = np.zeros(m), np.zeros(m)
        for cfl in (0.25, 0.05):
            x = np.array(k, float)
            _f(self.n, m, self.u, self.v, self.l, self.g, self.F.shape[1], self.F, self.D, S0, x,
               self.V0 if V is None else V, -1.0 if mu is None else mu, cfl, tol, ns, self.kmin / x.max(),
               G, S, ctypes.byref(r))
            if r.value < tol:
                break
        return x, G, S, r.value

    def eta(self, k, G, T):
        """Relief exponent of the signal of every open vessel."""
        o = k > 0
        x = np.where(o, self.D / np.where(o, k * np.sqrt(G), 1), 0)
        with np.errstate(divide="ignore", invalid="ignore"):
            return np.where(x > 0, (1 - T) * x / ((1 + x) * np.log1p(x)), 0)

    def T(self, k):
        R = B.solve(self.n, self.e, self.l, k, self.F)[1]
        o = k > 0
        s = np.where(o, self.l * np.where(o, k, 1.0) ** self.g, 0)
        return k / self.l * R, s / s.sum()
