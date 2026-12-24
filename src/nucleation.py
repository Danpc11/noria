"""
nucleation.py: opening of a closed vessel at fixed endothelial budget.

Model (one conductivity kappa_e per edge, length l_e, V = sum l kappa^gamma = V0)

    d kappa_e / dt = G_e + lam * m_e - mu * gamma * kappa_e^(gamma-1)

G_e = <(dphi_e)^2> / l_e^2 is the mean squared pressure gradient over the demand
ensemble (one inlet, each other node a unit sink in its own realisation), m_e the
tissue signal and mu the multiplier that keeps V = V0.

Closed edges carry EXACTLY zero conductance (no numerical floor), so no floored
edge can enter mu. Tissue: P1 finite elements on the triangles of the lattice.

Single-edge theory used and tested here. A closed edge (u,v) sees the parent
network through its open-circuit drop and its two-point resistance R:

    G(k) = <dphi0^2> / (l + k R)^2                      (rank-one update, exact)
    sign f(k) = sign[ G(k) + lam m - mu0 gamma k^(gamma-1) ]

with mu0 the multiplier of the parent: including the sprout in mu changes the
size of f but not its sign.
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from noria import Net                       # noqa: E402
from fem_tissue import assemble             # noqa: E402


def make_net(nx, seed, jitter=0.20):
    """Periodic triangular lattice with quenched geometric disorder.

    Net(seed=...) alone changes nothing when every node is a sink, so replicates
    need real disorder: node positions are displaced uniformly in a disc of
    radius `jitter` (lattice units) and lengths and elements are recomputed.
    """
    net = Net(nx, nx, seed=0, periodic_y=True)
    rng = np.random.default_rng(seed)
    r = jitter * np.sqrt(rng.random(net.N))
    a = 2 * np.pi * rng.random(net.N)
    net.pos = net.pos + np.c_[r * np.cos(a), r * np.sin(a)]
    d = net.pos[net.edges[:, 0]] - net.pos[net.edges[:, 1]]
    d[:, 1] -= net.Ly * np.round(d[:, 1] / net.Ly)
    net.l = np.linalg.norm(d, axis=1)
    return net


class Model:
    def __init__(self, net, gamma, lam=0.0, base=0.4, ld=0.20, lm=0.15, kc=0.5,
                 Ostar=0.0, r_tum=0.35, cons=1.0, tissue="fem",
                 coupling="add"):
        self.net, self.gamma, self.lam = net, float(gamma), float(lam)
        self.kc, self.Ostar = kc, float(Ostar)
        self.u, self.v = net.edges[:, 0], net.edges[:, 1]
        self.l = net.l
        self.V0 = float(np.sum(self.l * base ** gamma))
        L = float(net.nx - 1)
        self.D_O, self.D_m = (ld * L) ** 2, (lm * L) ** 2
        self.tissue = tissue
        # add: drive = G + lam m.   mult: drive = G (1 + lam m), signals that add
        # on a logarithmic scale, so the signal amplifies flow and is inert without it
        self.coupling = coupling
        if tissue == "fem":
            K, M, _, _ = assemble(net)
            self.K, self.Mm = K.toarray(), M.toarray()
        else:
            self.K, self.Mm = net.Llat.toarray(), np.eye(net.N)
        self.Gm = np.linalg.solve(self.Mm + self.D_m * self.K, self.Mm)
        c = net.pos.mean(axis=0)
        d = net.pos - c
        d[:, 1] -= net.Ly * np.round(d[:, 1] / net.Ly)
        self.tum = np.hypot(d[:, 0], d[:, 1]) <= r_tum * L
        self.set_cons(cons)

    def set_cons(self, c):
        self.cons = float(c)
        r = np.where(self.tum, np.sqrt(c), 1.0)
        A = r[:, None] * self.Mm * r[None, :] + self.D_O * self.K
        self.GO = np.linalg.inv(A)

    # ------------------------------------------------------------- flow
    def flow(self, k):
        n, C = self.net, k / self.l
        N, g = n.N, n.ground
        Lp = np.zeros((N, N))
        np.add.at(Lp, (self.u, self.v), -C)
        Lp += Lp.T
        Lp[np.diag_indices(N)] = -Lp.sum(axis=1)
        keep = n.keep
        Z = np.zeros((N, N))
        Z[np.ix_(keep, keep)] = np.linalg.inv(Lp[np.ix_(keep, keep)])
        X = (Z[self.u] - Z[self.v])[:, keep]        # drop of every edge, every sink
        return Z, X

    def state(self, k):
        Z, X = self.flow(k)
        G = np.mean(X ** 2, axis=1) / self.l ** 2
        # delivery: flow times exchange efficiency, which falls with calibre
        s = k * np.mean(np.abs(X), axis=1) / (1.0 + (k / self.kc) ** 2)
        O = h = None
        m = np.zeros(self.net.E)
        if self.lam or self.Ostar == 0.0:
            load = np.bincount(self.u, 0.5 * s, self.net.N) + \
                np.bincount(self.v, 0.5 * s, self.net.N)
            O = self.GO @ load
            h = np.maximum(0.0, self.Ostar - O)
            mn = self.Gm @ h
            m = 0.5 * (mn[self.u] + mn[self.v])
        drive = G * (1 + self.lam * m) if self.coupling == 'mult' else G + self.lam * m
        return dict(G=G, m=m, O=O, h=h, Z=Z, drive=drive)

    def mu(self, k, drive):
        a = k > 0
        w = self.gamma * k[a] ** (self.gamma - 1)
        return float(np.sum(self.l[a] * w * drive[a]) / np.sum(self.l[a] * w * w))

    def project(self, k):
        a = k > 0
        V = np.sum(self.l[a] * k[a] ** self.gamma)
        k = k.copy()
        k[a] *= (self.V0 / V) ** (1 / self.gamma)
        return k

    def residual(self, k, st=None):
        """max over open edges of |f| / (cost + drive)."""
        st = st or self.state(k)
        a = k > 0
        cost = self.mu(k, st["drive"]) * self.gamma * k[a] ** (self.gamma - 1)
        return float(np.max(np.abs(st["drive"][a] - cost) / (st["drive"][a] + cost)))

    # --------------------------------------------------------- relaxation
    def relax(self, k, cfl=0.25, tol=1e-9, max_steps=20000, kclose=1e-7, trace=None):
        """Integrate dx/dt = f/kappa, x = ln kappa, with a step that is implicit
        in the local cost term only, so thin edges do not set the step.
        An edge is closed below kclose * max(kappa); the caller can certify that
        this lies inside the collapsing basin (see `barrier`)."""
        k = self.project(k)
        res = np.inf
        for n in range(max_steps):
            st = self.state(k)
            a = k > 0
            d, ka = st["drive"][a], k[a]
            cost = self.mu(k, st["drive"]) * self.gamma * ka ** (self.gamma - 1)
            res = float(np.max(np.abs(d - cost) / (d + cost)))
            if trace is not None:
                trace(n, k, res)
            if res < tol:
                break
            # local clock tau_e = kappa/(drive+cost): same fixed points and the
            # same sign of every component as the unscaled law
            k[a] = ka * np.exp(cfl * 2 * (d - cost) / (d + cost))
            k[k < kclose * k.max()] = 0.0
            k = self.project(k)
        return k, res, n

    def rest(self, k0, tol=1e-7, max_steps=8000):
        """relax with step refinement from the same start: a large step can
        sustain a spurious oscillation that disappears when the step shrinks."""
        for cfl, ns in ((0.25, max_steps), (0.05, 2 * max_steps), (0.01, 4 * max_steps)):
            k, res, n = self.relax(k0, cfl=cfl, tol=tol, max_steps=ns)
            if res < tol:
                break
        self.cfl_used = cfl
        return k, res, n

    def integrate(self, k, T=np.inf, eps=0.02, max_steps=200000, tol=1e-6,
                  kclose=1e-7, watch=None):
        """Unscaled law d kappa/dt = f, explicit, |d ln kappa| <= eps per step.
        Reference integrator for the fate tests."""
        k = self.project(k)
        t = 0.0
        for n in range(max_steps):
            st = self.state(k)
            a = k > 0
            d, ka = st["drive"][a], k[a]
            cost = self.mu(k, st["drive"]) * self.gamma * ka ** (self.gamma - 1)
            g = (d - cost) / ka
            if np.max(np.abs(d - cost) / (d + cost)) < tol or t >= T:
                break
            if watch is not None and watch(t, k):
                break
            dt = eps / np.max(np.abs(g))
            k[a] = ka * np.exp(dt * g)
            t += dt
            k[k < kclose * k.max()] = 0.0
            k = self.project(k)
        return k, t, n

    # ------------------------------------------------------ single-edge theory
    def closed(self, k, st=None):
        """Theory for every closed edge of a relaxed parent state."""
        st = st or self.state(k)
        e = np.where(k == 0)[0]
        Z = st["Z"]
        u, v = self.u[e], self.v[e]
        R = Z[u, u] + Z[v, v] - 2 * Z[u, v]
        return dict(e=e, R=R, G0=st["G"][e], m=st["m"][e], l=self.l[e],
                    mu0=self.mu(k, st["drive"]))

    def drive_theory(self, c, kappa):
        G = c["G0"] / (1 + kappa * c["R"] / c["l"]) ** 2
        return G * (1 + self.lam * c["m"]) if self.coupling == "mult" \
            else G + self.lam * c["m"]

    def f_theory(self, c, kappa):
        """Sign-exact field on closed edges at trial calibre kappa (broadcast)."""
        return self.drive_theory(c, kappa) - \
            c["mu0"] * self.gamma * kappa ** (self.gamma - 1)

    def barrier(self, c, n=800):
        """Roots of f along the calibre axis, up to the calibre that would spend
        the whole budget on that edge. Returns (kc, ks): the critical calibre
        (first upward crossing) and the stable calibre above it (first downward
        crossing); NaN where there is none. kc without ks means that a sprout
        above threshold has no stable calibre: it grows until the budget stops it.
        """
        top = (self.V0 / c["l"]) ** (1 / self.gamma)
        x = np.linspace(np.log(1e-9), 0.0, n)[:, None] + np.log(top)
        F = self.f_theory(c, np.exp(x))
        kc = np.full(len(top), np.nan)
        ks = np.full(len(top), np.nan)

        def root(j, i, up):
            cj = {q: (y[j] if np.ndim(y) else y) for q, y in c.items()}
            lo, hi = x[i, j], x[i + 1, j]
            for _ in range(60):
                mid = 0.5 * (lo + hi)
                if (self.f_theory(cj, np.exp(mid)) > 0) == up:
                    hi = mid
                else:
                    lo = mid
            return np.exp(hi)

        for j in range(len(top)):
            pos = F[:, j] > 0
            if pos[0]:
                kc[j], i0 = 0.0, 0
            else:
                up = np.where(~pos[:-1] & pos[1:])[0]
                if len(up) == 0:
                    continue
                i0 = up[0]
                kc[j] = root(j, i0, True)
            dn = np.where(pos[i0:-1] & ~pos[i0 + 1:])[0]
            if len(dn):
                ks[j] = root(j, i0 + dn[0], False)
        return kc, ks


def healthy(net, gamma, seed, **kw):
    """Relaxed state without signal, from a disordered uniform start."""
    m = Model(net, gamma, lam=0.0, **kw)
    k0 = 0.4 * np.exp(0.3 * np.random.default_rng(1000 + seed).standard_normal(net.E))
    k, res, n = m.relax(k0)
    return k, res, n
