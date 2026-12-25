"""
noria.py - core of the NORIA package (non-reciprocal vascular remodeling).

Changes with respect to vasculo.py (the three that matter):

  (1) ANALYTIC JACOBIAN. The finite-difference Jacobian of a field with a
      freezing rule is not reliable near the pruning floor: it is the
      documented origin of the three spurious positive eigenvalues. Here the
      Jacobian is derived in closed form, including the chain
          k -> Q -> O2 -> hypoxia -> morphogen -> k
      and the budget multiplier. The only non-smooth ingredient
      (max(0, O*-O) and the pruning floor) enters as an explicit mask, so
      that it is known exactly where the field is not differentiable.

  (2) HARD BUDGET WITHOUT ZOMBIES. In v1, project() rescaled EVERY edge,
      including those frozen at kmin; with s>1 that lifted them above the
      floor, unfroze them and let them come back. That is the main
      hypothesis for the disagreement 127 vs 254 live edges between the two
      solvers. Here death is absorbing (a persistent `dead` mask) and the
      reprojection touches only live, non-host edges.

  (3) COOPTION. A subset H of edges represents pre-existing host vessels.
      They are not paid for out of the endothelial budget of the tumor
      (they do not enter V), they have a floor of their own (they cannot thin
      below their host caliber) and they follow a shear rule with a price of
      their own, nu_h, calibrated at the early stage. As the flow through them
      grows, they dilate: it is the missing mechanism for reproducing
      d_max 27 -> 186 um and for the hypoxia to persist (chi(k) -> 0 in a large
      vessel => it transports and does not deliver).

Convention: k_e intrinsic conductivity (prop. to r^4), C_e = k_e/l_e,
            metabolic cost l_e k_e^gamma, gamma = b/2, x_bifurc = 2 + b.
"""
from __future__ import annotations

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from scipy.linalg import eig, qr


# ----------------------------------------------------------------- geometry
def triangular_lattice(nx=12, ny=12, periodic_y=False):
    """Triangular lattice. With periodic_y the rows close on themselves.

    Why periodic in the transverse direction: the morphogen generated at the
    boundary of the domain reaches an appreciable fraction of the interior
    (with lm_rel = 0.3, a third of the domain), so that on open lattices the
    "interface" that governs the dynamics is the EXTERNAL boundary and not a
    tissue interface (FORMALISM 16.5). Closing the transverse direction leaves
    only two boundaries, the arterial inlet and the outlet, which is what a
    slice of perfused tissue really has.

    It requires an even ny so that the parity of the row shift matches on
    closing the cylinder.
    """
    if periodic_y and ny % 2:
        raise ValueError("periodic_y requires an even ny (parity of the rows)")
    pos, idx = [], {}
    for j in range(ny):
        for i in range(nx):
            idx[(i, j)] = len(pos)
            pos.append((i + 0.5 * (j % 2), j * np.sqrt(3) / 2))
    pos = np.array(pos)
    edges = set()
    for (i, j), a in idx.items():
        cand = [(i + 1, j)]
        cand += [(i - 1, j + 1), (i, j + 1)] if j % 2 == 0 else [(i, j + 1), (i + 1, j + 1)]
        for (ci, cj) in cand:
            if periodic_y:
                cj = cj % ny
            c = (ci, cj)
            if c in idx and idx[c] != a:
                edges.add((min(a, idx[c]), max(a, idx[c])))
    return pos, np.array(sorted(edges))


class Net:
    """Geometry + constant operators + ensemble of fluctuating demand."""

    def __init__(self, nx=12, ny=12, n_real=None, seed=0, stationary=False,
                 periodic_y=False):
        self.periodic_y = bool(periodic_y)
        self.Ly = ny * np.sqrt(3) / 2.0
        self.pos, self.edges = triangular_lattice(nx, ny, periodic_y)
        self.N, self.E = len(self.pos), len(self.edges)
        self.nx, self.ny = nx, ny
        d = self.pos[self.edges[:, 0]] - self.pos[self.edges[:, 1]]
        if self.periodic_y:            # minimum-image convention in y
            d[:, 1] -= self.Ly * np.round(d[:, 1] / self.Ly)
        self.l = np.linalg.norm(d, axis=1)
        self.mid = 0.5 * (self.pos[self.edges[:, 0]] + self.pos[self.edges[:, 1]])

        rows = np.repeat(np.arange(self.E), 2)
        cols = self.edges.ravel()
        vals = np.tile([1.0, -1.0], self.E)
        self.B = sp.csr_matrix((vals, (rows, cols)), shape=(self.E, self.N))
        self.Llat = (self.B.T @ self.B).tocsc()
        self.A_en = sp.csr_matrix(
            (np.full(2 * self.E, 0.5), (rows, cols)), shape=(self.E, self.N))
        self.A_ne = self.A_en.T.tocsr()

        xs, ys = self.pos[:, 0], self.pos[:, 1]
        self.inlet = int(np.argmin(xs + 1e-3 * np.abs(ys - ys.mean())))
        self.ground = self.inlet
        self.keep = np.setdiff1d(np.arange(self.N), [self.ground])
        self.Bd = np.asarray(self.B.todense())
        self.Bk = self.Bd[:, self.keep]

        if stationary:
            self.q = np.full(self.N, -1.0 / (self.N - 1)); self.q[self.inlet] = 1.0
            # STATIONARY DISTRIBUTED DEMAND: a single realization with the
            # arterial source and ALL the sinks at once. It is the classical
            # Hu-Cai / Ronellenfitsch load, which at gamma > 1 sustains
            # loops: it allows stationary and fluctuating loads to be compared
            # at equal topology, which is impossible with a single
            # source-sink pair, where the optimum is always a tree.
            self.Qmat = self.q[self.keep][:, None].copy()
            self.M = 1
            self.stationary = True
            return
        self.stationary = False
        # Corson-Katifori ensemble: fixed source, a different sink each time
        sinks = np.setdiff1d(np.arange(self.N), [self.inlet])
        if n_real is not None and n_real < len(sinks):
            sinks = np.sort(np.random.default_rng(seed).choice(
                sinks, size=n_real, replace=False))
        self.sinks = sinks
        self.w_sink = np.ones(len(sinks))
        Qm = np.zeros((self.N, len(sinks)))
        Qm[self.inlet, :] = 1.0
        Qm[sinks, np.arange(len(sinks))] = -1.0
        self.Qmat = Qm[self.keep, :]
        self.M = len(sinks)

    def set_sink_weights(self, w):
        """Extraction weights per sink: realization j now moves w_j.

        It is the only knob through which NEW DEMAND enters. In the
        Corson-Katifori ensemble every node is a sink in its own realization, so
        that raising w_j raises the flow crossing the network toward node j and,
        with it, the pressure drop in its neighborhood. It is the network
        version of "the tumor grows and the new tissue asks for perfusion":
        angiogenesis is triggered by new demand, not by the reopening of edges
        in a fixed demand field (FORMALISM 24.4).

        The budget V0 is NOT touched: what changes is the load, not the material.
        """
        if getattr(self, "stationary", False):
            raise ValueError("per-sink weights only in the fluctuating ensemble")
        w = np.asarray(w, float)
        if w.shape != (self.M,):
            raise ValueError("w must have one weight per sink")
        if np.any(w < 0):
            raise ValueError("the extraction weights cannot be negative")
        self.w_sink = w
        Qm = np.zeros((self.N, self.M))
        Qm[self.inlet, :] = w
        Qm[self.sinks, np.arange(self.M)] = -w
        self.Qmat = Qm[self.keep, :]
        return self.Qmat

    # --------------------------------------------------------- geometry
    def boundary(self):
        """Mask of boundary nodes (degree lower than that of the interior)."""
        deg = np.bincount(self.edges.ravel(), minlength=self.N)
        return deg < deg.max()

    def boundary_fraction(self):
        return float(self.boundary().mean())

    def interior(self):
        return ~self.boundary()

    def diffusion(self, ld_rel, lm_rel, kcons=1.0):
        """D_O and D_m from diffusion lengths RELATIVE TO THE DOMAIN.

        The tissue operators use the UNWEIGHTED Laplacian of the lattice, so
        that sqrt(D/k) is a length in NETWORK STEPS. With D fixed, as the
        lattice grows the diffusion scale shrinks relative to the domain and any
        size sweep is confounded. Here the length is specified as a fraction of
        the side of the domain and the D that realizes it at each size is
        returned:

            l_steps = ld_rel * L,  L = side of the domain in steps
            D_O = kcons * l_steps^2,   D_m = l_steps^2   (that of m has k = 1)
        """
        L = float(max(self.nx - 1, 1))
        return kcons * (ld_rel * L) ** 2, (lm_rel * L) ** 2

    # --------------------------------------------------------- cooption
    def host_path(self, frac_y=0.5):
        """Path of edges crossing the domain: the coopted host vessel.

        It returns a boolean mask over edges. It is built as the shortest path
        (in Euclidean length) from the arterial inlet to the node farthest in x
        at the height `frac_y` of the domain.
        """
        import heapq
        target = int(np.argmin(
            -self.pos[:, 0] + 5.0 * np.abs(self.pos[:, 1] - frac_y * self.pos[:, 1].max())))
        adj = [[] for _ in range(self.N)]
        for e, (u, v) in enumerate(self.edges):
            adj[u].append((v, self.l[e], e))
            adj[v].append((u, self.l[e], e))
        dist = np.full(self.N, np.inf)
        prev = np.full(self.N, -1, dtype=int)
        dist[self.inlet] = 0.0
        pq = [(0.0, self.inlet)]
        while pq:
            dcur, u = heapq.heappop(pq)
            if dcur > dist[u] + 1e-12:
                continue
            for v, w, e in adj[u]:
                if dcur + w < dist[v] - 1e-12:
                    dist[v] = dcur + w
                    prev[v] = e
                    heapq.heappush(pq, (dist[v], v))
        mask = np.zeros(self.E, dtype=bool)
        node = target
        while node != self.inlet and prev[node] >= 0:
            e = prev[node]
            mask[e] = True
            u, v = self.edges[e]
            node = v if node == u else u
        return mask


# ------------------------------------------------------------------- model
def chi(k, kc):
    return 1.0 / (1.0 + (k / kc) ** 2)


def dchi(k, kc):
    r = (k / kc) ** 2
    return -2.0 * k / kc ** 2 / (1.0 + r) ** 2


class NoriaModel:
    """dk/dt = [shear + lam*morphogen] - budget multiplier.

    Free edges: hard budget V = sum_{free} l k^gamma = V0.
    Host (coopted) edges: a shear rule with a price of their own, nu_h,
    outside the budget, with a floor k >= host_floor.
    """

    def __init__(self, net: Net, V0, gamma=0.5, lam=0.0, eta=1.0, kc=0.5,
                 D_O=1.0, kcons=1.0, D_m=4.0, Otarget=0.6, beta=1.0,
                 kmin=1e-4, kmax=1e3, host_mask=None, host_floor=None, nu_h=0.0,
                 drive=1.0, c_wall=0.0, p_wall=0.77, rho_cond=0.0, w_cond=0.0,
                 tissue="graph"):
        self.net, self.gamma, self.lam, self.eta = net, float(gamma), float(lam), float(eta)
        self.kc, self.D_O, self.kcons, self.D_m = kc, D_O, kcons, D_m
        self.Otarget, self.beta = Otarget, beta
        self.kmin, self.V0, self.drive = kmin, float(V0), drive
        # kmax can be a scalar or a per-edge vector: a per-edge cap is how the
        # occlusion of the peritumoral bed is modeled (mechanical compression by
        # the tumor mass), which is an OPTIONAL ingredient and is declared as
        # such, not a hidden adjustment.
        self.kmax = np.asarray(kmax, float) * np.ones(net.E) if np.ndim(kmax) == 0 else np.asarray(kmax, float)
        # --- tissue operators. "graph" uses the UNWEIGHTED Laplacian of the
        # graph of the network: the diffusion length stays in network steps and
        # with a geometric constant that was never fixed (FORMALISM 15.1).
        # "fem" uses P1 on the triangles of the lattice, with a consistent mass
        # matrix, so that sqrt(D/k) is a physical length of the domain.
        self.tissue = str(tissue)
        if self.tissue == "fem":
            from fem_tissue import assemble
            K, Mm, self._tris, self._area = assemble(net)
            self._K_fem, self._M_fem = K, Mm
            self.lu_m = spla.splu((Mm + D_m * K).tocsc())
            self._Mh = Mm                 # h is a FIELD: it enters weighted by M
        elif self.tissue == "graph":
            self.lu_m = spla.splu((sp.eye(net.N) + D_m * net.Llat).tocsc())
            self._Mh = None
        else:
            raise ValueError("tissue must be 'graph' or 'fem'")
        self.kcons_vec = float(kcons) * np.ones(net.N)
        self._build_O()
        self.host = np.zeros(net.E, dtype=bool) if host_mask is None else np.asarray(host_mask, bool)
        self.free = ~self.host
        self.host_floor = host_floor
        self.nu_h = float(nu_h)
        # --- wall cost (Marchesi, arXiv:2603.13687). The cost stops being
        # homogeneous: g(k) = k^gamma + c_wall * k^gamma_w with
        # gamma_w = (1+p)/4 (wall ~ r^(1+p), k ~ r^4). By the Cauchy theorem,
        # homogeneity is necessary and sufficient for a UNIVERSAL bifurcation
        # exponent to exist: with c_wall > 0, x stops being 2+b and comes to
        # depend on the flow. c_wall = 0 recovers the previous model exactly.
        self.c_wall = float(c_wall)
        self.gamma_w = (1.0 + float(p_wall)) / 4.0
        # --- conducted response (Pries & Secomb). The tissue morphogen is an
        # isotropic channel; the known physiological channel propagates the
        # metabolic signal UPSTREAM along the vessel wall. That operator is
        # intrinsically directional, hence not symmetrizable: it is a source of
        # non-reciprocity stronger and better documented than diffusion.
        # rho_cond in [0,1) is the RANGE of the upstream propagation (spectral
        # radius of W <= 1 because it is row-substochastic, hence I - rho W is
        # invertible if rho < 1); w_cond is its GAIN. Separating them is
        # necessary: with a single parameter the limit rho -> 0 does not return
        # the model without a conducted channel, but the model with a local copy
        # of the hypoxia added to the morphogen.
        if not (0.0 <= float(rho_cond) < 1.0):
            raise ValueError("rho_cond must lie in [0, 1)")
        self.rho_cond = float(rho_cond)
        self.w_cond = float(w_cond)
        self._Wup = None
        self.dead = np.zeros(net.E, dtype=bool)   # absorbing death
        self._GO = None
        self._Gm = None

    # ------------------------------------------- tissue oxygen consumption
    def _build_O(self):
        """Factorizes the oxygen operator with the current nodal consumption."""
        n = self.net
        kcv = self.kcons_vec
        if self.tissue == "fem":
            # variable coefficient keeping the symmetry; with constant kcv it
            # returns exactly kcons * M
            r = np.sqrt(kcv)
            Mk = sp.diags(r) @ self._M_fem @ sp.diags(r)
            self.lu_O = spla.splu((Mk + self.D_O * self._K_fem).tocsc())
        else:
            self.lu_O = spla.splu((sp.diags(kcv) + self.D_O * n.Llat).tocsc())
        self._GO = None
        self._Gm = None

    def set_consumption(self, kc_field):
        """Oxygen consumption per node. The tumor is NOT only perfusion demand:
        it is tissue that consumes more oxygen than it receives.

        Raising only the extraction weight of the sink (`Net.set_sink_weights`)
        raises the flow and, since in this model the oxygen source is
        s = beta |Q| l chi(k), it raises the oxygenation too: the hypoxia FALLS
        and with it the angiogenic signal. That is a hydraulic shunt, not
        angiogenesis. The tumor is modeled by raising both things at once: the
        consumption (which raises the hypoxia and the morphogen) and the
        perfusion demand (which raises the shear).
        """
        self.kcons_vec = np.asarray(kc_field, float) * np.ones(self.net.N)
        if np.any(self.kcons_vec <= 0):
            raise ValueError("the consumption must be positive")
        self.kcons = float(self.kcons_vec.mean())
        self._build_O()
        return self.kcons_vec

    # ------------------------------------------------------------- dense
    def _dense_green(self):
        """Tissue Green operators in dense form (for the Jacobian)."""
        if self._GO is None:
            n = self.net.N
            I = np.eye(n)
            self._GO = np.column_stack([self.lu_O.solve(I[:, j]) for j in range(n)])
            self._Gm = np.column_stack([self.lu_m.solve(I[:, j]) for j in range(n)])
        return self._GO, self._Gm

    # --------------------------------------------------- generalized cost
    def g_cost(self, k):
        v = k ** self.gamma
        if self.c_wall:
            v = v + self.c_wall * k ** self.gamma_w
        return v

    def dg_cost(self, k):
        v = self.gamma * k ** (self.gamma - 1.0)
        if self.c_wall:
            v = v + self.c_wall * self.gamma_w * k ** (self.gamma_w - 1.0)
        return v

    def d2g_cost(self, k):
        v = self.gamma * (self.gamma - 1.0) * k ** (self.gamma - 2.0)
        if self.c_wall:
            v = v + (self.c_wall * self.gamma_w * (self.gamma_w - 1.0)
                     * k ** (self.gamma_w - 2.0))
        return v

    # ------------------------------------------ upstream conducted response
    def upstream_matrix(self, Qmean):
        """W[f, e] = fraction of the outflow of edge f that enters edge e.
        The metabolic signal propagates UPSTREAM:
            S = d + rho * W S  =>  S = (I - rho W)^{-1} d.
        W is row-substochastic and manifestly non-symmetric."""
        n = self.net
        W = np.zeros((n.E, n.E))
        head = np.where(Qmean >= 0, n.edges[:, 1], n.edges[:, 0])
        tail = np.where(Qmean >= 0, n.edges[:, 0], n.edges[:, 1])
        q = np.abs(Qmean)
        for nd in range(n.N):
            inc = np.where(head == nd)[0]          # edges entering the node
            out = np.where(tail == nd)[0]          # edges leaving the node
            if len(inc) == 0 or len(out) == 0:
                continue
            tot = q[out].sum()
            if tot <= 0:
                continue
            W[np.ix_(inc, out)] = q[out][None, :] / tot
        return W

    def floor(self, k=None):
        f = np.full(self.net.E, self.kmin)
        if self.host_floor is not None:
            f[self.host] = self.host_floor
        return f

    # ---------------------------------------------------------- state
    def state(self, k, full=True, cross=False):
        n = self.net
        k = np.clip(k, self.floor(), self.kmax)
        C = k / n.l
        Lr = n.Bk.T @ (C[:, None] * n.Bk)
        lu = np.linalg.inv(Lr)                      # E ~ N, inverting is cheap and reusable
        P = lu @ n.Qmat
        Qall = C[:, None] * (n.Bk @ P) * self.drive
        q2 = (Qall ** 2).mean(axis=1)
        qabs = np.abs(Qall).mean(axis=1)
        out = dict(k=k, C=C, Q=np.sqrt(q2), q2=q2, qabs=qabs, Qall=Qall, Lrinv=lu)
        if full or self.lam != 0.0:
            s = self.beta * qabs * n.l * chi(k, self.kc)
            O = self.lu_O.solve(n.A_ne @ s)
            h = np.maximum(0.0, self.Otarget - O)
            m = n.A_en @ self.lu_m.solve(h if self._Mh is None else self._Mh @ h)
            if self.w_cond:
                Qm = Qall.mean(axis=1)
                self._Wup = self.upstream_matrix(Qm)
                d = n.A_en @ h
                A = np.eye(n.E) - self.rho_cond * self._Wup
                m = m + self.w_cond * np.linalg.solve(A, d)
            out.update(s=s, O=O, h=h, m=m, hyp=float((h > 0).mean()), mbar=float(m.mean()))
        if cross:
            M = n.M
            out["S2"] = (Qall @ Qall.T) / M
            out["Ssg"] = (np.sign(Qall) @ Qall.T) / M
            out["T"] = C[:, None] * (n.Bk @ (lu @ n.Bk.T))
        return out

    # ---------------------------------------------------------- field
    def _mu(self, k, dr):
        g, l = self.gamma, self.net.l
        fr = self.free & self.live(k)   # an edge at the floor does NOT set the
                                        # multiplier: w = l k^(g-1) diverges
                                        # and a single dying edge hijacks the
                                        # budget of the whole network.
        w = l * self.dg_cost(k)
        num = float(np.sum(w[fr] * dr[fr]))
        den = self.eta * float(np.sum(l[fr] * self.dg_cost(k[fr]) ** 2))
        return num / max(den, 1e-300), num, den

    def raw_field(self, k, st=None):
        """Field before the freezing mask (smooth where h>0 is fixed)."""
        if st is None:
            st = self.state(k, full=(self.lam != 0.0))
        g = self.gamma
        dr = self.eta * st["q2"] / k ** 2
        if self.lam != 0.0:
            dr = dr + self.lam * st["m"]
        mu, _, _ = self._mu(k, dr)
        f = dr - self.eta * mu * self.dg_cost(k)
        # host edges: a price of their own, outside the budget
        if self.host.any():
            f[self.host] = (dr[self.host]
                            - self.eta * self.nu_h * self.dg_cost(k[self.host]))
        return f, dr, mu, st

    def F(self, k):
        k = np.clip(k, self.floor(), self.kmax)
        f, _, _, _ = self.raw_field(k)
        fl = self.floor()
        frozen = ((k <= fl * (1 + 1e-9)) & (f < 0)) | self.dead
        f = np.where(frozen, 0.0, f)
        f = np.where((k >= self.kmax * (1 - 1e-12)) & (f > 0), 0.0, f)
        return f

    # ----------------------------------------------- analytic Jacobian
    def jacobian(self, k, mask_frozen=True):
        """Exact dF/dk at the state k (with the hypoxia pattern h>0 frozen).

        It returns J (E x E). The rows/columns of dead or frozen edges are
        zeroed if mask_frozen.
        """
        n, g, eta, lam = self.net, self.gamma, self.eta, self.lam
        st = self.state(k, full=True, cross=True)
        k = st["k"]
        q2, qabs, T, S2, Ssg = st["q2"], st["qabs"], st["T"], st["S2"], st["Ssg"]

        # d<Q^2>/dk  and  d<|Q|>/dk
        dq2 = -2.0 * S2 * T / k[None, :]
        dq2[np.diag_indices(n.E)] += 2.0 * q2 / k
        dqa = -1.0 * Ssg * T / k[None, :]
        dqa[np.diag_indices(n.E)] += qabs / k

        dr_dk = eta * (dq2 / k[:, None] ** 2)
        dr_dk[np.diag_indices(n.E)] += -2.0 * eta * q2 / k ** 3

        if lam != 0.0:
            GO, Gm = self._dense_green()
            X = chi(k, self.kc)
            ds = self.beta * n.l[:, None] * (X[:, None] * dqa)
            ds[np.diag_indices(n.E)] += self.beta * n.l * qabs * dchi(k, self.kc)
            dO = GO @ (n.A_ne @ ds)                    # N x E
            act = (st["h"] > 0).astype(float)
            dh = -act[:, None] * dO
            dm = n.A_en @ (Gm @ (dh if self._Mh is None else self._Mh @ dh))
            if self.w_cond:
                # Conducted signal S = (I - rho W)^{-1} d. W depends on k
                # through the flow apportionment at each node, so its derivative
                # is NOT negligible: with W frozen the Jacobian departs by 2 %
                # from finite differences. Here W is differentiated too.
                Gc = np.linalg.inv(np.eye(n.E) - self.rho_cond * self._Wup)
                Qm = st["Qall"].mean(axis=1)
                dQm = -(Qm[None, :] / k[None, :]).repeat(n.E, 0) * 0.0
                dQm = -(Qm / k)[None, :] * T
                dQm[np.diag_indices(n.E)] += Qm / k
                dq = np.sign(Qm)[:, None] * dQm              # d|Qm|/dk
                S = self.w_cond * (Gc @ (n.A_en @ st["h"]))
                q = np.abs(Qm)
                head = np.where(Qm >= 0, n.edges[:, 1], n.edges[:, 0])
                tail = np.where(Qm >= 0, n.edges[:, 0], n.edges[:, 1])
                R = np.zeros((n.E, n.E))
                for nd in range(n.N):
                    inc = np.where(head == nd)[0]
                    out = np.where(tail == nd)[0]
                    if len(inc) == 0 or len(out) == 0:
                        continue
                    Tt = q[out].sum()
                    if Tt <= 0:
                        continue
                    a = S[out] @ dq[out, :]
                    c = dq[out, :].sum(axis=0)
                    b = float(q[out] @ S[out])
                    R[inc, :] = (a - (b / Tt) * c) / Tt
                dm = dm + Gc @ (self.w_cond * (n.A_en @ dh) + self.rho_cond * R)
            dr_dk = dr_dk + lam * dm

        # multiplier
        fr = self.free & self.live(k)
        dg, d2g = self.dg_cost(k), self.d2g_cost(k)
        w = n.l * dg
        dr = eta * q2 / k ** 2 + (lam * st["m"] if lam != 0.0 else 0.0)
        mu, num, den = self._mu(k, dr)
        dnum = (w * fr) @ dr_dk + (n.l * d2g * dr) * fr
        dden = np.zeros(n.E)
        dden[fr] = eta * n.l[fr] * 2.0 * dg[fr] * d2g[fr]
        dmu = dnum / max(den, 1e-300) - mu * dden / max(den, 1e-300)

        J = dr_dk.copy()
        J[np.ix_(self.free, np.arange(n.E))] -= eta * np.outer(dg[self.free], dmu)
        idx = np.where(self.free)[0]
        J[idx, idx] -= eta * mu * d2g[idx]
        if self.host.any():
            hidx = np.where(self.host)[0]
            J[hidx, hidx] -= eta * self.nu_h * d2g[hidx]

        if mask_frozen:
            fl = self.floor()
            f = self.F(k)
            frozen = self.dead | ((k <= fl * (1 + 1e-9)) & (f <= 0))
            J[frozen, :] = 0.0
            J[:, frozen] = 0.0
        return J, st

    def jacobian_fd(self, k, eps=1e-6):
        J = np.zeros((self.net.E, self.net.E))
        f0 = self.F(k)
        for i in range(self.net.E):
            dk = np.zeros_like(k)
            dk[i] = eps * max(k[i], 1e-3)
            J[:, i] = (self.F(k + dk) - f0) / dk[i]
        return J

    # --------------------------------- positive-realness criterion (passivity)
    def passivity(self, k, tangent=True):
        """Margin of stability GUARANTEED by positive realness.

        It writes the Jacobian as  J = J_s - lam*K,  with J_s the shear arm
        (projected gradient) and K = M_tis * S' the tissue loop. Taking
        P = diag(l/eta), which is the inverse of the metric of the gradient flow:

            S := sym(P J_s) < 0        (the open loop is stable)
            Q := sym(P K)

        If Q >= 0 the loop is PASSIVE and V = x^T P x is a Liapunov function for
        EVERY lam > 0: there is no Hopf bifurcation at any gain. If Q has a
        negative part, the guarantee is lost at

            lam* = 1 / mu_max,   mu_max = largest generalized eigenvalue of
                                 (Q, -S),

        which is a rigorous LOWER BOUND on the critical gain: below lam* the
        fixed point is stable with a certificate, not by inspection of the
        spectrum.

        Unlike Theta, lam* has no denominator that vanishes near the
        bifurcation, and it has units of gain: it is the "distance to the
        oscillatory regime" measured on the physical knob, not on an invented
        factor.
        """
        from scipy.linalg import eigh
        lam = self.lam
        J_full, _ = self.jacobian(k)
        shear = NoriaModel.__new__(NoriaModel)
        shear.__dict__ = dict(self.__dict__)
        shear.lam = 0.0
        J_s, _ = shear.jacobian(k)
        K = (J_s - J_full) / lam if lam != 0.0 else None
        if K is None:
            return dict(lam_star=np.inf, passive=True, lmin_Q=0.0, lam=0.0)

        liv = self.live(k)
        idx = np.where(liv)[0]
        P = np.diag(self.net.l[idx] / self.eta)
        A_s, A_k = J_s[np.ix_(idx, idx)], K[np.ix_(idx, idx)]
        if tangent:
            gv = np.zeros(len(idx))
            sf = self.free[idx]
            gv[sf] = self.net.l[idx][sf] * self.dg_cost(k[idx][sf])
            nrm = np.linalg.norm(gv)
            if nrm > 0:
                Z = qr((gv / nrm)[:, None], mode="full")[0][:, 1:]
                A_s, A_k, P = Z.T @ A_s @ Z, Z.T @ A_k @ Z, Z.T @ P @ Z
        S = 0.5 * (P @ A_s + A_s.T @ P)
        Q = 0.5 * (P @ A_k + A_k.T @ P)
        # The open loop has nearly neutral modes: at nx = 16 and 20 ONE
        # positive eigenvalue of order 1e-6 appears, the size of the
        # convergence residual, which invalidated the whole criterion. That
        # subspace is deflated instead of giving up: the work is done on the
        # genuinely dissipative modes.
        wS, VS = eigh(S)
        scale = float(np.max(np.abs(wS)))
        tol = 1e-6 * scale   # minimal deflation: only NON-dissipative modes
        keep = wS < -tol
        n_neutral = int((~keep).sum())
        if keep.sum() < 2:
            return dict(lam_star=np.nan, passive=False, lmin_Q=np.nan,
                        lam=lam, open_loop_stable=False, n_neutral=n_neutral)
        if n_neutral:
            Vk = VS[:, keep]
            S = np.diag(wS[keep])
            Q = Vk.T @ Q @ Vk
        wQ = eigh(Q, eigvals_only=True)
        if wQ.min() >= -1e-12 * max(abs(wQ).max(), 1e-300):
            return dict(lam_star=np.inf, passive=True, lmin_Q=float(wQ.min()),
                        lam=lam, open_loop_stable=True, n_neutral=n_neutral)
        mu = eigh(Q, -S, eigvals_only=True)
        mu_max = float(mu.max())
        return dict(lam_star=float(1.0 / mu_max) if mu_max > 0 else np.inf,
                    passive=False, lmin_Q=float(wQ.min()), lam=lam,
                    open_loop_stable=True, n_neutral=n_neutral,
                    margin=float(1.0 / mu_max / lam)
                    if mu_max > 0 and lam > 0 else np.inf)

    # -------------------------------------------------- order parameter
    def live(self, k, tol=1e-6):
        fl = self.floor()
        return (~self.dead) & (k > fl * (1 + tol))

    def hypoxic(self, k, interior_only=False):
        """Hypoxic set and its geometry, with O* taken as it is: a PHYSICAL
        parameter. The hypoxic fraction is here an OUTPUT of the model.

        `interior_only` excludes the boundary nodes of the domain: on small
        lattices the boundary is the majority of the nodes and contaminates any
        measure of an internal interface.
        """
        st = self.state(k, full=True)
        hb = (st["h"] > 0)
        if interior_only:
            keep = self.net.interior()
            frac = float(hb[keep].mean()) if keep.any() else np.nan
            e_ok = keep[self.net.edges[:, 0]] & keep[self.net.edges[:, 1]]
        else:
            frac = float(hb.mean())
            e_ok = np.ones(self.net.E, bool)
        cut = hb[self.net.edges[:, 0]] != hb[self.net.edges[:, 1]]
        per = int(np.sum(cut & e_ok))
        # dimensionless perimeter: cut edges over available edges
        denom = max(int(e_ok.sum()), 1)
        return dict(frac=frac, perimeter=per, perim_rel=per / denom,
                    O_min=float(st["O"].min()), O_max=float(st["O"].max()),
                    Otarget=float(self.Otarget))

    def hypoxia_margin(self, k):
        """Relative distance of the state to the boundary of the hypoxic set.

        h = max(0, O* - O) is not differentiable where O = O*. The Jacobian uses
        the mask h > 0 frozen, which is legitimate ONLY if no node sits on the
        boundary. It returns min_i |O_i - O*| / O*: if it is about 0, the
        Jacobian is a one-sided derivative and Theta is not reliable in that
        state."""
        st = self.state(k, full=True)
        if "O" not in st:
            return np.inf
        return float(np.min(np.abs(st["O"] - self.Otarget)) /
                     max(abs(self.Otarget), 1e-300))

    def kkt(self, k):
        liv = self.live(k)
        if not liv.any():
            return 0.0
        return float(np.max(np.abs(self.F(k)[liv]) / k[liv]))

    def theta(self, k, tangent=True):
        """Theta = max|Im mu| / max|Re mu| over the live subnetwork, in the
        space tangent to the budget (the uniform scaling direction that the
        reprojection annihilates is removed)."""
        J, st = self.jacobian(k)
        liv = self.live(k)
        if liv.sum() < 2:
            return dict(theta=0.0, ncomplex=0, re_max=0.0, nlive=int(liv.sum()), eigs=np.array([]))
        Jl = J[np.ix_(liv, liv)]
        if tangent and (self.free & liv).any():
            gvec = np.zeros(liv.sum())
            sub_free = self.free[liv]
            kk = k[liv]
            gvec[sub_free] = self.net.l[liv][sub_free] * self.dg_cost(kk[sub_free])
            nrm = np.linalg.norm(gvec)
            if nrm > 0:
                gvec = gvec / nrm
                Z = qr(gvec[:, None], mode="full")[0][:, 1:]
                Jl = Z.T @ Jl @ Z
        ev = eig(Jl, right=False)
        re, im = ev.real, ev.imag
        den = max(np.max(np.abs(re)), 1e-300)
        res = self.kkt(k)
        marg = self.hypoxia_margin(k) if self.lam != 0.0 else np.inf
        # The restriction to the tangent space is legitimate only at the fixed
        # point: the identity grad(V)^T J = -l g''(k) f has a second term that
        # vanishes only when f = 0. That is why Theta comes with its residual.
        return dict(theta=float(np.max(np.abs(im)) / den),
                    ncomplex=int(np.sum(np.abs(im) > 1e-12 * den)),
                    re_max=float(np.max(re)), nlive=int(liv.sum()), eigs=ev,
                    kkt=res, hyp_margin=marg,
                    trustworthy=bool(res < 1e-5 and marg > 1e-6))

    # ------------------------------------------------------- topology
    def b1(self, k):
        liv = self.live(k)
        import collections
        par = list(range(self.net.N))

        def find(a):
            while par[a] != a:
                par[a] = par[par[a]]
                a = par[a]
            return a
        nodes = set()
        m = 0
        for e in np.where(liv)[0]:
            u, v = self.net.edges[e]
            nodes.add(int(u)); nodes.add(int(v)); m += 1
            ru, rv = find(u), find(v)
            if ru != rv:
                par[ru] = rv
        comp = len({find(u) for u in nodes}) if nodes else 0
        return int(m - len(nodes) + comp)

    # --------------------------------------------------- reprojection
    def project(self, k):
        """Exact reprojection onto the budget. ONLY over free and live edges:
        the dead stay dead (absorbing death), the host edges are not paid for
        out of the budget of the tumor."""
        fl = self.floor()
        k = np.clip(k, fl, self.kmax)
        k[self.dead] = self.kmin
        self.dead |= self.free & (k <= self.kmin * (1 + 1e-9))   # absorbing death
        k[self.dead] = self.kmin
        act = self.free & ~self.dead
        if not act.any():
            return k
        l, ka = self.net.l[act], k[act]
        if not self.c_wall:
            V = float(np.sum(l * ka ** self.gamma))
            s = (self.V0 / max(V, 1e-300)) ** (1.0 / self.gamma)
        else:
            # inhomogeneous cost: there is no closed-form rescaling; Newton in
            # log s on  V(s) = sum l * g(s k) = V0, which increases monotonically
            ls = 0.0
            for _ in range(80):
                ss = np.exp(ls)
                V = float(np.sum(l * self.g_cost(ss * ka)))
                dV = float(np.sum(l * self.dg_cost(ss * ka) * ss * ka))
                if abs(V - self.V0) <= 1e-13 * self.V0 or dV <= 0:
                    break
                ls -= (V - self.V0) / max(dV, 1e-300)
            s = float(np.exp(ls))
        k[act] = np.clip(ka * s, self.kmin, self.kmax[act])
        return k

    def kill(self, k, rel=1e-3):
        """Pruning: a free edge whose radius falls below `rel` times the
        largest radius is declared dead.

        Death is absorbing WITHIN a relaxation, which is needed for the support
        to stabilize and for the trajectory to be a finite concatenation of
        smooth pieces. Between stages, `sprout` can revive it: that is
        angiogenesis, and it is the only thing that makes it possible.
        """
        r = k ** 0.25
        thr = rel * r.max()
        new = self.free & ~self.dead & (r < thr)
        self.dead |= new
        k = k.copy()
        k[self.dead] = self.kmin
        return k, int(new.sum())

    # ------------------------------------------------------- angiogenesis
    def sprout(self, k, frac=0.10, seed_rel=0.05, by="morphogen", rng=None):
        """Angiogenic sprout: it revives dead edges where the tissue asks for it.

        Up to here death was absorbing forever, so that the network could only
        thin out: ANGIOGENESIS was structurally excluded from the model, not by
        the physics but by that rule. Measured on a fixed point with 127 closed
        edges, the adaptation field evaluated on them at conductance epsilon has
        f > 0 in 55 % of cases at eps = 1e-9. (Caution: that measurement is the
        one retracted in FORMALISM 24.1; it was an artifact of the multiplier.)

        Which edge sprouts. The morphogen m_e is defined on EVERY edge, live or
        not, because it is the tissue field read at its position. The dead edges
        with the largest m_e sprout, which is the biological rule (the sprout
        goes toward the gradient of VEGF) and introduces no new knob: it uses
        the field the model already computes.

        With what caliber. seed_rel times the median of the live edges, that is
        a thin capillary. The sprout is NOT imposed: it is opened with a small
        caliber and the dynamics decides whether it survives. A sprout that does
        not transport dies again in the next relaxation, and that is the
        turnover.

        The budget is not relaxed: the reprojection shares V0 between the live
        edges plus the new ones, so that sprouting COSTS caliber to the rest.
        """
        cand = np.where(self.dead & self.free)[0]
        if len(cand) == 0:
            return k, 0
        n_new = max(1, int(round(frac * len(cand))))
        if by == "morphogen" and self.lam != 0.0:
            score = self.state(k, full=True)["m"][cand]
        elif by == "viable":
            # CONTROL, not biology: it selects by the adaptation field itself
            # evaluated at the seeding caliber. A vessel cannot know this; it
            # serves to separate "the model cannot sprout" from "the angiogenic
            # signal points where the sprout does not survive" (section 24.2).
            liv0 = self.live(k)
            med0 = float(np.median(k[liv0])) if liv0.any() else self.kmin
            ktry = k.copy()
            ktry[cand] = max(seed_rel * med0, self.kmin * (1.0 + 1e-6))
            keep = self.dead.copy()
            self.dead[cand] = False
            score = self.raw_field(ktry)[0][cand]
            self.dead = keep
        elif by == "random":
            rng = rng or np.random.default_rng(0)
            score = rng.standard_normal(len(cand))
        else:   # "hypoxia": the morphogen without the lam weighting
            score = self.net.A_en @ self.state(k, full=True)["h"]
            score = score[cand]
        pick = cand[np.argsort(score)[-n_new:]]
        liv = self.live(k)
        med = float(np.median(k[liv])) if liv.any() else self.kmin
        kseed = seed_rel * med
        # The pruning floor kmin sets a MINIMUM caliber for a viable sprout,
        # and that couples two parameters I treated as independent: an edge
        # seeded at kmin or below is killed by project() at once, but survival
        # requires seeding THIN (section 24.1). If kmin > the requested caliber,
        # there is no window and the sprout is impossible at that kmin: it is
        # declared instead of being clipped silently, which is what made every
        # run with kmin_rel = 0.02 fail.
        self.sprout_clamped = bool(kseed <= self.kmin)
        kseed = max(kseed, self.kmin * (1.0 + 1e-6))
        self.sprout_kseed, self.sprout_kseed_rel = kseed, kseed / med
        self.dead[pick] = False
        k = k.copy()
        k[pick] = kseed
        return self.project(k), int(len(pick))

    def _dijkstra(self, cost, sources, forbidden=None):
        """Multi-source shortest path over the lattice with a per-edge cost.

        It returns (dist, prev_edge). `forbidden` is a mask of edges that cannot
        be traversed.
        """
        import heapq
        n = self.net
        adj = [[] for _ in range(n.N)]
        for e, (u, v) in enumerate(n.edges):
            if forbidden is not None and forbidden[e]:
                continue
            adj[u].append((v, cost[e], e))
            adj[v].append((u, cost[e], e))
        dist = np.full(n.N, np.inf)
        prev = np.full(n.N, -1, dtype=int)
        pq = []
        for s in np.atleast_1d(sources):
            dist[int(s)] = 0.0
            heapq.heappush(pq, (0.0, int(s)))
        while pq:
            d, u = heapq.heappop(pq)
            if d > dist[u] + 1e-12:
                continue
            for v, w, e in adj[u]:
                if d + w < dist[v] - 1e-12:
                    dist[v] = d + w
                    prev[v] = e
                    heapq.heappush(pq, (dist[v], v))
        return dist, prev

    def _trace(self, prev, target, sources):
        """Edges of the path that `prev` stores from `target` backwards."""
        n = self.net
        src = set(int(s) for s in np.atleast_1d(sources))
        out, node, guard = [], int(target), 0
        while node not in src and prev[node] >= 0 and guard < 10 * n.E:
            e = int(prev[node])
            out.append(e)
            u, v = n.edges[e]
            node = int(v) if node == int(u) else int(u)
            guard += 1
        return np.array(out, dtype=int)

    def potentials(self, st):
        """Nodal potentials per realization, with the ground node at zero."""
        n = self.net
        pot = np.zeros((n.N, n.M))
        pot[n.keep, :] = st["Lrinv"] @ n.Qmat
        return pot

    def path_candidates(self, k, st=None, n_try=12, n_keep=30):
        """Candidate anastomotic paths over the subgraph of DEAD edges.

        A single closed edge does not conduct because its two ends are at almost
        the same potential: that is the result measured in FORMALISM 24.2-24.3,
        and it is why viability is not a property of the edge but of the set
        that opens at the same time. An ANASTOMOSIS does conduct: it is a path
        of dead edges joining two nodes u, v at different potentials through the
        hypoxic tissue, so that the flow across it is (p_u - p_v) / R with R the
        resistance of the whole path.

        They are generated as follows: for each of the `n_try` most hypoxic
        nodes touching some dead edge, Dijkstra over the dead subgraph; each
        pair (u, v) reached from that node gives the path u <- t -> v. They are
        ordered by the mean square flow the network itself predicts,
        <(p_u - p_v)^2> / R^2, and the best `n_keep` are returned. The final
        selection does NOT use this heuristic: the adaptation field is evaluated
        on each path (see `sprout_path`).
        """
        n = self.net
        openable = self.dead & self.free
        if st is None:
            st = self.state(k, full=True)
        pot = self.potentials(st)
        h = st["h"]
        touch = np.zeros(n.N, dtype=bool)
        touch[n.edges[openable].ravel()] = True
        order = np.argsort(h)[::-1]
        seeds = [int(t) for t in order if touch[t] and h[t] > 0][:n_try]
        if not seeds:
            # with no hypoxic tissue touching closed edges there is no
            # angiogenic sprout, but the question of whether the PHYSICS admits
            # an anastomosis still stands: seed by the order of h anyway.
            seeds = [int(t) for t in order if touch[t]][:n_try]
        cost = np.where(openable, n.l, np.inf)
        out = []
        for t in seeds:
            dist, prev = self._dijkstra(cost, [t], forbidden=~openable)
            reach = np.where(np.isfinite(dist) & (dist > 0))[0]
            if len(reach) < 2:
                continue
            paths = {int(u): self._trace(prev, int(u), [t]) for u in reach}
            for i, u in enumerate(reach):
                for v in reach[i + 1:]:
                    eu, ev = paths[int(u)], paths[int(v)]
                    route = np.union1d(eu, ev)
                    if len(route) == 0 or len(route) != len(eu) + len(ev):
                        continue          # branches not disjoint: not an anastomosis
                    R = float(np.sum(n.l[route]))
                    dp2 = float(np.mean((pot[u] - pot[v]) ** 2))
                    out.append((dp2 / R ** 2, route, int(u), int(v), int(t)))
        out.sort(key=lambda r: -r[0])
        return out[:n_keep]

    def sprout_path(self, k, seed_rel=0.05, n_try=12, n_keep=30, target=None):
        """Collective sprout: it opens a whole ANASTOMOSIS, not single edges.

        A real sprout is not an edge: it grows guided until it anastomoses with
        another vessel, and only then does it conduct. Here candidate paths are
        generated with `path_candidates` and the one the adaptation field
        rewards most is chosen: the whole path is seeded at a caliber `seed_rel`
        times the live median, f is evaluated on it and it is scored by min f
        over the path, because the weakest edge is the one that decides whether
        the whole path dies.

        This is an ORACLE, not biology: no vessel can evaluate f before growing.
        It serves to separate two different things: that the model admits no
        collective sprouts, and that the angiogenic signal cannot find them. If
        not even the best possible path survives, the limit is one of physics.

        The budget is not relaxed: the path is paid for with caliber from the rest.
        """
        n = self.net
        liv = self.live(k)
        if not (self.dead & self.free).any() or not liv.any():
            return k, 0
        st = self.state(k, full=True)
        med = float(np.median(k[liv]))
        kseed = seed_rel * med
        self.sprout_clamped = bool(kseed <= self.kmin)
        kseed = max(kseed, self.kmin * (1.0 + 1e-6))
        self.sprout_kseed, self.sprout_kseed_rel = kseed, kseed / med

        if target is not None:
            cands = [(np.nan, np.asarray(target, int), -1, -1, -1)]
        else:
            cands = self.path_candidates(k, st=st, n_try=n_try, n_keep=n_keep)
        if not cands:
            self.path_score, self.path_len, self.path_target = np.nan, 0, -1
            return k, 0
        keep = self.dead.copy()
        best = None
        for score, route, u, v, t in cands:
            ktry = k.copy()
            ktry[route] = kseed
            self.dead[route] = False
            fmin = float(self.raw_field(ktry)[0][route].min())
            self.dead = keep.copy()
            if best is None or fmin > best[0]:
                best = (fmin, route, u, v, t, score)
        self.path_score, self.path_fmin = float(best[5]), float(best[0])
        pick = np.asarray(best[1], dtype=int)
        self.path_target, self.path_len = int(best[4]), int(len(pick))
        self.path_ends = (int(best[2]), int(best[3]))
        if len(pick) == 0:
            return k, 0
        self.dead[pick] = False
        k = k.copy()
        k[pick] = kseed
        return self.project(k), int(len(pick))

    def tumor_nodes(self, radius, center=None):
        """Mask of NODES inside the tumor disk of radius `radius`."""
        n = self.net
        if center is None:
            center = np.array([n.pos[:, 0].mean(), n.pos[:, 1].mean()])
        d = n.pos - np.asarray(center, float)
        if n.periodic_y:
            d[:, 1] -= n.Ly * np.round(d[:, 1] / n.Ly)
        return np.linalg.norm(d, axis=1) <= float(radius)

    def tumor_sinks(self, radius, center=None):
        """Mask of SINKS inside the tumor disk of radius `radius`."""
        return self.tumor_nodes(radius, center)[self.net.sinks]

    def grow_demand(self, k0, stages=8, r0=0.0, r1=0.35, amp=8.0, cons_amp=8.0,
                    center=None, sprout=None, seed_rel=0.05, frac=0.10,
                    max_steps=60000, prune_rel=1e-3,
                    tols=(2e-2, 5e-3, 1e-3, 2e-4), seed=0):
        """Growing tumor: the disk expands, consumes more and asks for more perfusion.

        At each stage the radius of the disk goes from `r0` to `r1` (a fraction
        of the side of the domain). Inside the disk the oxygen consumption is
        multiplied by `cons_amp` and the extraction of the sinks by `amp`. Then
        it relaxes. Optionally it sprouts between stages (`sprout` = "path",
        "morphogen", "hypoxia", "random").

        Both amplitudes are needed and they do opposite things. Raising only the
        extraction raises the flow and, since the oxygen source is proportional
        to the flow, it SWITCHES OFF the hypoxia: the result is a hydraulic
        shunt with no angiogenic signal. Raising only the consumption switches
        the signal on but not the pressure drop. A tumor is both at once.

        It is the second route of FORMALISM 24.4: the pressure drop appears
        where there was none, so that a closed edge in that region stops being
        unviable by construction.
        """
        rng = np.random.default_rng(seed)
        n = self.net
        L = float(max(n.nx - 1, 1))
        kc0 = self.kcons_vec.copy()
        k = self.solve_to_rest(k0.copy(), max_steps=max_steps,
                               prune_rel=prune_rel, tols=tols)["k"]
        prev = self.live(k).copy()
        rows = []
        for s in range(stages):
            frac_s = (s + 1) / float(stages)
            r = (r0 + (r1 - r0) * frac_s) * L
            tumn = self.tumor_nodes(r, center)
            tum = tumn[n.sinks]
            w = np.ones(n.M)
            w[tum] = amp
            n.set_sink_weights(w)
            kcv = kc0.copy()
            kcv[tumn] = kc0[tumn] * cons_amp
            self.set_consumption(kcv)
            n_sprout = 0
            if sprout == "path":
                k, n_sprout = self.sprout_path(k, seed_rel=seed_rel)
            elif sprout:
                k, n_sprout = self.sprout(k, frac=frac, seed_rel=seed_rel,
                                          by=sprout, rng=rng)
            out = self.solve_to_rest(k, max_steps=max_steps,
                                     prune_rel=prune_rel, tols=tols)
            k = out["k"]
            liv = self.live(k)
            born = int((liv & ~prev).sum())
            died = int((~liv & prev).sum())
            st = self.state(k, full=True)
            rows.append(dict(stage=s, r_tum=float(r / L), n_tum=int(tumn.sum()),
                             amp=float(amp), cons_amp=float(cons_amp),
                             hyp_tum=float((st["h"][tumn] > 0).mean()) if tumn.any() else 0.0,
                             n_sprout=n_sprout,
                             born=born, died=died,
                             turnover=(born + died) / max(int(liv.sum()), 1),
                             nlive=int(liv.sum()), b1=self.b1(k),
                             kkt=self.kkt(k),
                             D=float(np.sum(n.l * st["q2"] / k)),
                             hyp=float((st["h"] > 0).mean()),
                             hier=float((k[liv] ** 0.25).max() /
                                        (k[liv] ** 0.25).mean())))
            prev = liv.copy()
        return dict(k=k, stages=rows)

    def grow(self, k0, stages=8, frac=0.10, seed_rel=0.05, by="morphogen",
             max_steps=60000, prune_rel=1e-3, tols=(2e-2, 5e-3, 1e-3, 2e-4),
             seed=0):
        """Remodeling by stages: relax, sprout, relax.

        It is the staged growth protocol of paper A, which reopens the pruned
        connections at each stage, carried over to the case with a morphogenic
        arm.

        It returns one row per stage with the TURNOVER, which is the quantity
        this model had never been able to produce: the fraction of edges that
        change state between consecutive stages. If the turnover decays to zero,
        the network converges and there is no perpetual remodeling; if it
        settles at a positive value with stationary aggregate statistics, that
        IS the sustained turnover that motivates the whole work.
        """
        rng = np.random.default_rng(seed)
        k = self.solve_to_rest(k0.copy(), max_steps=max_steps,
                               prune_rel=prune_rel, tols=tols)["k"]
        prev = self.live(k).copy()
        rows = []
        for s in range(stages):
            if by == "path":
                k, n_sprout = self.sprout_path(k, seed_rel=seed_rel)
            else:
                k, n_sprout = self.sprout(k, frac=frac, seed_rel=seed_rel,
                                          by=by, rng=rng)
            out = self.solve_to_rest(k, max_steps=max_steps,
                                     prune_rel=prune_rel, tols=tols)
            k = out["k"]
            liv = self.live(k)
            born = int((liv & ~prev).sum())
            died = int((~liv & prev).sum())
            st = self.state(k, full=True)
            rows.append(dict(stage=s, n_sprout=n_sprout, born=born, died=died,
                             kseed_rel=getattr(self, "sprout_kseed_rel", np.nan),
                             clamped=int(getattr(self, "sprout_clamped", False)),
                             turnover=(born + died) / max(int(liv.sum()), 1),
                             nlive=int(liv.sum()), b1=self.b1(k),
                             kkt=self.kkt(k),
                             D=float(np.sum(self.net.l * st["q2"] / k)),
                             hyp=float((st["h"] > 0).mean()),
                             d_max=float(2 * (k[liv] ** 0.25).max()),
                             hier=float((k[liv] ** 0.25).max() /
                                        (k[liv] ** 0.25).mean())))
            prev = liv.copy()
        return dict(k=k, stages=rows)

    # ---------------------------------------------------------- solvers
    def relax(self, k0, T=1e9, rtol=1e-10, max_steps=200000, dt_max=1e3,
              tol=0.02, prune_every=50, prune_rel=1e-3):
        """Solver A: projected flow integrated in x = log k.

        In logarithmic coordinates (the choice of Eq. (B1) of paper A) a dying
        edge decays linearly in x and does not freeze the step: that was the
        origin of the stiffness that made the v1 integration stop far from the
        fixed point, with the fixed-point solver reaching a different support.
        """
        k = self.project(np.clip(k0.copy(), self.floor(), self.kmax))
        t, rate = 0.0, np.inf
        n = 0
        for n in range(max_steps):
            f = self.F(k)
            liv = self.live(k)
            g = np.where(liv, f / np.maximum(k, 1e-300), 0.0)   # dx/dt
            rate = float(np.max(np.abs(g))) if liv.any() else 0.0
            if rate < rtol or t >= T:
                break
            step = min(dt_max, tol / max(rate, 1e-300), T - t)
            k = np.clip(k * np.exp(step * g), self.kmin, self.kmax)
            k = self.project(k)
            t += step
            if prune_every and n % prune_every == prune_every - 1:
                k, nk = self.kill(k, prune_rel)
                if nk:
                    k = self.project(k)
        k, _ = self.kill(k, prune_rel)
        k = self.project(k)
        return dict(k=k, t=t, rate=rate, steps=n)

    def solve_to_rest(self, k0, rounds=4, rtol=1e-8, tols=(2e-2, 5e-3, 1e-3, 2e-4),
                      **kw):
        """Relaxation by REFINING THE STEP, not by taking more steps.

        The explicit integrator stalls at a residual proportional to the
        relative step size `tol`: with tol = 2e-2 the KKT residual stays at
        about 1e-3 and does not fall even if the steps are multiplied by twenty,
        because the stiff modes oscillate with an amplitude set by the step (it
        is the same failure mode the audit of the draft found in the limit
        cycle, seen now in the residual instead of in the trajectory). The only
        way to converge is to tighten the step, which is also the protocol of
        paper A (reduction of the delta cap).

        It returns the per-round history, so that convergence is READ, not
        assumed: if kkt does not fall on tightening the step, the state is not a
        fixed point and Theta must not be reported on it.
        """
        k = k0.copy()
        base = kw.pop("max_steps", 200000)
        hist = []
        # phase 1: coarse step until the SUPPORT stops changing
        for r in range(rounds):
            nd = int(self.dead.sum())
            out = self.relax(k, rtol=rtol, tol=tols[0], max_steps=base, **kw)
            k = out["k"]
            hist.append(dict(phase="support", round=r, tol=tols[0], t=out["t"],
                             rate=out["rate"], kkt=self.kkt(k),
                             nlive=int(self.live(k).sum()),
                             dead=int(self.dead.sum())))
            if int(self.dead.sum()) == nd and out["rate"] < 1e-5:
                break
        # phase 2: step refinement at fixed support.
        for tol in tols[1:]:
            # starting from the approximate fixed point, tightening the step
            # converges geometrically in a few hundred steps: there is no need
            # to scale the budget as 1/tol (doing so multiplies the cost by 100
            # with no gain).
            ms = base
            out = self.relax(k, rtol=rtol, tol=tol, max_steps=ms, **kw)
            k = out["k"]
            hist.append(dict(phase="refine", tol=tol, t=out["t"],
                             rate=out["rate"], kkt=self.kkt(k),
                             nlive=int(self.live(k).sum()),
                             dead=int(self.dead.sum())))
            if out["rate"] < rtol:
                break
        return dict(k=k, hist=hist, rate=out["rate"], kkt=self.kkt(k))

    def newton(self, k0, iters=200, tol=1e-10, prune_rel=1e-3, verbose=False):
        """Solver B: damped Newton on F=0 in x = log k, with the analytic
        Jacobian, a pseudo-inverse (the uniform scaling direction is singular by
        construction: the reprojection annihilates it) and a line search on
        ||F||. It shares with solver A exactly the same pruning, budget and
        absorbing-death policy.
        """
        k = self.project(np.clip(k0.copy(), self.floor(), self.kmax))
        res = np.inf
        it = 0
        for it in range(iters):
            f = self.F(k)
            liv = self.live(k)
            if liv.sum() < 2:
                break
            res = float(np.max(np.abs(f[liv]) / k[liv]))
            if res < tol:
                break
            J, _ = self.jacobian(k)
            idx = np.where(liv)[0]
            Jl = J[np.ix_(idx, idx)] * k[idx][None, :]      # dF/dlog k
            dx = np.linalg.lstsq(Jl, -f[idx], rcond=1e-10)[0]
            dx = np.clip(dx, -1.0, 1.0)
            best, bk = None, None
            for damp in (1.0, 0.5, 0.25, 0.1, 0.03):
                kn = k.copy()
                kn[idx] = np.clip(k[idx] * np.exp(damp * dx), self.kmin, self.kmax[idx])
                kn = self.project(kn)
                lv = self.live(kn)
                if not lv.any():
                    continue
                r = float(np.max(np.abs(self.F(kn)[lv]) / kn[lv]))
                if best is None or r < best:
                    best, bk = r, kn
                if r < res:
                    break
            if bk is None or best >= res * (1 - 1e-12):
                break
            k, res = bk, best
            k, _ = self.kill(k, prune_rel)
            k = self.project(k)
            if verbose:
                print(f"    newton {it:3d} res={res:.3e} live={int(self.live(k).sum())}")
        return dict(k=k, iters=it, res=res)

    # ------------------------------------------- solver C: static optimizer
    def minimize_D(self, k0, maxiter=4000, cut=1e-5, refine=True):
        """Solver C (lam = 0 only): direct minimization of the dissipation at
        fixed budget with the two-stage protocol of paper B (Eqs. 13-14): the
        RESOURCE SHARE of each edge is optimized in softmax coordinates with
        L-BFGS-B, the shares below `cut` are truncated and the remaining support
        is refined.

        It is a route independent of the adaptation dynamics, so that the
        agreement between this and `relax` is a real reconciliation and not two
        implementations of the same loop.
        """
        from scipy.optimize import minimize
        if self.lam != 0.0:
            raise ValueError("minimize_D is valid only in the reciprocal regime")
        n, g, V0 = self.net, self.gamma, self.V0
        free = np.where(self.free)[0]
        l = n.l[free]

        def k_of(share, mask):
            k = np.full(n.E, self.kmin)
            if self.host.any():
                k[self.host] = self.host_floor if self.host_floor else self.kmin
            kk = np.zeros(len(free))
            kk[mask] = (V0 * share / l[mask]) ** (1.0 / g)
            k[free] = np.maximum(kk, self.kmin)
            return k

        def obj(x, mask):
            e = np.exp(x - x.max())
            s = e / e.sum()
            k = k_of(s, mask)
            st = self.state(k, full=False)
            D = float(np.sum(n.l * st["q2"] / k))
            dDdk = -n.l * st["q2"] / k ** 2
            kf = k[free][mask]
            dkds = (1.0 / g) * (V0 / l[mask]) ** (1.0 / g) * s ** (1.0 / g - 1.0)
            gs = dDdk[free][mask] * dkds
            gx = s * (gs - float(np.dot(s, gs)))
            return D, gx

        share0 = n.l[free] * np.maximum(k0[free], self.kmin) ** g
        share0 = share0 / share0.sum()
        mask = np.ones(len(free), bool)
        x = np.log(np.maximum(share0, 1e-12))
        r = minimize(obj, x, args=(mask,), jac=True, method="L-BFGS-B",
                     options=dict(maxiter=maxiter, maxfun=4 * maxiter))
        e = np.exp(r.x - r.x.max()); s = e / e.sum()
        if refine:
            mask = s > cut
            if mask.sum() >= 2:
                s2 = s[mask] / s[mask].sum()
                r2 = minimize(obj, np.log(s2), args=(mask,), jac=True,
                              method="L-BFGS-B", options=dict(maxiter=maxiter))
                e2 = np.exp(r2.x - r2.x.max()); s = np.zeros(len(free))
                s[mask] = e2 / e2.sum()
                r = r2
        full = np.zeros(len(free), bool); full[s > 0] = True
        k = k_of(s[full] / max(s[full].sum(), 1e-300), full)
        self.dead = self.free & (k <= self.kmin * (1 + 1e-9))
        return dict(k=k, D=float(r.fun), nit=int(r.nit), ok=bool(r.success))

    # ----------------------------------------------------- dynamical test
    def perturb_decay(self, k, amp=0.02, T=400.0, dt_max=0.05, seed=0, npts=60):
        """The test that settles it: on disagreement between the spectrum and
        the integration, the converged integration wins. It returns the decay
        rate."""
        rng = np.random.default_rng(seed)
        liv = self.live(k)
        kp = k.copy()
        kp[liv] = k[liv] * (1.0 + amp * rng.standard_normal(liv.sum()))
        kp = self.project(np.clip(kp, self.floor(), self.kmax))
        ts, ds = [], []
        t = 0.0
        while t < T:
            f = self.F(kp)
            rate = float(np.max(np.abs(f) / np.maximum(kp, 1e-6)))
            step = min(dt_max, 0.005 / max(rate, 1e-300), T - t)
            kp = self.project(np.clip(kp + step * f, self.floor(), self.kmax))
            t += step
            ts.append(t)
            ds.append(float(np.linalg.norm((kp - k)[liv] / k[liv])))
        ts, ds = np.array(ts), np.array(ds)
        sel = (ds > 0) & (ts > 0.1 * T)
        rate = np.nan
        if sel.sum() > 5:
            rate = float(np.polyfit(ts[sel], np.log(ds[sel]), 1)[0])
        return dict(t=ts, d=ds, rate=rate, monotone=bool(np.all(np.diff(ds[sel]) <= 1e-12)) if sel.sum() > 5 else False)


# ------------------------------------------------------------- diagnostics
def murray_exponent(model, k):
    """p in k ~ |Q|^p, and x = 2 + b = 2(1+gamma) from it."""
    st = model.state(k, full=False)
    liv = model.live(k) & model.free
    q, kk = np.sqrt(st["q2"])[liv], k[liv]
    sel = (q > 1e-12) & (kk > model.kmin * 10)
    if sel.sum() < 5:
        return dict(p=np.nan, x=np.nan, n=int(sel.sum()))
    p = float(np.polyfit(np.log(q[sel]), np.log(kk[sel]), 1)[0])
    if model.c_wall:
        # With an inhomogeneous cost there is no universal bifurcation exponent
        # (Marchesi, arXiv:2603.13687: homogeneity is necessary and sufficient).
        # The fit is returned, but NOT a theoretical prediction.
        return dict(p=p, x=4.0 / p, n=int(sel.sum()), p_teo=np.nan, x_teo=np.nan,
                    homogeneous=False)
    return dict(p=p, x=4.0 / p, n=int(sel.sum()), p_teo=2.0 / (1 + model.gamma),
                x_teo=2.0 + 2 * model.gamma, homogeneous=True)


def morphology(model, k):
    st = model.state(k, full=True)
    liv = model.live(k)
    r = k[liv] ** 0.25
    return dict(nlive=int(liv.sum()), b1=model.b1(k),
                d_max=float(2 * r.max()), d_mean=float(2 * r.mean()),
                hier=float(r.max() / r.mean()),
                hyp=st.get("hyp", np.nan), mbar=st.get("mbar", np.nan),
                O2=float(st["O"].mean()) if "O" in st else np.nan,
                V_free=float(np.sum(model.net.l[model.free & liv] *
                                    model.g_cost(k[model.free & liv]))))
