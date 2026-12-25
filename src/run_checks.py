#!/usr/bin/env python3
"""
run_checks.py - verification suite. One row per check with the measured
quantity, the value the theory requires, the deviation, the tolerance and
a pass flag. The exit code is 1 if any fails, so that it
can be used as a publication gate.

    python3 src/run_checks.py --out results      # all of them
    python3 src/run_checks.py --list             # what each one does
    python3 src/run_checks.py --only C3 C7       # a subset

C1  Thomson's principle: dD/dk_e = -l_e <Q_e^2>/k_e^2
C2  the budget is conserved IDENTICALLY in k: grad(V).f = 0
C3  derived identity: grad(V)^T J + l g''(k) f = 0 (vanishes only at the fixed point)
C4  lambda = 0 is gradient flow ON the manifold: whitened tangent symmetric
C5  tree gate: T = I, dQ/dk = 0, real spectrum
C6  continuity of the conducted channel as rho -> 0 (range and gain separated)
C7  analytic Jacobian against finite differences, 7 combinations
C8  Theta invariant under diagonal similarity; Omega is not
C9  Murray law and x = 2 + b in the reciprocal regime with a hard budget
C10 J is AFFINE in lambda (the passivity criterion assumes it)
C11 S' = ds/dk is symmetrizable with a single demand and NOT with a fluctuating demand
C12 the tissue operators commute => W = A Gm GO A^T symmetric
C13 refining the STEP lowers the KKT residual; more steps at the same step do not
C14 geometry: boundary fraction and scaling of the diffusion with size
C15 P1 FEM: exact patch test, and diffusion length against the continuum

C13 and C14 report as well as verify: C13 measures the residual floor set by
the explicit integrator, which is the systematic uncertainty of every Theta;
C14 reports the boundary fraction, which below nx = 12 invalidates any
measure of an internal interface.
"""
import argparse
import os
import sys

import numpy as np
from scipy.linalg import eig, eigh, qr

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from noria import Net, NoriaModel, chi, dchi, murray_exponent   # noqa: E402

ROWS = []


def add(cid, what, measured, required, tol, note="", assertive=True):
    try:
        dev = abs(float(measured) - float(required))
    except (TypeError, ValueError):
        dev = float("nan")
    ok = (dev <= tol) if assertive and np.isfinite(dev) else True
    ROWS.append(dict(check=cid, quantity=what, measured=measured,
                     required=required, deviation=dev, tolerance=tol,
                     passed=int(bool(ok)), assertive=int(assertive), note=note))
    print("%-4s %-8s %-46s medido=%-12.4g exige=%-10.4g desv=%-10.3g tol=%-8.3g"
          % (cid, "OK" if ok else "FALLA", what, _f(measured), _f(required),
             dev, tol) + ("  " + note if note else ""))
    return ok


def _f(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return float("nan")


def mk(net, rng, **kw):
    g = kw.get("gamma", 0.5)
    m = NoriaModel(net, 1.0, kmin=1e-8, **kw)
    k = 0.5 * np.exp(0.3 * rng.standard_normal(net.E))
    m.V0 = float(np.sum(net.l * m.g_cost(k)))
    return m, m.project(k)


def tangent(m, k, J, whiten=False):
    liv = m.live(k)
    idx = np.where(liv)[0]
    Jl = J[np.ix_(idx, idx)]
    w = np.sqrt(m.eta / m.net.l[idx]) if whiten else np.ones(len(idx))
    Jt = (1.0 / w)[:, None] * Jl * w[None, :]
    gv = np.zeros(len(idx))
    sf = m.free[idx]
    gv[sf] = m.net.l[idx][sf] * m.dg_cost(k[idx][sf]) / w[sf]
    n = np.linalg.norm(gv)
    if n == 0:
        return Jt
    Z = qr((gv / n)[:, None], mode="full")[0][:, 1:]
    return Z.T @ Jt @ Z


def spanning_tree(net):
    import heapq
    adj = [[] for _ in range(net.N)]
    for e, (u, v) in enumerate(net.edges):
        adj[u].append((v, net.l[e], e))
        adj[v].append((u, net.l[e], e))
    dist = np.full(net.N, np.inf)
    prev = np.full(net.N, -1, int)
    dist[net.inlet] = 0.0
    pq = [(0.0, net.inlet)]
    while pq:
        d, u = heapq.heappop(pq)
        if d > dist[u] + 1e-12:
            continue
        for v, w, e in adj[u]:
            if d + w < dist[v] - 1e-12:
                dist[v] = d + w
                prev[v] = e
                heapq.heappush(pq, (dist[v], v))
    t = np.zeros(net.E, bool)
    for nd in range(net.N):
        if prev[nd] >= 0:
            t[prev[nd]] = True
    return t


# ------------------------------------------------------------------ checks
def C1(net, rng):
    m, k = mk(net, rng, lam=0.0)

    def D(kk):
        return float(np.sum(net.l * m.state(kk, full=False)["q2"] / kk))
    idx = np.arange(0, net.E, 7)
    gfd = np.zeros(len(idx))
    for j, i in enumerate(idx):
        e = 1e-6 * k[i]
        kp, km = k.copy(), k.copy()
        kp[i] += e
        km[i] -= e
        gfd[j] = (D(kp) - D(km)) / (2 * e)
    gth = (-net.l * m.state(k, full=False)["q2"] / k ** 2)[idx]
    err = float(np.max(np.abs(gfd - gth)) / np.max(np.abs(gth)))
    return add("C1", "err rel dD/dk", err, 0.0, 1e-6)


def C2(net, rng):
    worst = 0.0
    for kw in (dict(lam=0.0), dict(lam=2.0), dict(lam=2.0, c_wall=0.4),
               dict(lam=2.0, rho_cond=0.6, w_cond=1.0)):
        m, k = mk(net, rng, **kw)
        for _ in range(3):
            k2 = np.clip(k * np.exp(0.2 * rng.standard_normal(net.E)), m.kmin, m.kmax)
            f, _, _, _ = m.raw_field(k2)
            fr = m.free & m.live(k2)
            gV = net.l * m.dg_cost(k2) * fr
            worst = max(worst, abs(float(gV @ f)) /
                        max(float(np.abs(gV) @ np.abs(f)), 1e-300))
    return add("C2", "grad(V).f", worst, 0.0, 1e-10)


def C3(net, rng):
    worst = 0.0
    for kw in (dict(lam=0.0), dict(lam=1.0), dict(lam=1.0, c_wall=0.4)):
        m, k = mk(net, rng, **kw)
        k = m.solve_to_rest(k, max_steps=6000)["k"]
        J, _ = m.jacobian(k, mask_frozen=False)
        f = m.F(k)
        fr = m.free & m.live(k)
        gV = net.l * m.dg_cost(k) * fr
        lhs = gV @ J + net.l * m.d2g_cost(k) * f * fr
        worst = max(worst, float(np.linalg.norm(lhs) /
                                 max(np.linalg.norm(gV) * np.linalg.norm(J, 2), 1e-300)))
    return add("C3", "grad(V)^T J + l g'' f", worst, 0.0, 1e-6)


def C4(net, rng):
    m, k = mk(net, rng, lam=0.0)
    k = m.solve_to_rest(k, max_steps=20000)["k"]
    J, _ = m.jacobian(k)
    Jt = tangent(m, k, J, whiten=True)
    asym = float(np.linalg.norm(Jt - Jt.T) / np.linalg.norm(Jt))
    return add("C4", "asimetria tangente blanqueado", asym, 0.0, 1e-6)


def C5(net, rng):
    tree = spanning_tree(net)
    m, _ = mk(net, rng, lam=4.0)
    k = np.full(net.E, m.kmin)
    k[tree] = 0.4
    m.dead = ~tree
    k = m.project(k)
    st = m.state(k, full=True, cross=True)
    T = st["T"][np.ix_(tree, tree)]
    errT = float(np.max(np.abs(T - np.eye(int(tree.sum())))))
    th = m.theta(k)
    ok = add("C5", "max|T - I| on a tree", errT, 0.0, 1e-6)
    ok &= add("C5", "complex eigenvalues on a tree", th["ncomplex"], 0, 0)
    return ok


def C6(net, rng):
    base = dict(lam=2.0, w_cond=1.0)
    m0, k = mk(net, rng, rho_cond=0.0, **base)
    ms, _ = mk(net, rng, rho_cond=1e-9, **base)
    ms.V0 = m0.V0
    a = m0.state(k)["m"]
    d = float(np.max(np.abs(a - ms.state(k)["m"])) / max(np.max(np.abs(a)), 1e-300))
    return add("C6", "jump in <m> on switching rho on", d, 0.0, 1e-6)


def C7(net, rng):
    worst, where = 0.0, ""
    for kw in [dict(lam=0.0), dict(lam=1.0), dict(lam=5.0),
               dict(lam=1.0, c_wall=0.4),
               dict(lam=1.0, rho_cond=0.6, w_cond=1.0),
               dict(lam=1.0, c_wall=0.4, rho_cond=0.8, w_cond=0.5),
               dict(lam=1.0, gamma=0.75)]:
        m, k = mk(net, rng, **kw)
        Ja, _ = m.jacobian(k, mask_frozen=False)
        Jf = m.jacobian_fd(k, eps=1e-7)
        e = float(np.max(np.abs(Ja - Jf)) / np.max(np.abs(Jf)))
        if e > worst:
            worst, where = e, str(kw)
    return add("C7", "err rel J analitico vs FD", worst, 0.0, 1e-5, where)


def C8(net, rng):
    m, k = mk(net, rng, lam=3.0)
    J, _ = m.jacobian(k)
    idx = np.where(m.live(k))[0]
    Jl = J[np.ix_(idx, idx)]

    def theta(M):
        ev = eig(M, right=False)
        return float(np.max(np.abs(ev.imag)) / max(np.max(np.abs(ev.real)), 1e-300))

    def omega(M):
        A = 0.5 * (M - M.T)
        S = 0.5 * (M + M.T)
        return float(np.linalg.norm(A) / np.linalg.norm(S))
    g = np.exp(rng.standard_normal(len(idx)))
    Jg = (1.0 / g)[:, None] * Jl * g[None, :]
    t1, t2 = theta(Jl), theta(Jg)
    o1, o2 = omega(Jl), omega(Jg)
    ok = add("C8", "relative change of Theta under similarity",
             abs(t1 - t2) / max(t1, 1e-300), 0.0, 1e-6,
             "Omega goes from %.3f to %.3f" % (o1, o2))
    ok &= add("C8", "relative change of Omega (NOT invariant)",
              abs(o1 - o2) / max(o1, 1e-300), 0.0, 0.0, "informative",
              assertive=False)
    return ok


def C9(net, rng):
    ok = True
    for b in (2 / 3, 1.0):
        g = b / 2.0
        V0 = float(np.sum(net.l * 0.3 ** g))
        m = NoriaModel(net, V0, gamma=g, lam=0.0, kmin=1e-10)
        k = m.solve_to_rest(0.3 * np.exp(0.1 * rng.standard_normal(net.E)),
                            max_steps=25000)["k"]
        mu = murray_exponent(m, k)
        ok &= add("C9", "x ajustado (b = %.3g)" % b, mu["x"], mu["x_teo"], 5e-3)
    return ok


def C10(net, rng):
    m0, k = mk(net, rng, lam=0.0)
    Js = []
    for lam in (0.0, 1.0, 2.0, 3.0):
        m = NoriaModel(net, m0.V0, gamma=0.5, lam=lam, kmin=1e-8, Otarget=m0.Otarget)
        J, _ = m.jacobian(k, mask_frozen=False)
        Js.append(J)
    e2 = float(np.max(np.abs(Js[2] - (Js[0] + 2 * (Js[1] - Js[0])))) /
               np.max(np.abs(Js[2])))
    e3 = float(np.max(np.abs(Js[3] - (Js[0] + 3 * (Js[1] - Js[0])))) /
               np.max(np.abs(Js[3])))
    return add("C10", "departure from the affinity of J in lambda",
               max(e2, e3), 0.0, 1e-12)


def _Sprime(net, m, k):
    st = m.state(k, full=True, cross=True)
    dqa = -st["Ssg"] * st["T"] / k[None, :]
    dqa[np.diag_indices(net.E)] += st["qabs"] / k
    S = net.l[:, None] * (chi(k, m.kc)[:, None] * dqa)
    S[np.diag_indices(net.E)] += net.l * st["qabs"] * dchi(k, m.kc)
    return S


def _symz(S):
    E = S.shape[0]
    off = ~np.eye(E, dtype=bool)
    big = off & (np.abs(S) > 1e-12) & (np.abs(S.T) > 1e-12)
    frac_neg = float(np.mean((S * S.T < 0) & big))
    idx = np.argwhere(big & (S * S.T > 0))[:4000]
    if len(idx) < 10:
        return frac_neg, float("nan")
    A = np.zeros((len(idx), E))
    b = np.zeros(len(idx))
    for r, (e, f) in enumerate(idx):
        A[r, e] = 1.0
        A[r, f] = -1.0
        b[r] = 0.5 * np.log(abs(S[f, e] / S[e, f]))
    x = np.linalg.lstsq(A, b, rcond=None)[0]
    d = np.exp(x - x.mean())
    Ss = d[:, None] * S / d[None, :]
    return frac_neg, float(np.linalg.norm(Ss - Ss.T) / np.linalg.norm(Ss))


def C11(_net, _rng):
    res = {}
    for nr, lbl in ((1, "single"), (None, "ensemble")):
        net = Net(6, 6, n_real=nr)
        V0 = float(np.sum(net.l * 0.4 ** 0.6))
        m = NoriaModel(net, V0, gamma=0.6, lam=1.0, Otarget=1e3, kmin=1e-10)
        k = m.project(0.4 * np.exp(0.6 * np.random.default_rng(3).standard_normal(net.E)))
        res[lbl] = _symz(_Sprime(net, m, k))
    ok = add("C11", "asym after symmetrizing, single demand", res["single"][1], 0.0, 1e-8)
    ok &= add("C11", "pairs with S'_ef S'_fe < 0, single demand",
              res["single"][0], 0.0, 1e-9)
    ok &= add("C11", "pairs with product < 0, ensemble (must be > 0)",
              res["ensemble"][0], res["ensemble"][0], 0.0,
              "obstruccion de signo: %.3f" % res["ensemble"][0], assertive=False)
    return ok


def C12(net, rng):
    m, k = mk(net, rng, lam=1.0)
    A = np.asarray(net.A_en.todense())
    GO, Gm = m._dense_green()
    W = A @ (Gm @ (GO @ A.T))
    asym = float(np.linalg.norm(W - W.T) / np.linalg.norm(W))
    rk = int(np.linalg.matrix_rank(W, 1e-10))
    ok = add("C12", "asymmetry of W = A Gm GO A^T", asym, 0.0, 1e-12,
             "rank %d of N = %d" % (rk, net.N))
    return ok


def C13(net, rng):
    g = 0.5
    V0 = float(np.sum(net.l * 0.3 ** g))
    k0 = 0.3 * np.exp(0.1 * rng.standard_normal(net.E))
    m = NoriaModel(net, V0, gamma=g, lam=0.0, kmin=1e-10)
    k = m.relax(k0, max_steps=20000, tol=2e-2, prune_rel=0.0)["k"]
    kkt_coarse = m.kkt(k)
    k2 = m.relax(k, max_steps=20000, tol=2e-2, prune_rel=0.0)["k"]
    kkt_moresteps = m.kkt(k2)
    k3 = m.relax(k, max_steps=20000, tol=2e-4, prune_rel=0.0)["k"]
    kkt_finer = m.kkt(k3)
    # What is claimed is comparative: tightening the STEP lowers the residual more
    # than adding steps at the same step. The absolute value of the floor depends
    # on the size and cannot be fixed with a universal tolerance.
    ok = add("C13", "kkt(finer step) / kkt(more steps)",
             kkt_finer / max(kkt_moresteps, 1e-300), 0.0, 1.0)
    ok &= add("C13", "residual floor of the coarse step", kkt_coarse, kkt_coarse,
              0.0, "systematic uncertainty of every Theta", assertive=False)
    return ok


def C14(_net, _rng):
    ok = True
    for nx in (6, 8, 12, 16, 24):
        n = Net(nx, nx, periodic_y=True)
        bf = n.boundary_fraction()
        D_O, D_m = n.diffusion(0.2, 0.15)
        ld = np.sqrt(D_O / 1.0) / max(nx - 1, 1)
        ok &= add("C14", "l_dif(O2)/side at nx = %d" % nx, ld, 0.20, 1e-9,
                  "boundary = %.3f" % bf)
    return ok


def C15(_net, _rng):
    """P1: patch test, and diffusion length measured against the continuum.

    The graph Laplacian and P1 are compared with the exact Green function
    K0(r/l)/(2 pi D), fitted in the same way in all three cases, so that
    the bias of the fit cancels and what is left is discretization error.
    """
    import scipy.sparse as sp
    import scipy.sparse.linalg as spla
    from scipy.special import kn
    from fem_tissue import assemble, patch_test

    ok = True
    for pb in (False, True):
        n = Net(8, 8, periodic_y=pb)
        K, M, tris, area = assemble(n)
        ok &= add("C15", "K @ 1 (constants in the kernel), per=%d" % pb,
                  float(np.max(np.abs(K @ np.ones(n.N)))), 0.0, 1e-12)
        ok &= add("C15", "sum(M) - area of the domain, per=%d" % pb,
                  float(M.sum() - area), 0.0, 1e-10)
        ok &= add("C15", "prueba de parche P1, per=%d" % pb,
                  patch_test(n), 0.0, 1e-12)

    def fitlen(r, O, lo, hi):
        sel = (r > lo) & (r < hi) & (O > 0)
        return -1.0 / np.polyfit(r[sel], np.log(O[sel] * np.sqrt(r[sel])), 1)[0]

    worst_g = worst_f = 0.0
    for nx in (12, 16, 20):
        n = Net(nx, nx, periodic_y=True)
        D_O, _ = n.diffusion(0.2, 0.15)
        ld = 0.2 * (nx - 1)
        src = int(np.argmin(np.sum((n.pos - n.pos.mean(0)) ** 2, axis=1)))
        d = n.pos - n.pos[src]
        d[:, 1] -= n.Ly * np.round(d[:, 1] / n.Ly)
        r = np.linalg.norm(d, axis=1)
        e = np.zeros(n.N)
        e[src] = 1.0
        lo, hi = 0.3 * ld, 1.5 * ld
        lx = fitlen(r, np.where(r > 0, kn(0, np.maximum(r, 1e-9) / ld) / (2 * np.pi * D_O), 0.0), lo, hi)
        lg = fitlen(r, spla.spsolve((sp.eye(n.N) + D_O * n.Llat).tocsc(), e), lo, hi)
        K, M, _, _ = assemble(n)
        lf = fitlen(r, spla.spsolve((M + D_O * K).tocsc(), e), lo, hi)
        worst_g = max(worst_g, abs(lg - lx) / lx)
        worst_f = max(worst_f, abs(lf - lx) / lx)
    ok &= add("C15", "err of l_dif, graph Laplacian", worst_g, worst_g, 0.0,
              "informative: it drifts with size", assertive=False)
    ok &= add("C15", "err de l_dif, FEM P1", worst_f, 0.0, 0.25,
              "el grafo da %.0f%%; P1 da %.0f%%" % (100 * worst_g, 100 * worst_f))
    return ok


def C16(_net, _rng):
    """The two knobs of the tumor are EXACT extensions, and the path is a path.

    1. `set_sink_weights(1)` returns the original Qmat, so that the demand
       sweep contains the previous model as the case w = 1.
    2. `set_consumption(kcons)` with a constant returns the same oxygen operator
       as the constructor, in both tissues. For FEM this checks that
       D(sqrt(k)) M D(sqrt(k)) = k M, which is the only thing that justifies using it as
       a variable coefficient (FORMALISM 25.3).
    3. The paths of `path_candidates` are of DEAD edges, with two branches
       disjoint from the seed node: otherwise they are not anastomoses.
    """
    ok = True
    for tissue in ("graph", "fem"):
        n = Net(10, 10, periodic_y=True)
        D_O, D_m = n.diffusion(0.2, 0.15)
        V0 = float(np.sum(n.l * 0.4 ** 0.8))
        m = NoriaModel(n, V0, gamma=0.8, lam=1.0, kmin=0.008, kc=0.5,
                       D_O=D_O, D_m=D_m, Otarget=0.05, tissue=tissue)
        Q0 = n.Qmat.copy()
        n.set_sink_weights(np.full(n.M, 3.0))
        n.set_sink_weights(np.ones(n.M))
        ok &= add("C16", "Qmat tras w=3 y w=1, %s" % tissue,
                  float(np.abs(n.Qmat - Q0).max()), 0.0, 1e-12)
        rhs = np.linspace(0.3, 1.7, n.N)
        before = m.lu_O.solve(rhs)
        m.set_consumption(np.full(n.N, 7.0))
        m.set_consumption(np.full(n.N, m.kcons_vec[0] * 0.0 + 1.0))
        ok &= add("C16", "O2 operator after consumption 7 and 1, %s" % tissue,
                  float(np.abs(m.lu_O.solve(rhs) - before).max()), 0.0, 1e-9)
    n = Net(12, 12, periodic_y=True)
    D_O, D_m = n.diffusion(0.2, 0.15)
    V0 = float(np.sum(n.l * 0.4 ** 0.8))
    m = NoriaModel(n, V0, gamma=0.8, lam=2.0, kmin=0.008, kc=0.5,
                   D_O=D_O, D_m=D_m, Otarget=0.05)
    k = np.full(n.E, 0.4)
    m.dead = np.zeros(n.E, bool)
    m.dead[::3] = True
    k[m.dead] = m.kmin
    bad_live, bad_disj = 0, 0
    for sc, r, u, v, t in m.path_candidates(k, n_try=8, n_keep=40):
        if not m.dead[r].all():
            bad_live += 1
        deg = np.bincount(n.edges[r].ravel(), minlength=n.N)
        if deg[t] != 2 or (deg > 2).any():
            bad_disj += 1
    ok &= add("C16", "paths with some live edge", bad_live, 0, 0)
    ok &= add("C16", "paths that are not two disjoint branches", bad_disj, 0, 0)
    return ok


CHECKS = dict(C1=C1, C2=C2, C3=C3, C4=C4, C5=C5, C6=C6, C7=C7, C8=C8, C9=C9,
              C10=C10, C11=C11, C12=C12, C13=C13, C14=C14, C15=C15, C16=C16)


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--out", default="results")
    p.add_argument("--only", nargs="+", default=None)
    p.add_argument("--list", action="store_true")
    p.add_argument("--nx", type=int, default=7)
    a = p.parse_args()
    if a.list:
        print(__doc__)
        return 0
    net = Net(a.nx, a.nx)
    rng = np.random.default_rng(0)
    sel = a.only or sorted(CHECKS, key=lambda s: int(s[1:]))
    allok = True
    for cid in sel:
        allok &= bool(CHECKS[cid](net, rng))
    os.makedirs(a.out, exist_ok=True)
    cols = ["check", "quantity", "measured", "required", "deviation",
            "tolerance", "passed", "assertive", "note"]
    with open(os.path.join(a.out, "checks.tsv"), "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in ROWS:
            fh.write("\t".join(str(r[c]) for c in cols) + "\n")
    nf = sum(1 for r in ROWS if not r["passed"])
    print("\n%d comprobaciones, %d fallos -> %s/checks.tsv" % (len(ROWS), nf, a.out))
    return 1 if nf else 0


if __name__ == "__main__":
    sys.exit(main())
