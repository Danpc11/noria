"""
audit.py - audit of the mathematical consistency of the model as it is
implemented. Each test corresponds to a claim of the theory.

A1  Thomson: dD/dk_e = -l_e <Q_e^2>/k_e^2  (the total gradient coincides with the
    partial one at fixed flow). The whole gradient-flow structure depends on this.
A2  The budget is conserved IDENTICALLY in k, not only on V = V0:
    grad(V) . f = 0 for any k.
A3  Consequence of A2 at the fixed point: grad(V)^T J = 0, hence the Euclidean
    orthogonal complement of grad(V) is J-invariant and the tangent restriction is legitimate.
A4  At lam = 0 the projected flow is a gradient flow ON THE MANIFOLD: the restriction
    tangent whitened by the metric M = diag(eta/l) must be symmetric.
A5  Topological gate: on a tree, dQ/dk = 0 exactly (T = I).
A6  Continuity in rho: the conducted channel must vanish as rho -> 0.
A7  Analytic Jacobian vs finite differences in every combination.
A8  Invariance of Theta under diagonal similarity (it is the property that justifies
    using Theta and not Omega).
A9  S' = ds/dk is diagonally symmetrizable with a SINGLE demand and stops being so
    with a fluctuating demand, because of an irreparable obstruction of SIGN.
    See FORMALISM.md Section 10.
A10 G_O and G_m commute (rational functions of the same Laplacian), hence
    W = A Gm GO A^T is symmetric: the composition of the two channels is NOT the
    source of the asymmetry, against what the draft claims in 4.2.
"""
import numpy as np

from noria import Net, NoriaModel

rng = np.random.default_rng(0)
OK, FAIL = "  OK  ", "  FAIL"


def report(name, ok, detail):
    print(f"[{OK if ok else FAIL}] {name}: {detail}")
    return ok


def mk(net, **kw):
    g = kw.get("gamma", 0.5)
    m = NoriaModel(net, 1.0, kmin=1e-8, **kw)
    k = 0.5 * np.exp(0.3 * rng.standard_normal(net.E))
    m.V0 = float(np.sum(net.l * m.g_cost(k)))
    return m, m.project(k)


def a1_thomson(net):
    m, k = mk(net, lam=0.0)

    def D(kk):
        st = m.state(kk, full=False)
        return float(np.sum(net.l * st["q2"] / kk))
    g_fd = np.zeros(net.E)
    for i in range(0, net.E, 7):
        e = 1e-6 * k[i]
        kp, km = k.copy(), k.copy()
        kp[i] += e; km[i] -= e
        g_fd[i] = (D(kp) - D(km)) / (2 * e)
    st = m.state(k, full=False)
    g_th = -net.l * st["q2"] / k ** 2
    idx = np.arange(0, net.E, 7)
    err = np.max(np.abs(g_fd[idx] - g_th[idx])) / np.max(np.abs(g_th[idx]))
    return report("A1 Thomson dD/dk = -l q2/k^2", err < 1e-6, f"err rel = {err:.2e}")


def a2_budget(net):
    worst = 0.0
    for kw in (dict(lam=0.0), dict(lam=2.0), dict(lam=2.0, c_wall=0.4),
               dict(lam=2.0, rho_cond=0.6, w_cond=1.0)):
        m, k = mk(net, **kw)
        for _ in range(3):
            k2 = np.clip(k * np.exp(0.2 * rng.standard_normal(net.E)),
                         m.kmin, m.kmax)
            f, _, _, _ = m.raw_field(k2)
            fr = m.free & m.live(k2)
            gV = net.l * m.dg_cost(k2) * fr
            r = abs(float(gV @ f)) / max(float(np.abs(gV) @ np.abs(f)), 1e-300)
            worst = max(worst, r)
    return report("A2 grad(V).f = 0 identicamente", worst < 1e-10,
                  f"max residuo relativo = {worst:.2e}")


def a3_leftnull(net):
    worst = 0.0
    for kw in (dict(lam=0.0), dict(lam=2.0), dict(lam=2.0, c_wall=0.4),
               dict(lam=2.0, rho_cond=0.6, w_cond=1.0)):
        m, k = mk(net, **kw)
        k = m.solve_to_rest(k, max_steps=6000)["k"]
        J, _ = m.jacobian(k, mask_frozen=False)
        f = m.F(k)
        fr = m.free & m.live(k)
        gV = net.l * m.dg_cost(k) * fr
        # exact identity on differentiating  grad(V).f = 0:
        #     grad(V)^T J + l g''(k) * f  =  0
        # (the second term vanishes ONLY at the fixed point)
        lhs = gV @ J + net.l * m.d2g_cost(k) * f * fr
        scale = np.linalg.norm(gV) * np.linalg.norm(J, 2)
        r = np.linalg.norm(lhs) / max(scale, 1e-300)
        rfix = np.linalg.norm(gV @ J) / max(scale, 1e-300)
        worst = max(worst, r)
        print(f"        {kw}: identity {r:.2e}, |gV^T J| only {rfix:.2e}, "
              f"residuo |f|/k = {np.max(np.abs(f[m.live(k)])/k[m.live(k)]):.1e}")
    return report("A3 grad(V)^T J + l g'' f = 0 (identidad exacta)", worst < 1e-6,
                  f"max residuo = {worst:.2e}")


def a4_symmetry(net):
    m, k = mk(net, lam=0.0)
    k = m.solve_to_rest(k, max_steps=20000)["k"]
    J, _ = m.jacobian(k)
    liv = m.live(k)
    idx = np.where(liv)[0]
    Jl = J[np.ix_(idx, idx)]
    w = np.sqrt(m.eta / net.l[idx])          # whitening by M = diag(eta/l)
    Jt = (1.0 / w)[:, None] * Jl * w[None, :]
    gV = net.l[idx] * m.dg_cost(k[idx]) / w  # grad V in whitened coordinates
    gV = gV / np.linalg.norm(gV)
    from scipy.linalg import qr
    Z = qr(gV[:, None], mode="full")[0][:, 1:]
    Jtan = Z.T @ Jt @ Z
    asym = np.linalg.norm(Jtan - Jtan.T) / np.linalg.norm(Jtan)
    return report("A4 lam=0 is a gradient flow ON the manifold", asym < 1e-6,
                  f"||J-J^T||/||J|| in the whitened tangent = {asym:.2e}")


def a5_tree(net):
    import heapq
    adj = [[] for _ in range(net.N)]
    for e, (u, v) in enumerate(net.edges):
        adj[u].append((v, net.l[e], e)); adj[v].append((u, net.l[e], e))
    dist = np.full(net.N, np.inf); prev = np.full(net.N, -1, int)
    dist[net.inlet] = 0; pq = [(0.0, net.inlet)]
    while pq:
        d, u = heapq.heappop(pq)
        if d > dist[u] + 1e-12:
            continue
        for v, wgt, e in adj[u]:
            if d + wgt < dist[v] - 1e-12:
                dist[v] = d + wgt; prev[v] = e; heapq.heappush(pq, (dist[v], v))
    tree = np.zeros(net.E, bool)
    for nd in range(net.N):
        if prev[nd] >= 0:
            tree[prev[nd]] = True
    m, _ = mk(net, lam=4.0)
    k = np.full(net.E, m.kmin)
    k[tree] = 0.4
    m.dead = ~tree
    k = m.project(k)
    st = m.state(k, full=True, cross=True)
    T = st["T"][np.ix_(tree, tree)]
    errT = np.max(np.abs(T - np.eye(tree.sum())))
    th = m.theta(k)
    return report("A5 tree: T = I, dQ/dk = 0, real spectrum",
                  errT < 1e-6 and th["ncomplex"] == 0,
                  f"max|T-I| = {errT:.2e}, Theta = {th['theta']:.2e}, "
                  f"complejos = {th['ncomplex']}")


def a6_rho_continuity(net):
    base = dict(lam=2.0, w_cond=1.0)
    m0, k = mk(net, **base, rho_cond=0.0)
    ms, _ = mk(net, **base, rho_cond=1e-9)
    ms.V0 = m0.V0
    d = float(np.max(np.abs(m0.state(k)["m"] - ms.state(k)["m"])) /
              max(np.max(np.abs(m0.state(k)["m"])), 1e-300))
    return report("A6 continuity of the conducted channel as rho -> 0", d < 1e-6,
                  f"relative jump in <m> = {d:.2e}")


def a7_jacobian(net):
    worst, where = 0.0, None
    cases = [dict(lam=0.0), dict(lam=1.0), dict(lam=5.0),
             dict(lam=1.0, c_wall=0.4),
             dict(lam=1.0, rho_cond=0.6, w_cond=1.0),
             dict(lam=1.0, c_wall=0.4, rho_cond=0.8, w_cond=0.5),
             dict(lam=1.0, gamma=0.75)]
    for kw in cases:
        m, k = mk(net, **kw)
        Ja, _ = m.jacobian(k, mask_frozen=False)
        Jf = m.jacobian_fd(k, eps=1e-7)
        e = np.max(np.abs(Ja - Jf)) / np.max(np.abs(Jf))
        if e > worst:
            worst, where = e, kw
    return report("A7 analytic Jacobian vs finite differences", worst < 1e-5,
                  f"worst rel err = {worst:.2e} in {where}")


def a8_similarity(net):
    """Theta must be invariant under diagonal similarity; Omega must not."""
    m, k = mk(net, lam=3.0)
    J, _ = m.jacobian(k)
    liv = m.live(k)
    idx = np.where(liv)[0]
    Jl = J[np.ix_(idx, idx)]
    from scipy.linalg import eig
    ev = eig(Jl, right=False)
    th1 = np.max(np.abs(ev.imag)) / max(np.max(np.abs(ev.real)), 1e-300)
    g = np.exp(rng.standard_normal(len(idx)))
    Jg = (1.0 / g)[:, None] * Jl * g[None, :]
    ev2 = eig(Jg, right=False)
    th2 = np.max(np.abs(ev2.imag)) / max(np.max(np.abs(ev2.real)), 1e-300)
    A = 0.5 * (Jl - Jl.T); S = 0.5 * (Jl + Jl.T)
    om1 = np.linalg.norm(A) / np.linalg.norm(S)
    A2 = 0.5 * (Jg - Jg.T); S2 = 0.5 * (Jg + Jg.T)
    om2 = np.linalg.norm(A2) / np.linalg.norm(S2)
    rel = abs(th1 - th2) / max(abs(th1), 1e-300)
    return report("A8 Theta invariant under similarity (Omega is not)", rel < 1e-6,
                  f"Theta {th1:.6e} -> {th2:.6e} (rel {rel:.1e}); "
                  f"Omega {om1:.3f} -> {om2:.3f}")


def _tree(net):
    import heapq
    adj = [[] for _ in range(net.N)]
    for e, (u, v) in enumerate(net.edges):
        adj[u].append((v, net.l[e], e)); adj[v].append((u, net.l[e], e))
    dist = np.full(net.N, np.inf); prev = np.full(net.N, -1, int)
    dist[net.inlet] = 0; pq = [(0.0, net.inlet)]
    while pq:
        d, u = heapq.heappop(pq)
        if d > dist[u] + 1e-12:
            continue
        for v, wgt, e in adj[u]:
            if d + wgt < dist[v] - 1e-12:
                dist[v] = d + wgt; prev[v] = e; heapq.heappush(pq, (dist[v], v))
    t = np.zeros(net.E, bool)
    for nd in range(net.N):
        if prev[nd] >= 0:
            t[prev[nd]] = True
    return t


def _spectrum(m, k):
    from scipy.linalg import eig
    J, _ = m.jacobian(k)
    idx = np.where(m.live(k))[0]
    ev = eig(J[np.ix_(idx, idx)], right=False)
    den = max(np.max(np.abs(ev.real)), 1e-300)
    return int(np.sum(np.abs(ev.imag) > 1e-12 * den)), float(np.max(np.abs(ev.imag)) / den)


def _Sprime(net, m, k):
    from noria import chi, dchi
    st = m.state(k, full=True, cross=True)
    dqa = -st["Ssg"] * st["T"] / k[None, :]
    dqa[np.diag_indices(net.E)] += st["qabs"] / k
    S = net.l[:, None] * (chi(k, m.kc)[:, None] * dqa)
    S[np.diag_indices(net.E)] += net.l * st["qabs"] * dchi(k, m.kc)
    return S


def _symmetrizability(S):
    """Diagonal symmetrizability requires (i) S_ef S_fe > 0 on every pair and (ii) that
    the equations  log d_e - log d_f = (1/2) log|S_fe/S_ef|  be compatible.
    (i) is an obstruction of SIGN that no diagonal matrix can remove."""
    E = S.shape[0]
    off = ~np.eye(E, dtype=bool)
    big = off & (np.abs(S) > 1e-12) & (np.abs(S.T) > 1e-12)
    frac_neg = float(np.mean((S * S.T < 0) & big))
    idx = np.argwhere(big & (S * S.T > 0))[:4000]
    if len(idx) < 10:
        return frac_neg, np.nan
    A = np.zeros((len(idx), E)); b = np.zeros(len(idx))
    for r, (e, f) in enumerate(idx):
        A[r, e] = 1.0; A[r, f] = -1.0
        b[r] = 0.5 * np.log(abs(S[f, e] / S[e, f]))
    x = np.linalg.lstsq(A, b, rcond=None)[0]
    d = np.exp(x - x.mean())
    Ss = d[:, None] * S / d[None, :]
    return frac_neg, float(np.linalg.norm(Ss - Ss.T) / np.linalg.norm(Ss))


def a9_symmetrizability(_net):
    """With a SINGLE demand S' is diagonally symmetrizable; with the ensemble of
    Corson-Katifori it stops being so, and the obstruction is of sign (irreparable)."""
    out = {}
    for nr, lbl in ((1, "one realization"), (None, "ensemble")):
        net = Net(6, 6, n_real=nr)
        g = 0.6
        V0 = float(np.sum(net.l * 0.4 ** g))
        m = NoriaModel(net, V0, gamma=g, lam=1.0, Otarget=1e3, kmin=1e-10)
        k = m.project(0.4 * np.exp(0.6 * np.random.default_rng(3).standard_normal(net.E)))
        out[lbl] = _symmetrizability(_Sprime(net, m, k))
        print(f"        {lbl:<16s} pairs with S'_ef S'_fe < 0: {out[lbl][0]:.3f}   "
              f"asim tras simetrizar: {out[lbl][1]:.2e}")
    ok = out["one realization"][0] < 1e-9 and out["one realization"][1] < 1e-8 \
        and out["ensemble"][0] > 0.05
    return report("A9 S' symmetrizable with a single demand, not with an ensemble", ok,
                  "the fluctuating demand breaks symmetrizability by sign")


def a10_commute(net):
    """The two tissue operators commute: W = A Gm GO A^T is symmetric."""
    m, k = mk(net, lam=1.0)
    A = np.asarray(net.A_en.todense())
    GO, Gm = m._dense_green()
    W = A @ (Gm @ (GO @ A.T))
    asym = float(np.linalg.norm(W - W.T) / np.linalg.norm(W))
    rk = int(np.linalg.matrix_rank(W, 1e-10))
    return report("A10 tissue operators commute => W symmetric",
                  asym < 1e-12 and rk <= net.N,
                  f"asymmetry(W) = {asym:.2e}, rank = {rk} (N = {net.N}); "
                  f"the composition is NOT the source of the asymmetry")


if __name__ == "__main__":
    net = Net(7, 7)
    res = [a1_thomson(net), a2_budget(net), a3_leftnull(net), a4_symmetry(net),
           a5_tree(net), a6_rho_continuity(net), a7_jacobian(net),
           a8_similarity(net), a9_symmetrizability(net), a10_commute(net)]
    print(f"\n{sum(res)}/{len(res)} tests pass")
