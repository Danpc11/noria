"""
audit.py — auditoria de consistencia matematica del modelo tal como esta
implementado. Cada prueba corresponde a una afirmacion de la teoria.

A1  Thomson: dD/dk_e = -l_e <Q_e^2>/k_e^2  (el gradiente total coincide con el
    parcial a caudal fijo). Toda la estructura de flujo gradiente depende de esto.
A2  El presupuesto se conserva IDENTICAMENTE en k, no solo sobre V = V0:
    grad(V) . f = 0 para cualquier k.
A3  Consecuencia de A2 en el punto fijo: grad(V)^T J = 0, luego el ortogonal
    euclideo de grad(V) es J-invariante y la restriccion tangente es legitima.
A4  A lam = 0 el flujo proyectado es gradiente SOBRE LA VARIEDAD: la restriccion
    tangente blanqueada por la metrica M = diag(eta/l) debe ser simetrica.
A5  Compuerta topologica: en un arbol, dQ/dk = 0 exactamente (T = I).
A6  Continuidad en rho: el canal conducido debe anularse en rho -> 0.
A7  Jacobiano analitico vs diferencias finitas en todas las combinaciones.
A8  Invariancia de Theta bajo semejanza diagonal (es la propiedad que justifica
    usar Theta y no Omega).
A9  S' = ds/dk es simetrizable por diagonal con demanda UNICA y deja de serlo
    con demanda fluctuante, por una obstruccion de SIGNO irreparable.
    Ver FORMALISMO.md Seccion 10.
A10 G_O y G_m conmutan (funciones racionales del mismo laplaciano), luego
    W = A Gm GO A^T es simetrica: la composicion de los dos canales NO es la
    fuente de la asimetria, contra lo que afirma el borrador en 4.2.
"""
import numpy as np

from noria import Net, NoriaModel

rng = np.random.default_rng(0)
OK, FAIL = "  OK  ", " FALLA"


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
        # identidad exacta al derivar  grad(V).f = 0:
        #     grad(V)^T J + l g''(k) * f  =  0
        # (el segundo termino se anula SOLO en el punto fijo)
        lhs = gV @ J + net.l * m.d2g_cost(k) * f * fr
        scale = np.linalg.norm(gV) * np.linalg.norm(J, 2)
        r = np.linalg.norm(lhs) / max(scale, 1e-300)
        rfix = np.linalg.norm(gV @ J) / max(scale, 1e-300)
        worst = max(worst, r)
        print(f"        {kw}: identidad {r:.2e}, |gV^T J| solo {rfix:.2e}, "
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
    w = np.sqrt(m.eta / net.l[idx])          # blanqueo por M = diag(eta/l)
    Jt = (1.0 / w)[:, None] * Jl * w[None, :]
    gV = net.l[idx] * m.dg_cost(k[idx]) / w  # grad V en coordenadas blanqueadas
    gV = gV / np.linalg.norm(gV)
    from scipy.linalg import qr
    Z = qr(gV[:, None], mode="full")[0][:, 1:]
    Jtan = Z.T @ Jt @ Z
    asym = np.linalg.norm(Jtan - Jtan.T) / np.linalg.norm(Jtan)
    return report("A4 lam=0 es gradiente SOBRE la variedad", asym < 1e-6,
                  f"||J-J^T||/||J|| en el tangente blanqueado = {asym:.2e}")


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
    return report("A5 arbol: T = I, dQ/dk = 0, espectro real",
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
    return report("A6 continuidad del canal conducido en rho -> 0", d < 1e-6,
                  f"salto relativo en <m> = {d:.2e}")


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
    return report("A7 jacobiano analitico vs diferencias finitas", worst < 1e-5,
                  f"peor err rel = {worst:.2e} en {where}")


def a8_similarity(net):
    """Theta debe ser invariante bajo semejanza diagonal; Omega no."""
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
    return report("A8 Theta invariante bajo semejanza (Omega no)", rel < 1e-6,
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
    """Simetrizable por diagonal exige (i) S_ef S_fe > 0 en todo par y (ii) que
    las ecuaciones  log d_e - log d_f = (1/2) log|S_fe/S_ef|  sean compatibles.
    (i) es una obstruccion de SIGNO que ninguna diagonal puede quitar."""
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
    """Con demanda UNICA S' es simetrizable por diagonal; con el ensemble de
    Corson-Katifori deja de serlo, y la obstruccion es de signo (irreparable)."""
    out = {}
    for nr, lbl in ((1, "una realizacion"), (None, "ensemble")):
        net = Net(6, 6, n_real=nr)
        g = 0.6
        V0 = float(np.sum(net.l * 0.4 ** g))
        m = NoriaModel(net, V0, gamma=g, lam=1.0, Otarget=1e3, kmin=1e-10)
        k = m.project(0.4 * np.exp(0.6 * np.random.default_rng(3).standard_normal(net.E)))
        out[lbl] = _symmetrizability(_Sprime(net, m, k))
        print(f"        {lbl:<16s} pares con S'_ef S'_fe < 0: {out[lbl][0]:.3f}   "
              f"asim tras simetrizar: {out[lbl][1]:.2e}")
    ok = out["una realizacion"][0] < 1e-9 and out["una realizacion"][1] < 1e-8 \
        and out["ensemble"][0] > 0.05
    return report("A9 S' simetrizable con demanda unica, no con ensemble", ok,
                  "la demanda fluctuante rompe la simetrizabilidad por signo")


def a10_commute(net):
    """Los dos operadores tisulares conmutan: W = A Gm GO A^T es simetrica."""
    m, k = mk(net, lam=1.0)
    A = np.asarray(net.A_en.todense())
    GO, Gm = m._dense_green()
    W = A @ (Gm @ (GO @ A.T))
    asym = float(np.linalg.norm(W - W.T) / np.linalg.norm(W))
    rk = int(np.linalg.matrix_rank(W, 1e-10))
    return report("A10 operadores tisulares conmutan => W simetrica",
                  asym < 1e-12 and rk <= net.N,
                  f"asimetria(W) = {asym:.2e}, rango = {rk} (N = {net.N}); "
                  f"la composicion NO es la fuente de asimetria")


if __name__ == "__main__":
    net = Net(7, 7)
    res = [a1_thomson(net), a2_budget(net), a3_leftnull(net), a4_symmetry(net),
           a5_tree(net), a6_rho_continuity(net), a7_jacobian(net),
           a8_similarity(net), a9_symmetrizability(net), a10_commute(net)]
    print(f"\n{sum(res)}/{len(res)} pruebas pasan")
