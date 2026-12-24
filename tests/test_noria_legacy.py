"""Validacion de noria: jacobiano analitico, compuerta topologica, Murray."""
import numpy as np
from noria import Net, NoriaModel, murray_exponent, morphology

rng = np.random.default_rng(0)


def test_jacobian(lam, gamma=0.5, nx=7, ny=7):
    net = Net(nx, ny)
    V0 = float(np.sum(net.l * (0.5 ** gamma)))
    m = NoriaModel(net, V0, gamma=gamma, lam=lam, kmin=1e-8, Otarget=0.6)
    k = 0.5 * np.exp(0.3 * rng.standard_normal(net.E))
    k = m.project(k)
    Ja, _ = m.jacobian(k, mask_frozen=False)
    Jf = m.jacobian_fd(k, eps=1e-7)
    err = np.max(np.abs(Ja - Jf)) / max(np.max(np.abs(Jf)), 1e-30)
    print(f"  lam={lam:<5} gamma={gamma}  err_rel(J_analitico vs J_fd) = {err:.2e}")
    return err


def test_tree_gate(gamma=0.5, lam=4.0, nx=8, ny=8):
    """En un arbol el espectro debe ser real sea cual sea lam."""
    net = Net(nx, ny)
    V0 = float(np.sum(net.l * (0.3 ** gamma)))
    m = NoriaModel(net, V0, gamma=gamma, lam=lam, kmin=1e-8)
    # arbol generador por camino mas corto desde la entrada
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
        for v, w, e in adj[u]:
            if d + w < dist[v] - 1e-12:
                dist[v] = d + w; prev[v] = e; heapq.heappush(pq, (dist[v], v))
    tree = np.zeros(net.E, bool)
    for nd in range(net.N):
        if prev[nd] >= 0:
            tree[prev[nd]] = True
    k = np.full(net.E, 1e-8)
    k[tree] = 0.3
    m.dead = ~tree
    k = m.project(k)
    th = m.theta(k)
    print(f"  arbol: b1={m.b1(k)}  vivas={th['nlive']}  Theta={th['theta']:.3e}  "
          f"complejos={th['ncomplex']}")
    return th


def test_murray(gamma=0.5, nx=9, ny=9):
    net = Net(nx, ny)
    V0 = float(np.sum(net.l * (0.3 ** gamma)))
    m = NoriaModel(net, V0, gamma=gamma, lam=0.0, kmin=1e-10)
    k0 = 0.3 * np.exp(0.1 * rng.standard_normal(net.E))
    out = m.solve_to_rest(k0, max_steps=60000)
    mu = murray_exponent(m, out["k"])
    mo = morphology(m, out["k"])
    th = m.theta(out["k"])
    print(f"  gamma={gamma} b={2*gamma:.3g}: p={mu['p']:.5f} (teo {mu['p_teo']:.5f})  "
          f"x={mu['x']:.5f} (teo {mu['x_teo']:.3f})  b1={mo['b1']}  "
          f"Theta={th['theta']:.2e} ncplx={th['ncomplex']}")
    return mu, mo, th


if __name__ == "__main__":
    print("1) jacobiano analitico vs diferencias finitas")
    for lam in (0.0, 1.0, 5.0):
        test_jacobian(lam)
    print("\n2) compuerta topologica: arbol => espectro real")
    test_tree_gate()
    print("\n3) regimen reciproco: ley de Murray a presupuesto duro")
    for g in (1 / 3, 0.375, 0.5):
        test_murray(g)
