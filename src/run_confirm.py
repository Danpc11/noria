"""
run_confirm.py - the test that decides between the two hypotheses.

H_topology (draft): the obstruction is opened by the LOOPS. b1 > 0 necessary.
H_demand   (FORMALISM 10): the obstruction is opened by the FLUCTUATING DEMAND, and
            the loops are the other effect of the same cause, not the cause.

Design. The two hypotheses are confounded in any naive sweep, because
the fluctuating demand is precisely what generates loops (Corson, Katifori). They
have to be disentangled by evaluating Theta over THE SAME SUPPORT under both loads:

  1. relax with a fluctuating demand and lam = 0  ->  support with loops
  2. that support is FROZEN (`dead` mask fixed, pruning disabled)
  3. over the frozen support relax to a fixed point with lam > 0, once with
     a fluctuating demand and once with a stationary one (a single realization)
  4. se compara Theta, exigiendo convergencia

Rules that are not negotiable (FORMALISM 2):
  - Theta is reported ONLY at fixed points: away from them grad(V)^T J != 0 and
    the tangent restriction is not legitimate.
  - every cell with kkt above the threshold is marked NOT CONVERGED and does not count.
"""
import argparse
import heapq
import json
import os

import numpy as np

from noria import Net, NoriaModel


def spanning_tree(net):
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


def equilibrium_lambda(m, k):
    st = m.state(k, full=True)
    liv = m.live(k)
    return float(np.median(m.eta * st["q2"][liv] / k[liv] ** 2) /
                 max(np.median(np.abs(st["m"][liv])), 1e-12))


def cell(net_f, net_s, dead, V0, gamma, frac_hyp, lam_mult, k_init,
         stationary, max_steps, kkt_tol, kmin):
    """Fixed point with lam > 0 over a FROZEN support.

    Two controls that are what makes the comparison valid:
      - high kmin: no edge can die, hence b1 is IDENTICAL under both
        loads and the topology is out of the contrast;
      - O* is calibrated separately for each load to equalize the HYPOXIC
        FRACTION, hence Lambda has the same size in both and is also out
        of the contrast.
    So the only thing that changes between the two cells is the load.
    """
    net = net_s if stationary else net_f
    m0 = NoriaModel(net, V0, gamma=gamma, lam=0.0, kmin=kmin)
    m0.dead = dead.copy()
    k0 = m0.solve_to_rest(k_init.copy(), max_steps=max_steps, prune_rel=0.0)["k"]
    m0.Otarget = 1e9
    Otarget = float(np.quantile(m0.state(k0, full=True)["O"], frac_hyp))
    m0.Otarget = Otarget
    leq = equilibrium_lambda(m0, k0)
    m = NoriaModel(net, V0, gamma=gamma, lam=lam_mult * leq, Otarget=Otarget,
                   kmin=kmin)
    m.dead = dead.copy()
    out = m.solve_to_rest(k0, max_steps=max_steps, prune_rel=0.0,
                          tols=(2e-2, 5e-3, 1e-3, 2e-4, 5e-5, 1e-5))
    k = out["k"]
    th = m.theta(k)
    st = m.state(k, full=True)
    return dict(stationary=bool(stationary), lam_mult=lam_mult, lam_eq=leq,
                Otarget=Otarget,
                b1=m.b1(k), nlive=int(m.live(k).sum()),
                hyp=float((st["h"] > 0).mean()),
                kkt=th["kkt"], hyp_margin=th["hyp_margin"],
                converged=bool(th["kkt"] < kkt_tol),
                theta=th["theta"], ncomplex=th["ncomplex"],
                re_max=th["re_max"])


def run(nx=7, ny=7, b=1.2, lam_mults=(1.0, 2.0, 4.0), seed=0, base_k=0.4,
        max_steps=60000, kkt_tol=1e-5, frac_hyp=0.5, force_tree=False,
        kmin_rel=0.05):
    gamma = b / 2.0
    net_f = Net(nx, ny, seed=seed)                 # full ensemble
    net_s = Net(nx, ny, seed=seed, stationary=True)   # distributed STATIONARY load
    rng = np.random.default_rng(seed)
    k_init = base_k * np.exp(0.05 * rng.standard_normal(net_f.E))

    # step 1: reference support, fluctuating demand, lam = 0
    V0 = float(np.sum(net_f.l * base_k ** gamma))
    kmin = kmin_rel * base_k      # high floor: nothing dies, b1 fixed
    m0 = NoriaModel(net_f, V0, gamma=gamma, lam=0.0, kmin=kmin)
    kref = m0.solve_to_rest(k_init, max_steps=max_steps)["k"]
    if force_tree:
        tree = spanning_tree(net_f)
        m0.dead = ~tree
        kref = m0.solve_to_rest(m0.project(np.where(tree, kref, kmin)),
                                max_steps=max_steps, prune_rel=0.0)["k"]
    dead = m0.dead.copy()
    base = dict(b1=m0.b1(kref), nlive=int(m0.live(kref).sum()),
                kkt_ref=m0.kkt(kref), kmin=kmin)
    rows = []
    for lm in lam_mults:
        for stat in (False, True):
            rows.append(cell(net_f, net_s, dead, V0, gamma, frac_hyp, lm, kref,
                             stat, max_steps, kkt_tol, kmin))
    return dict(nx=nx, ny=ny, b=b, gamma=gamma, seed=seed,
                force_tree=bool(force_tree), base=base, cells=rows)


def verdict(res):
    ok = [c for c in res["cells"] if c["converged"]]
    if not ok:
        return "NO VERDICT: no cell converges"
    fl = [c for c in ok if not c["stationary"]]
    st = [c for c in ok if c["stationary"]]
    if not fl or not st:
        return "NO VERDICT: one of the two loads did not converge"
    # the contrast is valid only if b1 and the hypoxic fraction coincide
    if len({c["b1"] for c in ok}) > 1:
        return ("NO VERDICT: the support differs between loads (b1 = "
                f"{sorted({c['b1'] for c in ok})}); contraste confundido")
    hy = [c["hyp"] for c in ok]
    if max(hy) - min(hy) > 0.1:
        return ("NO VERDICT: the hypoxic fraction differs between loads "
                f"({min(hy):.2f} a {max(hy):.2f}); contraste confundido")
    f_pos = any(c["ncomplex"] > 0 for c in fl)
    s_pos = any(c["ncomplex"] > 0 for c in st)
    if f_pos and not s_pos:
        return ("CONFIRMS H_demand: with the SAME support, Theta > 0 only "
                "with a fluctuating demand")
    if f_pos and s_pos:
        return ("REFUTES H_demand: Theta > 0 with a stationary demand too; "
                "the fluctuation is not necessary")
    if not f_pos and not s_pos:
        return ("INCONCLUSIVE: Theta = 0 under both loads; this support or this "
                "range of lambda does not reach the non-reciprocal regime")
    return "ANOMALOUS: stationary complex and fluctuating real; check"


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--nx", type=int, default=7)
    ap.add_argument("--ny", type=int, default=7)
    ap.add_argument("--b", type=float, default=1.2)
    ap.add_argument("--lam-mults", type=float, nargs="+", default=[1.0, 2.0, 4.0])
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--max-steps", type=int, default=60000)
    ap.add_argument("--kkt-tol", type=float, default=1e-5)
    ap.add_argument("--force-tree", action="store_true")
    ap.add_argument("--kmin-rel", type=float, default=0.05)
    ap.add_argument("--out", default="out/confirm")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    r = run(a.nx, a.ny, a.b, tuple(a.lam_mults), seed=a.seed,
            max_steps=a.max_steps, kkt_tol=a.kkt_tol, force_tree=a.force_tree,
            kmin_rel=a.kmin_rel)
    tag = (f"n{a.nx}x{a.ny}_b{a.b:g}_s{a.seed}"
           f"{'_tree' if a.force_tree else ''}")
    with open(os.path.join(a.out, tag + ".json"), "w") as fh:
        json.dump(r, fh, indent=1, default=float)
    print(f"# {tag}  reference support: b1={r['base']['b1']} "
          f"live={r['base']['nlive']} kkt={r['base']['kkt_ref']:.1e}")
    print(f"{'load':>13} {'lam':>5} {'b1':>4} {'hypox':>6} {'kkt':>9} "
          f"{'conv':>5} {'ncplx':>6} {'Theta':>10}")
    for c in r["cells"]:
        print(f"{'stationary' if c['stationary'] else 'fluctuating':>13} "
              f"{c['lam_mult']:>5g} {c['b1']:>4d} {c['hyp']:>6.2f} "
              f"{c['kkt']:>9.1e} {str(c['converged']):>5} {c['ncomplex']:>6d} "
              f"{c['theta']:>10.3e}")
    print("\n" + verdict(r))
