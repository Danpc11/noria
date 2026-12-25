"""
exp_reconcile.py - Experiment 1: reconciliation of the two solvers.

It is the first step declared in the draft: until the fixed point and the integration
converge to the same constrained minimum, neither the contrast b=1 vs b~0.7 nor the
Theta=0 at the measured exponent means anything.

The script runs, from the SAME initial condition and with the SAME pruning and
budget protocol:

  A) projected Euler in log k            (model.relax / solve_to_rest)
  B) Newton on F=0 with the analytic Jacobian (model.newton)

and, as controls, the three pathologies of v1 switched on one at a time:

  zombie   : the reprojection also rescales the edges at the floor, which
             unfreeze and come back      -> hypothesis of 127 vs 254
  mu_floor : the multiplier is computed over every edge, including those
             at the floor, whose weight l k^(g-1) diverges
  step_all : the step limiter looks at |f|/k on every edge

Output: one json per cell with D, V, support, b1, KKT residual, Theta and the
Jaccard index between the supports of A and B.
"""
import argparse
import json
import os

import numpy as np

from noria import Net, NoriaModel, morphology, murray_exponent


class BuggyModel(NoriaModel):
    """Selectively reintroduces the pathologies of v1 in order to document them."""

    def __init__(self, *a, bug="none", **kw):
        super().__init__(*a, **kw)
        self.bug = bug

    def _mu(self, k, dr):
        if self.bug == "mu_floor":
            g, l = self.gamma, self.net.l
            fr = self.free & ~self.dead          # includes edges at the floor
            w = l * k ** (g - 1.0)
            num = float(np.sum(w[fr] * dr[fr]))
            den = self.eta * g * float(np.sum(l[fr] * k[fr] ** (2 * (g - 1.0))))
            return num / max(den, 1e-300), num, den
        return super()._mu(k, dr)

    def project(self, k):
        if self.bug == "zombie":
            fl = self.floor()
            k = np.clip(k, fl, self.kmax)
            act = self.free                      # reescala TODO, resucita podadas
            V = float(np.sum(self.net.l[act] * k[act] ** self.gamma))
            s = (self.V0 / max(V, 1e-300)) ** (1.0 / self.gamma)
            k[act] = np.clip(k[act] * s, self.kmin, self.kmax)
            return k
        return super().project(k)

    def relax(self, k0, T=1e9, rtol=1e-10, max_steps=200000, dt_max=1e3,
              tol=0.02, prune_every=50, prune_rel=1e-3):
        if self.bug != "step_all":
            return super().relax(k0, T, rtol, max_steps, dt_max, tol,
                                 prune_every, prune_rel)
        k = self.project(np.clip(k0.copy(), self.floor(), self.kmax))
        t, rate, n = 0.0, np.inf, 0
        for n in range(max_steps):
            f = self.F(k)
            g = f / np.maximum(k, 1e-300)        # no live mask
            rate = float(np.max(np.abs(g)))
            if rate < rtol or t >= T:
                break
            step = min(dt_max, tol / max(rate, 1e-300), T - t)
            k = self.project(np.clip(k * np.exp(step * g), self.kmin, self.kmax))
            t += step
        return dict(k=k, t=t, rate=rate, steps=n)


def dissipation(model, k):
    st = model.state(k, full=False)
    return float(np.sum(model.net.l * st["q2"] / k))


def kkt_residual(model, k):
    liv = model.live(k)
    if not liv.any():
        return np.nan
    return float(np.max(np.abs(model.F(k)[liv]) / k[liv]))


def jaccard(a, b):
    inter = int((a & b).sum())
    uni = int((a | b).sum())
    return inter / uni if uni else 1.0


def run_cell(nx, ny, b, lam, seed, V_per_edge=0.3, kmin=1e-10, max_steps=120000,
             bugs=("none", "zombie", "mu_floor", "step_all")):
    gamma = b / 2.0
    net = Net(nx, ny, seed=seed)
    V0 = float(np.sum(net.l * V_per_edge ** gamma))
    rng = np.random.default_rng(seed)
    k0 = V_per_edge * np.exp(0.1 * rng.standard_normal(net.E))

    res = dict(nx=nx, ny=ny, N=net.N, E=net.E, b=b, gamma=gamma, lam=lam, seed=seed)
    sup = {}
    solvers = ["euler", "static"] if lam == 0.0 else ["euler", "newton"]
    for bug in bugs:
        for solver in solvers:
            if bug != "none" and solver != "euler":
                continue
            m = BuggyModel(net, V0, gamma=gamma, lam=lam, kmin=kmin, bug=bug)
            if solver == "euler":
                k = m.solve_to_rest(k0.copy(), max_steps=max_steps)["k"]
            elif solver == "static":
                k = m.minimize_D(k0.copy())["k"]
            else:
                k = m.newton(k0.copy(), iters=120)["k"]
            mo = morphology(m, k)
            th = m.theta(k)
            mu = murray_exponent(m, k)
            tag = f"{bug}:{solver}"
            sup[tag] = m.live(k)
            res[tag] = dict(D=dissipation(m, k),
                            V=float(np.sum(net.l[m.free & m.live(k)] *
                                           k[m.free & m.live(k)] ** gamma)),
                            nlive=mo["nlive"], b1=mo["b1"], dmax=mo["d_max"],
                            hier=mo["hier"], kkt=kkt_residual(m, k),
                            theta=th["theta"], ncomplex=th["ncomplex"],
                            re_max=th["re_max"], p=mu["p"], x=mu["x"],
                            p_teo=mu["p_teo"], x_teo=mu["x_teo"])
    ref = "none:static" if "none:static" in sup else "none:newton"
    if "none:euler" in sup and ref in sup:
        res["jaccard_AB"] = jaccard(sup["none:euler"], sup[ref])
        res["dD_rel"] = abs(res["none:euler"]["D"] - res[ref]["D"]) / res[ref]["D"]
    return res


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--nx", type=int, default=12)
    ap.add_argument("--ny", type=int, default=12)
    ap.add_argument("--b", type=float, default=1.0)
    ap.add_argument("--lam", type=float, default=0.0)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--max-steps", type=int, default=120000)
    ap.add_argument("--out", default="out/reconcile")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    r = run_cell(a.nx, a.ny, a.b, a.lam, a.seed, max_steps=a.max_steps)
    tag = f"n{a.nx}x{a.ny}_b{a.b:g}_lam{a.lam:g}_s{a.seed}"
    with open(os.path.join(a.out, tag + ".json"), "w") as fh:
        json.dump(r, fh, indent=1)
    print(json.dumps({k: v for k, v in r.items() if not isinstance(v, dict)}))
    for k, v in r.items():
        if isinstance(v, dict):
            print(f"  {k:18s} nlive={v['nlive']:4d} b1={v['b1']:4d} "
                  f"D={v['D']:.6g} kkt={v['kkt']:.2e} p={v['p']:.5f} "
                  f"Theta={v['theta']:.2e}")
