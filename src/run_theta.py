"""
exp_theta_scan.py - Experiment 3: (b, lambda) diagram of the order parameter.

Differences from the v1 sweep, all of them a consequence of the audit:

  - lambda is ALWAYS measured in multiples of the equilibrium scale between the two
    arms measured in the reciprocal state of each cell itself, not in absolute
    units. A fixed nominal lambda means different things at different b.
  - b runs over the physiological range of paper A, b in [0.25 , 1], plus two
    supra-physiological values as a continuity control with the draft.
  - Theta is computed from the ANALYTIC Jacobian, restricted to the live subnetwork
    and to the tangent space of the budget.
  - Each cell includes the dynamical test: on disagreement between the spectrum and
    the integration, the converged integration wins. If Re_max > 0 but the
    perturbation decays, the eigenvalue is spurious and the cell is flagged.
  - <m> is reported: if the network abolished the hypoxia, Theta = 0 is trivial and
    the cell is uninformative. That flag is what the draft was missing.
"""
import argparse
import itertools
import json
import os

import numpy as np

from noria import Net, NoriaModel, morphology, murray_exponent


def equilibrium_lambda(model, k):
    st = model.state(k, full=True)
    liv = model.live(k)
    shear = model.eta * st["q2"] / k ** 2
    return float(np.median(np.abs(shear[liv])) /
                 max(np.median(np.abs(st["m"][liv])), 1e-12))


def cell(nx, ny, b, lam_mult, seed=0, base_k=0.3, kc=0.5, frac_hyp=0.5,
         max_steps=120000, host=False, host_scale=25.0):
    gamma = b / 2.0
    net = Net(nx, ny, seed=seed)
    hm = net.host_path() if host else np.zeros(net.E, bool)
    V0 = float(np.sum(net.l[~hm] * base_k ** gamma))
    rng = np.random.default_rng(seed)
    k0 = base_k * np.exp(0.1 * rng.standard_normal(net.E))
    if host:
        k0[hm] = host_scale * base_k

    # (1) reciprocal reference
    m0 = NoriaModel(net, V0, gamma=gamma, lam=0.0, kmin=1e-10, kc=kc,
                   host_mask=hm, host_floor=host_scale * base_k if host else None)
    if host:
        st = m0.state(k0, full=False)
        m0.nu_h = float(np.median(st["q2"][hm] / k0[hm] ** 2 /
                                  (gamma * k0[hm] ** (gamma - 1.0))))
    kr = m0.solve_to_rest(k0.copy(), max_steps=max_steps)["k"]
    m0.Otarget = 1e9
    Ot = float(np.quantile(m0.state(kr, full=True)["O"], frac_hyp))
    m0.Otarget = Ot
    th0 = m0.theta(kr)
    mo0 = morphology(m0, kr)
    mu0 = murray_exponent(m0, kr)
    lam_eq = equilibrium_lambda(m0, kr)

    out = dict(nx=nx, ny=ny, N=net.N, E=net.E, b=b, gamma=gamma, seed=seed,
               host=host, lam_mult=lam_mult, lam_eq=lam_eq, Otarget=Ot,
               ref=dict(theta=th0["theta"], ncomplex=th0["ncomplex"],
                        re_max=th0["re_max"], kkt=th0["kkt"],
                        trustworthy=th0["trustworthy"], p=mu0["p"], p_teo=mu0["p_teo"],
                        x=mu0["x"], x_teo=mu0["x_teo"], **mo0))

    if lam_mult == 0.0:
        out["res"] = out["ref"]
        return out

    # (2) brazo morfogenico encendido
    m = NoriaModel(net, V0, gamma=gamma, lam=lam_mult * lam_eq, kmin=1e-10,
                  kc=kc, Otarget=Ot, host_mask=hm,
                  host_floor=host_scale * base_k if host else None,
                  nu_h=m0.nu_h)
    m.dead = m0.dead.copy()
    k = m.solve_to_rest(kr.copy(), max_steps=max_steps)["k"]
    th = m.theta(k)
    mo = morphology(m, k)
    pb = m.perturb_decay(k, amp=0.02, T=200.0, seed=seed)
    out["res"] = dict(theta=th["theta"], ncomplex=th["ncomplex"],
                      re_max=th["re_max"], kkt=th["kkt"],
                      hyp_margin=th["hyp_margin"], trustworthy=th["trustworthy"], decay_rate=pb["rate"],
                      decay_monotone=bool(pb["monotone"]),
                      spurious=bool(th["re_max"] > 0 and pb["rate"] < 0),
                      morphogen_off=bool(mo["mbar"] < 1e-8), **mo)
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--nx", type=int, default=12)
    ap.add_argument("--ny", type=int, default=12)
    ap.add_argument("--b", type=float, nargs="+",
                    default=[0.25, 0.5, 2 / 3, 0.75, 1.0, 1.5, 2.4])
    ap.add_argument("--lam-mult", type=float, nargs="+",
                    default=[0.0, 0.25, 0.5, 1.0, 2.0, 4.0, 8.0])
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--host", action="store_true")
    ap.add_argument("--max-steps", type=int, default=120000)
    ap.add_argument("--index", type=int, default=-1,
                    help="if >=0, run only the cell with that index (SLURM array)")
    ap.add_argument("--out", default="out/theta")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)

    grid = list(itertools.product(a.b, a.lam_mult))
    sel = [grid[a.index]] if a.index >= 0 else grid
    for b, lm in sel:
        r = cell(a.nx, a.ny, b, lm, seed=a.seed, max_steps=a.max_steps, host=a.host)
        tag = (f"n{a.nx}x{a.ny}_b{b:g}_lm{lm:g}_s{a.seed}"
               f"_{'host' if a.host else 'nohost'}")
        with open(os.path.join(a.out, tag + ".json"), "w") as fh:
            json.dump(r, fh, indent=1, default=float)
        s = r["res"]
        print(f"b={b:<5g} lam/lam_eq={lm:<5g} b1={s['b1']:<5d} "
              f"Theta={s['theta']:.3e} ncplx={s['ncomplex']:<4d} "
              f"Re={s['re_max']:+.2e} <m>={s['mbar']:.2e} "
              f"decay={s.get('decay_rate', float('nan')):+.2e} "
              f"{'' if s.get('trustworthy', True) else 'NO-FIABLE '}"
              f"{'ESPURIO' if s.get('spurious') else ''}"
              f"{' MORFOGENO-APAGADO' if s.get('morphogen_off') else ''}")
