#!/usr/bin/env python3
"""
run_experiment.py - single entry point, one experiment per invocation.

    python3 src/run_experiment.py <exp> [flags] --out DIR

Each run writes a row to DIR/<exp>.tsv and, where appropriate, saves the
state of the network as .npz so it can be resumed or reanalyzed without recomputing.

Experimentos
------------
  ref        healthy reference state (lambda = 0). Run it BEFORE the others
             for a given (nx, b): it writes results/ref_n<nx>_b<b>.npz,
             which everything else reads.
  cell       a fixed point with lambda > 0 over the reference. It is the basic
             experiment of the sweep: (nx, b, O_frac, lam).
  size       the same cell at several nx, for the scaling with size.
  lam        sweep of lambda at fixed O_frac (separates the driver from the effect).
  ofrac      sweep of the PHYSICAL oxygen threshold at fixed lambda.
  reconcile  dynamics against a static optimizer (protocol of paper B).
  cooption   cooption of host vessels by stages.
  grow       ANGIOGENESIS: relax, sprout, relax, by stages. It is the only
             experiment in which the network can GROW: in all the others the
             death of edges is absorbing and the network only thins. It measures
             the TURNOVER (edges that change state between stages), which is the
             quantity the model had never been able to produce.

Conventions that are not negotiable (see docs/FORMALISM.md):
  * lambda is given in ABSOLUTE terms, not in multiples of lambda_eq (section 17).
  * O* is a physical threshold; the hypoxic fraction is an OUTPUT (section 16.1).
  * diffusion is specified as a fraction of the side of the domain (section 16.2).
  * transversely periodic boundary by default (section 16.6).
  * Theta is reported only at converged fixed points: every row carries kkt and
    the trustworthy flag, and rows that did not converge must NOT be used.
"""
import argparse
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from noria import Net, NoriaModel, morphology, murray_exponent   # noqa: E402

TOLS = (2e-2, 5e-3, 1e-3, 2e-4, 5e-5, 1e-5)


# --------------------------------------------------------------- utilidades
def build(a, nx=None):
    nx = nx or a.nx
    g = a.b / 2.0
    net = Net(nx, nx, seed=a.domain_seed, periodic_y=not a.open_boundary)
    D_O, D_m = net.diffusion(a.ld_rel, a.lm_rel)
    kw = dict(gamma=g, kmin=a.kmin_rel * a.base_k, kc=a.kc, D_O=D_O, D_m=D_m,
              tissue=a.tissue)
    V0 = float(np.sum(net.l * a.base_k ** g))
    return net, V0, kw


def ref_path(a, nx):
    # The tissue ENTERS the name: without this a --tissue fem run silently
    # reuses the reference computed with the graph Laplacian and the
    # comparison between the two is falsified at the root.
    return os.path.join(a.out, "ref_n%d_b%g_s%d_%s.npz"
                        % (nx, a.b, a.domain_seed, a.tissue))


def load_ref(a, nx):
    p = ref_path(a, nx)
    if not os.path.exists(p):
        raise SystemExit("missing reference %s: run `run_experiment.py ref` first" % p)
    z = np.load(p)
    return z["k"], z["dead"]


def row_write(out, exp, row):
    os.makedirs(out, exist_ok=True)
    p = os.path.join(out, exp + ".tsv")
    cols = sorted(row)
    new = not os.path.exists(p)
    with open(p, "a") as fh:
        if new:
            fh.write("\t".join(cols) + "\n")
        fh.write("\t".join(str(row[c]) for c in cols) + "\n")


def Otarget_of(a, net, V0, kw, kref, dead):
    """PHYSICAL O*: a fraction of O_max of the healthy state, fixed in every cell."""
    m = NoriaModel(net, V0, lam=0.0, Otarget=1e9, **kw)
    m.dead = dead.copy()
    return a.O_frac * float(m.state(kref, full=True)["O"].max())


# ------------------------------------------------------------- experimentos
def exp_ref(a):
    net, V0, kw = build(a)
    m = NoriaModel(net, V0, lam=0.0, Otarget=0.0, **kw)
    k0 = np.full(net.E, a.base_k)
    p = ref_path(a, a.nx)
    if os.path.exists(p) and not a.force:
        z = np.load(p)
        k0, m.dead = z["k"], z["dead"]
    out = m.solve_to_rest(k0, max_steps=a.max_steps, prune_rel=0.0, tols=TOLS)
    k = out["k"]
    np.savez(p, k=k, dead=m.dead)
    row = dict(exp="ref", nx=a.nx, b=a.b, domain_seed=a.domain_seed, N=net.N,
               E=net.E, M=net.M, periodic=int(not a.open_boundary),
               boundary_frac=round(net.boundary_fraction(), 4),
               D_O=kw["D_O"], D_m=kw["D_m"], tissue=a.tissue,
               kkt=m.kkt(k), b1=m.b1(k),
               nlive=int(m.live(k).sum()),
               trustworthy=int(m.kkt(k) < a.kkt_tol))
    row.update({k2: v for k2, v in murray_exponent(m, k).items()
                if k2 in ("p", "p_teo", "x", "x_teo")})
    row_write(a.out, "ref", row)
    print(row)
    return row


def cell_core(a, nx, lam, kref, dead, resume=True):
    net, V0, kw = build(a, nx)
    Ot = Otarget_of(a, net, V0, kw, kref, dead)
    m = NoriaModel(net, V0, lam=lam, Otarget=Ot, **kw)
    m.dead = dead.copy()
    ck = os.path.join(a.out, "cell_n%d_b%g_O%.3g_lam%.4g_s%d_%s.npz"
                      % (nx, a.b, a.O_frac, lam, a.domain_seed, a.tissue))
    k0 = np.load(ck)["k"] if (resume and os.path.exists(ck)) else kref.copy()
    k = m.solve_to_rest(k0, max_steps=a.max_steps, prune_rel=0.0, tols=TOLS)["k"]
    np.savez(ck, k=k)
    th = m.theta(k)
    pa = m.passivity(k)
    hx = m.hypoxic(k, interior_only=not a.all_nodes)
    mo = morphology(m, k)
    st = m.state(k, full=False)
    row = dict(exp="cell", nx=nx, N=net.N, E=net.E, b=a.b, O_frac=a.O_frac,
               lam=lam, domain_seed=a.domain_seed,
               periodic=int(not a.open_boundary),
               boundary_frac=round(net.boundary_fraction(), 4),
               Otarget=Ot, D_O=kw["D_O"], D_m=kw["D_m"], tissue=a.tissue,
               hyp_frac=hx["frac"], perimeter=hx["perimeter"],
               perim_rel=hx["perim_rel"], b1=mo["b1"], nlive=mo["nlive"],
               d_max=mo["d_max"], hier=mo["hier"],
               D=float(np.sum(net.l * st["q2"] / k)),
               kkt=th["kkt"], hyp_margin=th["hyp_margin"],
               trustworthy=int(bool(th["trustworthy"])),
               ncomplex=th["ncomplex"], theta=th["theta"], re_max=th["re_max"],
               max_im=float(np.max(np.abs(th["eigs"].imag))),
               max_re=float(np.max(np.abs(th["eigs"].real))),
               sum_im=float(np.sum(np.abs(th["eigs"].imag))),
               n_modes=int(len(th["eigs"])),
               lam_star=pa["lam_star"], n_neutral=pa.get("n_neutral", 0))
    return row


def exp_cell(a):
    kref, dead = load_ref(a, a.nx)
    row = cell_core(a, a.nx, a.lam, kref, dead)
    row_write(a.out, "cell", row)
    print({k: row[k] for k in ("nx", "O_frac", "lam", "hyp_frac", "perimeter",
                               "b1", "kkt", "trustworthy", "ncomplex",
                               "theta", "lam_star")})
    return row


def exp_size(a):
    for nx in a.sizes:
        a2 = argparse.Namespace(**vars(a))
        a2.nx = nx
        try:
            kref, dead = load_ref(a2, nx)
        except SystemExit as e:
            print(e)
            continue
        row = cell_core(a2, nx, a.lam, kref, dead)
        row["exp"] = "size"
        row_write(a.out, "size", row)
        print({k: row[k] for k in ("nx", "N", "kkt", "trustworthy", "ncomplex",
                                   "max_im", "max_re", "theta", "lam_star")})


def exp_lam(a):
    kref, dead = load_ref(a, a.nx)
    for lam in a.lams:
        row = cell_core(a, a.nx, lam, kref, dead)
        row["exp"] = "lam"
        row_write(a.out, "lam", row)
        print({k: row[k] for k in ("lam", "hyp_frac", "perimeter", "b1", "kkt",
                                   "trustworthy", "ncomplex", "theta", "lam_star")})


def exp_ofrac(a):
    kref, dead = load_ref(a, a.nx)
    base = a.O_frac
    for of in a.o_fracs:
        a.O_frac = of
        row = cell_core(a, a.nx, a.lam, kref, dead)
        row["exp"] = "ofrac"
        row_write(a.out, "ofrac", row)
        print({k: row[k] for k in ("O_frac", "hyp_frac", "perimeter", "b1",
                                   "kkt", "trustworthy", "ncomplex", "theta")})
    a.O_frac = base


def exp_grow(a):
    kref, dead = load_ref(a, a.nx)
    net, V0, kw = build(a)
    Ot = Otarget_of(a, net, V0, kw, kref, dead)
    m = NoriaModel(net, V0, lam=a.lam, Otarget=Ot, **kw)
    m.dead = dead.copy()
    out = m.grow(kref, stages=a.stages, frac=a.sprout_frac,
                 seed_rel=a.seed_rel, by=a.sprout_by,
                 max_steps=a.max_steps, seed=a.domain_seed)
    for r in out["stages"]:
        row = dict(exp="grow", nx=a.nx, N=net.N, E=net.E, b=a.b, lam=a.lam,
                   O_frac=a.O_frac, Otarget=Ot, domain_seed=a.domain_seed,
                   tissue=a.tissue, sprout_frac=a.sprout_frac,
                   seed_rel=a.seed_rel, sprout_by=a.sprout_by,
                   trustworthy=int(r["kkt"] < a.kkt_tol), **r)
        row_write(a.out, "grow", row)
        print("stage=%d sprouts=%3d born=%3d died=%3d turnover=%.3f live=%4d "
              "b1=%4d kkt=%.1e D=%.5f hypox=%.3f"
              % (r["stage"], r["n_sprout"], r["born"], r["died"],
                 r["turnover"], r["nlive"], r["b1"], r["kkt"], r["D"],
                 r["hyp"]))
    return out


def exp_reconcile(a):
    from run_reconcile import run_cell
    r = run_cell(a.nx, a.nx, a.b, 0.0, a.domain_seed, max_steps=a.max_steps)
    flat = {k: v for k, v in r.items() if not isinstance(v, dict)}
    for tag, v in r.items():
        if isinstance(v, dict):
            for k2, v2 in v.items():
                flat[tag.replace(":", "_") + "." + k2] = v2
    flat["exp"] = "reconcile"
    row_write(a.out, "reconcile", flat)
    print(flat)


def exp_cooption(a):
    from run_cooption import run
    r = run(a.nx, a.nx, a.b, a.lam, seed=a.domain_seed, max_steps=a.max_steps)
    for st in r["stages"]:
        row = {k: v for k, v in r.items() if k != "stages"}
        row.update({"st_" + k: v for k, v in st.items()})
        row["exp"] = "cooption"
        row_write(a.out, "cooption", row)
    print("%d estadios escritos" % len(r["stages"]))


def exp_tumor(a):
    """Angiogenic viability window: sweep of the tumor CONSUMPTION.

    On an already relaxed fixed point it measures the best possible anastomosis at
    each consumption amplitude, with the three terms of the field separately and the
    local excess of morphogen. It is a STATIC sweep: it does not relax, so that
    it is cheap and gives the whole window in seconds (FORMALISM 25.3).
    """
    kref, dead = load_ref(a, a.nx)
    net, V0, kw = build(a)
    Ot = Otarget_of(a, net, V0, kw, kref, dead)
    m = NoriaModel(net, V0, lam=a.lam, Otarget=Ot, **kw)
    m.dead = dead.copy()
    k = m.solve_to_rest(kref.copy(), max_steps=a.max_steps, prune_rel=1e-3,
                        tols=TOLS)["k"]
    liv = m.live(k)
    med = float(np.median(k[liv]))
    kseed = max(a.tumor_seed_rel * med, m.kmin * (1 + 1e-6))
    kc0 = m.kcons_vec.copy()
    tumn = m.tumor_nodes(a.r_tum * float(max(net.nx - 1, 1)))
    tum = tumn[net.sinks]
    for ca in a.cons_amps:
        w = np.ones(net.M)
        w[tum] = a.dem_amp
        net.set_sink_weights(w)
        kcv = kc0.copy()
        kcv[tumn] = kc0[tumn] * ca
        m.set_consumption(kcv)
        st = m.state(k, full=True)
        cands = m.path_candidates(k, st=st, n_try=a.n_try, n_keep=a.n_keep)
        keep = m.dead.copy()
        best = None
        for sc, r, u, v, t in cands:
            ktry = k.copy()
            ktry[r] = kseed
            m.dead[r] = False
            f, dr, mu, s3 = m.raw_field(ktry)
            m.dead = keep.copy()
            fm = float(f[r].min())
            if best is None or fm > best[0]:
                best = (fm, r, mu, float((m.eta * s3["q2"][r] / kseed ** 2).min()),
                        float((m.lam * s3["m"][r]).min()),
                        float(s3["m"][r].min() / np.mean(s3["m"][liv])))
        if best is None:
            continue
        fm, r, mu, sh, mo, ratio = best
        row = dict(exp="tumor", nx=a.nx, b=a.b, lam=a.lam, O_frac=a.O_frac,
                   Otarget=Ot, domain_seed=a.domain_seed, tissue=a.tissue,
                   r_tum=a.r_tum, cons_amp=ca, dem_amp=a.dem_amp,
                   seed_rel=a.tumor_seed_rel, kseed_rel=kseed / med,
                   n_tum=int(tumn.sum()), n_cand=len(cands), n_edges=int(len(r)),
                   hyp=st["hyp"], hyp_tum=float((st["h"][tumn] > 0).mean()),
                   mu=mu, min_f=fm, shear=sh, morph=mo, cost=m.eta * mu * m.dg_cost(kseed),
                   excess=ratio, viable=int(fm > 0), kkt=m.kkt(k),
                   trustworthy=int(m.kkt(k) < a.kkt_tol))
        row_write(a.out, "tumor", row)
        print("consumption=%5.2f hyp_tum=%.3f mu=%.5f min_f=%+.3e shear=%.4f "
              "lam*m=%.4f cost=%.4f excess=%.3f viable=%d"
              % (ca, row["hyp_tum"], mu, fm, sh, mo, row["cost"], ratio, row["viable"]))
    net.set_sink_weights(np.ones(net.M))
    m.set_consumption(kc0)


EXPS = dict(ref=exp_ref, cell=exp_cell, size=exp_size, lam=exp_lam,
            ofrac=exp_ofrac, grow=exp_grow, tumor=exp_tumor,
            reconcile=exp_reconcile, cooption=exp_cooption)


def parser():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("exp", choices=sorted(EXPS))
    p.add_argument("--nx", type=int, default=12, help="side of the lattice (>=12)")
    p.add_argument("--sizes", type=int, nargs="+", default=[12, 16, 20, 24])
    p.add_argument("--b", type=float, default=1.6, help="exponente de coste; gamma = b/2")
    p.add_argument("--lam", type=float, default=2.0, help="ganancia morfogenica ABSOLUTA")
    p.add_argument("--lams", type=float, nargs="+", default=[0.0, 0.5, 1.0, 2.0, 5.0])
    p.add_argument("--O-frac", type=float, default=0.90,
                   help="O* / O_max of the healthy state (PHYSICAL threshold)")
    p.add_argument("--o-fracs", type=float, nargs="+", default=[0.85, 0.9, 0.95, 1.0])
    p.add_argument("--ld-rel", type=float, default=0.20, help="l_dif(O2) / side of the domain")
    p.add_argument("--lm-rel", type=float, default=0.15, help="l_dif(morphogen) / side")
    p.add_argument("--kc", type=float, default=0.5)
    p.add_argument("--base-k", type=float, default=0.4)
    p.add_argument("--kmin-rel", type=float, default=0.02)
    p.add_argument("--domain-seed", type=int, default=0)
    p.add_argument("--max-steps", type=int, default=60000)
    p.add_argument("--kkt-tol", type=float, default=1e-5)
    p.add_argument("--stages", type=int, default=8, help="grow only")
    p.add_argument("--sprout-frac", type=float, default=0.10,
                   help="grow only: fraction of dead edges that sprout per stage")
    p.add_argument("--seed-rel", type=float, default=0.01,
                   help="grow only: caliber of the sprout, in multiples of the live median")
    p.add_argument("--sprout-by", choices=["morphogen", "hypoxia", "viable",
                                           "random", "path"],
                   default="morphogen", help="grow only: which edge sprouts; "
                   "`path` opens a whole anastomosis (FORMALISM 25.1)")
    p.add_argument("--cons-amps", type=float, nargs="+",
                   default=[1.0, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0, 6.0, 8.0, 12.0, 16.0],
                   help="tumor only: consumption of the disk, in multiples of the healthy one")
    p.add_argument("--dem-amp", type=float, default=1.0,
                   help="tumor only: extraction of the disk, in multiples of the healthy one")
    p.add_argument("--tumor-seed-rel", type=float, default=0.2,
                   help="tumor only: seeding caliber of the path, in multiples "
                   "of the live median; the measured viable band is 0.07 to 1.5")
    p.add_argument("--r-tum", type=float, default=0.35,
                   help="tumor only: radius of the disk, as a fraction of the side")
    p.add_argument("--n-try", type=int, default=40,
                   help="hypoxic nodes from which anastomoses are sought")
    p.add_argument("--n-keep", type=int, default=100,
                   help="candidate paths evaluated with the field")
    p.add_argument("--tissue", choices=["graph", "fem"], default="graph",
                   help="tissue operator: graph Laplacian or P1 on the mesh")
    p.add_argument("--open-boundary", action="store_true")
    p.add_argument("--all-nodes", action="store_true",
                   help="measure the interface on the boundary of the domain too")
    p.add_argument("--force", action="store_true", help="recalcular la referencia")
    p.add_argument("--out", default="results")
    return p


if __name__ == "__main__":
    a = parser().parse_args()
    os.makedirs(a.out, exist_ok=True)
    EXPS[a.exp](a)
