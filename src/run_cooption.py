"""
exp_cooption.py — Experimento 2: cooptacion de vasos del huesped.

Es el ingrediente que el modelo no tenia y al que el propio trabajo de glioma
atribuye los vasos grandes. Dos fallos documentados del modelo dependen de el:

  (i) a presupuesto igual el brazo morfogenico APLANA la jerarquia de calibres
      (d_max baja), mientras la imagen reporta d_max 27,16 -> 57,60 -> 186,22 um;
  (ii) la red relajada abolia por completo la hipoxia (<m> -> 0), de modo que el
      brazo morfogenico se apagaba solo y Theta = 0 salia trivialmente.

Montaje. Un camino de aristas que cruza el dominio es el vaso del huesped:
  - suelo propio: no puede adelgazar por debajo de su calibre anfitrion;
  - FUERA del presupuesto endotelial: el tumor no lo fabrica, lo encuentra;
  - precio propio nu_h CALIBRADO para que en el estadio temprano este
    exactamente en su punto de consigna, de modo que no introduce ningun mando
    libre ajustable.
Al crecer el caudal que lo atraviesa se dilata solo, y como chi(k) -> 0 en vaso
grande, transporta sin entregar: la paradoja de perfusion con un sustrato.

Estadios: el presupuesto endotelial del tumor crece (x1, x2, x4) con el
huesped fijo. Control pareado: el mismo barrido sin huesped.
"""
import argparse
import json
import os

import numpy as np

from noria import Net, NoriaModel, morphology, murray_exponent

D_MAX_REF_UM = 27.16   # Sci Adv 10.1126/sciadv.adw8330, estadio temprano


def calibrate_nu_h(model, k, host):
    """nu_h tal que el huesped este en su punto de consigna en este estado."""
    st = model.state(k, full=False)
    g = model.gamma
    val = st["q2"][host] / k[host] ** 2 / (g * k[host] ** (g - 1.0))
    return float(np.median(val))


def calibrate_Otarget(model, k, frac_hyp=0.5):
    """O* fijado como el cuantil de O2 que deja `frac_hyp` de tejido hipoxico EN
    EL MISMO ESTADO en que luego se evalua. La calibracion cruzada entre dos
    estados distintos es exactamente el artefacto de §8.2 del borrador."""
    model.Otarget = 1e9
    st = model.state(k, full=True)
    model.Otarget = float(np.quantile(st["O"], frac_hyp))
    return model.Otarget


def run(nx=12, ny=12, b=1.0, lam_mult=2.0, stages=(1.0, 2.0, 4.0),
        drives=(1.0, 2.0, 4.0), seed=0,
        with_host=True, host_scale=25.0, kc=0.5, max_steps=120000,
        base_k=0.3, frac_hyp=0.5):
    gamma = b / 2.0
    net = Net(nx, ny, seed=seed)
    host = net.host_path() if with_host else np.zeros(net.E, bool)
    free = ~host
    V1 = float(np.sum(net.l[free] * base_k ** gamma))

    rng = np.random.default_rng(seed)
    k0 = base_k * np.exp(0.1 * rng.standard_normal(net.E))
    k_host0 = host_scale * base_k
    k0[host] = k_host0

    rows = []
    k = k0.copy()
    nu_h, Otarget = None, None
    for i, mult in enumerate(stages):
        drv = drives[i] if i < len(drives) else drives[-1]
        m = NoriaModel(net, V1 * mult, gamma=gamma, lam=0.0, kmin=1e-10, kc=kc,
                      host_mask=host, host_floor=k_host0 if with_host else None,
                      nu_h=0.0, drive=drv)
        if with_host:
            m.nu_h = nu_h if nu_h is not None else calibrate_nu_h(m, k, host)
            nu_h = m.nu_h
        # (1) estado reciproco de referencia del estadio
        k = m.solve_to_rest(k.copy(), max_steps=max_steps)["k"]
        if Otarget is None:
            Otarget = calibrate_Otarget(m, k, frac_hyp)
        m.Otarget = Otarget
        st0 = m.state(k, full=True)
        # escala de equilibrio entre los dos brazos, medida en este estado
        shear = m.eta * st0["q2"] / k ** 2
        lam_eq = float(np.median(np.abs(shear[m.live(k)])) /
                       max(np.median(np.abs(st0["m"][m.live(k)])), 1e-12))
        # (2) se enciende el brazo morfogenico
        m2 = NoriaModel(net, V1 * mult, gamma=gamma, lam=lam_mult * lam_eq,
                       kmin=1e-10, kc=kc, Otarget=Otarget,
                       host_mask=host, host_floor=k_host0 if with_host else None,
                       nu_h=nu_h if with_host else 0.0, drive=drv)
        m2.dead = m.dead.copy()
        k = m2.solve_to_rest(k.copy(), max_steps=max_steps)["k"]
        mo = morphology(m2, k)
        th = m2.theta(k)
        pb = m2.perturb_decay(k, amp=0.02, T=200.0, seed=seed)
        mu = murray_exponent(m2, k)
        rows.append(dict(stage=i, mult=mult, drive=drv, lam_eq=lam_eq, lam=m2.lam,
                         nu_h=nu_h, Otarget=Otarget, with_host=with_host,
                         k_host=float(np.median(k[host])) if with_host else np.nan,
                         **{kk: (float(vv) if np.isscalar(vv) else vv)
                            for kk, vv in mo.items()},
                         theta=th["theta"], ncomplex=th["ncomplex"],
                         re_max=th["re_max"], kkt=th["kkt"],
                      hyp_margin=th["hyp_margin"], trustworthy=th["trustworthy"], nlive_spec=th["nlive"],
                         decay_rate=pb["rate"], decay_monotone=pb["monotone"],
                         p=mu["p"], x=mu["x"], x_teo=mu["x_teo"]))
    d0 = rows[0]["d_max"]
    for r in rows:
        r["d_max_um"] = D_MAX_REF_UM * r["d_max"] / d0
    return dict(nx=nx, ny=ny, b=b, lam_mult=lam_mult, seed=seed,
                with_host=with_host, host_edges=int(host.sum()), stages=rows)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--nx", type=int, default=12)
    ap.add_argument("--ny", type=int, default=12)
    ap.add_argument("--b", type=float, default=1.0)
    ap.add_argument("--lam-mult", type=float, default=2.0)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--no-host", action="store_true")
    ap.add_argument("--drives", type=float, nargs="+", default=[1.0, 2.0, 4.0])
    ap.add_argument("--budgets", type=float, nargs="+", default=[1.0, 2.0, 4.0])
    ap.add_argument("--max-steps", type=int, default=120000)
    ap.add_argument("--out", default="out/cooption")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    r = run(a.nx, a.ny, a.b, a.lam_mult, stages=tuple(a.budgets),
            drives=tuple(a.drives), seed=a.seed,
            with_host=not a.no_host, max_steps=a.max_steps)
    tag = (f"n{a.nx}x{a.ny}_b{a.b:g}_lm{a.lam_mult:g}_s{a.seed}"
           f"_{'host' if not a.no_host else 'nohost'}")
    with open(os.path.join(a.out, tag + ".json"), "w") as fh:
        json.dump(r, fh, indent=1, default=float)
    print(f"# {tag}")
    print(f"{'est':>4} {'b1':>5} {'d_max_um':>9} {'jerarq':>7} {'hipox':>7} "
          f"{'<m>':>9} {'Theta':>10} {'Re_max':>11} {'decay':>10}")
    for s in r["stages"]:
        print(f"{s['stage']:>4} {s['b1']:>5} {s['d_max_um']:>9.2f} "
              f"{s['hier']:>7.3f} {s['hyp']:>7.3f} {s['mbar']:>9.3e} "
              f"{s['theta']:>10.3e} {s['re_max']:>11.3e} {s['decay_rate']:>10.3e}")
