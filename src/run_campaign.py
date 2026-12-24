#!/usr/bin/env python3
"""
run_campaign.py — campana completa, cada experimento como subproceso
independiente, con `--procs` trabajadores.

    python3 src/run_campaign.py --procs 26 --out results

Orden de ejecucion (importa): los trabajos `ref` van PRIMERO y en serie por
tamano, porque escriben el estado sano de referencia que el resto lee. Despues
el resto corre en paralelo.

Fijado de hilos
---------------
numpy/OpenBLAS decide su numero de hilos al importarse, de modo que la unica
forma fiable de controlarlo por trabajo es arrancar cada uno con su propio
entorno. Sin esto, N trabajos abren cada uno tantos hilos como CPUs vea la
maquina y el escalado se hunde. Regla practica en el cluster:

    procs * threads  ~  numero de NUCLEOS FISICOS

En una maquina de 53 nucleos / 104 hilos, `--procs 26 --threads 2` es el punto
de partida. El trabajo es BLAS denso y el hyperthreading no ayuda.

Memoria: el objeto pesado es el jacobiano denso E x E mas tres matrices del
mismo tamano. A nx = 12 son unos 5 MB por trabajo; a nx = 24 (E ~ 1700) unos
90 MB; a nx = 40 (E ~ 4800) unos 740 MB. Con 250 GB caben 26 trabajos hasta
nx ~ 40; por encima, bajar `--procs`.

Reanudable: un trabajo cuyo .npz y cuya fila ya existen se salta, salvo
`--force`. Borrar la fila o el .npz para rehacerlo.
"""
import argparse
import itertools
import os
import queue
import subprocess
import sys
import threading
import time

HERE = os.path.dirname(os.path.abspath(__file__))
PY = sys.executable


def jobs(a):
    out = []
    # 1) referencias, una por (nx, b, semilla de dominio)
    for nx, b, ds in itertools.product(a.sizes, a.b, a.domain_seeds):
        out.append(("ref", ["ref", "--nx", str(nx), "--b", repr(b),
                            "--domain-seed", str(ds)],
                    "ref_n%d_b%g_s%d_%s.npz" % (nx, b, ds, a.tissue)))
    if a.skip and "ref" in a.skip:
        out = []
    jb = []
    # 2) barrido de lambda a O* fijo, al tamano base
    if not (a.skip and "lam" in a.skip):
        for b, ds in itertools.product(a.b, a.domain_seeds):
            jb.append(("lam", ["lam", "--nx", str(a.sizes[0]), "--b", repr(b),
                               "--domain-seed", str(ds), "--O-frac", repr(a.o_fracs[0]),
                               "--lams"] + [repr(x) for x in a.lams], None))
    # 3) barrido del umbral fisico de oxigeno
    if not (a.skip and "ofrac" in a.skip):
        for b, ds in itertools.product(a.b, a.domain_seeds):
            jb.append(("ofrac", ["ofrac", "--nx", str(a.sizes[0]), "--b", repr(b),
                                 "--domain-seed", str(ds), "--lam", repr(a.lam),
                                 "--o-fracs"] + [repr(x) for x in a.o_fracs], None))
    # 4) escalado con el tamano, punto de operacion fijo
    if not (a.skip and "size" in a.skip):
        for b, ds in itertools.product(a.b, a.domain_seeds):
            jb.append(("size", ["size", "--b", repr(b), "--domain-seed", str(ds),
                                "--lam", repr(a.lam), "--O-frac", repr(a.o_fracs[0]),
                                "--sizes"] + [str(x) for x in a.sizes], None))
    # 5) reconciliacion de solvers
    if not (a.skip and "reconcile" in a.skip):
        for b, ds in itertools.product(a.b, range(a.starts)):
            jb.append(("reconcile", ["reconcile", "--nx", str(a.sizes[0]),
                                     "--b", repr(b), "--domain-seed", str(ds)], None))
    # 6) ventana de viabilidad angiogenica en el consumo tumoral
    if not (a.skip and "tumor" in a.skip):
        for b, ds in itertools.product(a.b, a.domain_seeds):
            jb.append(("tumor", ["tumor", "--nx", str(a.sizes[0]), "--b", repr(b),
                                 "--domain-seed", str(ds), "--lam", repr(a.lam),
                                 "--O-frac", repr(a.o_fracs[0])], None))
    # 7) cooptacion
    if not (a.skip and "cooption" in a.skip):
        for b, ds in itertools.product(a.b, a.domain_seeds):
            jb.append(("cooption", ["cooption", "--nx", str(a.sizes[0]),
                                    "--b", repr(b), "--domain-seed", str(ds),
                                    "--lam", repr(a.lam)], None))
    return out, jb


def decorate(a, argv):
    return [PY, "-u", os.path.join(HERE, "run_experiment.py")] + argv + [
        "--ld-rel", repr(a.ld_rel), "--lm-rel", repr(a.lm_rel),
        "--tissue", a.tissue,
        "--max-steps", str(a.max_steps), "--out", a.out] + (
        ["--open-boundary"] if a.open_boundary else [])


def run_pool(a, items, procs, phase):
    os.makedirs(os.path.join(a.out, "logs"), exist_ok=True)
    todo = []
    for name, argv, guard in items:
        if guard and not a.force and os.path.exists(os.path.join(a.out, guard)):
            continue
        todo.append((name, decorate(a, argv)))
    print("[%s] %d trabajos, %d por correr, %d en paralelo x %d hilos"
          % (phase, len(items), len(todo), procs, a.threads))
    if a.dry_run:
        for n, c in todo:
            print("   " + " ".join(c))
        return 0
    env = dict(os.environ)
    for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
              "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
        env[v] = str(a.threads)
    q = queue.Queue()
    for i, j in enumerate(todo):
        q.put((i, j))
    state = {"done": 0, "fail": 0}
    lock = threading.Lock()
    t0 = time.time()

    def worker():
        while True:
            try:
                i, (name, cmd) = q.get_nowait()
            except queue.Empty:
                return
            log = os.path.join(a.out, "logs", "%s_%04d.log" % (name, i))
            with open(log, "w") as fh:
                fh.write(" ".join(cmd) + "\n\n")
                fh.flush()
                rc = subprocess.call(cmd, cwd=HERE, env=env, stdout=fh,
                                     stderr=subprocess.STDOUT)
            with lock:
                state["done"] += 1
                state["fail"] += int(rc != 0)
                print("[%s %d/%d] %s rc=%d  %.1f min"
                      % (phase, state["done"], len(todo), name, rc,
                         (time.time() - t0) / 60), flush=True)

    ths = [threading.Thread(target=worker, daemon=True) for _ in range(procs)]
    for t in ths:
        t.start()
    for t in ths:
        t.join()
    print("[%s] %.1f min, %d fallos" % (phase, (time.time() - t0) / 60, state["fail"]))
    return state["fail"]


PRESETS = {
    # (sizes, b, lams, o_fracs, domain_seeds, starts, max_steps)
    "quick":  ([12],              [1.6],            [0.0, 2.0],
               [0.9],             [0],    2,  60000),
    "size":   ([12, 16, 20, 24],  [1.6],            [0.0, 2.0],
               [0.9],             [0, 1, 2], 2, 200000),
    "full":   ([12, 16, 20, 24],  [1.0, 1.6, 2.4],  [0.0, 0.5, 1.0, 2.0, 5.0],
               [0.85, 0.9, 0.95, 1.0], [0, 1, 2, 3], 4, 200000),
}


def apply_preset(a):
    if not a.preset:
        return a
    sz, b, lams, ofr, ds, st, ms = PRESETS[a.preset]
    for name, val in (("sizes", sz), ("b", b), ("lams", lams),
                      ("o_fracs", ofr), ("domain_seeds", ds),
                      ("starts", st), ("max_steps", ms)):
        if not getattr(a, "_set_" + name, False):
            setattr(a, name, val)
    return a


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--preset", choices=sorted(PRESETS), default=None,
                   help="quick (humo), size (escalado), full (campana completa)")
    p.add_argument("--procs", type=int, default=16)
    p.add_argument("--threads", type=int, default=2,
                   help="hilos de BLAS por trabajo; procs*threads ~ nucleos fisicos")
    p.add_argument("--sizes", type=int, nargs="+", default=[12, 16, 20, 24])
    p.add_argument("--b", type=float, nargs="+", default=[1.6])
    p.add_argument("--lams", type=float, nargs="+", default=[0.0, 0.5, 1.0, 2.0, 5.0])
    p.add_argument("--lam", type=float, default=2.0, help="lambda del punto de operacion")
    p.add_argument("--o-fracs", type=float, nargs="+", default=[0.85, 0.9, 0.95, 1.0])
    p.add_argument("--domain-seeds", type=int, nargs="+", default=[0, 1, 2])
    p.add_argument("--starts", type=int, default=4, help="arranques en reconcile")
    p.add_argument("--ld-rel", type=float, default=0.20)
    p.add_argument("--lm-rel", type=float, default=0.15)
    p.add_argument("--max-steps", type=int, default=200000)
    p.add_argument("--tissue", choices=["graph", "fem"], default="graph",
                   help="operador tisular: laplaciano del grafo o P1 (FORMALISMO 23)")
    p.add_argument("--open-boundary", action="store_true")
    p.add_argument("--skip", nargs="+", default=[],
                   help="familias a omitir: ref lam ofrac size tumor reconcile cooption")
    p.add_argument("--checks", action="store_true", help="correr run_checks.py al final")
    p.add_argument("--force", action="store_true")
    p.add_argument("--dry-run", action="store_true")
    p.add_argument("--out", default="results")
    argv = set(sys.argv[1:])
    a = p.parse_args()
    for nm in ("sizes", "b", "lams", "o_fracs", "domain_seeds", "starts",
               "max_steps"):
        setattr(a, "_set_" + nm, ("--" + nm.replace("_", "-")) in argv)
    a = apply_preset(a)
    os.makedirs(a.out, exist_ok=True)
    print("preset=%s  sizes=%s  b=%s  lams=%s  o_fracs=%s  seeds=%s  "
          "max_steps=%d" % (a.preset, a.sizes, a.b, a.lams, a.o_fracs,
                            a.domain_seeds, a.max_steps))

    refs, rest = jobs(a)
    fails = run_pool(a, refs, min(a.procs, max(len(refs), 1)), "ref")
    fails += run_pool(a, rest, a.procs, "resto")
    if not a.dry_run:
        subprocess.call([PY, os.path.join(HERE, "collect.py"), "--out", a.out])
        if a.checks:
            fails += subprocess.call([PY, os.path.join(HERE, "run_checks.py"),
                                      "--out", a.out])
    sys.exit(1 if fails else 0)


if __name__ == "__main__":
    main()
