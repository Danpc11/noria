"""
Teorema al alcance: Lambda = I  =>  espectro real?

Reduccion algebraica. Con Lambda = I,  h = O* 1 - O  y
      m = A Gm (O* 1 - GO A^T s) = const - W s(k),   W = A Gm GO A^T
y como GO y Gm son funciones racionales del mismo laplaciano, CONMUTAN, luego W
es simetrica semidefinida positiva.  El bloque morfogenico es  -lam W S'  con
S' = ds/dk.

  (i) Si S' fuese SIMETRICA, W S' seria semejante a W^{1/2} S' W^{1/2}
      (simetrica) => espectro real.  La conjetura se reduce entonces a:
          s(k) es un campo GRADIENTE?
  (ii) s_e = beta l_e <|Q_e|> chi(k_e).  Aunque l|Q| lo fuera, multiplicar por
      chi(k_e) (funcion de k_e sola) NO preserva la gradientidad.

Este script mide directamente las dos cosas en puntos fijos CONVERGIDOS:
  - cuanto se aparta S' de ser simetrica (y si existe simetrizador diagonal)
  - si el espectro del bloque y el del jacobiano completo tangente son reales
"""
import numpy as np
from scipy.linalg import eig, qr
from noria import Net, NoriaModel, chi, dchi


def Sprime(net, m, k):
    st = m.state(k, full=True, cross=True)
    dqa = -st["Ssg"] * st["T"] / k[None, :]
    dqa[np.diag_indices(net.E)] += st["qabs"] / k
    S = net.l[:, None] * (chi(k, m.kc)[:, None] * dqa)
    S[np.diag_indices(net.E)] += net.l * st["qabs"] * dchi(k, m.kc)
    return S, st


def spec(M):
    ev = eig(M, right=False)
    den = max(np.max(np.abs(ev.real)), 1e-300)
    return int(np.sum(np.abs(ev.imag) > 1e-10 * den)), \
        float(np.max(np.abs(ev.imag)) / den), float(np.max(ev.real))


def tangent(m, k, J):
    liv = m.live(k)
    idx = np.where(liv)[0]
    Jl = J[np.ix_(idx, idx)]
    gv = np.zeros(len(idx))
    sf = m.free[idx]
    gv[sf] = m.net.l[idx][sf] * m.dg_cost(k[idx][sf])
    n = np.linalg.norm(gv)
    if n > 0:
        Z = qr((gv / n)[:, None], mode="full")[0][:, 1:]
        Jl = Z.T @ Jl @ Z
    return Jl


def run(nx, ny, b, seed, lam_mults=(1.0, 4.0), base_k=0.4, kmin_rel=0.02,
        max_steps=25000):
    g = b / 2.0
    net = Net(nx, ny, seed=seed)
    kmin = kmin_rel * base_k
    V0 = float(np.sum(net.l * base_k ** g))
    rng = np.random.default_rng(seed)
    m0 = NoriaModel(net, V0, gamma=g, lam=0.0, kmin=kmin)
    k0 = m0.solve_to_rest(base_k * np.exp(0.05 * rng.standard_normal(net.E)),
                          max_steps=max_steps, prune_rel=0.0)["k"]
    m0.Otarget = 1e9
    Ot = float(m0.state(k0, full=True)["O"].max()) * 3.0      # Lambda = I
    mr = NoriaModel(net, V0, gamma=g, lam=0.0, Otarget=Ot, kmin=kmin)
    mr.dead = m0.dead.copy()
    s = mr.state(k0, full=True)
    liv = mr.live(k0)
    leq = float(np.median(s["q2"][liv] / k0[liv] ** 2) /
                max(np.median(np.abs(s["m"][liv])), 1e-12))
    out = []
    for mult in lam_mults:
        M = NoriaModel(net, V0, gamma=g, lam=mult * leq, Otarget=Ot, kmin=kmin)
        M.dead = m0.dead.copy()
        k = M.solve_to_rest(k0.copy(), max_steps=max_steps, prune_rel=0.0,
                            tols=(2e-2, 5e-3, 1e-3, 2e-4, 5e-5, 1e-5))["k"]
        S, st = Sprime(net, M, k)
        hyp = float((st["h"] > 0).mean())
        A = np.asarray(net.A_en.todense())
        GO, Gm = M._dense_green()
        W = A @ (Gm @ (GO @ A.T))
        ncb, thb, _ = spec(W @ S)                 # bloque morfogenico
        J, _ = M.jacobian(k)
        nct, tht, ret = spec(tangent(M, k, J))    # jacobiano completo tangente
        asy = float(np.linalg.norm(S - S.T) / np.linalg.norm(S))
        out.append(dict(nx=nx, b=b, seed=seed, mult=mult, kkt=M.kkt(k), hyp=hyp,
                        b1=M.b1(k), asymS=asy, nc_block=ncb, nc_tan=nct,
                        theta=tht, re_max=ret))
    return out


if __name__ == "__main__":
    print(f"{'n':>3} {'b':>5} {'sd':>3} {'lam':>4} {'kkt':>8} {'hipox':>6} "
          f"{'b1':>4} {'asim S':>7} {'cplx bloque':>11} {'cplx tang':>9} "
          f"{'Theta':>9} {'Re_max':>10}")
    for (nx, ny, b, sd) in [(5, 5, 2.4, 0), (5, 5, 2.4, 1), (5, 5, 1.0, 0),
                            (6, 6, 2.4, 0), (6, 6, 1.6, 2)]:
        for r in run(nx, ny, b, sd):
            print(f"{nx:>3} {r['b']:>5g} {r['seed']:>3} {r['mult']:>4g} "
                  f"{r['kkt']:>8.1e} {r['hyp']:>6.2f} {r['b1']:>4d} "
                  f"{r['asymS']:>7.3f} {r['nc_block']:>11d} {r['nc_tan']:>9d} "
                  f"{r['theta']:>9.2e} {r['re_max']:>10.2e}")

def asym_tan(m, k, J):
    """Asimetria del jacobiano tangente BLANQUEADO por M = diag(eta/l)."""
    liv = m.live(k); idx = np.where(liv)[0]
    Jl = J[np.ix_(idx, idx)]
    w = np.sqrt(m.eta / m.net.l[idx])
    Jt = (1.0 / w)[:, None] * Jl * w[None, :]
    gv = np.zeros(len(idx)); sf = m.free[idx]
    gv[sf] = m.net.l[idx][sf] * m.dg_cost(k[idx][sf]) / w[sf]
    gv = gv / np.linalg.norm(gv)
    Z = qr(gv[:, None], mode="full")[0][:, 1:]
    Jr = Z.T @ Jt @ Z
    return float(np.linalg.norm(Jr - Jr.T) / np.linalg.norm(Jr))
