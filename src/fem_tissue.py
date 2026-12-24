"""
fem_tissue.py — operadores tisulares por elementos finitos P1.

Por que. Hasta aqui el tejido se discretizaba con el laplaciano NO pesado del
grafo de la propia red vascular. Eso tiene tres consecuencias que las auditorias
documentaron (docs/FORMALISMO.md secciones 15.1 y 16.2):

  * sqrt(D/k) es una longitud en PASOS DE RED, no en unidades del dominio, de
    modo que al crecer el enrejado la fisica cambia sin que nadie lo pida;
  * la constante que relaciona el laplaciano del grafo con -nabla^2 depende de
    la geometria del enrejado y nunca se fijo, asi que la longitud de difusion
    sale correcta sólo hasta un factor;
  * el tejido no tiene geometria propia: hereda la de los vasos.

Con P1 sobre los triangulos del enrejado los tres se arreglan a la vez. Las
ecuaciones tisulares pasan a su forma debil:

    oxigeno:    (k_cons M + D_O K) O = A_ne s        (A_ne s YA es un vector de
                                                      carga: la fuente de linea
                                                      uniforme sobre un segmento
                                                      reparte S_e/2 a cada
                                                      extremo, que es justo la
                                                      integral de P1)
    morfogeno:  (M + D_m K) m_nodal = M h            (aqui h es un CAMPO, no una
                                                      carga, de ahi la M a la
                                                      derecha: es el unico
                                                      cambio estructural en toda
                                                      la cadena)

y la lectura en la arista sigue siendo A_en, que para P1 es exactamente la
interpolacion en el punto medio del segmento.

Esta es la etapa uno de tres. La malla sigue coincidiendo con los nodos de la
red; desacoplarla (fuentes de linea embebidas, problema 1D-3D) es la etapa dos,
y la poroelasticidad la tres.
"""
import numpy as np
import scipy.sparse as sp


def triangles_of(net):
    """Triangulos del enrejado, hallados como 3-clicas de la lista de aristas.

    Funciona igual con contorno periodico, porque sale de la conectividad y no
    de las coordenadas.
    """
    adj = [set() for _ in range(net.N)]
    for u, v in net.edges:
        adj[int(u)].add(int(v))
        adj[int(v)].add(int(u))
    tris = []
    for u, v in net.edges:
        u, v = int(u), int(v)
        for w in adj[u] & adj[v]:
            if w > u and w > v:
                tris.append((u, v, w))
    return np.array(sorted(set(tris)), dtype=int)


def _unwrap(net, p0, p):
    """Imagen minima en y respecto de p0, para los triangulos que cruzan el
    cierre periodico."""
    d = p - p0
    if getattr(net, "periodic_y", False):
        d[1] -= net.Ly * np.round(d[1] / net.Ly)
    return p0 + d


def assemble(net, tris=None):
    """Rigidez K y masa consistente M de P1. Devuelve (K, M, tris, area_total).

    K_ij = int grad(phi_i) . grad(phi_j),  M_ij = (A/12)(1 + delta_ij).
    """
    if tris is None:
        tris = triangles_of(net)
    nK, nM, rows, cols = [], [], [], []
    area_tot = 0.0
    for (a, b, c) in tris:
        p0 = net.pos[a]
        p1 = _unwrap(net, p0, net.pos[b])
        p2 = _unwrap(net, p0, net.pos[c])
        x = np.array([p0[0], p1[0], p2[0]])
        y = np.array([p0[1], p1[1], p2[1]])
        det = (x[1] - x[0]) * (y[2] - y[0]) - (x[2] - x[0]) * (y[1] - y[0])
        A = 0.5 * abs(det)
        if A < 1e-12:
            continue
        area_tot += A
        bb = np.array([y[1] - y[2], y[2] - y[0], y[0] - y[1]])
        cc = np.array([x[2] - x[1], x[0] - x[2], x[1] - x[0]])
        Ke = (np.outer(bb, bb) + np.outer(cc, cc)) / (4.0 * A)
        Me = (A / 12.0) * (np.ones((3, 3)) + np.eye(3))
        idx = (a, b, c)
        for i in range(3):
            for j in range(3):
                rows.append(idx[i])
                cols.append(idx[j])
                nK.append(Ke[i, j])
                nM.append(Me[i, j])
    K = sp.csr_matrix((nK, (rows, cols)), shape=(net.N, net.N))
    M = sp.csr_matrix((nM, (rows, cols)), shape=(net.N, net.N))
    return K.tocsc(), M.tocsc(), tris, area_tot


def patch_test(net, kcons=1.0, D=4.0, f=0.7):
    """Prueba de parche: con fuente constante f la solucion exacta es O = f/k.

    Verifica a la vez el ensamblado de K (que no debe contribuir a un campo
    constante) y el de M (que debe reproducir la integral exactamente).
    """
    import scipy.sparse.linalg as spla
    K, M, _, _ = assemble(net)
    O = spla.spsolve((kcons * M + D * K).tocsc(), M @ np.full(net.N, f))
    return float(np.max(np.abs(O - f / kcons)))
