"""
fem_tissue.py - tissue operators by P1 finite elements.

Why. Up to here the tissue was discretized with the UNWEIGHTED Laplacian of the
graph of the vascular network itself. That has three consequences that the audits
documented (docs/FORMALISM.md sections 15.1 and 16.2):

  * sqrt(D/k) is a length in NETWORK STEPS, not in units of the domain, so
    that as the lattice grows the physics changes without anyone asking for it;
  * the constant relating the graph Laplacian to -nabla^2 depends on
    the geometry of the lattice and was never fixed, so the diffusion length
    comes out right only up to a factor;
  * the tissue has no geometry of its own: it inherits that of the vessels.

With P1 on the triangles of the lattice all three are fixed at once. The
ecuaciones tisulares pasan a su forma debil:

    oxygen:     (k_cons M + D_O K) O = A_ne s        (A_ne s is ALREADY a load
                                                      vector: the line source
                                                      uniform over a segment
                                                      distributes S_e/2 to each
                                                      end, which is exactly the
                                                      integral of P1)
    morphogen:  (M + D_m K) m_nodal = M h            (here h is a FIELD, not a
                                                      load, hence the M on the
                                                      right: it is the only
                                                      structural change in the
                                                      whole chain)

and the reading on the edge is still A_en, which for P1 is exactly the
interpolation at the midpoint of the segment.

This is stage one of three. The mesh still coincides with the nodes of the
network; decoupling it (embedded line sources, 1D-3D problem) is stage two,
and poroelasticity is stage three.
"""
import numpy as np
import scipy.sparse as sp


def triangles_of(net):
    """Triangles of the lattice, found as 3-cliques of the edge list.

    It works the same with a periodic boundary, because it comes from the connectivity
    and not from the coordinates.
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
    """Minimum image in y with respect to p0, for the triangles that cross the
    cierre periodico."""
    d = p - p0
    if getattr(net, "periodic_y", False):
        d[1] -= net.Ly * np.round(d[1] / net.Ly)
    return p0 + d


def assemble(net, tris=None):
    """Stiffness K and consistent mass M of P1. Returns (K, M, tris, total_area).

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
    """Patch test: with a constant source f the exact solution is O = f/k.

    It verifies at once the assembly of K (which must not contribute to a constant
    field) and that of M (which must reproduce the integral exactly).
    """
    import scipy.sparse.linalg as spla
    K, M, _, _ = assemble(net)
    O = spla.spsolve((kcons * M + D * K).tocsc(), M @ np.full(net.N, f))
    return float(np.max(np.abs(O - f / kcons)))
