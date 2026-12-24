"""
real_networks.py: loop participation T = C R_eff of every vessel in measured
microvascular networks (files distributed by T. W. Secomb, github.com/secomb).

T_e is the share of a unit current injected at the two ends of vessel e that goes
through e itself. T = 1 for a bridge, T -> 0 for a vessel with an ample bypass.
It needs diameters, lengths and connectivity, not flows.
"""
import numpy as np


def read_network(path, coords=False):
    """Secomb's network.dat format -> (from, to, diameter, length), node ids."""
    L = [x.replace("\ufeff", "").strip() for x in open(path, encoding="utf-8", errors="replace")]
    i = next(j for j, x in enumerate(L) if "total number of segments" in x.lower())
    ns = int(L[i].split()[0])
    seg = []
    for x in L[i + 2:i + 2 + ns]:
        p = x.split()
        seg.append((int(p[0]), int(p[1]), int(p[2]), int(p[3]), float(p[4]),
                    float(p[5]) if len(p) > 5 else np.nan))
    i = next(j for j, x in enumerate(L) if "number of nodes" in x.lower())
    nn = int(L[i].split()[0])
    pos = {}
    for x in L[i + 2:i + 2 + nn]:
        p = x.split()
        pos[int(p[0])] = np.array([float(q) for q in p[1:4]])
    s = [q for q in seg if q[1] in (4, 5)]
    u = np.array([q[2] for q in s])
    v = np.array([q[3] for q in s])
    d = np.array([q[4] for q in s])
    ln = np.array([np.linalg.norm(pos[a] - pos[b]) for a, b in zip(u, v)])
    if coords:
        return u, v, d, ln, pos
    return u, v, d, ln, np.array([q[5] for q in s])


def viscosity(d, hd=0.45):
    """Relative apparent viscosity in vivo (Pries & Secomb 1994), d in micron."""
    c = (0.8 + np.exp(-0.075 * d)) * (-1 + 1 / (1 + 1e-11 * d ** 12)) + 1 / (1 + 1e-11 * d ** 12)
    m45 = 6 * np.exp(-0.085 * d) + 3.2 - 2.44 * np.exp(-0.06 * d ** 0.645)
    w = (d / (d - 1.1)) ** 2
    return (1 + (m45 - 1) * ((1 - hd) ** c - 1) / ((1 - 0.45) ** c - 1) * w) * w


def vessels(u, v, d, ln, visc=True, members=False):
    """Merge the measured segments into unbranched vessels (series resistance adds).

    Returns arrays (a, b, resistance, length, volume-equivalent diameter)."""
    ids = np.unique(np.r_[u, v])
    ix = {q: i for i, q in enumerate(ids)}
    u, v = np.array([ix[q] for q in u]), np.array([ix[q] for q in v])
    r = ln * (viscosity(np.maximum(d, 2.5)) if visc else 1.0) / d ** 4
    inc = [[] for _ in ids]
    for e, (a, b) in enumerate(zip(u, v)):
        inc[a].append(e)
        inc[b].append(e)
    used = np.zeros(len(u), bool)
    out, mem = [], []
    ends = [i for i in range(len(ids)) if len(inc[i]) != 2]
    for s in ends:
        for e0 in inc[s]:
            if used[e0]:
                continue
            e, node, R, le, vol = e0, s, 0.0, 0.0, 0.0
            mem.append([])
            while True:
                used[e] = True
                mem[-1].append(e)
                R += r[e]
                le += ln[e]
                vol += d[e] ** 2 * ln[e]
                node = v[e] if u[e] == node else u[e]
                if len(inc[node]) != 2:
                    break
                e = inc[node][0] if inc[node][1] == e else inc[node][1]
            out.append((s, node, R, le, np.sqrt(vol / le)))
    A = np.array(out)
    a, b = A[:, 0].astype(int), A[:, 1].astype(int)
    keep = (a != b) & (A[:, 3] > 0)
    if members:
        return a[keep], b[keep], A[keep, 2], [q for q, k in zip(mem, keep) if k]
    return a[keep], b[keep], A[keep, 2], A[keep, 3], A[keep, 4]


def participation(a, b, R):
    """T = C R_eff for every vessel, component by component."""
    ids, inv = np.unique(np.r_[a, b], return_inverse=True)
    n, m = len(ids), len(a)
    a, b = inv[:m], inv[m:]
    C = 1 / R
    L = np.zeros((n, n))
    np.add.at(L, (a, b), -C)
    np.add.at(L, (b, a), -C)
    L[np.diag_indices(n)] = -L.sum(1)
    lab = np.arange(n)                       # components by label propagation
    while True:
        new = lab.copy()
        np.minimum.at(new, a, lab[b])
        np.minimum.at(new, b, lab[a])
        if (new == lab).all():
            break
        lab = new
    T = np.empty(m)
    for c in np.unique(lab):
        nd = np.where(lab == c)[0]
        ix = -np.ones(n, int)
        ix[nd] = np.arange(len(nd))
        Z = np.zeros((len(nd),) * 2)
        s = 1 / np.sqrt(np.diag(L)[nd[1:]])          # equilibrate before inverting
        Z[1:, 1:] = np.linalg.inv(L[np.ix_(nd[1:], nd[1:])] * s[:, None] * s) * s[:, None] * s
        e = np.where(lab[a] == c)[0]
        p, q = ix[a[e]], ix[b[e]]
        T[e] = C[e] * (Z[p, p] + Z[q, q] - 2 * Z[p, q])
    return T, n, len(np.unique(lab))
