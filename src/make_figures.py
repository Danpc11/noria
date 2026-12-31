#!/usr/bin/env python3
"""Figures of the loop-participation article.
    python3 src/make_figures.py results/bound paper/figures [pdf|png]"""
import gzip
import json
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.collections
import matplotlib.colors
import matplotlib.patches
import matplotlib.pyplot as plt
import numpy as np

SRC, OUT = sys.argv[1], sys.argv[2]
EXT = sys.argv[3] if len(sys.argv) > 3 else "pdf"
os.makedirs(OUT, exist_ok=True)
plt.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Arial", "Liberation Sans", "DejaVu Sans"],
    "font.size": 8, "axes.labelsize": 8, "axes.titlesize": 8, "axes.titlelocation": "left",
    "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 7, "legend.frameon": False,
    "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": 0.7,
    "xtick.major.width": 0.7, "ytick.major.width": 0.7, "lines.linewidth": 1.3,
    "pdf.fonttype": 42, "savefig.dpi": 300, "mathtext.fontset": "custom",
    "mathtext.rm": "sans", "mathtext.it": "sans:italic", "mathtext.bf": "sans:bold"})
GC = {0.35: "#1b6ca8", 0.5: "#d1495b", 0.65: "#e0a030", 0.8: "#5b8e55"}
INK = "#333333"
_f = os.path.join(SRC, "runs.jsonl")
R = [json.loads(x) for x in (open(_f) if os.path.exists(_f) else gzip.open(_f + ".gz", "rt"))]
R = [r for r in R if "error" not in r]
fam = lambda f, **k: [r for r in R if r["job"]["fam"] == f and all(r["job"][a] == b for a, b in k.items())]
bnd = lambda s, g: (1 - g) / 2 + (1 + g) / 2 * s


def letter(ax, c, dx=-0.17):
    ax.text(dx, 1.06, c, transform=ax.transAxes, fontsize=10, fontweight="bold", va="bottom")


def save(fig, name):
    fig.savefig(os.path.join(OUT, name + "." + EXT))
    plt.close(fig)


# ---------------------------------------------------------------- 1 theory
RED, BLU, LB, GRN = "#d1495b", "#1b6ca8", "#9fb4c7", "#5b8e55"


def blank(ax, w=10, h=8):
    ax.axis("off")
    ax.set(xlim=(0, w), ylim=(0, h))


def arc(p, q, bend=0.0, n=40):
    """Curved path from p to q; bend is the offset of the middle over the length."""
    p, q, t = np.array(p, float), np.array(q, float), np.linspace(0, 1, n)[:, None]
    c = (p + q) / 2 + 2 * bend * np.array([-(q - p)[1], (q - p)[0]])
    return (1 - t) ** 2 * p + 2 * t * (1 - t) * c + t ** 2 * q


SH = {"n": ("#4f6b86", "#e9f1f8"), "r": ("#9e1b2f", "#ffb3a7"), "g": ("#2f6b4f", "#cdebd3")}


def tubes(ax, paths, z=1, soft=True, scale=1.0):
    """Shaded vessels. All vessels are drawn layer by layer, so that junctions stay open."""
    mix = matplotlib.colors.LinearSegmentedColormap.from_list
    cm = {c: mix(c, v) for c, v in SH.items()}
    if soft:
        for xy, w, c in paths:
            ax.plot(xy[:, 0] + 0.03 * scale, xy[:, 1] - 0.09 * scale, color="#5b6b7a", alpha=0.10, lw=w + 3.2,
                    solid_capstyle="round", zorder=z, rasterized=True)
    for grp, dz in (("ng", 1), ("r", 3)):
        for k in range(8):
            for xy, w, c in paths:
                if c in grp:
                    ax.plot(*xy.T, color=cm[c]((k / 7) ** 0.8), lw=(w + 0.9) * (1 - 0.115 * k), solid_capstyle="round",
                            solid_joinstyle="round", zorder=z + dz + 0.1 * k)


def cells(ax, xy, r, n, seed=0, c="#c8434f", z=8, size=9):
    """Red cells along a path."""
    s = np.r_[0, np.cumsum(np.hypot(*np.diff(xy, axis=0).T))]
    q = np.linspace(0.08, 0.92, n) * s[-1]
    x, y = np.interp(q, s, xy[:, 0]), np.interp(q, s, xy[:, 1])
    j = np.random.default_rng(seed).uniform(-r, r, n)
    ax.scatter(x, y + j, s=size, color=c, lw=0.3, edgecolor="white", zorder=z)


def flow(ax, a, b, c=INK, lw=0.8):
    ax.annotate("", b, a, arrowprops=dict(arrowstyle="-|>,head_length=0.35,head_width=0.16", lw=lw, color=c,
                                          shrinkA=0, shrinkB=0), zorder=9)


# example network: Voronoi cells, calibers from a flow solution, colour from the test itself
SEED = 21


def example(seed):
    from scipy.spatial import Voronoi
    q = np.random.default_rng(seed)
    P = []
    while len(P) < 60:                                   # evenly spread points
        c = q.uniform([-1.6, -1.6], [8.6, 7.6], (60, 2))
        P.append(c[np.argmax([min([9] + [np.hypot(*(a - b)) for b in P]) for a in c])])
    V = Voronoi(np.array(P))
    ok = ((V.vertices - [3.5, 3]) / [3.55, 3.05])
    ok = (ok ** 2).sum(1) < 1.02
    ed = [tuple(e) for e in V.ridge_vertices if min(e) >= 0 and ok[e[0]] and ok[e[1]]]
    while True:                                          # no dead ends
        d = np.bincount(np.ravel(ed), minlength=len(ok))
        k = [e for e in ed if d[e[0]] > 1 and d[e[1]] > 1]
        if len(k) == len(ed):
            break
        ed = k
    ix = {v: i for i, v in enumerate(sorted(set(np.ravel(ed))))}
    X = V.vertices[sorted(ix)]
    ed = np.array([(ix[a], ix[b]) for a, b in ed])
    ln = np.hypot(*(X[ed[:, 0]] - X[ed[:, 1]]).T)
    a, b = np.argmin(X[:, 0]), np.argmax(X[:, 0])
    I = np.zeros(len(X))
    I[a], I[b] = 1, -1
    r4 = np.ones(len(ed))
    part = lambda w: np.linalg.pinv(np.diag(np.bincount(ed.ravel(), np.repeat(w, 2), len(X))) - sum(
        [np.bincount(ed[:, s] * len(X) + ed[:, 1 - s], w, len(X) ** 2).reshape(len(X), -1) for s in (0, 1)]))
    for _ in range(3):                                   # calibers follow flow, with a floor
        Z = part(r4 / ln)
        ph = Z @ I
        fl = np.abs(r4 / ln * (ph[ed[:, 0]] - ph[ed[:, 1]]))
        r4 = (0.17 + (fl / fl.max()) ** (1 / 3)) ** 4
    w = r4 / ln
    Z = part(w)
    T = w * (Z[ed[:, 0], ed[:, 0]] + Z[ed[:, 1], ed[:, 1]] - 2 * Z[ed[:, 0], ed[:, 1]])
    return X, ed, r4 ** 0.25, T, a, b


XN, EN, RN, TN, NA, NB = example(SEED)
XN = (XN - (XN.max(0) + XN.min(0)) / 2) * 1.12 + [3.9, 3.0]          # centred in its tissue
qb = np.random.default_rng(1).uniform(-0.09, 0.09, len(EN))
PN = [arc(XN[p], XN[q], b) for (p, q), b in zip(EN, qb)] + [arc(XN[NA] + [-0.75, -0.2], XN[NA], 0.05), arc(XN[NB], XN[NB] + [0.75, 0.2], 0.05)]
WN = np.r_[5.6 * RN, 6.2, 6.2]
TN = np.r_[TN, 1, 1]
print("example network: %d vessels, %d with T < 1/4" % (len(EN), (TN < 0.25).sum()))

fig = plt.figure(figsize=(7.05, 5.1))
a = fig.add_axes([0.0, 0.5, 1.0, 0.48])
W, Hh = 26.0, 26.0 * (0.48 * 5.1) / 7.05
blank(a, W, Hh)
a.set_ylim(-1.35, Hh - 1.35)
for x0, col in ((0.65, "#fbf3ee"), (18.1, "#fbf3ee")):    # tissue
    a.add_patch(matplotlib.patches.Ellipse((x0 + 3.7, 3.0), 8.0, 6.9, fc=col, ec="none", zorder=0))
o1, o2 = np.array([0.45, 0]), np.array([17.9, 0])
tubes(a, [(z + o1, w, "n") for z, w in zip(PN, WN)])
tubes(a, [(z + o2, w, "r" if t < 0.25 else "n") for z, w, t in zip(PN, WN, TN)])
# magnified vessel: the weakest one near the right side of the network
mid = np.array([z[20] for z in PN[:-2]])
k = np.where(TN[:-2] < 0.25)[0]
k = k[np.argmax(mid[k, 0] - 0.4 * np.abs(mid[k, 1] - 3))]
c0, c1, R0, R1 = mid[k] + o1, np.array([13.1, 3.0]), 0.62, 3.05
for s in (1, -1):                                         # tangent lines of the lens
    d = c1 - c0
    L, th = np.hypot(*d), np.arctan2(d[1], d[0])
    ph = th + s * np.arccos((R0 - R1) / L)
    u = np.array([np.cos(ph), np.sin(ph)])
    a.plot(*np.array([c0 + R0 * u, c1 + R1 * u]).T, color="#9aa7b3", lw=0.7, zorder=1)
a.add_patch(matplotlib.patches.Circle(c0, R0, fc="none", ec=INK, lw=0.9, zorder=9))
a.add_patch(matplotlib.patches.Circle(c1, R1, fc="#fbf3ee", ec="#9aa7b3", lw=0.9, zorder=2))
P, Q = c1 + [-1.75, -0.6], c1 + [1.75, -0.6]
by, by2, me = arc(P, Q, 0.52), arc(P, Q, 0.22), arc(P, Q, 0.0)
tubes(a, [(by, 8.5, "n"), (by2, 3.6, "n"), (me, 2.6, "r")], z=3)
for z, n, sz in ((by, 13, 11), (by2, 7, 5)):
    cells(a, z, 0.05, n, size=sz, z=8)
flow(a, P + [-0.95, 0], P + [-0.25, 0], lw=1.1)
flow(a, Q + [0.25, 0], Q + [0.95, 0], lw=1.1)
a.text(P[0] - 0.6, P[1] - 0.72, "1", ha="center")
a.text(Q[0] + 0.6, P[1] - 0.72, "1", ha="center")
a.text(c1[0], P[1] - 0.75, "$T$", ha="center", color=SH["r"][0], fontsize=9)
a.text(c1[0], c1[1] + 1.75, "$1-T$", ha="center", color=SH["n"][0], fontsize=9)
flow(a, (16.5, 3.0), (17.6, 3.0), lw=1.3)
for x, t1 in ((4.35, "Network"), (13.1, "Test of one vessel"), (21.8, "Vessels that need a signal")):
    a.text(x, -0.98, t1, ha="center", fontsize=8.5)
fig.text(0.012, 0.955, "A", fontsize=10, fontweight="bold")

gs = fig.add_gridspec(1, 3, wspace=0.42, left=0.02, right=0.985, bottom=0.095, top=0.405, width_ratios=[1.12, 1, 1])
a = fig.add_subplot(gs[0])
blank(a, 10, 7)
for y, T, w, by, n, c in ((6.0, "1", 5.2, 0, "no bypass", "g"), (3.4, "0.5", 4.2, 4.2, "equal bypass", "g"),
                          (0.6, "0.1", 1.6, 8, "ample bypass", "r")):
    p, q = (0.5, y), (4.3, y)
    z = [(arc(p, q, 0.0), w, c)]
    if by:
        z.insert(0, (arc(p, q, 0.42), by, "n"))
    tubes(a, z, scale=1.4)
    if by:
        cells(a, z[0][0], 0.05, 9, size=3 + by, z=8)
    a.text(5.2, y + 0.55, "$T$ = %s, %s" % (T, n), fontsize=7, va="center")
    a.text(5.2, y - 0.25, "can be stable" if c == "g" else "unstable", fontsize=7, va="center", color=SH[c][0])
fig.text(0.012, 0.43, "B", fontsize=10, fontweight="bold")

a = fig.add_subplot(gs[2])
g = 0.5
k = np.geomspace(3e-3, 60, 500)
mu = 0.80
dr = lambda G0: G0 / (1 + k) ** 2
pr = mu * g * k ** (g - 1)
a.loglog(k, pr, color=INK, label="price of caliber")
a.loglog(k, dr(2.6), color=RED, label="shear drive")
z = np.where(np.diff(np.sign(dr(2.6) - pr)))[0]
a.plot(k[z[0]], pr[z[0]], "o", mfc="white", mec=INK, ms=5, zorder=5)
a.plot(k[z[1]], pr[z[1]], "o", color=INK, ms=5, zorder=5)
kf = (1 - g) / (1 + g)
a.loglog(k, dr(mu * g * kf ** (g - 1) * (1 + kf) ** 2), color=RED, ls=":", lw=1.1, label="lowest drive")
a.plot(kf, mu * g * kf ** (g - 1), "D", color=RED, ms=4, zorder=5)
a.set(ylim=(0.015, 8), xlim=(3e-3, 60), xlabel="Vessel / rest conductance", ylabel="Growth and loss terms")
a.annotate("critical size", (k[z[0]], pr[z[0]]), (0.0042, 0.4), fontsize=7, arrowprops=dict(arrowstyle="-", lw=0.6))
a.annotate("stable", (k[z[1]], pr[z[1]]), (4.5, 0.75), fontsize=7, arrowprops=dict(arrowstyle="-", lw=0.6))
a.legend(loc="lower left", handlelength=1.4, borderaxespad=0.1, labelspacing=0.25)
fig.text(0.665, 0.43, "D", fontsize=10, fontweight="bold")

a = fig.add_subplot(gs[1])
g = np.linspace(0, 1, 200)
a.fill_between(g, 0, (1 - g) / 2, color=RED, alpha=0.16, lw=0)
a.plot(g, (1 - g) / 2, color=RED)
a.plot([0.32, 0.4025], [0.34, 0.29875], color=INK, lw=3.5, solid_capstyle="butt", alpha=0.45)
for q, n in ((0.25, "wall surface"), (0.37, "arteries"), (0.5, "blood volume")):
    a.plot(q, (1 - q) / 2, "o", color=INK, ms=4)
    a.annotate(n, (q, (1 - q) / 2), (q + 0.1, {0.25: 0.60, 0.37: 0.49, 0.5: 0.38}[q]), fontsize=7,
               arrowprops=dict(arrowstyle="-", lw=0.6, shrinkB=3))
a.text(0.04, 0.12, "unstable", color=SH["r"][0])
a.text(0.42, 0.8, "can be stable")
a.set(xlim=(0, 1), ylim=(0, 1), xlabel="Cost exponent $\\alpha$", ylabel="Loop participation $T$")
fig.text(0.365, 0.43, "C", fontsize=10, fontweight="bold")
save(fig, "fig1_theory")

# ---------------------------------------------------------------- 2 simulations
fig = plt.figure(figsize=(7.05, 6.3))
g1 = fig.add_gridspec(1, 3, left=0.07, right=0.985, bottom=0.71, top=0.955, wspace=0.42)
g3 = fig.add_gridspec(1, 3, left=0.07, right=0.985, bottom=0.068, top=0.315, wspace=0.42)
A = {q: fig.add_subplot(g1[k]) for k, q in enumerate("ABC")}
A.update({q: fig.add_subplot(g3[k]) for k, q in enumerate("EFG")})
sn = json.load(open(os.path.join(SRC, "snaps.json")))["loss"]
X, ed = np.array(sn["pos"]), np.array(sn["edges"])
for q, (s, t) in enumerate(zip(sn["snaps"], ("strong fluctuations", "weaker", "weak", "strong again"))):
    a = fig.add_axes([0.03 + 0.247 * q, 0.4, 0.205, 0.185])
    a.axis("off")
    a.add_patch(matplotlib.patches.FancyBboxPatch((-0.35, -0.35), np.ptp(X[:, 0]) + 0.5, np.ptp(X[:, 1]) + 0.5,
                                                  boxstyle="round,pad=0.3", fc="#fbf3ee", ec="none", zorder=0))
    k = np.array(s["k"])
    r_ = (k / k.max()) ** 0.25
    tubes(a, [(arc(X[p], X[z], 0.03), 1.0 + 6.2 * r_[m], "n") for m, (p, z) in enumerate(ed) if k[m] > 0], scale=0.6)
    a.scatter(*X[0], s=26, color=RED, zorder=12, lw=0.8, edgecolor="white")
    a.set_aspect("equal")
    a.autoscale_view()
    fig.text(0.03 + 0.247 * q + 0.1025, 0.588, t, ha="center", fontsize=8)
    fig.text(0.03 + 0.247 * q + 0.1025, 0.383, "%d loops" % s["loops"], ha="center", fontsize=8, color="#666666")
    if q < 3:
        fig.add_artist(matplotlib.patches.FancyArrowPatch((0.238 + 0.247 * q, 0.4925), (0.272 + 0.247 * q, 0.4925),
                       transform=fig.transFigure, arrowstyle="-|>,head_length=3.5,head_width=1.6", lw=1.1, color=INK))
fig.text(0.012, 0.605, "D", fontsize=10, fontweight="bold")
a = A["A"]
rng = np.random.default_rng(0)
for kind, c, m in (("lattice", "#1b6ca8", "o"), ("delaunay", "#e0a030", "s"), ("complete", "#5b8e55", "^")):
    s, T = [np.concatenate([r[q] for r in fam("check", graph=kind, g=0.5)]) for q in "sT"]
    i = rng.permutation(len(s))[:1800]
    a.scatter(s[i], T[i], s=4, color=c, marker=m, alpha=0.35, lw=0, rasterized=True,
              label={"lattice": "Lattice", "delaunay": "Random planar", "complete": "Complete"}[kind])
q = np.geomspace(1e-4, 0.6, 200)
a.plot(q, bnd(q, 0.5), color="#d1495b", label="Limit")
a.fill_between(q, 0, bnd(q, 0.5), color="#d1495b", alpha=0.16, lw=0)
a.set(xscale="log", xlim=(3e-4, 0.4), ylim=(0, 1.03), xlabel="Budget share $s$", ylabel="Loop participation $T$")
a.set_ylim(-0.42, 1.03)
a.set_yticks([0, 0.5, 1])
h = a.legend(loc="lower left", ncol=2, markerscale=2.5, handletextpad=0.3, columnspacing=0.8, handlelength=1.2, borderaxespad=0)
for z in h.legend_handles:
    z.set_alpha(1)
letter(a, "A", -0.22)

a = A["E"]
for i, g in enumerate(GC):
    D = np.array([d for r in fam("death", g=g) for d in r["deaths"] if d[3] == 1])
    y = D[:, 1] / bnd(D[:, 2], g)
    a.scatter(i + rng.uniform(-.24, .24, len(y)), y, s=5, color=GC[g], alpha=0.5, lw=0)
    a.plot([i - .3, i + .3], [np.median(y)] * 2, color=INK, lw=1.6)
    a.text(i, 4.3, str(len(y)), ha="center", fontsize=7)
a.axhline(1, color="#d1495b")
a.set(xticks=range(4), xticklabels=list(GC), yscale="log", ylim=(0.85, 5), xlabel="Cost exponent $\\alpha$",
      ylabel="$T$ / limit before closing")
a.set_yticks([1, 2, 4], ["1", "2", "4"])
a.minorticks_off()
letter(a, "E", -0.22)

a = A["F"]
for r in fam("death", g=0.5):
    d, u = np.array(r["down"]), np.array(r["up"])
    a.plot(d[:, 0], d[:, 1], color="#1b6ca8", lw=0.8, alpha=0.6)
    a.plot(u[:, 0], u[:, 1], color="#d1495b", lw=1.6)
a.set(xscale="log", xlabel="Amplitude of fluctuations", ylabel="Number of loops", ylim=(-0.5, 17))
a.text(8.5, 3.6, "lowering", color="#1b6ca8", fontsize=8)
a.text(4, 0.45, "raising again", color="#d1495b", fontsize=8)
a.set_yticks(range(0, 17, 4))
a.set_xticks([1, 3, 10, 30], ["1", "3", "10", "30"])
a.minorticks_off()
letter(a, "F", -0.22)

a = A["G"]
for g in GC:
    S = [(q, z > 1) for r in fam("sprout", g=g) for _, _, q, z in r["rows"]]
    xs = sorted({q for q, _ in S})
    a.plot(xs, [np.mean([z for q, z in S if q == t]) for t in xs], "o-", ms=3.5, color=GC[g],
           label="$\\alpha$ = %s" % g)
a.axvline(1, color=INK, lw=0.8, ls=":")
a.set(xscale="log", xlabel="Seed / critical conductance", ylabel="Seeds that grow",
      ylim=(-0.04, 1.06))
a.set_xticks([0.5, 1, 2], ["0.5", "1", "2"])
a.minorticks_off()
a.legend(loc="lower right")
letter(a, "G", -0.22)
P = np.array([[r[3], r[7], r[5] / r[2], r[5]] for r in json.load(open(os.path.join(SRC, "pre_states.json")))])
P = P[P[:, 3] > 0]
al = np.unique(P[:, 0])
a = A["B"]
a.scatter(P[:, 0], P[:, 1], s=3, color="#5d7c99", alpha=0.25, lw=0, rasterized=True)
a.plot(al, [np.median(P[P[:, 0] == q, 1]) for q in al], color=INK, label="Median")
a.axhline(1, color="#d1495b", label="Limit")
a.set(yscale="log", ylim=(0.85, 40), xlim=(0, 1), xlabel="Cost exponent $\\alpha$", ylabel="Smallest $T$ / limit")
a.set_yticks([1, 3, 10, 30], ["1", "3", "10", "30"])
a.minorticks_off()
a.legend(loc="upper left")
letter(a, "B", -0.22)
a = A["C"]
a.scatter(P[:, 0], P[:, 2], s=3, color="#5d7c99", alpha=0.25, lw=0, rasterized=True)
q = np.linspace(0, 0.99, 200)
a.plot(q, (1 + q) / (1 - q), color="#d1495b", label="Limit for any load")
a.plot(al, [np.median(P[P[:, 0] == q, 2]) for q in al], color=INK, label="Median")
a.set(yscale="log", ylim=(0.003, 200), xlim=(0, 1), xlabel="Cost exponent $\\alpha$", ylabel="Loops per node")
a.set_yticks([0.01, 0.1, 1, 10, 100], ["0.01", "0.1", "1", "10", "100"])
a.minorticks_off()
a.legend(loc="upper left")
letter(a, "C", -0.22)
save(fig, "fig2_simulations")

# ---------------------------------------------------------------- 3 signals
fig = plt.figure(figsize=(7.05, 5.1))
low = fig.add_gridspec(1, 3, left=0.07, right=0.985, bottom=0.085, top=0.42, wspace=0.42)
a = fig.add_axes([0.012, 0.52, 0.63, 0.445])
W, Hh = 17.0, 17.0 * (0.445 * 5.1) / (0.63 * 7.05)
blank(a, W, Hh)
cmap = matplotlib.colors.LinearSegmentedColormap.from_list("sig", ["#f6f1ea", "#f0c98c", "#d9822b"])
cr = np.random.default_rng(3)
for y0, n, sub, c, s2 in ((4.55, "Relieved", "perfusion corrects\nthe hypoxia", "g", 0.16),
                          (0.75, "Persistent", "the hypoxia\nstays on", "r", 0.95)):
    a.text(0.05, y0 + 2.35, n, color=SH[c][0])
    a.text(0.05, y0 + 1.95, sub, fontsize=7, color="#666666", va="top")
    for x0, rv, s in ((3.7, 0.2, 1.0), (8.9, 0.78, s2)):
        clip = matplotlib.patches.FancyBboxPatch((x0, y0), 3.9, 3.0, boxstyle="round,pad=0,rounding_size=0.25",
                                                 fc="#fbf8f4", ec="none")
        a.add_patch(clip)
        ctr = np.array([x0 + 1.95, y0 + 1.5])
        for p in range(-1, 13):
            for q in range(-1, 11):
                z = np.array([x0 + 0.38 * (p + 0.5 * (q % 2)), y0 + 0.33 * q]) + cr.normal(0, 0.025, 2)
                d = np.hypot(*(z - ctr)) - rv
                if d > 0.2:
                    e = matplotlib.patches.Ellipse(z, 0.35, 0.3, angle=cr.uniform(0, 180), lw=0.35, ec="white",
                                                   fc=cmap(s * (0.35 + 0.65 * (1 - np.exp(-d / 0.8)))))
                    a.add_patch(e)
                    e.set_clip_path(clip)
                    m = matplotlib.patches.Circle(z + cr.normal(0, 0.02, 2), 0.055, fc="#7a4a1e", alpha=0.45, lw=0, zorder=4)
                    a.add_patch(m)
                    m.set_clip_path(clip)
        for w_, c_ in ((1.0, "#8f2433"), (0.86, "#e58c93"), (0.8, "#fbe3e3")):       # wall and lumen
            a.add_patch(matplotlib.patches.Circle(ctr, rv * w_ + 0.03, fc=c_, lw=0, zorder=5))
        if rv > 0.5:                                                                # endothelial nuclei, red cells
            for th in np.linspace(0, 2 * np.pi, 8)[:-1]:
                a.add_patch(matplotlib.patches.Ellipse(ctr + rv * 0.96 * np.array([np.cos(th), np.sin(th)]), 0.09, 0.26,
                                                       angle=np.degrees(th), fc="#5d1420", lw=0, zorder=6))
            for dx, dy, an in ((-0.25, 0.2, 20), (0.22, 0.27, 100), (0.02, -0.07, 60), (-0.3, -0.24, 140), (0.3, -0.2, 10)):
                a.add_patch(matplotlib.patches.Ellipse(ctr + [dx, dy], 0.32, 0.2, angle=an, fc="#c8434f", ec="#fbe3e3",
                                                       lw=0.4, zorder=7))
        else:
            a.add_patch(matplotlib.patches.Ellipse(ctr, 0.2, 0.13, angle=30, fc="#c8434f", lw=0, zorder=7))
    flow(a, (7.75, y0 + 1.5), (8.75, y0 + 1.5))
    a.text(13.1, y0 + 1.5, "can hold a\nweak vessel" if c == "g" else "cannot hold a\nweak vessel", va="center", color=SH[c][0])
a.text(5.65, 0.2, "thin vessel", ha="center", fontsize=7, color="#666666")
a.text(10.85, 0.2, "wide vessel", ha="center", fontsize=7, color="#666666")
a.imshow(np.linspace(0, 1, 100)[None], extent=(13.1, 15.6, 0.28, 0.48), cmap=cmap, aspect="auto")
a.text(14.35, 0.62, "growth signal", ha="center", fontsize=7, color="#666666")
a.set(xlim=(0, W), ylim=(0, Hh))
fig.text(0.012, 0.957, "A", fontsize=10, fontweight="bold")

a = fig.add_axes([0.715, 0.575, 0.27, 0.36])
x = np.geomspace(0.03, 30, 50)
a.loglog(x, x ** -0.5, color=INK)
a.loglog(x, x ** -1.1, color=SH["g"][0])
a.loglog(x, x ** -0.12, color=RED)
a.set(xlabel="Vessel conductance $w$", ylabel="Signal or price", ylim=(0.012, 90), xlim=(0.03, 30))
a.set_xticks([])
a.set_yticks([])
a.minorticks_off()
a.text(0.075, 26, "relieved, $\\eta>1-\\alpha$", color=SH["g"][0], fontsize=7)
a.text(3.2, 1.25, "persistent", color=RED, fontsize=7)
a.text(28, 0.32, "price", color=INK, fontsize=7, ha="right")
fig.text(0.672, 0.965, "B", fontsize=10, fontweight="bold")
ax = [fig.add_subplot(low[q]) for q in range(3)]
a = ax[0]
H = sorted({r["job"]["eta"] for r in fam("rescue")})
for g in GC:
    y = [np.mean([np.sum(np.array(r["T"]) < (1 - g) / 2) for r in fam("rescue", g=g, eta=h, A=1)]) for h in H]
    a.plot(np.array(H) - (1 - g), y, "o-", ms=3.2, color=GC[g], label="$\\alpha$ = %s" % g)
a.axvline(0, color=INK, lw=0.8, ls=":")
a.set(xlabel="$\\eta-(1-\\alpha)$", ylabel="Vessels below the limit", ylim=(-3, 108), xlim=(-1.45, 1.4))
a.set_xticks([-1, 0, 1])
a.legend(loc="upper left", handlelength=1.3, borderaxespad=0)
letter(a, "C", -0.24)

a = ax[1]
g = 0.5
v = fam("sat", g=g, h=2, A=10)
ks = sorted({r["job"]["ks"] for r in v})
for r in v:
    j = rng.uniform(0.9, 1.1)
    a.plot(r["job"]["ks"] * j, r["E"], "o", ms=2.5, color="#1b6ca8", alpha=0.55, mew=0)
    a.plot(r["job"]["ks"] * j, np.sum(np.array(r["T"]) < 0.25), "s", ms=2.5, color="#d1495b", alpha=0.55, mew=0)
m = lambda f: [np.median([f(r) for r in v if r["job"]["ks"] == q]) for q in ks]
a.plot(ks, m(lambda r: r["E"]), color="#1b6ca8", label="All open")
a.plot(ks, m(lambda r: np.sum(np.array(r["T"]) < 0.25)), color="#d1495b", label="Below the limit")
a.axhline(np.mean([r["E0"] for r in v]), color=INK, lw=0.8, ls=":")
a.text(0.0011, 88, "no signal", fontsize=7)
a.set(xscale="log", xlabel="Saturation size $\\kappa_s$ / median", ylabel="Number of vessels", ylim=(-5, 215))
a.set_xticks([0.001, 0.01, 0.1, 1], ["0.001", "0.01", "0.1", "1"])
a.minorticks_off()
a.legend(loc="upper left", handlelength=1.3, borderaxespad=0)
letter(a, "D", -0.22)

a = ax[2]
v = fam("sat", g=g)
T, e = [np.concatenate([r[q] for r in v]) for q in ("T", "eta")]
i = rng.permutation(len(T))[:9000]
a.scatter(e[i], T[i], s=2.5, color="#5d7c99", alpha=0.25, lw=0, rasterized=True)
a.fill_between([0, 1 - g], 0, (1 - g) / 2, color="#d1495b", alpha=0.25, lw=0)
a.text(0.03, 0.035, "excluded", color="#a33a49", fontsize=7)
a.set(xlim=(0, 2), ylim=(0, 1.02), xlabel="Relief exponent $\\eta$ at the vessel's size",
      ylabel="Loop participation $T$")
letter(a, "E", -0.22)
save(fig, "fig3_signals")

# ---------------------------------------------------------------- 4 tumor
TU = [json.loads(x) for x in open(os.path.join(SRC, "tumor.jsonl"))]
SN = json.load(open(os.path.join(SRC, "tumor_snap.json")))
fig = plt.figure(figsize=(7.05, 6.7))
X, ed, Ly = np.array(SN["pos"]), np.array(SN["edges"]), SN["Ly"]
tm = np.array(SN["tum"])
c = X[tm].mean(0)
lo, hi = X.min(0) - 0.45, X.max(0) + 0.45
kr = np.median([z for z in SN["maps"][0]["k"] if z > 0])
for q, (mp, t1, t2) in enumerate(zip(SN["maps"], ("Host tissue", "Angiogenesis", "Signal blocked", "High demand"),
                                     ("shear alone", "moderate demand", "after angiogenesis", "signal not relieved"))):
    x0 = (0.012, 0.247, 0.482, 0.767)[q]
    a = fig.add_axes([x0, 0.7, 0.215, 0.245])
    a.axis("off")
    a.set(xlim=(lo[0], hi[0]), ylim=(lo[1], hi[1]), aspect="equal")
    box = matplotlib.patches.FancyBboxPatch(lo + 0.12, *(hi - lo - 0.24), boxstyle="round,pad=0,rounding_size=0.4",
                                            fc="#fbf3ee", ec="none", zorder=0)
    a.add_patch(box)
    th = np.linspace(0, 2 * np.pi, 200)
    rr = 3.05 * (1 + 0.035 * np.sin(5 * th) + 0.03 * np.sin(8 * th + 1))
    a.fill(c[0] + rr * np.cos(th), c[1] + rr * np.sin(th), color="#f3d9c4", lw=0, zorder=0.5)
    k, T = np.array(mp["k"]), np.array(mp["T"])
    P = []
    for m, (u, v) in enumerate(ed):
        if k[m] <= 0:
            continue
        w = min(0.7 + 1.55 * (k[m] / kr) ** 0.25, 11)
        s = np.array([0, Ly * np.round((X[u, 1] - X[v, 1]) / Ly)])
        for z in ([(X[u], X[v])] if not s[1] else [(X[u], X[v] + s), (X[u] - s, X[v])]):
            P.append((arc(*z, 0.03), w, "r" if T[m] < 0.25 else "n"))
    n0 = len(a.lines)
    tubes(a, P, scale=0.6)
    for z in a.lines[n0:]:
        z.set_clip_path(box)
    a.scatter(*X[0], s=20, color=RED, zorder=12, lw=0.7, edgecolor="white")
    a.text(0.5, 1.115, t1, transform=a.transAxes, ha="center", fontsize=8)
    a.text(0.5, 1.02, t2, transform=a.transAxes, ha="center", fontsize=7, color="#666666")
    if q < 2:
        fig.add_artist(matplotlib.patches.FancyArrowPatch((x0 + 0.214, 0.8225), (x0 + 0.237, 0.8225),
                       transform=fig.transFigure, arrowstyle="-|>,head_length=3.2,head_width=1.6", lw=1.1, color=INK))
fig.add_artist(plt.Line2D([0.7325] * 2, [0.725, 0.965], color="#c9c9c9", lw=0.7))
fig.text(0.012, 0.957, "A", fontsize=10, fontweight="bold")
fig.text(0.755, 0.957, "B", fontsize=10, fontweight="bold")
g2 = fig.add_gridspec(1, 4, left=0.07, right=0.988, bottom=0.415, top=0.645, wspace=0.62)
g3 = fig.add_gridspec(1, 3, left=0.07, right=0.988, bottom=0.067, top=0.287, wspace=0.42, width_ratios=[0.8, 1, 1.25])
Z5 = [r for r in TU if r["g"] == 0.5 and r["S0"] == 10]
DD = sorted({r["D"] for r in Z5})
jt = np.random.default_rng(4)
a = fig.add_subplot(g2[0])
for key, col, lab in (("open_t", BLU, "All open"), ("low", RED, "Below the limit")):
    for D in DD:
        y = [r[key] for r in Z5 if r["D"] == D]
        a.scatter(D * np.exp(jt.uniform(-0.09, 0.09, len(y))), y, s=5, color=col, alpha=0.45, lw=0)
    a.plot(DD, [np.median([r[key] for r in Z5 if r["D"] == D]) for D in DD], color=col, label=lab)
a.set(xscale="log", xlabel="Demand / host flow", ylabel="Vessels in the tumor", ylim=(-4, 135))
a.set_yticks([0, 40, 80, 120])
a.set_xticks([0.01, 0.1, 1], ["0.01", "0.1", "1"])
a.legend(loc="upper right", bbox_to_anchor=(1.08, 1.04), handlelength=1.2)
letter(a, "C", -0.36)
a = fig.add_subplot(g2[1])
for D in DD:
    y = [r["smax"] for r in Z5 if r["D"] == D]
    a.scatter(D * np.exp(jt.uniform(-0.09, 0.09, len(y))), y, s=5, color=INK, alpha=0.4, lw=0)
a.plot(DD, [np.median([r["smax"] for r in Z5 if r["D"] == D]) for D in DD], color=INK)
a.set(xscale="log", xlabel="Demand / host flow", ylabel="Cost share, largest vessel", ylim=(-0.03, 1.03))
a.set_xticks([0.01, 0.1, 1], ["0.01", "0.1", "1"])
letter(a, "D", -0.36)
a = fig.add_subplot(g2[2])
be = np.array([0, 0.25, 0.5, 0.75, 1, 1.25, 1.5, 1.75, 2, 2.5, 3.2])
for g, col in ((0.37, GC[0.35]), (0.5, GC[0.5]), (0.65, GC[0.65])):
    z = [r for r in TU if r["g"] == g and r["S0"] == 10 and r["smax"] < 0.3]
    x = np.concatenate([np.array(r["T"]) / ((1 - g) / 2) for r in z])
    y = np.concatenate([r["shut"]["0.0"] for r in z])
    h = [((x >= p) & (x < q)) for p, q in zip(be, be[1:])]
    pt = [(x[m].mean(), y[m].mean()) for m in h if m.sum() >= 10]
    a.plot(*np.array(pt).T, "o-", ms=3.2, color=col, label="$\\alpha$ = %s" % g)
a.axvline(1, color=INK, lw=0.8, ls=":")
a.set(xlabel="$T$ / limit before the blockade", ylabel="Fraction that closes", ylim=(-0.04, 1.06), xlim=(0, 3.2))
a.legend(loc="upper right", bbox_to_anchor=(1.08, 1.04), handlelength=1.2)
letter(a, "E", -0.36)
# every-rate stability of the states of panels C and D (run_dstable.py)
DS_ = [json.loads(x) for x in open(os.path.join(SRC, "dstable.jsonl"))]
a = fig.add_subplot(g2[3])
for cap, col in ((False, BLU), (True, "#8a8a8a")):
    z = [r for r in DS_ if r["g"] == 0.5 and r["S0"] == 10 and r["capped"] == cap]
    x = np.array([r["D"] for r in z]) * np.exp(jt.uniform(-0.09, 0.09, len(z)))
    a.scatter(x, [r["margin"] for r in z], s=5, color=col, alpha=0.5, lw=0)
a.axhline(0, color=INK, lw=0.8, ls=":")
a.set(xscale="log", xlabel="Demand / host flow", ylabel="Stability margin at fixed price", ylim=(-0.32, 0.16))
a.set_xticks([0.01, 0.1, 1], ["0.01", "0.1", "1"])
a.text(0.04, 0.93, "stable for every rate", transform=a.transAxes, color=BLU, fontsize=7)
a.text(0.99, 0.2, "held by the\ncost cap", transform=a.transAxes, color="#777777", fontsize=7, ha="right")
a.set_yticks([-0.2, 0, 0.1])
letter(a, "F", -0.36)
# sprouts of unequal size: bypass against caliber (run_hetero.py)
HT = [json.loads(x) for x in open(os.path.join(SRC, "hetero.jsonl"))]
hT = np.concatenate([np.array(r["T"]) / ((1 - r["g"]) / 2) for r in HT])
hk = np.concatenate([np.array(r["size"]) / np.median(r["size"]) if r["size"] else [] for r in HT])
hc = np.concatenate([r["cut"] for r in HT]).astype(bool)
ii = np.random.default_rng(7).permutation(len(hT))[:7000]
a = fig.add_subplot(g3[0])
for m, col, lab in ((~hc, BLU, "stays"), (hc, RED, "closes")):
    j = ii[m[ii]]
    a.scatter(hk[j], hT[j], s=2.5, color=col, alpha=0.35, lw=0, rasterized=True, label=lab)
a.axhline(1, color=INK, lw=0.8, ls=":")
a.set(xscale="log", yscale="log", xlim=(1e-3, 1e3), ylim=(0.02, 8),
      xlabel="Caliber / median", ylabel="$T$ / limit before the blockade")
a.set_xticks([1e-2, 1, 1e2])
a.set_yticks([0.1, 1], ["0.1", "1"])
a.minorticks_off()
a.legend(loc="lower right", markerscale=2.5, handletextpad=0.1, borderaxespad=0.1)
letter(a, "G", -0.36)
PB = json.load(open(os.path.join(SRC, "blockade.json")))
a = fig.add_subplot(g3[1])
for r in PB["mc38"]:
    col = {"Control": "#8a8a8a", "DC101": RED}[r["group"]]
    a.plot(r["day"], np.array(r["loops_per_vessel"]) / r["loops_per_vessel"][0], "o-", ms=2.8, lw=1, color=col, alpha=0.8)
a.axhline(1, color=INK, lw=0.7, ls=":")
a.set(xlabel="Days of treatment", ylabel="Loops per vessel / day 0", yscale="log", ylim=(0.25, 6.5), xlim=(-0.15, 4.25))
a.set_yticks([0.3, 1, 3], ["0.3", "1", "3"])
a.minorticks_off()
a.text(0.03, 0.93, "control (7)", transform=a.transAxes, color="#777777", fontsize=7)
a.text(0.03, 0.05, "VEGFR2 antibody (5)", transform=a.transAxes, color=RED, fontsize=7)
a.set_title("MC38, colon", fontsize=8, loc="right")
a.text(0.97, 0.93, "$P$ = %.4f" % PB["mc38_P"], transform=a.transAxes, fontsize=7, ha="right")
letter(a, "H", -0.24)
a = fig.add_subplot(g3[2])
for i, d in enumerate((1, 3, 7, 14)):
    for tr, dx, col in ((0, -0.17, "#8a8a8a"), (1, 0.17, RED)):
        y = [r["loops_per_vessel"] for r in PB["kpl4"] if r["day"] == d and r["treated"] == tr]
        a.scatter(i + dx + np.linspace(-0.06, 0.06, len(y)) if len(y) > 1 else [i + dx], y, s=14, color=col, alpha=0.8, lw=0)
        a.plot([i + dx - 0.11, i + dx + 0.11], [np.median(y)] * 2, color=INK, lw=1.4)
    a.text(i, 0.3505, "$P$ = %s" % PB["kpl4_P"][str(d)], ha="center", fontsize=7)
a.set(xlabel="Days of treatment", ylabel="Loops per vessel", ylim=(0.25, 0.36), xlim=(-0.55, 3.55))
a.set_xticks(range(4), ["1", "3", "7", "14"])
a.set_yticks([0.26, 0.28, 0.30, 0.32, 0.34])
a.set_title("KPL-4, breast", fontsize=8, loc="right")
a.text(0.6, 0.257, "control (18)", color="#777777", fontsize=7, ha="right")
a.text(3.5, 0.257, "VEGF antibody (12)", color=RED, fontsize=7, ha="right")
letter(a, "I", -0.2)
save(fig, "fig4_tumor")

# ---------------------------------------------------------------- 5 measured networks
N = json.load(open(os.path.join(SRC, "real.json")))
WT = json.load(open(os.path.join(SRC, "reanimate.json")))
N.append(dict(name="Whole tumor", T=WT["T"], frac=WT["frac"], below=WT["below"], inloop=WT["inloop"], P=WT["P"],
              null=WT["null"], err={"0.1": WT["err10"]}))
C = ["#1b6ca8", "#5b8e55", "#e0a030", "#8d6cab", "#7f7f7f", "#d1495b", "#8c2f39", "#111111"]
fig = plt.figure(figsize=(7.05, 7.7))
top = fig.add_gridspec(1, 3, left=0.012, right=0.988, bottom=0.68, top=0.965, wspace=0.05)
low = fig.add_gridspec(2, 2, left=0.08, right=0.985, bottom=0.057, top=0.625, wspace=0.36, hspace=0.42)
M = json.load(open(os.path.join(SRC, "maps.json")))
for q, (n, c) in enumerate((("Rat mesentery", "A"), ("Tumor FaDu", "B"))):
    a = fig.add_subplot(top[q], facecolor="#0f1b2a")
    a.set_xticks([])
    a.set_yticks([])
    for z in a.spines.values():
        z.set_visible(False)
    for low_, col, zo in ((False, "#6d93b3", 1), (True, "#ff6f59", 3)):
        S = [(s, d) for v in M[n] if (v["T"] < 0.25) == low_ for s, d in zip(v["xy"], v["d"])]
        s = np.array([z[0] for z in S])
        if n == "Rat mesentery":                         # long axis horizontal
            s = s[:, [1, 0, 2, 4, 3, 5]] * [1, -1, 1, 1, -1, 1]
        if low_:                                             # soft halo around the weak vessels
            a.add_collection(matplotlib.collections.LineCollection(
                s[:, [0, 1, 3, 4]].reshape(-1, 2, 2), colors=col, alpha=0.18, zorder=2, capstyle="round",
                linewidths=[max(0.5, z[1] / 16) + 2.6 for z in S]))
        a.add_collection(matplotlib.collections.LineCollection(
            s[:, [0, 1, 3, 4]].reshape(-1, 2, 2), colors=col, zorder=zo, capstyle="round",
            linewidths=[max(0.4, z[1] / 16) + 0.4 * low_ for z in S]))
    a.autoscale()
    a.set_aspect("equal", adjustable="datalim")
    x0, x1 = a.get_xlim()
    y0, y1 = a.get_ylim()
    L = 1000 if n == "Rat mesentery" else 100
    a.plot([x0, x0 + L], [y0 - 0.02 * (y1 - y0)] * 2, color="white", lw=2, solid_capstyle="butt")
    a.text(x0 + L / 2, y0 - 0.04 * (y1 - y0), "%s $\\mu$m" % ("1000" if L == 1000 else "100"), ha="center", va="top", fontsize=7, color="white")
    a.set_ylim(y0 - 0.12 * (y1 - y0), y1)
    k = sum(v["T"] < 0.25 for v in M[n])
    fig.text((0.012, 0.342)[q], 0.973, c, fontsize=10, fontweight="bold")
    fig.text((0.037, 0.367)[q], 0.9735, n, fontsize=8)
    a.text(0.98, 0.03, "%d vessels with $T$ < 1/4" % k, transform=a.transAxes, ha="right", fontsize=7, color="#ff9a89")
z = np.load(os.path.join(SRC, "reanimate_map.npz"))
a = fig.add_subplot(top[2], facecolor="#0f1b2a")
a.set_xticks([])
a.set_yticks([])
for s in a.spines.values():
    s.set_visible(False)
xyz, cut = z["xyz"] * 0.0105, np.cumsum(z["n"])[:-1]              # mm
mid = np.median(xyz[:, 1])
for low_, col, zo in ((False, "#6d93b3", 1), (True, "#ff6f59", 3)):
    S = [(s[:, [0, 2]], d) for s, d, t in zip(np.split(xyz, cut), z["d"], z["T"])
         if (t < 0.25) == low_ and abs(s[:, 1].mean() - mid) < 0.5]     # central slab of 1 mm
    a.add_collection(matplotlib.collections.LineCollection([s for s, _ in S], colors=col, zorder=zo, alpha=0.95 if low_ else 0.8,
                     linewidths=[0.75 if low_ else max(0.3, d / 32) for _, d in S], rasterized=True))
a.autoscale()
a.set_aspect("equal", adjustable="datalim")
a.set_ylim(-1.35, 10.75)
a.plot([-0.9, 1.1], [-0.35] * 2, color="white", lw=2, solid_capstyle="butt")
a.text(0.1, -0.52, "2 mm", ha="center", va="top", fontsize=7, color="white")
a.text(0.98, 0.03, "%.0f%% of loop vessels with $T$ < 1/4" % (100 * WT["frac"]), transform=a.transAxes, ha="right", fontsize=7, color="#ff9a89")
fig.text(0.672, 0.973, "C", fontsize=10, fontweight="bold")
fig.text(0.697, 0.9735, "Whole tumor", fontsize=8)
ax = np.array([[fig.add_subplot(low[p, q]) for q in range(2)] for p in range(2)])
a = ax[0, 0]
for r, c in zip(N, C):
    T = np.r_[0, np.sort(r["T"])]
    a.step(T, np.arange(len(T)) / (len(T) - 1), color=c, where="post", lw=1.2, label="%s (%d)" % (r["name"].replace("Tumour", "Tumor"), len(T) - 1))
a.axvspan(0, 0.25, color="#d1495b", alpha=0.12, lw=0)
a.set(xlim=(0, 1), ylim=(0, 1.01), xlabel="Loop participation $T$", ylabel="Cumulative fraction of loop vessels")
a.legend(loc="upper left", bbox_to_anchor=(0.0, 1.02), handlelength=1.2, labelspacing=0.25)
letter(a, "D", -0.14)

a = ax[0, 1]
for i, (r, c) in enumerate(zip(N, C)):
    y = len(N) - 1 - i
    lo, _, hi = r["null"]
    a.plot([lo, hi], [y - 0.2] * 2, color="#bbbbbb", lw=5, solid_capstyle="butt", label="Shuffled calibers" if i == 0 else None)
    lo, _, hi = r["err"]["0.1"]
    a.plot([lo, hi], [y + 0.14] * 2, color=c, lw=1.4)
    a.plot(r["frac"], y + 0.14, "o", color=c, ms=5)
    a.text(0.262, y, "%d/%d" % (r["below"], r["inloop"]), va="center", fontsize=7)
    a.text(0.352, y, "%.2f" % r["P"] if r["P"] < 1 else "1", va="center", fontsize=7)
a.text(0.262, 7.75, "Count", fontsize=7)
a.text(0.352, 7.75, "$P$", fontsize=7)
a.set(yticks=range(len(N)), xlim=(-0.005, 0.39), ylim=(-0.6, 8.1), xlabel="Fraction of loop vessels with $T$ < 1/4")
a.set_yticklabels([r["name"].replace("Tumour ", "Tumor\n") for r in N][::-1])
a.set_xticks([0, 0.1, 0.2])
letter(a, "E", -0.3)

a = ax[1, 1]
g = np.linspace(0, 1, 201)
for r, c in zip(N, C):
    T = np.array(r["T"])
    a.plot(g, [(T < (1 - q) / 2).mean() for q in g], color=c, lw=1.2)
a.axvspan(0.32, 0.4025, color="#999999", alpha=0.3, lw=0)
a.axvline(0.5, color=INK, lw=0.8, ls=":")
a.text(0.515, 0.36, "blood volume", fontsize=7)
a.text(0.31, 0.375, "arteries", fontsize=7, ha="right")
a.set(xlim=(0, 1), ylim=(0, 0.4), xlabel="Cost exponent $\\alpha$", ylabel="Loop vessels below the limit")
letter(a, "G", -0.14)

a = ax[1, 0]
for r, c in zip(N, C):
    if "d" not in r:
        continue
    T, d, l = np.array(r["T"]), np.array(r["d"]), np.array(r["l"])
    if r["name"] not in ("Rat mesentery", "Tumour FaDu"):
        continue
    o = T < 0.25
    a.scatter(d[~o], T[~o], s=7, color=c, alpha=0.3, lw=0)
    a.scatter(d[o], T[o], s=9, color=c, alpha=0.95, lw=0, label=r["name"].replace("Tumour", "Tumor"))
    i, w = np.argsort(d), max(21, len(d) // 12)       # running median over diameter
    mv = lambda z: [np.median(z[i][q:q + w]) for q in range(len(d) - w)]
    a.plot(mv(d), mv(T), color=c, lw=1.4)
a.axhspan(0, 0.25, color="#d1495b", alpha=0.12, lw=0)
a.set(xscale="log", ylim=(0, 1.02), xlabel="Vessel diameter ($\\mu$m)", ylabel="Loop participation $T$")
a.set_xticks([3, 5, 10, 20, 50], ["3", "5", "10", "20", "50"])
a.minorticks_off()
a.legend(loc="lower right", handletextpad=0.2)
letter(a, "F", -0.14)
save(fig, "fig5_measured")
