# noria

Non-reciprocal vascular remodeling on flow networks under a budget.
Shear adaptation coupled to a second sensory channel through the tissue, an
invariant non-integrability criterion and a passivity certificate.
All the code is in `src/`; the theory notes and the audits are in `docs/`.

*Noria*: a hydraulic machine of continuous circulation.


## Paper: which vessels shear can hold

    python3 src/run_bound.py --procs 50 --reps 48 --out results/bound     # simulations, resumable
    python3 src/run_real.py --data ~/data --out results/bound/real.json   # measured networks
    python3 src/run_pre_states.py ../cost-convexity results/bound/pre_states.json      # optima from PRE
    python3 src/run_fate.py --repo ../vascular-shear-setpoint --reps 4 --out results/bound/fate.json
    python3 src/run_removal.py results/bound/removal.json
    python3 src/run_map.py ~/data results/bound/maps.json              # coordinates for the maps
    python3 src/check_proof.py                                         # check of the proof
    python3 src/run_tumor.py --procs 50 --reps 12 --out results/bound/tumor.jsonl     # tumor angiogenesis and blockade
    python3 src/run_collapse.py results/bound/collapse.json results/bound/tumor_snap.json
    python3 src/run_reanimate.py ~/data/osf_zh9eu/spatialGraph_RIN.am results/bound/reanimate.json results/bound/reanimate_map.npz
    python3 src/run_diam.py results/bound/real.json results/bound/reanimate.json results/bound/diam.json
    python3 src/run_blockade.py --data ~/data/TDA-Tumour-Vasculature --out results/bound/blockade.json  # MC38 and KPL-4
    python3 src/bypass_test.py network.csv --alpha 0.5                   # test for any network
    python -m pytest tests -q                                           # fast checks
    python3 src/run_snap.py results/bound/snaps.json                     # networks of Fig. 2D
    python3 src/make_figures.py results/bound paper/figures

On 2 cores with 12 replicates the simulations took 10 minutes. `relax.c` compiles
by itself with gcc; without gcc the Python version is used, which gives the same
result and is slower. The measured networks are cloned from github.com/secomb
(paths in `run_real.py`); the whole tumor is spatialGraph_RIN.am from
doi.org/10.17605/OSF.IO/ZH9EU. The theorem is in `docs/FORMALISM.md` §26 and the
manuscript is in `paper/`.

## Install

```
python3 -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt
```

## Quick check

```
python3 src/run_experiment.py ref  --nx 12 --b 1.6 --max-steps 20000 --out /tmp/smoke
python3 src/run_experiment.py cell --nx 12 --b 1.6 --lam 2 --max-steps 20000 --out /tmp/smoke
python3 src/collect.py --out /tmp/smoke
```

`ref` writes the healthy reference state that everything else reads. Always run
it first for each `(nx, b, domain-seed)`.

## Full campaign

```
python3 src/run_campaign.py --preset size --procs 26 --threads 2 --out results
python3 src/run_campaign.py --preset full --procs 26 --threads 2 --checks --out results
```

Three presets: `quick` (7 jobs, smoke test), `size` (27, scaling with size, 2 to
3 h) and `full` (108, the whole campaign, 8 to 14 h of wall time with 26
workers). Any explicit flag wins over the preset. Cost, memory by size and which
question each family answers are in `docs/CAMPAIGN.md`.

`run_campaign.py` launches each experiment as an independent subprocess with
`--procs` workers. The `ref` jobs go first (they write the reference the others
read); the rest run in parallel afterwards. `collect.py` is called at the end and
writes `results/summary.tsv`, where `D_ratio` is each network's dissipation
relative to the healthy state of the same `(nx, b, seed)` and `usable` marks the
rows that can really be used.

Useful flags (`--help` lists them all):

```
--sizes 12 16 20 24          lattice sizes (side nx; minimum 12)
--b 1.6                      cost exponents; gamma = b/2
--lams 0 0.5 1 2 5           ABSOLUTE morphogenic gain
--lam 2                      lambda of the operating point
--o-fracs 0.85 0.9 0.95 1.0  PHYSICAL oxygen threshold, O*/O_max of the healthy state
--domain-seeds 0 1 2         no effect if every node is a sink
--ld-rel 0.20 --lm-rel 0.15  diffusion lengths / side of the domain
--max-steps 200000           budget of steps per relaxation
--open-boundary              open lattice (default: transversely periodic)
--skip ref cooption          leave families of experiments out
--checks                     run the verification suite at the end
--dry-run                    print the list of jobs
```

### Thread pinning, which is what decides the scaling

numpy/OpenBLAS fixes its number of threads **on import**, so the only reliable
way to control it per job is to start each one with its own environment;
`run_campaign.py` does that. Rule of thumb:

```
procs * threads  ~  number of PHYSICAL CORES
```

On 53 cores / 104 threads, `--procs 26 --threads 2`. The work is dense BLAS and
hyperthreading does not help. Without this, 26 jobs open 104 threads each and the
sweep takes longer than running in series.

**Memory.** The heavy object is the dense E×E Jacobian plus three matrices of the
same size. At nx = 12 that is about 5 MB per job; at nx = 24, about 90 MB; at
nx = 40, about 740 MB. With 250 GB there is room for 26 jobs up to nx ≈ 40; above
that, lower `--procs`.

**Cost.** One evaluation of the field costs O(N³): 2.4 ms at nx = 12, 9 ms at
nx = 16, 30 ms at nx = 20 on one core. A cell converges in 10⁴ to 10⁵ steps.

## Single experiments

```
python3 src/run_experiment.py <exp> --nx NX --b B [--lam L] [--O-frac F] [--out DIR] ...
```

`<exp>` is one of `ref`, `cell`, `size`, `lam`, `ofrac`, `reconcile`,
`cooption`. Each run adds a row to `DIR/<exp>.tsv` and saves the state of the
network as `.npz`, so that a large cell can be resumed over several short
sessions if the wall time does not allow it in one.

| exp | what it does |
|---|---|
| `ref` | healthy reference state (λ = 0). First, always |
| `cell` | a fixed point with λ > 0: the basic experiment |
| `size` | the same cell at several `nx`: scaling with size |
| `lam` | sweep of λ at fixed O\*; separates the driver from the effect |
| `ofrac` | sweep of the physical oxygen threshold at fixed λ |
| `reconcile` | dynamics against a static optimizer (protocol of paper B) |
| `cooption` | cooption of host vessels by stages |
| `grow` | angiogenesis: relax, sprout, relax; measures the **turnover** |
| `tumor` | angiogenic viability window in tumor consumption (§25) |

**The tumor has two knobs, not one.** `--cons-amps` multiplies the **oxygen
consumption** of the tumor disk and `--dem-amp` its **perfusion draw**. They do
opposite things to the angiogenic signal: since the oxygen source is proportional
to the flow, raising the draw alone switches hypoxia off and what is left is a
hydraulic short circuit. A tumor is both things at once (`docs/FORMALISM.md`
§25.2).

**Collective sprouting.** `--sprout-by path` opens a **whole anastomosis**
instead of single edges: `path_candidates` looks for routes of dead edges with
two disjoint branches from a hypoxic node, and `sprout_path` keeps the one the
adaptation field rewards most. It is an oracle, not biology, and it is declared
as such: it serves to separate "the model admits no sprouts" from "the signal
cannot find them" (§25.1).

**Finite-element tissue.** `--tissue fem` replaces the graph Laplacian with P1
and a consistent mass matrix on the triangles of the lattice
(`src/fem_tissue.py`). Measured against the exact Green function, the error in
the diffusion length falls from about 65 % to about 14 % and **stops drifting
with size**, which was the defect that contaminated the `size` sweep
(`docs/FORMALISM.md` §23). The analytic Jacobian is still exact to 1.5·10⁻⁷. The
default is still `graph`, so as not to invalidate the series already run.

### Conventions the code enforces

* **λ in absolute terms**, not in multiples of λ_eq: λ_eq varies by a factor of
  17 with O\*, which is the control variable, and normalizing it confuses the
  experiment (`docs/FORMALISM.md` §17).
* **O\* is a physical threshold** and the hypoxic fraction is an output (§16.1).
* **Diffusion is given as a fraction of the side of the domain** and recomputed
  at each size; with D fixed, a size sweep changes the physics (§16.2).
* **Periodic boundary in the transverse direction** by default: it leaves only an
  arterial inlet and an outlet, which is what a slice of perfused tissue has
  (§16.6).
* **Θ is reported only at converged fixed points.** Every row carries `kkt` and
  `trustworthy`; `collect.py` adds `usable`. Away from the fixed point the
  tangent restriction is not legitimate (§2).

## Verification suite

```
python3 src/run_checks.py --out results          # all of them
python3 src/run_checks.py --list                 # what each one does
python3 src/run_checks.py --only C3 C7 C11       # a subset
python3 src/run_campaign.py --procs 26 --checks  # campaign and then checks
```

It writes `results/checks.tsv` with one row per check: the measured quantity, the
value the theory requires, the deviation, the tolerance and a pass flag. The exit
code is 1 if any of them fails, so it works as a gate.

```
C1  Thomson's principle: dD/dk_e = -l_e <Q_e^2>/k_e^2
C2  the budget is conserved IDENTICALLY in k: grad(V).f = 0
C3  derived identity grad(V)^T J + l g''(k) f = 0
C4  lambda = 0 is gradient flow ON the manifold
C5  tree gate: T = I, dQ/dk = 0, real spectrum
C6  continuity of the conducted channel as rho -> 0
C7  analytic Jacobian against finite differences, 7 combinations
C8  Theta invariant under diagonal similarity; Omega is not
C9  Murray's law and x = 2 + b in the reciprocal regime
C10 J is AFFINE in lambda (the passivity criterion assumes it)
C11 S' symmetrizable with a single demand and NOT with a fluctuating demand
C12 the tissue operators commute => W symmetric
C13 refining the STEP lowers the residual; more steps do not
C14 geometry: boundary fraction and scaling of the diffusion
C15 P1 FEM: exact patch test and diffusion length against the continuum
```

C8, C11, C13 and C14 report as well as verify. C13 measures the residual floor
set by the explicit integrator, which is the systematic uncertainty of every Θ.
C14 reports the boundary fraction: below nx = 12 the boundary dominates the
domain and invalidates any measure of an internal interface.

## Outputs

```
results/<exp>.tsv        one row per run
results/*.npz            conductances and live edges of each network
results/summary.tsv      everything together, rebased (collect.py)
results/checks.tsv       one row per verification (run_checks.py)
results/logs/            output of each subprocess of the campaign
```

## State of the work

Worth reading before using any number.

**Proved and verified:** the analytic Jacobian of the whole chain
κ → Q → O₂ → hypoxia → morphogen → κ; the tree lemma (T = I ⇒ ∂Q/∂κ ≡ 0); the
identical conservation of the budget and its corollary; that λ = 0 is gradient
flow on the manifold; Murray and x = 2 + b with a homogeneous cost; the
invariance of Θ against Ω; the commutation of the tissue operators; the affinity
of J in λ.

**Refuted within this work itself:** the topological gate (b₁ > 0 is not
necessary); the fluctuating-demand hypothesis; Λ = I ⇒ real spectrum; and the
perimeter of the hypoxic interface as the cause of Θ, which turns out to
anticorrelate with it in both directions of the sweep.

**Open:** whether the non-reciprocal signal survives the thermodynamic limit
(max|Im| flattens between nx = 16 and 20, but those are three points); and
perpetual remodeling.

> **Correction (23 Dec 2026).** The window and the comparison between single and
> collective sprouting described below depended on a fixed seeding caliber and on
> a frozen network. They are not general results: see the note at the start of
> §25 of the formalism.

**Angiogenesis does take, within a window.** With single edges the turnover is
zero under all four selection rules and every caliber tried, because
**Spearman(morphogen, f) = −0.805, P = 3.3·10⁻⁹**: the signal points where the
sprout does not survive (§24). Opening a whole anastomosis instead of single
edges reduces the deficit from a factor of a thousand to 8 %, and adding tumor
**consumption** closes it: the sprout is viable between 1.5 and 5 times the
healthy consumption, and stops being viable above that. What pays for it is the
morphogen, not the shear, which is constant across the whole range.

The window closes from above because the budget is hard: λm enters the push of
every edge and μ, the price of the budget, renormalizes it, so that a **global**
rise of the morphogen cancels itself. What opens a vessel is the **local excess**
of signal over the network mean, and that excess falls from 2.71 to 1.24 when the
whole domain is made hypoxic. Prediction: a strongly hypoxic tumor core
vascularizes worse per unit of VEGF than a moderately hypoxic rim, at fixed
endothelial mass.

With the correct protocol (adapt the network to the tumor first, sprout
afterwards) the two edges seeded at 0.2 × the median survive and end at 2.70 and
1.31 × the median. Seeding at the same time as the tumor is switched on kills
them, even though the field is positive at the seeding. Figure:
`results/noria_angiogenesis_window.png`.

This is a demonstration that the mechanism exists, not a result: n = 1 seed, one
lattice, one operating point, graph tissue, and kkt between 1.3·10⁻⁵ and
1.7·10⁻⁵, above the confidence threshold. Still missing are seed replicates, the
window under FEM and against size, and a growth rule that a vessel could execute
in place of the oracle (`docs/FORMALISM.md` §25).

Full detail, with the three audits and what has to be retracted from the draft,
is in `docs/FORMALISM.md`. The framing in the literature of free boundaries,
non-collocated control and projected systems is in `docs/MODEL.md`. The
bibliographic review and the routes to generalization are in
`docs/LITERATURE.md`.
