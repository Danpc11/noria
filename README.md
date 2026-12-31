# noria

A stability bound for adapting vascular networks, and its application to tumor
angiogenesis.

A vessel survives shear adaptation only if it carries a minimum share of the
current through its own ends. That share is T_e = C_e R_eff,e, the loop
participation, which is computable from the anatomy alone, and the bound is
T_e ≥ (1−α)/2 with α the exponent of the metabolic cost. The theory is in
`docs/THEORY.md` and the manuscript is in `paper/`.

*Noria*: a hydraulic machine of continuous circulation.

## Install

```
python3 -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt
python -m pytest tests -q
```

## Test any network

```
python3 src/bypass_test.py network.csv --alpha 0.5
```

The csv needs the columns `from,to,diameter,length`; a `network.dat` file in the
format of T. W. Secomb works too. It returns T, ρ and whether each vessel is
below the limit.

## Reproduce the manuscript

```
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
python3 src/run_snap.py results/bound/snaps.json                     # networks of Fig. 2D
python3 src/run_hetero.py --procs 50 --reps 24 --out results/bound/hetero.jsonl   # sprouts of unequal size
python3 src/run_review.py                                            # within-state AUCs and the limit with in vivo viscosity
python3 src/counterexample.py                                        # the signal condition is not necessary
python3 src/robust.py                                                # the margin is the Jacobian diagonal, at fixed price
python3 src/robust_budget.py                                         # the same question at fixed budget
python3 src/minors.py                                                # the higher-order necessary conditions
python3 src/factor.py                                                # the factorisation and the four cases
python3 src/close_gap.py                                             # classify relaxed states (needs a dump from run_tumor.py)
python3 src/conjecture.py                                            # evidence for the conjecture that closes the open case
python3 src/make_figures.py results/bound paper/figures
```

On 2 cores with 12 replicates the simulations took 10 minutes. `relax.c` compiles
by itself with gcc; without gcc the Python version is used, which gives the same
result and is slower.

`results/bound/` holds the raw output of every simulation reported in the
manuscript, so the figures can be rebuilt without rerunning the campaigns.

## Data

The measured networks are cloned from github.com/secomb (the paths are in
`run_real.py`). The whole tumor is `spatialGraph_RIN.am` from the REANIMATE
dataset, doi.org/10.17605/OSF.IO/ZH9EU. The treated tumors are the
TDA-Tumour-Vasculature dataset.

## The exploratory model

`src/` also contains the earlier exploratory model this project grew out of:
shear adaptation coupled to a second sensory channel through the tissue, with an
invariant non-integrability criterion and a passivity certificate. It is not part
of the manuscript. Its entry points are `run_experiment.py`, `run_campaign.py`
and `run_checks.py`, and it is documented in `docs/MODEL.md`,
`docs/LITERATURE.md` and `docs/CAMPAIGN.md`.

```
python3 src/run_experiment.py ref  --nx 12 --b 1.6 --out /tmp/smoke
python3 src/run_experiment.py cell --nx 12 --b 1.6 --lam 2 --out /tmp/smoke
python3 src/run_checks.py --list
```

`ref` writes the healthy reference state that everything else reads. Always run
it first for each `(nx, b, domain-seed)`. `run_campaign.py` launches the full
sweep as independent subprocesses; `docs/CAMPAIGN.md` gives its cost, its memory
by size and which question each family answers.

Comments in that part of the code cite sections of `FORMALISM.md`, the working
notebook of the exploratory model. It is not distributed with this repository.

Two conventions that code enforces and that are worth knowing before reading any
of its numbers: the order parameter Θ is reported only at converged fixed points,
so every row carries `kkt` and `trustworthy` and `collect.py` adds `usable`; and
rows with `usable = 0` must not enter any figure, because away from the fixed
point the tangent restriction is not legitimate.

## Outputs

```
results/bound/           the data behind the manuscript
results/<exp>.tsv        one row per run of the exploratory model
results/summary.tsv      everything together, rebased (collect.py)
results/checks.tsv       one row per verification (run_checks.py)
```
