# The full campaign

```bash
python3 src/run_campaign.py --preset full --procs 26 --threads 2 --checks --out results
```

Three presets. Any flag given on the command line wins over the preset, so
`--preset full --sizes 12 16` runs the full campaign at two sizes only.

| preset | sizes | b | λ | O\*/O_max | seeds | jobs |
|---|---|---|---|---|---|---|
| `quick` | 12 | 1.6 | 0, 2 | 0.9 | 1 | 7 |
| `size` | 12, 16, 20, 24 | 1.6 | 0, 2 | 0.9 | 3 | 27 |
| `full` | 12, 16, 20, 24 | 1.0, 1.6, 2.4 | 0, 0.5, 1, 2, 5 | 0.85 to 1.0 | 4 | 108 |

`full` is 48 references and 60 sweep jobs. The references go first and in
parallel with each other; the rest come afterwards.

## Cost

The cost per evaluation of the field grows as O(N³): 2.4 ms at nx = 12, 9 ms at
nx = 16, 30 ms at nx = 20, about 75 ms at nx = 24, on one core. A cell converges
in 10⁴ to 10⁵ steps.

| size | per cell (1 core) | cells in `full` |
|---|---|---|
| nx = 12 | 3 to 5 min | 36 |
| nx = 16 | 15 to 25 min | 24 |
| nx = 20 | 50 to 80 min | 24 |
| nx = 24 | 2 to 4 h | 24 |

With `--procs 26` the critical path is set by the nx = 24 cells: the full
campaign falls between **8 and 14 hours of wall time**. `--preset size`, which is
what really has to be run first, is 2 to 3 hours.

## Memory

The heavy object is the dense E×E Jacobian plus `T`, `S2` and `Ssg`, four
matrices of the same size:

| nx | N | E | memory per job |
|---|---|---|---|
| 12 | 144 | 408 | 5 MB |
| 16 | 256 | 736 | 17 MB |
| 20 | 400 | 1160 | 43 MB |
| 24 | 576 | 1680 | 90 MB |
| 40 | 1600 | 4720 | 710 MB |

With 250 GB there is room for 26 jobs up to nx ≈ 40. Above that, lower `--procs`.

## Which question each family answers

| family | question | reading |
|---|---|---|
| `ref` | does the reciprocal regime behave as the theory says? | `x` against `x_teo`; must give 2 + b to five decimals |
| `size` | does the non-reciprocal signal survive the thermodynamic limit? | `max_im` against `nx`; if it flattens, there is a phenomenon |
| `lam` | what is the driver? | Θ against λ at fixed O\* |
| `ofrac` | does the hypoxic interface matter? | Θ against `perimeter` at fixed λ |
| `reconcile` | how much non-convexity is there? | spread of `D` across starts |
| `cooption` | does it reproduce the glioma caliber? | `st_d_max_um` against 27.2 → 57.6 → 186.2 |

The `size` family is the one that decides whether there is any work here. Run it
first:

```bash
python3 src/run_campaign.py --preset size --procs 26 --threads 2 --out results
```

## Mandatory filtering before any figure

`collect.py` writes the `usable` column, which is 1 only if the row converged
(`trustworthy`) **and** the state is not on the boundary of the hypoxic set
(`hyp_margin > 1e-6`). Away from the fixed point the tangent restriction is not
legitimate and Θ has no content.

```python
import pandas as pd
d = pd.read_csv("results/summary.tsv", sep="\t")
d = d[d.usable == 1]
```

## Resuming

A job whose reference `.npz` already exists is skipped unless `--force` is
given. Each cell saves its own `.npz` and continues from it, so a cell at
nx = 24 that does not fit in the wall time is finished in a second pass with the
same command.
