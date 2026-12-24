# Changelog

## 1.0.0 (2026-12-24)

First public release, the one cited in the manuscript.

- `src/bound.py`: loop participation, relaxation of the adaptation law and the second
  variation used in the proof.
- `src/bypass_test.py`: applies the test to any list of vessels, from a csv or from a
  network.dat file of T. W. Secomb.
- `src/run_bound.py`: the campaigns behind Figs. 2 and 3.
- `src/run_tumor.py`, `src/run_collapse.py`: tumor angiogenesis and blockade of the signal.
- `src/run_blockade.py`: loops per vessel in the MC38 and KPL-4 tumors.
- `src/run_real.py`, `src/run_reanimate.py`, `src/run_diam.py`: the eight measured networks.
- `src/make_figures.py`: every figure of the paper.
- `results/bound/`: the raw output of every simulation reported in the paper.
- `docs/FORMALISMO.md`: the derivations, their checks and the open points.
