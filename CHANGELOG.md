# Changelog

## 1.0.2 (2026-12-25)

The documentation now describes the model of the manuscript.

- `docs/THEORY.md`, new: the bypass limit. The model, loop participation and its
  Foster check, the bound at fixed price and at fixed budget with its proof, the
  corollary on how many loops a network can keep, the condition a local signal
  must meet to hold a vessel below the limit, the two regimes of the metabolic
  signal of Pries, Secomb and Gaehtgens, what each program computes, what the
  checks give, the open points and the 1998 precedent.
- `docs/FORMALISMO.md` and its translation `docs/FORMALISM.md` removed from the
  repository. It was the working notebook of the exploratory model, kept by the
  author locally.
- `README.md` rewritten around the manuscript. The exploratory model keeps a
  section of its own, pointing to `docs/MODEL.md`, `docs/LITERATURE.md` and
  `docs/CAMPAIGN.md`.

No code changes.

## 1.0.1 (2026-12-24)

The whole repository is now in English.

- `README.md` and the four documents of `docs/` translated. The files are now
  `FORMALISM.md`, `MODEL.md`, `CAMPAIGN.md` and `LITERATURE.md`, and the cross
  references follow.
- Comments and docstrings of every program in `src/` and of `tests/`
  translated. No numerical behaviour changes.
- Four internal names changed with them: the phases reported by
  `solve_to_rest` are now `support` and `refine`; `murray_exponent` returns
  `homogeneous` instead of `homogeneo`; the labels of checks C11 and A9 are now
  `single` and `one realization`. Nothing in `results/` depends on them.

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
- `docs/FORMALISM.md`: the derivations, their checks and the open points.
