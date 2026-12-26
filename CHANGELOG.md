# Changelog

## 1.2.0 (2026-12-26)

Stability read as a property of the state and not of the adaptation rates. The
bound itself is unchanged; what changes is in what sense it is necessary.

- `src/robust_budget.py`, new: the same question as `robust.py`, at fixed budget.
  The multiplier that holds the cost must be weighted by the same rates, so the
  fixed-price argument does not carry over. What does: a closed form for the
  Jacobian, `J = diag(G)(I - p q^T/q.p) A` with `q = v*G`; a Lyapunov function
  `V = z^T diag(w) G^-1 z / 2` whose derivative on the budget tangent space is
  `z^T S z` for every positive diagonal rate, with no symmetry and no potential
  needed; and, from the two-vessel limit, one necessary condition per pair of
  vessels in place of one per vessel.
- The criterion `[phi/(1-phi)] eta/(1-T) < 2` of 1.1.0 is withdrawn. It asked for
  symmetrizability, which the Lyapunov argument shows is not what is needed. The
  counterexample of `counterexample.py` is unchanged but reads differently: its
  offending vessel has Jacobian diagonal +4.399 and the largest eigenvalue tends
  to +4.397 as the other rates vanish, so the state is stable only for a tuned
  set of rates, which is what the signal condition flags.
- `docs/THEORY.md`: a subsection "Stability that does not depend on the
  adaptation rates" with both halves, and two open points. The sharp
  rate-independent condition at fixed budget is not known: the pairwise
  conditions are necessary and `S` negative definite on the tangent space is
  sufficient, and neither implies the other.
- `tests/test_bound.py`: four more checks, for the closed form, the
  rate-independence of the pairwise sign, the Lyapunov identity and the
  fixed-budget bound as `H` on one direction. 15 checks in 0.4 s.

## 1.1.0 (2026-12-26)

Answers to a review of the manuscript. The bound itself is unchanged.

- `src/counterexample.py`, new: a four-vessel network with a stable state that
  violates the signal condition of Eqs. (14) and (15). Those conditions come
  from a second variation, which decides stability only where the field descends
  a potential; the metabolic signal depends on the flow and couples the vessels.
  The same state is unstable under the bare field, so with such a signal
  stability is not a property of the state alone.
- `src/run_hetero.py` and `results/bound/hetero.jsonl`, new: the tumor campaign
  with sprouts seeded at unequal calibers, which separates the limit from the
  caliber and from the flow. 3024 states and 171,355 vessels.
- `tests/test_bound.py`: a ninth check that pins the counterexample.
- `docs/THEORY.md`: both results, and the criterion under which the signal
  condition is still necessary.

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
