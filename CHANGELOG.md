# Changelog

## 1.6.1 (2026-12-30)

Revision of the manuscript after an internal review. No simulation was rerun.

- `src/run_review.py`, new, with `tests/test_review.py`. From the stored
  results it gives the two sets of numbers added to the manuscript.
  Unequal sprouts (`hetero.jsonl`): the area under the curve for closure within
  each state is 0.970 for T, 0.952 for caliber and 0.967 for flow (1112 states
  with both outcomes); the pooled values, 0.997, 0.705 and 0.996, mix states
  whose typical conductance differs tenfold between the three exponents. T does
  not predict closure better than caliber in these runs.
  Measured networks: with the in vivo viscosity law the first step of the proof
  gives T >= (1 - alpha_e)/2 with alpha_e = 1 + dlnC'/dlnw per vessel. The limit
  is 0.29 between 4 and 15 micron, and 464 of 3749 loop vessels lie below it
  (12.4 %) against 380 (10.1 %); 17.8 % against 16.2 % in the whole tumour.
- Manuscript: the conditions on a coupled signal are neither necessary nor
  sufficient at one set of rates, and necessary under every set; the paragraph
  on rates after Theorem 1 is removed, since shear alone descends a potential.
  The stability criterion at fixed price is stated as Theorem 2, with its proof
  and the fixed-budget case in two appendices. The identity for the products of
  minors carries theta over both index sets. The abstract is shorter.
- `src/make_figures.py` and `paper/figures/fig4_tumor.pdf`: panels F (stability
  margin for every rate) and G (unequal sprouts) of Fig. 4, which the manuscript
  of 1.6.0 already described and that release did not carry.
- `docs/LITERATURE.md`: one sentence of working notes removed.

## 1.6.0 (2026-12-26)

The open case of the factorisation is closed at fixed price.

- `src/dstable.py`, new. With P = {theta > 0} and Q = {theta < 0}, the matrix
  Gamma A is similar to K - R with K skew (the P-Q coupling) and
  R = diag(-s N_PP s, s N_QQ s). Stability for every positive rate requires
  N_PP <= 0 and N_QQ >= 0, and strict inequalities are sufficient, with the
  Lyapunov function sum z^2 / (Gamma |theta|) for every Gamma. The only
  exception is a null set with kernel vectors of matching sign pattern. The
  three settled cases are special cases.
- The conjecture of 1.5.0 is true off that null set and false on it: the block
  conditions are exactly the P0 family (mixed minors are automatic), and a 3x3
  matrix with every signed minor non-negative and eigenvalues +-i sqrt(2) is
  given. "Diagonal plus PSD" is every symmetric matrix, so the class has no
  extra structure.
- `src/run_dstable.py`, new, with `results/bound/dstable.jsonl`: the criterion
  on the 1008 states of the tumour campaign, regrown from the same seeds (open
  vessels and vessels below the limit match `tumor.jsonl` in all 1008).
  223 states have theta < 0 throughout; 220 are mixed, below the cost cap, and
  satisfy the criterion strictly (6379 of the 6867 vessels below the limit);
  565 are at the cap, where one vessel fails Eq. (14) at the price of the state
  and only the cap holds it (19 of them hold the other 488 vessels).
- Correction: 1.4.0 counted 769 states with theta of one sign. That count read
  theta = -2 where the stored eta/(1-T) was 0/0, which is the dominant bridge of
  the 546 capped states without a vessel below the limit. There theta > 0. The
  count of one-sign states is 223.
- Not closed: fixed budget, where only the sufficient condition of
  `robust_budget.py` is available.

## 1.5.0 (2026-12-26)

A conjecture that would close the open case, and the evidence for it.

- `src/conjecture.py`, new. The open case of the factorisation is a
  Sigma-self-adjoint matrix: Sigma A is symmetric with Sigma a signature. For
  any matrix the P0+ conditions are necessary for D-stability and not
  sufficient. The conjecture is that on this class they are both. Across 20000
  matrices at n = 5, 6 and 7, with N of the model's form and with N an
  arbitrary symmetric matrix, "every signed principal minor non-negative" and
  "stable for every rate vector tried" agreed in every case, with no
  disagreement in either direction; 500 further matrices placed within 5 % of
  failing the conditions were not destabilised by any of 6000 rate vectors.
  This is a search and not a proof.
- The open case is not empty: members of it that survive every rate vector were
  found at n = 5, 6 and 7, so the question is real. For n <= 4 the
  characterisation of D-stability is already in the literature, so the open
  case begins at n = 5.


## 1.4.1 (2026-12-26)

- `src/close_gap.py`, new: classifies a relaxed state into the four cases of the
  factorisation and reports whether the open case is ever occupied by a state
  that survives every adaptation rate. Its docstring says what to dump from
  `run_tumor.py`. This is the measurement the synthetic states cannot give,
  since those are saddles by construction.
- The specialised form of the necessary conditions: with A = diag(c) N, the
  P0+ family reads (-1)^|I| prod_{e in I} sign(c_e) det(N[I,I]) >= 0 for every
  subset I, explicit in the signs of c and the principal minors of N. Checked
  against the direct determinants to 8e-14. Whether they are also sufficient on
  this class is untested: of 389 mixed-sign states examined, all failed the
  conditions and all were unstable, so the premise never held.


## 1.4.0 (2026-12-26)

The Jacobian with a metabolic signal factors, and the factorisation decides when
the signal condition is necessary.

- `src/factor.py`, new. A = diag(d) + diag(c) M exactly, against finite
  differences to 3e-9, with M symmetric positive semidefinite by the Schur
  product theorem. c_e equals the Methods criterion minus two, to 3e-10. Where
  no c_e vanishes, A = diag(c) N with N symmetric, so Gamma A is similar to
  Sigma N' with Sigma = sign(c) and N' a positive-diagonal congruence of N,
  which carries the inertia of N for every Gamma.
- Four cases follow: c of uniform sign closes the gap, with stability equivalent
  to definiteness of N and independent of the rates; c mixed with N definite is
  unstable for every rate; c mixed with N indefinite stays open.
- **The criterion withdrawn in v1.2.0 is reinstated.** Saying that
  symmetrizability "is not what the argument needs" was half wrong: it is not
  needed for sufficiency, and it is exactly what gives necessity.
- In the tumour campaign 769 of 1008 states have c of uniform sign, all c < 0.
  None of the 6867 below-limit vessels lies in one of them, so the closure
  covers the states where there is nothing to decide and the open case is
  exactly the one the manuscript rests on.


## 1.3.0 (2026-12-26)

An audit against the wider literature. Stability under unknown adaptation rates
turns out to be the classical notion of D-stability, which supplies conditions
the bound was not using.

- `src/minors.py`, new: the higher-order necessary conditions. A D-stable matrix
  is a P0+ matrix, so every signed principal minor of `-A` must be non-negative,
  and Eq. (14) is only the order-one case. Order two reads
  `A_ee A_ff - A_ef A_fe >= 0` for every pair. It is binding: of 30 matrices
  that satisfy Eq. (14) in every vessel but fail one order-two condition, all 30
  were destabilised by some rate vector, the largest real part reaching +111.
- Scope of that result, which is narrower than it first looks. Against Eq. (14)
  the minors are the stronger test everywhere: of 774 shear-only states that
  satisfy Eq. (14), 715 fail an order-two condition, correctly, since those
  states are unstable. Against the theory already here they add nothing in the
  shear-only case, where `diag(w)A` is symmetric and the signed minors are
  positive exactly when the second variation is. They are new information only
  with a flow-coupled signal, and whether they bite there is untested: Eq. (14)
  failed somewhere in all 1200 states built for the check, so the premise was
  never met. Settling it needs a relaxation that keeps the incidence matrix.
- `docs/THEORY.md`: a subsection "The conditions the bound does not use", with
  the attribution of the v1.2.0 Lyapunov function to the classical diagonal
  stability criterion and of the open gap to the known one between diagonal
  stability and D-stability.
- `tests/test_bound.py`: three more checks. 18 in 0.4 s.
- Attributions corrected against the original papers, two of which were wrong
  when drawn from secondary sources. The sufficient condition is Proposition 1
  of Cross (1978), who names it Volterra-Lyapunov stability; Arrow and McManus
  (1958) prove the case D = I and the invariance of D-stability under diagonal
  similarity, which together give it. Carlson, Datta and Johnson (1982) do not
  show that D-stability fails to imply the Lyapunov condition in general, so
  that observation is ours and is reported as numerical.
- The shear-only case now closes by citation rather than by observation. With
  no signal `diag(w)A` is symmetric, so A is diagonally similar to a symmetric
  matrix (Arrow and McManus, Theorem 2), and there stability, D-stability and
  the Lyapunov condition coincide (Cross, Theorem 2). No gap at all without a
  flow-coupled signal.
- `docs/THEORY.md`: a section listing the matrix-theory results used, with the
  theorem numbers.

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
