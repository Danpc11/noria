# The bypass limit: theory and what the code checks

Companion to the manuscript *A bypass limit on vessel survival in tumor
angiogenesis*. It states the model, the bound and its corollaries, says which
program computes each number, and lists what is proved and what is only checked.

Notation follows the manuscript: α for the cost exponent, w for the vessel
weight. In the earlier papers of this group the same exponent appears as
γ = b/2.

---

## 1. The model

A network of N nodes and E vessels carries a flow fixed by Kirchhoff's laws. The
vessel e has weight w_e, length ℓ_e and conductance C_e = w_e/ℓ_e. Each vessel
adapts to the shear it feels, against the metabolic price of its own size:

    ẇ_e = Γ_e [ ⟨Δ_e²⟩ − λ α c_e w_e^(α−1) ]

with Δ_e the shear, ⟨·⟩ the average over the loads, and the cost

    C = Σ_e c_e w_e^α,    α = b/2,    0 < α < 1.

The exponent is concave in the physiological range: α = 1/2 for a cost
proportional to the volume, α = 0.37 for arteries, α = 0.25 for a cost
proportional to the surface. λ is the price of the budget, fixed when the budget
is, and given when the price is.

The bound holds for any rule that lowers D + λC, or D at fixed budget, so it is
not a property of this particular dynamics. That includes a coupled mobility, as
long as its symmetric part is positive definite, and it does not depend on the
coefficients c_e: it holds for c_e = ℓ^(3b/2), for the length-extensive cost and
for c_e = 1. Nor does it change if each vessel has a shear target of its own, at
fixed price.

## 2. Loop participation

The quantity that decides everything is

    T_e = C_e R_eff,e

with R_eff,e the effective resistance between the two ends of e **in the whole
network**, the vessel itself included. Equivalently T_e = 1/(1 + ρ_e), with ρ_e
the ratio of the vessel's own resistance to that of everything else joining its
two ends. T = 1 means there is no bypass and every drop of flow must cross the
vessel. T → 0 means the bypass is so good that closing the vessel costs the
network almost nothing.

T is a purely anatomical quantity: it is computed from lengths and diameters,
with no load and no parameter. In graph theory it is the leverage score, also
called spanning edge centrality.

Foster's theorem gives Σ_e T_e = N − 1 in any connected network, which is the
check `run_reanimate.py` runs on measured data before reporting anything.

## 3. The bound

For 0 < α < 1, in every stable state and under any load:

| | |
|---|---|
| fixed price | T_e ≥ (1−α)/2 |
| fixed budget | T_e ≥ (1−α)/2 + (1+α) s_e/2 |

with s_e the share of the budget held by e. In terms of ρ the first reads
ρ_e ≤ (1+α)/(1−α), which is 1.67 for a surface cost, 2.17 for arteries, 3 for a
volume cost, and tends to 1 as α → 0.

**Proof.** In x = ln w the second variation of the objective is

    H(z) = 2 zᵀMz − (1−α) Σ_e p_e z_e²

with p_e the power dissipated in e, M_ee = p_e T_e and M·1 = p. Taking z = 1_e
gives the fixed-price bound. Taking z = 1_e − s_e·1, which satisfies Σ p z = 0
and so respects the budget, gives the fixed-budget one. The load enters only
through p_e and cancels.

`check_proof.py` compares those second derivatives against finite differences,
for the flow and for the pressure formulation, and the error stays below 1e-8.

### What "stable" means

Stable means that the state attracts every nearby state, from which it follows
that it is a local minimum. A vessel below the bound makes **the network**
unstable; it is not always that vessel that closes. The bound is a necessary
condition, not a sufficient one, and it assumes a steady state.

Equation (1) also carries an adaptation rate per vessel that nothing fixes, so
"stable" can mean stable for the rates used in a simulation or stable for every
positive rate. The two differ, and the second is the one the bound should assert.
At fixed price the bound is necessary in that stronger sense; at fixed budget it
follows from a sufficient condition and is not known to be necessary. The
subsection "Stability that does not depend on the adaptation rates" in section 5
gives both, with `robust.py` and `robust_budget.py`.

With prescribed pressures the fixed-price bound holds with the fixed-pressure
nodes set to zero: that resistance is never larger, so T < (1−α)/2 violates it
too. A vessel made of segments in series counts as one vessel only if there is no
load at its interior nodes.

## 4. Corollary: how many loops a network can keep

Summing the bound over the vessels and using Foster's theorem:

    E − N + 1 ≤ (N − 2)(1+α)/(1−α)

A network under shear adaptation cannot keep more loops than that, whatever its
geometry. It is the first bound on vascular redundancy that needs no parameter
beyond the cost exponent.

## 5. Vessels a signal can hold below the limit

A local signal S_e(w_e) adds a push of its own. With η = −dlnS/dlnw and
φ = S/(G+S), where G is the shear term, the stability condition becomes

    2T(1−φ) + ηφ ≥ 1−α

A vessel below the geometric bound therefore needs **η > 1−α**, whatever the
intensity of the signal. The signal can keep a vessel alive only if it grows
fast enough as the vessel shrinks; a strong but flat signal cannot.

At fixed budget the exact condition carries a correction of order s_e; the
Methods of the manuscript give it.

### It is sufficient, not necessary, once the signal couples the vessels

Both conditions come from a second variation, and a second variation decides
stability only where the field descends a potential. That holds when S_e is a
function of w_e alone. It does not hold for the metabolic signal of the next
section, which depends on Q_e and therefore on every weight.

`counterexample.py` is a network of four nodes and four vessels at alpha = 1/2
with a stationary state in which one vessel has T = 0.113 and eta = 0.463, so the
condition fails by 0.039, and which is stable under the mobility used in the
campaigns: four real negative eigenvalues, the largest -0.0136, and perturbations
of up to 5 % in ln w return to it.

Worse for the notion of stability itself: the same state is **unstable** under
the bare difference between drive and price, the asymmetry of its Jacobian is
1.08 and no positive diagonal symmetrizes it, and 1379 of 2000 random positive
mobilities make it unstable. With a flow-coupled signal, whether a state is
stable is not a property of the anatomy.

Necessity does survive under a condition that can be checked on any state. At
fixed price the second variation is symmetrizable, and the argument goes through,
when

    [phi_e/(1 - phi_e)] * eta_e/(1 - T_e) < 2

in every vessel. In the tumor campaign that holds for 1475 of the 6867 vessels
below the limit, so for the other 5392 the fact that they all satisfy
eta > 1 - alpha is an observation and not an identity.

That criterion was withdrawn in v1.2.0, on the ground that symmetrizability is
not what the argument needs. **That was half wrong, and v1.4.0 reinstates it
with a proof.** It is not needed for the Lyapunov sufficiency, which is what
v1.2.0 established; it is exactly what makes the condition necessary. See "The
factorisation that decides it" below.

### Stability that does not depend on the adaptation rates

Equation (1) carries a rate Gamma_e per vessel that nothing fixes. A state whose
stability depends on those rates is stable only for a tuned endothelium, which is
not what the bound is meant to assert. Asking for stability under *every* positive
diagonal rate removes the ambiguity, and both halves of the bound survive it,
by different arguments.

**Fixed price** (`robust.py`). In x = ln w the diagonal of the Jacobian is, exactly
and for any signal,

    df_e/dx_e = -(<Delta_e^2> + S_e) [ 2T(1-phi) + eta*phi - (1-alpha) ]

so the margin of the signal condition *is* the diagonal entry, up to a positive
factor. Checked on 400 vessels of 40 networks: worst relative error 4.7e-9, signs
agree 400 of 400. If a state is stable for every positive Gamma then every
diagonal entry is negative, so the condition is necessary: take Gamma_e = 1 and
epsilon elsewhere, and as epsilon goes to zero the spectrum tends to that diagonal
entry together with n-1 zeros. The counterexample above has diagonal +4.399 and its
largest eigenvalue tends to +4.397 in that limit, so it is not a counterexample to
the rate-independent reading; it is a state that is stable only for the particular
mobility used in the campaigns.

**Fixed budget** (`robust_budget.py`). Here the multiplier that holds the budget
must be weighted by the same rates, so the rates and the multiplier are not
independent and the limit above degenerates: slow every vessel but one and the
budget pins that one too. Linearising gives the closed form

    J_Gamma = diag(Gamma) ( I - p q^T / q.p ) A,   q = v .* Gamma,

with v_e = w_e dV/dw_e, A the fixed-price Jacobian and no Gamma anywhere in A
(checked against finite differences of the field itself, with mu recomputed from
the rates at every evaluation, worst relative error 3.1e-9 over 240 cases).
Write w = v/p, M = diag(w) A and S = (M + M^T)/2. Two things follow.

*Sufficiency.* V(z) = (1/2) z^T diag(w) Gamma^-1 z is positive definite for every
positive Gamma, and on the budget tangent space {v.z = 0}

    dV/dt = z^T diag(w) A z - (z^T diag(w) p)(q^T A z)/(q.p) = z^T S z

because diag(w) p = v and z^T v = 0 kills the projector term. So **S negative
definite on the tangent space is sufficient for stability under every positive
diagonal rate, and no potential is required**: symmetry of diag(w)A is never used.
Checked on 600 random cases, worst relative error 7.9e-13, and on 16 constructed
cases with the antisymmetric part up to eight times the symmetric one, none of
which any of 4000 rates destabilised.

For the shear-only field this is the second variation itself: A = (1-alpha) diag(p)
- 2M is symmetric and H(z) = -z^T S z, so H >= 0 on the tangent space is exactly
the sufficient condition. The manuscript's test direction z = 1_e - s_e*1 lies in
that space and H on it reproduces p_e[2T_e - (1-alpha) - (1+alpha) s_e] to 4.7e-15
over eight networks and three values of alpha.

*Necessity, in the weaker pairwise form.* Slow every vessel but two, e and f. The
budget leaves exactly one direction of motion,

    u_ef = 1_e/v_e - 1_f/v_f,

which does not depend on the rates, so neither does the sign of the growth rate
along it:

    lam_ef = v_e v_f [ p_f (A u)_e - p_e (A u)_f ] / (v_e p_e + v_f p_f),

whose sign is that of u^T S u. Confirmed in 589 of 589 pairs, with no pair changing
sign across four choices of the rates on the pair. So at fixed budget the
per-vessel condition of fixed price becomes **one condition per pair**: with the
budget fixed a vessel cannot grow alone, it has to take material from another one.

### The conditions the bound does not use

At fixed price the Jacobian is diag(Gamma) A with A free of the rates, so
stability under every positive rate is exactly *D-stability* of A, a notion
studied since the 1950s. Three things follow from that literature.

The Lyapunov function above is a classical sufficient condition. Its direct
statement is Proposition 1 of Cross (1978): if some D > 0 makes A D + D A^T
negative definite then A is D-stable. Cross calls that Volterra-Lyapunov
stability. Arrow and McManus (1958) prove the case D = I, that negative
quasi-definite matrices are D-stable, and that D-stability survives diagonal
similarity; the two together give the general condition. The construction here
is that condition with D = diag(w) Gamma^-1.

Half of the gap below is known and half is ours. Cross's Proposition 1 gives
the sufficiency. For the other direction, Carlson, Datta and Johnson (1982)
state that P0+ is necessary for D-stability, that a diagonal solution of the
Lyapunov equation is sufficient, and that the three coincide for tridiagonal
matrices; they do not show that D-stability fails to imply the Lyapunov
condition in general. So the 34 of 300 states are a numerical observation here,
not a cited theorem. What is citable is that a complete characterisation of
D-stability is known only up to order four, so the gap will not close by trying
harder.

**The shear-only case closes by citation.** Theorem 2 of Cross gives that for
normal matrices the three stability types are all equivalent to stability, and
that a symmetric matrix is stable exactly when it lies in P. Theorem 2 of Arrow
and McManus gives that C is D-stable if and only if E C E^-1 is, for diagonal E.
Without a signal diag(w)A is symmetric, so A = diag(1/w) S and, with
E = diag(sqrt(w)), E A E^-1 = diag(1/sqrt(w)) S diag(1/sqrt(w)) is symmetric.
A is therefore diagonally similar to a symmetric matrix, and there stability,
D-stability and the Lyapunov condition coincide: no gap at all. Checked on 18
states, the similarity symmetric to 4e-9 with the spectra agreeing. The gap is a
property of the coupled signal, not of the bound.

The useful part: a D-stable matrix is a P0+ matrix, so every signed principal
minor must be non-negative, and Eq. (14) is only the order-one case (Cross 1978,
corollary to Theorem 1, who attributes the D-stable case to Johnson 1974). The
signed principal minor of order j is (-1)^j times the ordinary one, which is the
determinant of the corresponding block of -A. Writing the conditions on -A,

    order 1:  -A_ee >= 0                       Eq. (14)
    order 2:   A_ee A_ff - A_ef A_fe >= 0      for every pair
    order k:   det( (-A)[S,S] ) >= 0           for every S of size k

Orders two and up are necessary and unused. They are genuinely binding: of 30
matrices that satisfy Eq. (14) in every vessel but fail one order-two condition,
all 30 were destabilised by some rate vector, the largest real part reaching
+111. `minors.py` computes them.

Against Eq. (14) they are the stronger test in every regime: of 774 shear-only
states that satisfy Eq. (14) everywhere, 715 fail an order-two condition, and
those states are indeed unstable. Against the theory already here they add
nothing in the shear-only case, where diag(w)A is symmetric and the signed
minors are positive exactly when the second variation is, so they repackage
H >= 0. They are new information only with a flow-coupled signal, where the
second variation stops deciding.

Whether they bite there is untested. With the metabolic signal Eq. (14) failed
somewhere in all 1200 states built for the check, so the premise was never met;
those are stationary states made by choosing the cost, not relaxed ones. The
test needs a relaxation that keeps the incidence matrix.

### The factorisation that decides it

In power units the field of Eq. (1) is r_e = p_e + w_e S_e - lambda v_e, and at
a stationary state its Jacobian in x = ln w is exactly

    A = diag(d) + diag(c) M,
    d_e = (1-alpha)(p_e + w_e S_e) - h_e,
    c_e = h_e/p_e - 2,        h_e = w_e S0 x_e/(1+x_e),

checked against finite differences to 3e-9. M is the matrix of the proof, and it
is symmetric and positive semidefinite: it is the Hadamard product of the Gram
matrix of the shears with B L^+ B^T, so the Schur product theorem applies.

Two consequences.

**The coefficient is the criterion.** In the Methods notation,

    c_e = [phi_e/(1-phi_e)] eta_e/(1-T_e) - 2

to 3e-10, so c_e < 0 is the criterion of v1.1.0 exactly. What the algebra needs
is weaker than that criterion: only that c_e have the SAME SIGN in every vessel,
since then diag(1/|c|) A is symmetric up to an overall sign and A is
D-symmetrizable.

**Everything reduces to a signature times a symmetric matrix.** Where no c_e
vanishes, A = diag(c) N with N = diag(d/c) + M symmetric, so for any positive
rate Gamma, with Sigma = diag(sign(c)),

    |Gamma c|^(-1/2) (Gamma A) |Gamma c|^(1/2) = Sigma N',
    N' = |Gamma c|^(1/2) N |Gamma c|^(1/2),

and N' is a positive-diagonal congruence of N, so it carries the inertia of N
for every Gamma (Sylvester). Spectra checked to 3e-15, inertia preserved in 40
of 40. Hence:

| case | verdict |
|---|---|
| all c < 0 | stable for every rate exactly when N is positive definite; the three notions coincide and Eqs. (14), (15) are necessary |
| all c > 0 | the same with N negative definite |
| c mixed, N definite | unstable for EVERY rate |
| c mixed, N indefinite | open |

The first two cases are the statement that A is D-symmetrizable, for which the
equivalence of stability, D-stability and the Lyapunov condition is known in the
Lotka-Volterra literature. `factor.py` runs all of it.

**The open row is closed (v1.6.0).** With P = {c > 0} and Q = {c < 0}, Gamma A
is similar to K - R, K skew and R = diag(-s N_PP s, s N_QQ s). Stability for
every rate requires N_PP <= 0 and N_QQ >= 0; strict inequalities are sufficient.
The proof, the null-set exception and the checks are in `dstable.py`.

**Where this leaves the campaign.** `run_dstable.py` regrows the 1008 states.
223 have c < 0 throughout (the 769 of v1.4.0 was a 0/0 read as negative at the
dominant bridge). 220 are mixed and below the cost cap: all satisfy the block
criterion strictly and hold 6379 of the 6867 vessels below the limit, so they
are stable for every rate. 565 are at the cap, where the dominant vessel fails
Eq. (14) at the price of the state; 19 of them hold the other 488 vessels. Those
are fixed-budget states and stay under the weaker statement below.

*What is not settled.* The two do not meet. The pairwise conditions are necessary
but not sufficient: of 40 constructed cases with every pairwise form negative and S
indefinite on the tangent space, all 40 were destabilised by some rate vector, with
the largest real part reaching +91. And S negative definite is not necessary: of
300 random cases, 36 had S indefinite yet survived 3000 rate vectors. The sharp
condition therefore lies strictly between the two, and we do not have it.

The consequence for the manuscript is one-sided and should be stated as such. At
fixed price the bound is necessary for stability under every rate. At fixed budget
it is a consequence of a sufficient condition, not a necessary one.

## 6. The metabolic signal of a tumor

Taking the metabolic stimulus of Pries, Secomb and Gaehtgens (1998),

    S_e = S0 ln(1 + D/Q_e)

with D the demand and Q_e the flow. If only vessel e changes, Q ∝ w^(1−T), so

    η = (1−T) x / [(1+x) ln(1+x)],    x = D/Q

That has two regimes:

* A vessel with a good bypass (T → 0) satisfies η > 1−α while D/Q < 3.92 at
  α = 1/2, or < 1.74 at α = 0.37. The signal holds it.
* A vessel with no bypass (T = 1) has η = 0. The signal can give at most (1+α)/2
  of its push, and cannot rescue it.

So the same signal that keeps a well bypassed vessel open is useless to the
vessel that is taking over the flow. That is the asymmetry the manuscript builds
the tumor argument on.

## 7. What each program computes

| program | what it does |
|---|---|
| `bound.py` | loop participation, relaxation of the adaptation law, second variation |
| `check_proof.py` | the second derivatives of the proof against finite differences |
| `run_bound.py` | the campaigns of Figs. 2 and 3 |
| `run_pre_states.py` | the bound on the optimal states of the earlier PRE paper |
| `run_fate.py` | whether T forecasts early which vessel survives in a dense plexus |
| `run_removal.py` | what closes when the signal is removed |
| `run_tumor.py` | tumor angiogenesis and blockade of the signal |
| `run_hetero.py` | the same campaign with sprouts of unequal caliber |
| `counterexample.py` | a stable state that violates the signal condition |
| `robust.py` | the signal margin as the diagonal of the Jacobian, at fixed price |
| `robust_budget.py` | the same question at fixed budget: closed form, Lyapunov function, pairwise conditions |
| `minors.py` | the higher-order necessary conditions, from the principal minors of the Jacobian |
| `run_collapse.py` | continuation to the vessel that takes over the flow |
| `run_blockade.py` | loops per vessel in the treated MC38 and KPL-4 tumors |
| `run_real.py` | the measured networks of T. W. Secomb |
| `run_reanimate.py` | the whole tumor of the REANIMATE dataset |
| `run_diam.py` | whether diameter alone identifies vessels below the limit |
| `bypass_test.py` | applies the test to any list of vessels, from a csv or a Secomb .dat |
| `make_figures.py` | every figure of the manuscript |

## 8. What the checks give

**Simulated networks** (`run_bound.py`, 12 networks per condition): 61,088
vessels, 0 violations. With a signal, 12,413 vessels below the bound and none
with η ≤ 1−α.

**Optima of the earlier paper** (`run_pre_states.py`): 13,166 states, 2,061,888
channels in networks with loops, 0 violations, minimum ratio T/bound = 1.16. The
1e-5 cutoff of that code has to be used; below it there are numerically dead
channels.

**Tumor campaign** (`run_tumor.py`, 48 networks, 21 demands, 1008 states): 6867
vessels below the limit, all with eta > 1 - alpha; on blocking the signal, 6851
close (99.8 %). Above the limit, 1403 of 47,586 close (2.9 %). The vessels below
the limit are not evenly spread: 77 % come from alpha = 0.65, 22 % from 0.5 and
1 % from 0.37, and so does the leakage above the limit, 8.9 % at 0.65 against
0.1 % at 0.37.

**Sprouts of unequal size** (`run_hetero.py`, 24 networks, three exponents, two
widths, 3024 states, 171,355 vessels). In the campaign above every sprout starts
at the same caliber, so a vessel below the limit is also the thinnest and the one
with the least flow, and the three cannot be told apart. Seeding each sprout from
a lognormal spanning five orders of magnitude in conductance breaks the tie: the
rank correlation between T and caliber falls to 0.09, and of the 26,360 vessels
below the limit 99.8 % close when the signal is blocked, against 3.6 % of those
within it. T separates them with AUC 0.997 and caliber with 0.705. Holding
caliber inside its quintile, T still separates them, 0.78 to 1.00; holding T
inside its quintile, caliber does not, 0.03 to 0.60.

**Collapse** (`run_collapse.py`, 24 networks): the vessel that takes over has T
between 0.35 and 1, with the signal condition almost at equality (median absolute
difference 0.07 and 0.06).

**Measured networks** (`run_real.py`): 380 of 3749 vessels in loops have
T < 1/4. With b = 0.74 in arteries the bound is T = 0.315 and 526 of 3749 fall
below it.

**Whole tumor** (`run_reanimate.py`, `spatialGraph_RIN.am` from OSF ZH9EU):
18,093 nodes, 26,118 vessels, 7.7 × 5.9 × 10.5 mm, voxel of 10.5 µm. Radii are
taken point by point, so the resistance is integrated along each vessel and
segments are not merged; 892 vessels return to their own node and are discarded.
Foster gives 18,092 = N − 1. **16.2 % of the 21,327 vessels in loops are below
the bound.** Controls: a 10 % error in the diameters gives 16.6 to 17.0 %; half a
voxel on each radius, 20.3 %; only vessels wider than 2.5 voxels, 2.0 %; one
vessel per parallel group, 13.2 %; contracting those shorter than two diameters,
16.5 %; constant viscosity, 14.4 %.

**T is not a forecast.** In a dense plexus (`run_fate.py`) T gives AUC 0.61 to
0.66 for which vessel survives, against 0.75 to 0.77 for the flow. The bound says
which vessels cannot be held, not which one will close first.

## 9. Open points

* **Exchanging conductances in the whole tumor gives 13.2 % below the bound
  (P = 0.05), that is more than chance, not fewer.** That is the opposite
  direction to the FaDu network. It is reported as an open question, not
  explained.
* Flow predicts closure as well as T does, AUC 0.996 against 0.997 in the
  campaign with unequal sprouts. That is expected, since the signal is a function
  of D/Q. What T offers is the same statement read off the anatomy alone, with no
  flow measurement.
* The bound with a signal is proved only for a local signal. Transported and
  shared signals are checked numerically.
* **The sharp rate-independent condition at fixed budget is not known.** The
  pairwise conditions are necessary and S negative definite on the tangent space
  is sufficient, and neither implies the other: 40 of 40 constructed states with
  every pairwise form negative and S indefinite were destabilised by some rate
  vector, and 34 of 300 random states with S indefinite survived 3000 of them.
  Closing that gap would make the fixed-budget bound necessary for robust
  stability, as the fixed-price one already is.
* The fixed-price margin is not a good approximation to the fixed-budget
  condition for a vessel of small budget share. The two *bounds* differ only by
  (1+alpha) s_e/2, which is under 1 % of the bound for every vessel below the
  limit in the tumor campaign, but the rate-independent conditions converge only
  to first order in v_e/v_f with a prefactor set by the off-diagonal entries of
  diag(w)A: at a ratio of 1e-2 the median relative error is still 0.20.

## 10. Precedent

Appendix A of Pries, Secomb and Gaehtgens (1998) already contains this bound in
its simplest case. For a single segment fed at constant pressure through a fixed
resistance R0, with r = R0/R_e, their stability condition under shear alone is
r > 1/3. In the present notation the only external path between the ends of the
vessel is R0, so R_eff = R_e R0/(R_e + R0) and T = r/(1+r). Their r > 1/3 is then
exactly **T > 1/4**, which is (1−α)/2 at α = 1/2. The correspondence is not
accidental: their constant shear target is that of a cost proportional to the
volume. They also require k_m > 1/4 for stability with a metabolic signal at
fixed pressure, which is the analogue of η > 1−α in the case T = 0.

This is verified numerically with `bound.solve`, and it is cited in the
manuscript as a precedent, not as a result of ours. What is new here is that the
condition holds for any vessel of any network, under any load, with any concave
cost, and that T is computable from the anatomy alone.

## 11. The matrix-theory results used

* G. W. Cross, Three types of matrix stability, Linear Algebra Appl. **20**,
  253 (1978). Proposition 1: Volterra-Lyapunov stable implies D-stable.
  Corollary to Theorem 1: strongly stable or D-stable implies P0+. Theorem 2:
  for normal matrices the three types are equivalent to stability, and a
  symmetric matrix is stable exactly when it lies in P. Theorems 3 and 4 give
  necessary and sufficient conditions at orders 2 and 3.
* K. J. Arrow and M. McManus, A note on dynamic stability, Econometrica
  **26**, 448 (1958). Corollary to Theorem 1: negative quasi-definite implies
  D-stable. Theorem 2: C is D-stable if and only if E C E^-1 is, for
  nonsingular diagonal E.
* D. Carlson, B. N. Datta and C. R. Johnson, A semi-definite Lyapunov theorem
  and the characterization of tridiagonal D-stable matrices, SIAM J. Alg. Disc.
  Meth. **3**, 293 (1982). States P0+ as the well-known necessary condition and
  the diagonal Lyapunov solution as sufficient; characterises the tridiagonal
  case, where the three coincide.
* O. Kushel, Unifying matrix stability concepts with a view to applications,
  arXiv:1907.07089. Survey; the complete characterisation of D-stability is
  known only up to order four.
