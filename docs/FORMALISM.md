# Formalism

A precise statement of the model as a constrained dynamical system, with what is
proved, what is checked numerically and what remains open clearly separated. All
the numbers quoted come from `audit.py`.

---

## 1. The system is **piecewise** smooth, and the pieces have to be named

This is what the draft was missing and it is the root of almost every problem.
The adaptation field is not smooth on ℝ^E. It is smooth in the interior of cells
determined by two combinatorial data:

* the **support** σ ⊆ E, the set of live edges (κ_e > κ_min);
* the **hypoxic set** Λ = diag(1_{h_i > 0}) ∈ {0,1}^{N×N}, the projector onto the
  nodes where O_i < O\*.

In the interior of a cell with (σ, Λ) fixed, the field is C^∞. On the boundaries
it is not differentiable: crossing ∂σ an edge dies, crossing ∂Λ a node enters or
leaves hypoxia. **Every spectral statement is a statement inside a cell.**

Operational consequences, already implemented:

* The Jacobian is computed with (σ, Λ) frozen. It is the correct derivative in
  the interior, and a one-sided derivative on the boundary.
* `hypoxia_margin` = min_i |O_i − O\*| / O\* measures the distance to ∂Λ. If it is
  about 0, Θ means nothing in that state.
* Death is absorbing, which makes σ monotonically decreasing and the trajectory a
  finite concatenation of smooth pieces.

State space: the budget manifold
**M**(V₀) = { κ ∈ ℝ^E_{>0} : V(κ) = Σ_{e free} ℓ_e g(κ_e) = V₀ },
with g(κ) = κ^γ + c_w κ^{γ_w} (wall cost; c_w = 0 recovers the homogeneous case).

---

## 2. Theorem 1: the budget is conserved identically, not only on M

**Statement.** With μ defined by μ = Σ_σ w_e dr_e / (η Σ_σ ℓ_e g′(κ_e)²),
w = ℓ g′(κ), the field f = dr − η μ g′(κ) satisfies ∇V·f = 0 **for every κ**, not
only on M(V₀).

*Proof.* ∇V·f = Σ_σ ℓ g′ (dr − ημ g′) = num − μ·den = 0 by the definition of μ. ∎

Verified: relative residual 1.4·10⁻¹⁵ over random states, with and without wall
cost, with and without the conducted channel (A2).

**Corollary (and this is the one that matters).** Differentiating the identity
with respect to κ:

> **∇Vᵀ J + ℓ·g″(κ)⊙f = 0**

Verified to 2.7·10⁻²¹ (A3). The second term vanishes **only at the fixed point**.
Hence:

* At a fixed point, ∇Vᵀ J = 0: the Euclidean orthogonal complement of ∇V is
  J-invariant, the tangent restriction is well defined, and
  spec(J) = {0} ∪ spec(Z ᵀJZ).
* **Away from the fixed point the tangent restriction is not legitimate.**
  Measured: with residual ‖f‖/κ ≈ 2·10⁵, the normalized ‖∇Vᵀ J‖ is 4·10⁻⁴
  instead of 10⁻¹⁵.

That is why Θ always comes with its KKT residual and the `trustworthy` flag.
Without that condition, Θ is a number without content.

---

## 3. Theorem 2: λ = 0 is gradient flow **on the manifold**

**Statement.** With λ = 0, the restriction of J to the tangent space of M(V₀),
whitened by the metric M = diag(η/ℓ), is symmetric. The flow is the Riemannian
gradient flow of the dissipation D on M(V₀), and D is a Liapunov function.

The ingredient is Thomson's principle: ∂D/∂κ_e = −ℓ_e⟨Q_e²⟩/κ_e², the total
gradient coincides with the partial one at fixed flow. Verified to 2.1·10⁻⁸ (A1);
the symmetry of the whitened tangent, to 4.8·10⁻¹⁶ (A4).

Note that the **full** J is not symmetric: it carries a rank-one term
−η ∇V ⊗ dμ. The symmetry lives in the tangent space, not in ℝ^E. The draft stated
the symmetry without the restriction, which is false as written.

---

## 4. Lemma: on a tree the flow sensitivity vanishes exactly

With T = diag(C)·B·L⁺·Bᵀ the transfer current matrix:

> ∂Q_e/∂κ_f = δ_ef · Q_e/κ_e − (Q_f/κ_f) · T_ef

On a tree, injecting current through f moves current only through f, hence
**T = I**, the two terms cancel and ∂Q/∂κ ≡ 0. Verified: max|T−I| = 7.5·10⁻⁸
(A5).

For the Corson-Katifori ensemble, T **does not depend on the realization**, which
gives the closed forms ∂⟨Q²⟩/∂κ and ∂⟨|Q|⟩/∂κ of README §2.

---

## 5. Theorem 3: the topological gate, corrected

This is where the formalism changes the result of the draft. **The topological
gate, as it is stated, is false.**

### 5.1 The real structure of the morphogenic block

With (σ, Λ) fixed, the Jacobian of the morphogenic arm is

> J_morf = − A · G_m · **Λ** · G_O · Aᵀ · S′,  with S′ = ∂s/∂κ

where A = A_en, Aᵀ = A_ne, G_O = (kI + D_O L)⁻¹ and G_m = (I + D_m L)⁻¹.

The point the draft overlooks: **G_m and G_O commute**, because both are rational
functions of the same tissue Laplacian L. Hence A G_m G_O Aᵀ is symmetric
positive definite. The composition of the two channels is **not** the source of
asymmetry: the source is Λ, which does not commute with them.

G_m Λ G_O is symmetric ⟺ Λ commutes with G_m and G_O ⟺ **Λ = 0 or Λ = I**.

### 5.2 What the numbers say

Mesh with 21 loops, same state, λ = 4, only the hypoxic set changes:

| hypoxic set | b₁ | hypoxic fraction | no. complex | Θ |
|---|---|---|---|---|
| Λ = I (everything hypoxic) | 21 | 1.00 | **0** | 0 |
| Λ partial | 21 | 0.49 | **14** | 1.1·10⁻² |
| Λ = 0 (no hypoxia) | 21 | 0.00 | **0** | 0 |

Spanning tree (b₁ = 0), same sweep:

| | b₁ | hypoxic fraction | no. complex | Θ |
|---|---|---|---|---|
| Λ = I | 0 | 1.00 | 0 | 0 |
| Λ partial, q = 0.75 | 0 | 0.73 | **2** | 1.2·10⁻² |
| Λ partial, q = 0.50 | 0 | 0.49 | **2** | 1.4·10⁻² |
| Λ partial, q = 0.25 | 0 | 0.24 | **2** | 1.4·10⁻² |

And with Λ = I the reality of the spectrum is **structural, not a gap effect**:
it holds exactly at λ = 4, 40, 400 and 4000.

### 5.3 RETRACTION of the previous version of this section

In the previous version I stated that b₁ > 0 is not necessary and that the
condition is Λ ∉ {0, I}. **I withdraw it.** The spectra I based it on were
computed in states that are not fixed points of the field with λ > 0: I took the
fixed point of the λ = 0 field, switched λ on and diagonalized right there. By
the corollary of §2, away from the fixed point ∇VᵀJ ≠ 0, the tangent restriction
is not legitimate and Θ has no content. Exactly what the draft itself documents
in §5.2.1 happened to me: a convincing number produced by a badly resolved state.

Redone over genuine fixed points of the field with λ > 0, the tree gives Θ = 0 in
every case that converges, and the hypoxic set stops being something that can be
imposed: on relaxing, the network reorganizes and Λ comes out proper by itself
(imposing O\* for Λ = I leads to a fixed point with hypoxic fraction 0.58).

**Current status of the gate: not refuted and not confirmed.** To decide it the
large sweep is needed with the `trustworthy` flag active, discarding every cell
that does not converge. What is established is §5.1: the reason the draft gives
for the asymmetry is false, even though the conclusion may survive for another
reason.

### 5.4 Why this is better, not worse

The claim "0 cells with b₁ = 0 and a complex spectrum out of 36 cells, including
trees at λ = 16" is almost certainly an artifact of the sweep design: in the tree
cells with large λ the network is so sparse that **the whole tissue ends up
hypoxic**, Λ = I, and the gate holds for the wrong reason. That sweep has to be
redone recording the hypoxic fraction in each cell; `run_theta.py` already saves
it.

In exchange, the biological reading improves a great deal:

* **Healthy tissue:** the relay resolves the hypoxia, Λ → 0, the morphogenic arm
  switches off and the system is variational. Protected.
* **Uniform global hypoxia** (diffuse ischemia, early development): Λ = I, the
  morphogenic field is a forcing without an interface, and the system **remains**
  variational. Protected, and this is a non-trivial prediction.
* **Tumor:** hypoxia in patches, with a boundary inside the tissue. Λ proper. Not
  variational.

That is, the obstruction is created not by the amount of hypoxia but by its
**boundary**. A tumor that was equally hypoxic everywhere would be variational;
what breaks the principle is the coexistence of perfused and unperfused regions.
That is much closer to what is observed, and it is measurable: the relevant
quantity is not b₁ but the **perimeter of the hypoxic set** in the histology.

And it fits the shunt hypothesis of Pries-Secomb: a bed with functional shunts is
exactly a bed with hypoxia in patches next to overperfused regions.

### 5.5 What remains true of the original result

Lemma §4 is correct and is the technical core: on a tree ∂Q/∂κ ≡ 0 and the shear
arm is exactly diagonal. What does not follow is the conclusion: the diagonality
of the shear arm is not enough if Λ is proper, because the asymmetry enters
through the tissue channel and not through the flows.

---

## 6. The conducted channel, and an open inconsistency

The conducted channel S = (I − ρW)⁻¹d with W row-substochastic is manifestly
directional. I expected it to break the gate even with Λ = I. The numbers are not
clean:

* tree, Λ = I, ρ = 0.7: **12 complex eigenvalues**, Θ = 1.4·10⁻⁴;
* mesh with 21 loops, Λ = I, ρ = 0.7, λ = 4 and 400: **0 complex**, Θ = 0.

The two states are not comparable (one is an imposed tree, the other a relaxed
state), so **I conclude nothing**: it is the first cell to look at in the large
sweep, with both states generated by the same protocol. I note it as open rather
than pick the number that suits me.

---

## 7. Why norms mislead, quantified

A8 of the audit is the empirical justification of §4.3 of the draft. On the same
Jacobian, a random diagonal similarity:

| | before | after |
|---|---|---|
| Θ (invariant) | 2.809595·10⁻² | 2.809595·10⁻² |
| Ω = ‖antisym‖/‖sym‖ | 0.040 | 0.471 |

And in §5.2: with Λ = I the morphogenic block has a norm asymmetry of **0.18** in
a generic state and **zero** complex eigenvalues. The norm says the field is
asymmetric; the spectrum says it is symmetrizable. The spectrum is right.

---

## 8. What the formalism does not yet cover

1. **Θ is ill conditioned near marginality**, which is exactly where one wants to
   measure it: the denominator max|Re μ| → 0. It is invariant under similarity,
   yes, but it is not a good coordinate near the bifurcation. The correct
   replacement is the force decomposition f = −a∇V_q + l with the
   Freidlin-Wentzell quasipotential: ‖l‖/‖a∇V_q‖ is global and has no denominator
   that vanishes (`LITERATURE.md` §5).
2. **Dynamics on the cell boundaries.** The system is piecewise smooth; the
   concatenation is well defined because death is absorbing, but the transitions
   of Λ can be recurrent and there is no theory here. It is the framework of
   Filippov systems and nobody has applied it to this problem.
3. **Existence and uniqueness of the fixed point.** There is no uniqueness: the
   cost is concave in the physiological range (α = γ ≤ 0.5), the feasible set is
   not convex (paper B) and the dynamics and the static optimizer find different
   supports. Every statement is about *one* fixed point, reached by *one*
   protocol.
4. **Whether Λ = I implies a real spectrum in general.** Checked at λ = 4000 in
   generic and relaxed states, with and without loops, but without a proof. The
   missing step: with Λ = I the block is −W·S′ with W symmetric positive
   definite; W S′ has a real spectrum if S′ is symmetrizable in a compatible way,
   and S′ has a norm asymmetry of 0.55, so the symmetry is not obvious. It is a
   conjecture with strong numerical support, and proving or refuting it is the
   cleanest technical question this work leaves.

---

## 9. What has to be redone in the draft

| in the draft | what happens |
|---|---|
| §4.4 "b₁ > 0 is a necessary condition" | **False.** Replace with Λ ∉ {0, I}. |
| §4.4 "on a tree the morphogenic arm is W·D with W symmetric" | True only if Λ ∈ {0, I}. |
| §4.2 "the composition of two different operators is not symmetric" | **False** here: G_m and G_O commute. The asymmetry is introduced by Λ. |
| §5.3 "0 cells with b₁ = 0 and a complex spectrum out of 36 cells" | Probable artifact: those cells have Λ = I. Redo recording the hypoxic fraction. |
| §4.1 "the whitened Jacobian is symmetric" | True in the tangent space of the budget, not in ℝ^E. |
| §4.3 Θ as an order parameter | Correct and well justified (A8), but ill conditioned near the bifurcation. |
| §7 "the gate without exceptions" | It has to be withdrawn until the sweep is redone. |
| §5.1 Murray's law, exponents | Correct, and now exact: p = 1.50000 and 1.33334. |


---

## 10. The symmetry: proved in one case, refuted in general

The open question of §8.4 is settled. The result is not the expected one and it
points at a different culprit.

### 10.1 The two tissue operators commute (proved)

G_O = (kI + D_O L)⁻¹ and G_m = (I + D_m L)⁻¹ are rational functions of the same
Laplacian L, hence they commute, and W = A·G_m·G_O·Aᵀ is symmetric positive
semidefinite of rank ≤ N. Verified: asymmetry of W = 2.8·10⁻¹⁶, rank 49 with
E = 120 and N = 49.

**Consequence:** the non-zero spectrum of W·S′ coincides with that of
(G_m G_O)·(Aᵀ S′ A), an N×N product of a symmetric positive definite matrix with
M = Aᵀ S′ A. If M were symmetric, the spectrum would be real. Measured: asymmetry
of M = 0.39. The sufficient condition fails.

### 10.2 With a single demand, S′ **is** symmetrizable (proved)

With a single realization of the demand, σ_e = sgn(Q_e) is fixed and

⟨sgn(Q_e) Q_f⟩ = σ_e σ_f |Q_f|.

Substituting into ∂q/∂κ and using T_ef = (κ_e/ℓ_e)Φ_ef with Φ = B L⁺ Bᵀ
symmetric, the off-diagonal part factorizes exactly:

> **S′_off = diag(a)·Φ·diag(b)**, with a_e = −β χ_e κ_e σ_e, b_e = σ_e |Q_e| / κ_e

and the sign is the same on every edge:

> a_e b_e = −β χ_e |Q_e| < 0 for every e.

Hence with D = diag(√|b/a|) one has D S′ D⁻¹ = −diag(c)·Φ·diag(c) + diagonal,
which is symmetric. **S′ is diagonally symmetrizable.** Verified: 0 pairs with
S′_ef S′_fe < 0, and residual asymmetry after symmetrizing **7.8·10⁻¹⁴**.

### 10.3 With a fluctuating demand the symmetry breaks, and it is irreparable

With the Corson-Katifori ensemble, ⟨sgn(Q_e) Q_f⟩ no longer factorizes. The
effect is qualitative, not quantitative:

| | pairs with S′_ef S′_fe < 0 | asymmetry after symmetrizing |
|---|---|---|
| one realization | **0.000** | 7.8·10⁻¹⁴ |
| full ensemble | **0.204** | 1.6·10⁻¹ |

The 20.4 % of pairs with a negative product is an **obstruction that no diagonal
similarity can remove**: the condition S′_ef S′_fe > 0 is necessary for diagonal
symmetrizability and a diagonal matrix does not change the sign of the product.
And indeed, with Λ = I the morphogenic block W·S′ has **8 complex eigenvalues out
of 120** in a generic state.

### 10.4 Conclusion

> **The conjecture Λ = I ⇒ real spectrum is REFUTED.**
>
> And the culprit is not the one the draft pointed at. It is not the composition
> of two different tissue operators, which commute. It is the **fluctuating
> demand**: averaging over loads destroys the factorization that makes S′
> symmetrizable.

This is, if confirmed in the sweep, much more interesting than the original
version, because fluctuating demand is exactly the ingredient Corson and Katifori
identified as the cause of **loops** appearing. The same ingredient would buy the
topological redundancy and break the variational structure. That would explain
the correlation between loops and Θ > 0 that the draft observed, **without** the
loops being the cause: they would be the other effect of the same cause.

It is a hypothesis with a clean and cheap test: run the Θ sweep with a
**stationary** demand (a single realization) against a fluctuating demand, at
equal topology and budget. If Θ = 0 in every stationary cell and Θ > 0 only with
fluctuation, it is established.

### 10.5 What is still not proved

Everything in §10 is about the **morphogenic block in isolation in a generic
state**, not about the full Jacobian at a fixed point. That S′ is not
symmetrizable does not imply that the full field is not: the λ = 0 flow has an
equally asymmetric S′ and is nevertheless a gradient flow on the manifold
(Theorem 2), because the asymmetry cancels against that of the shear arm. The
remaining question is whether that cancellation survives λ > 0, and it **can only
be answered at converged fixed points**.


---

## 11. Attempt at confirmation: result

`run_confirm.py` evaluates Θ **only at converged fixed points** of the field with
λ > 0, with the convergence flag active and the contrast controlled. Small
triangular network, γ = 1.2 (b = 2.4), a high κ_min floor so that no edge dies
and the support stays fixed.

### 11.1 The fluctuating demand is NOT necessary

A **stationary distributed** load was added to `Net` (an arterial source and all
the sinks at once, a single realization): the classical Hu-Cai load, which at
γ > 1 sustains loops. It is what allows a comparison of stationary and
fluctuating loads at non-trivial topology; with a single source-sink pair the
optimum is always a tree (Thomson + concave cost, paper B §X) and the comparison
is impossible.

| load | b₁ | hypox | kkt | ncplx | Θ |
|---|---|---|---|---|---|
| fluctuating | 50 | 0.36 | 1.3·10⁻⁶ | 22 | 1.0·10⁻² |
| **stationary** | 21 | 0.42 | **4.7·10⁻⁷** | **10** | **2.3·10⁻²** |

> **H_demand refuted.** Θ > 0 with a stationary demand, at a fixed point
> converged to 5·10⁻⁷. The fluctuation is not necessary.

What §10 says remains true as algebra, that with a single demand S′ is
symmetrizable, but it does not carry over to the full field: the cancellation
against the shear arm that makes the λ = 0 case a gradient flow does not survive
λ > 0, and the asymmetry reappears by another route.

### 11.2 b₁ > 0 is NOT necessary, and now at fixed points

With the support forced to a spanning tree and relaxed to a genuine fixed point:

| load | λ/λ_eq | b₁ | hypox | kkt | ncplx | Θ |
|---|---|---|---|---|---|---|
| fluctuating | 1 | **0** | 0.44 | 1.6·10⁻⁶ | **2** | 4.3·10⁻³ |
| stationary | 1 | **0** | 0.52 | **7.3·10⁻⁷** | **2** | **1.4·10⁻²** |
| fluctuating | 8 | **0** | 0.16 | 3.4·10⁻⁶ | **4** | 6.0·10⁻² |
| stationary | 8 | **0** | 0.16 | 7.3·10⁻⁶ | **2** | 3.8·10⁻² |

> **The topological gate is refuted.** A spanning tree, at a fixed point
> converged to 7·10⁻⁷, has a complex spectrum and Θ = 1.4·10⁻².

This restores what I claimed and withdrew in §5.3, but now with the correct
methodology. The retraction was justified: those numbers came from states that
were not fixed points. These are.

Why Θ = 0 came out on the tree before: those tests were at γ = 0.5, where the
relaxation of the tree with λ > 0 does not converge. At γ = 1.2 it does converge,
and the spectrum is complex.

### 11.3 The only thing that survives: Λ ∉ {0, I}

Same support (b₁ = 32), same load, same network; the only thing that changes is
O\*:

| | b₁ | hypox | kkt | ncplx | Θ |
|---|---|---|---|---|---|
| Λ = I | 32 | 1.00 | 1.2·10⁻⁵ | **0** | 0 |
| Λ proper | 32 | 0.36 | 1.6·10⁻⁵ | **12** | 2.1·10⁻² |
| Λ = I, λ×4 | 32 | 1.00 | 1.5·10⁻⁵ | **0** | 0 |
| Λ proper, λ×4 | 32 | 0.20 | 5.2·10⁻⁵ | **14** | 1.7·10⁻² |

A clean contrast, but **marginally converged** (kkt between 1.2·10⁻⁵ and
5.2·10⁻⁵, above the threshold of 10⁻⁵). I do not declare it confirmed.

### 11.4 Verdict

> **The theory, as stated in the draft, CANNOT be confirmed.** Its central
> structural result, b₁ > 0 as a necessary condition, is refuted at converged
> fixed points, and so is the alternative explanation by fluctuating demand. The
> only condition still standing is that the hypoxic set be proper, Λ ∉ {0, I},
> and it is supported by a controlled contrast that is not yet converged to the
> threshold.

What **is** established and publishable without reservation: the tree lemma
(T = I ⇒ ∂Q/∂κ ≡ 0), Theorem 1 and its corollary, Theorem 2, Murray's laws and
x = 2 + b with a homogeneous cost, the invariance of Θ against Ω, and the
commutation of the tissue operators, which invalidates the argument of §4.2.

### 11.5 What is missing to close this

1. Take the Λ contrast to kkt < 10⁻⁶, which on this network costs minutes and at
   n = 144 costs hours. It is the first job for the cluster.
2. Sweep the hypoxic fraction continuously: if the hypothesis is right, Θ must
   vanish at both extremes (0 and 1) and be maximal in between. That bell shape
   is a much stronger signature than two points.
3. Measure the **perimeter** of the hypoxic set and not only its fraction: if
   what obstructs is the interface, the perimeter must predict Θ better than the
   fraction.


---

## 12. The collocation theorem: what is proved and what is refuted

A direct attack on the statement "Λ ∈ {0, I} ⟹ real spectrum". Result: **one half
is proved, the other is refuted, and what is left standing is better than the
original statement.** Scripts: `thm_collocation.py`, `sweep_interface.py`.

### 12.1 Proposition 1 (proved): the collocation condition is Λ ∈ {0, I}

G_O = (kI + D_O L)⁻¹ and G_m = (I + D_m L)⁻¹ are rational functions of the same
Laplacian, hence they commute. The tissue operator of the loop is
M = A·G_m·Λ·G_O·Aᵀ, and

> M is self-adjoint ⟺ G_m Λ G_O = G_O Λ G_m ⟺ Λ commutes with G_m and G_O ⟺
> **Λ is spectral for L**, which on a connected lattice happens only for Λ = 0 or
> Λ = I.

In the language of control: **Λ ∈ {0, I} is exactly the condition C = B\***,
sensor-actuator collocation. Verified: asymmetry of W = A G_m G_O Aᵀ equal to
2.8·10⁻¹⁶ and rank N.

### 12.2 Proposition 2 (proved): collocation is NOT enough

The loop has two operators, not one: J_morf = −λ·M·S′ with S′ = ∂s/∂κ the
operator on the vascular side. Even if M is self-adjoint, the product M S′ has a
real spectrum if S′ is symmetric, and **S′ is not**, because

> s_e = β ℓ_e ⟨|Q_e|⟩ χ(κ_e) **is not a gradient field**: even if ℓ⟨|Q|⟩ were
> one, multiplying each component by χ(κ_e), a function of κ_e alone, destroys
> the gradient property.

Measured at converged fixed points: asymmetry of S′ between 0.26 and 0.54, and
the isolated block W·S′ has complex eigenvalues (2, 6 and 16 depending on the
case) **even with Λ = I**.

### 12.3 Refutation of the strong statement

| case | kkt | hypox | asym S′ | asym tangent J | complex | Θ |
|---|---|---|---|---|---|---|
| b = 2.4, Λ = I | 2.2·10⁻⁶ | 1.00 | 0.295 | **1.2·10⁻²** | **2** | 1.1·10⁻³ |
| b = 2.4, Λ proper | 6.9·10⁻⁶ | 0.28 | 0.259 | 1.4·10⁻¹ | 10 | 1.6·10⁻² |
| b = 1.6, Λ = I | 3.4·10⁻⁶ | 1.00 | 0.421 | **6.8·10⁻³** | 0 | 0 |
| b = 1.6, Λ proper | 2.3·10⁻⁶ | 0.20 | 0.525 | 1.1·10⁻¹ | 4 | 3.8·10⁻² |

> **Λ = I does not imply a real spectrum.** At b = 2.4 there are two complex
> eigenvalues with Λ = I, at a fixed point converged to 2·10⁻⁶.

The previous times Θ = 0 came out with Λ = I it was a **gap effect**: the
residual asymmetry left by S′ (about 10⁻²) was below the separations between
eigenvalues. It was not structure. It is the same mode of deception I have been
correcting from the start, and this time it caught me twice in a row.

### 12.4 What does remain, and it is the positive result

There is no binary gate of any kind, neither topological (b₁, refuted in §11) nor
interfacial (Λ, refuted here). There is a **continuous order parameter**: the
**perimeter of the hypoxic interface**, the number of tissue links with one
hypoxic end and the other not.

| quantile of O\* | hypoxic fraction | **perimeter ∂Λ** | asym tangent J | complex | Θ |
|---|---|---|---|---|---|
| 0.00 | 0.00 | **0** | 0 | 0 | 0 |
| 0.15 | 0.04 | 2 | 1.2·10⁻¹ | 6 | 4.8·10⁻² |
| 0.30 | 0.04 | 2 | 8.3·10⁻² | 2 | 7.3·10⁻³ |
| 0.50 | 0.20 | 8 | 1.1·10⁻¹ | 4 | 3.8·10⁻² |
| 0.70 | 0.28 | 9 | 1.1·10⁻¹ | 6 | 3.0·10⁻² |
| 0.85 | 0.36 | 9 | 8.7·10⁻² | 4 | 7.6·10⁻³ |
| 1.00 | 1.00 | **0** | 6.8·10⁻³ | 0 | 0 |

**Both extremes have zero perimeter and both give Θ = 0.** In between, as soon as
the perimeter stops being zero, the asymmetry jumps by an order of magnitude and
stays there: it does not grade with the size of the interface, it switches on
with its existence.

And note that the hypoxic **fraction** does not work as a coordinate: 0.04 and
1.00 are both small values of apparent disorder and give opposite results. The
perimeter separates them. This confirms the prediction of §5.4 but corrects the
quantity: it is not how much hypoxia there is, it is **how much boundary it
has**.

### 12.5 Final statement

> Vascular adaptation loses the variational structure when the hypoxic set
> acquires an interior boundary. Sensor-actuator collocation (Λ ∈ {0, I}, proved
> equivalent to Λ being spectral for the tissue Laplacian) removes the dominant
> source of asymmetry but not all of it, because the vascular operator S′ is not
> symmetric either; the residue is an order of magnitude smaller and the spectrum
> is real only when it falls below the gaps. The order parameter is neither b₁
> nor the hypoxic fraction: it is the **perimeter of ∂Λ**.

It is testable in routine histology: the perimeter of the pimonidazole-positive
area, normalized, should predict the degree of vascular disorder better than the
hypoxic fraction and better than any topological descriptor of the network.


---

## 13. The positive-realness criterion: the one that does work

Positive realness does not give a real spectrum, which was asking of it what it
does not promise, but it gives something more useful for the question of the
draft: **stability guaranteed at any gain**, with a certificate. Implemented in
`NoriaModel.passivity`, measured in `run_passivity.py`.

### 13.1 The criterion

We write the Jacobian as J = J_s − λ·K, with J_s the shear arm (projected
gradient) and K = M_tis·S′ the tissue loop. Taking **P = diag(ℓ/η)**, the inverse
of the metric of the gradient flow:

> S := sym(P·J_s) ≺ 0  (the open loop is stable)
> Q := sym(P·K)
>
> If **Q ⪰ 0**, the loop is **passive** and V = xᵀPx is a Liapunov function for
> **every λ > 0**: there can be no Hopf bifurcation at any gain.
> If not, the guarantee is lost at **λ\* = 1/μ_max**, with μ_max the largest
> generalized eigenvalue of the pair (Q, −S).

λ\* is a rigorous lower bound on the critical gain. Two advantages over Θ: it has
no denominator that vanishes near the bifurcation, and **it has units of gain**,
so the distance to the oscillatory regime is measured on the physical knob and
not on a factor invented by hand.

### 13.2 What it measures

Sweep of the hypoxic interface, λ fixed at 2× the equilibrium scale of each cell:

| q | hypox | **perim ∂Λ** | λ_min(Q) | λ | **λ\*** | λ\*/λ | cplx | Θ | Re_max |
|---|---|---|---|---|---|---|---|---|---|
| 0.00 | 0.00 | **0** | — | — | **∞** | ∞ | 0 | 0 | — |
| 0.15 | 0.04 | 2 | −2.1·10⁻³ | 164 | 20.1 | 0.12 | 6 | 4.8·10⁻² | −1.0·10⁻¹ |
| 0.50 | 0.20 | 8 | −7.9·10⁻³ | 38.5 | 6.24 | 0.16 | 4 | 3.8·10⁻² | −2.8·10⁻² |
| 0.85 | 0.36 | 9 | −1.5·10⁻² | 18.5 | 4.12 | 0.22 | 4 | 7.6·10⁻³ | −2.1·10⁻² |
| 1.00 | 1.00 | **0** | −1.1·10⁻¹ | 0.795 | **∞** | ∞ | 0 | 0 | −1.6·10⁻³ |

> In the two rows of zero perimeter, μ_max ≤ 0 and λ\* = ∞: no gain can
> destabilize the fixed point, with an explicit Liapunov certificate. As soon as
> the perimeter stops being zero, λ\* becomes finite.

**Warning: this does NOT survive a change of size.** See §14.3. At n = 36 with
∂Λ = ∅ one gets λ\* = 4.62, finite. The implication "perimeter 0 ⟹
unconditional stability" holds on the 25-node network where it was measured and
not on the 36-node one. It is withdrawn as a general statement; what survives is
λ\* as a tool.

Note the row q = 1.00: λ_min(Q) = −0.105, the naive passivity test fails, and yet
λ\* = ∞. That is, **λ_min(Q) < 0 is not enough to lose the guarantee**; the
generalized problem has to be solved. It is another instance of the same thing we
keep seeing: norms and isolated minima mislead, the correct spectral problem does
not.

### 13.3 What it does NOT measure, and it is worth saying so

* **λ\* is conservative.** Re_max is still negative in every cell, that is, the
  system is in fact stable even though λ exceeds λ\* by a factor of 5 to 8. The
  criterion gives a sufficient bound, not the real critical gain.
* **The dimensionless margin λ\*/λ does not grade with the perimeter** (0.12,
  0.16, 0.22 for perimeters 2, 8, 9): the dependence goes in the opposite
  direction to the one I expected. What is sharp is the binary fact perimeter = 0
  ⟺ λ\* = ∞, not a scaling law. I do not report it as one.
* And it still says nothing about the **reality** of the spectrum: Θ > 0 coexists
  with guaranteed stability. That is not a failure of the criterion: it is the
  situation the draft called "Θ is dynamically mute", now quantified.

### 13.4 What replaces what

| question | correct tool |
|---|---|
| is there a potential? | Θ (invariant, but ill conditioned near the bifurcation) |
| can it oscillate at any gain? | **λ\*** (positive realness, with a certificate) |
| how far from variational, globally? | force decomposition / quasipotential (`LITERATURE.md` §5) |
| what switches it on? | perimeter of ∂Λ |

The statement that closes the program:

> Vasculature whose tissue has no hypoxic interface, either fully perfused or
> fully ischemic, is **unconditionally stable**: no angiogenic gain makes it
> oscillate, and there is a certificate. The appearance of an interior hypoxic
> boundary is what opens the possibility, and λ\* measures how much margin is
> left.

It is the rigorous version of the "factor of 2.5" of the draft, which there came
from scaling a term of the linearization by hand and which its own author
declared not to be a physical knob. λ\* is one.


---

## 14. Audit of the code and the methodology

`selfaudit.py`. What is checked and what comes out.

### 14.1 What is right

**J is affine in λ** to machine precision (error 2.4·10⁻¹⁶ at λ = 2, 4.6·10⁻¹⁶
at λ = 3). `passivity` assumes it when computing K = (J_s − J)/λ, and the
assumption is correct: dr is affine in λ, the denominator of the multiplier does
not depend on λ, hence μ is affine and so is J. The criterion of §13 is well
founded.

**The cache does not contaminate.** `passivity` copies the `__dict__` to build
the shear arm; touching the Green operator cache beforehand gives an identical
λ\* = 64.71. There is no state leak.

**The cells of the interface sweep do converge.** Tightening the tolerance to
10⁻⁵, kkt drops to 2·10⁻⁶ with `trustworthy = True`, and Θ and the number of
complex eigenvalues **do not change** (4.77·10⁻², 6 complex, identical). The
result did not depend on the convergence. But, and this is a defect of method,
the tables published in §12.4 and §13.2 were generated with the looser tolerance
and kkt between 10⁻⁵ and 4·10⁻⁵, **above my own reliability threshold**. They
have to be regenerated.

### 14.2 What is missing, in order of severity

1. **Everything is done on networks of 25 to 49 nodes.** 120 to 208 edges. There
   is not a single finite-size analysis in the whole work. For a problem where
   paper B itself proves that the collapse exponent **drifts with n** (from 0.555
   to 0.675 between n = 8 and 64), that is not a detail.
2. **There is no replication.** Almost every number comes from one realization,
   one seed, one b. And when I tried two seeds, they gave results **identical to
   every digit** (λ\* = 6.24, perimeter 8, Θ = 3.83·10⁻² for sd = 0 and 1), which
   means my seeds do not explore different basins: I have no evidence at all
   about the multiplicity of fixed points that paper B guarantees exists.
3. **There is no independent implementation.** The analytic Jacobian is validated
   against finite differences of the same code. If `state()` has a bias, both
   inherit it.
4. **The numbers in the documentation do not verify themselves.** There is no
   regression test: if a change moves a result, nothing warns.
5. **The threshold `trustworthy < 10⁻⁵` is arbitrary.** It is calibrated against
   nothing; it should be set from how much Θ moves when the step is tightened.
6. **`audit.py` uses a module-level random generator** consumed in order, so the
   results depend on the order in which the tests are called.
7. No unit test of `b1` (union-find) or of `host_path`. `minimize_D` modifies
   `self.dead` as a side effect.

### 14.3 And the serious defect: the central result does not survive size

| n | seed | b | case | perim | kkt | λ\* | cplx | Θ |
|---|---|---|---|---|---|---|---|---|
| 25 | 0 | 1.6 | Λ = I | 0 | 3.7·10⁻⁶ | **∞** | 0 | 0 |
| 25 | 0 | 1.6 | proper | 8 | 4.4·10⁻⁶ | 6.24 | 4 | 3.8·10⁻² |
| 25 | 1 | 1.6 | Λ = I | 0 | 1.7·10⁻⁶ | **∞** | 0 | 0 |
| 25 | 1 | 1.6 | proper | 8 | 1.9·10⁻⁶ | 6.24 | 4 | 3.8·10⁻² |
| **36** | 0 | 1.6 | **Λ = I** | **0** | 4.2·10⁻⁶ | **4.62** | 0 | 0 |
| **36** | 0 | 1.6 | proper | 4 | 3.8·10⁻⁶ | **5.42** | 2 | 2.2·10⁻² |
| 25 | 0 | 2.4 | Λ = I | 0 | 3.2·10⁻⁶ | ∞ | **2** | 1.1·10⁻³ |

Two failures:

* **At n = 36 with zero perimeter, λ\* = 4.62, finite.** The unconditional
  stability of §13.2 does not survive the change of size.
* **The order reverses:** at n = 36, λ\* is *larger* with an interface (5.42)
  than without it (4.62). If the perimeter were the control, it should be the
  other way round.

> The result of §13.2 holds on the 25-node network where it was measured, and not
> on the 36-node one. It is **withdrawn as a general statement.** What survives
> is λ\* as a well founded tool, not the conclusion I drew with it.

### 14.4 What has to be done before writing anything

1. A size sweep n = 25, 36, 49, 64, 100, 144 of the pair (perimeter, λ\*), with 8
   seeds and 3 values of b. It is the first job for the cluster and it must be
   done **before** the (b, λ) sweep, not after.
2. Real multistart: structurally different initializations (uniform, star, tree,
   Dirichlet), as in the protocol of paper B, to probe basins and not repeat the
   same one.
3. Reimplement `state()` independently, with another Kirchhoff formulation, a
   pseudoinverse instead of a reduced system, and compare.
4. A regression test that pins the numbers quoted in the documentation.
5. Calibrate the `trustworthy` threshold by measuring the sensitivity of Θ to the
   step.


---

## 15. Audit 2: the modeling decisions

The previous audit (§14) reviewed the code. This one reviews the **model**, which
is where the serious problems were. `audit2.py`.

### 15.1 The diffusion length is in NETWORK units, not domain units

The tissue operators are (kI + D_O·L)⁻¹ and (I + D_m·L)⁻¹ with **L the unweighted
Laplacian of the lattice**. The resulting diffusion length, √(D_O/k_cons), is in
**network steps**: as the lattice grows with D_O fixed, the diffusion scale
shrinks relative to the domain. With D_O = 1 it goes from 0.20 to 0.14 of the
side of the domain between nx = 5 and 7.

That **confounds any size sweep**, including the one I recommended in §14.4. And
it is not only this: the number of realizations of the ensemble is M = N−1, so
the fluctuating load also changes character with size (M = 24, 35, 48).

I checked it by scaling D ∝ n² to fix the relative diffusion length:

| nx | D_O | ℓ_dif/L | perim | λ\* |
|---|---|---|---|---|
| 5 | 1.00 | 0.200 | 0 | **∞** |
| 6 | 1.00 | 0.167 | 0 | 4.62 |
| 7 | 1.00 | 0.143 | 0 | 2.40 |
| 5 | 1.00 | 0.200 | 0 | **∞** |
| 6 | 1.44 | 0.200 | 0 | 5.47 |
| 7 | 1.96 | 0.200 | 0 | 2.79 |

**The scaling does not rescue the result.** With the diffusion length fixed
relative to the domain, λ\* keeps falling: ∞ → 5.47 → 2.79. That is, the
unconditional stability of §13.2 was an artifact of a small system and not of the
diffusion confound. Worse: λ\* decreases monotonically with n, which suggests
**λ\* → 0 in the thermodynamic limit**, and then the certificate is of no use at
all on a large network. This has to be checked before using λ\* for anything.

### 15.2 The "tissue" is almost all boundary

| nx | N | boundary nodes | % |
|---|---|---|---|
| 5 | 25 | 16 | **64.0** |
| 6 | 36 | 20 | 55.6 |
| 7 | 49 | 24 | 49.0 |
| 12 | 144 | 44 | 30.6 |
| 16 | 256 | 60 | 23.4 |

On the networks where I measured everything, **between half and two thirds of the
nodes are boundary**. There is no bulk. For a work whose thesis is that what
matters is an **interface inside the tissue**, measuring it in a system that is
almost all external interface is an elementary design error. Nothing below
nx = 12 should have been used to speak about interfaces, and even there the
boundary is still 31 %.

### 15.3 The hypoxic fraction is an INPUT, not a result

O\* is set as a quantile of the field O of the reference state itself. What is
asked for is what is obtained:

| quantile requested | hypoxic fraction obtained |
|---|---|
| 0.20 | 0.19 |
| 0.50 | 0.50 |
| 0.80 | 0.78 |

I did it to avoid the cross-calibration artifact of §8.2 of the draft, and in
that it works. But it has a price I did not declare: **the size of the hypoxic
set is a design variable, not a prediction of the model.** When I then claim that
"the hypoxic interface controls Θ", I am correlating Θ with something I imposed
myself. It is not entirely circular, since Θ might not have responded, but it is
far from a clean observation.

The right thing would be to fix O\* as a **physiological** parameter (a threshold
oxygen partial pressure, the same in every cell) and let the hypoxic fraction
come out of the network. Then hypoxia would be a result and the contrast would
have the value I attributed to it.

### 15.4 The model has never been calibrated against anything

κ_c, D_O, k_cons, D_m, O\*, β, η: seven parameters, none identified from data.
Every figure in the work is in arbitrary units, and there is no sensitivity
analysis to any of them except λ and b. For a model that aspires to predict a
histological observable, that is the hole at the bottom.

### 15.5 What all this means

The three audits together leave this:

**Solid:** the analytic Jacobian, the tree lemma, Theorems 1 and 2, Murray's laws
and x = 2 + b, the invariance of Θ, the commutation of the tissue operators, the
affinity of J in λ and the construction of λ\*.

**Refuted by myself:** the topological gate (§11), the fluctuating-demand
hypothesis (§11.1), the implication Λ = I ⟹ real spectrum (§12.3), and the
unconditional stability at zero perimeter (§14.3, §15.1).

**Worthless until redone:** everything quantitative measured below nx = 12, which
is almost everything in these documents.

The correct order of work is neither the (b, λ) sweep nor even the size sweep: it
is **first** to fix O\* as a physical parameter instead of a quantile, **second**
to decide how D_O and D_m scale with size and justify it, **third** to repeat
everything at nx ≥ 12 with real multistart, and only **then** to look at whether
any result is left.


---

## 16. The corrections applied

`run_design.py` implements the corrected protocol. What changes and what is seen
on changing it.

### 16.1 O\* becomes a physical parameter

Before: O\* = quantile q of the field O of the reference state ⇒ the hypoxic
fraction was an input (you asked for 0.20, you got 0.19).
Now: O\* = `O_frac` × O_max of the **healthy** state, fixed once and used in
every cell; **the hypoxic fraction is an output**. `O_frac` is swept, which is a
partial-pressure threshold, and the resulting hypoxia is measured.

An immediate and unpleasant effect: the useful window is narrow. With
O_frac = 0.5 nothing is hypoxic and with 1.5 everything is, because the field O
on these lattices has a range smaller than a factor of two. Partial hypoxia,
which used to be imposed at will, has to be hunted for here.

### 16.2 Diffusion is specified in domain units

`Net.diffusion(ld_rel, lm_rel)` returns D_O and D_m from diffusion lengths
expressed as a fraction of the side of the domain, and recomputes them at each
size. Without this, a size sweep with D fixed changes the physics while you
believe you are changing only n (§15.1).

### 16.3 Interface measured only in the interior, and nx ≥ 12

`NoriaModel.hypoxic(k, interior_only=True)` measures fraction and perimeter
discarding the boundary nodes, and also returns a dimensionless perimeter (cut
edges over available edges). `run_design.py` rejects nx < 12 unless
`--allow-small` is given.

### 16.4 Real multistart, and what it reveals

Before, two seeds gave results identical to every digit: they were noise around
the same start. Now the starts are structurally different (uniform, shortest-path
tree, minimum spanning tree, Dirichlet).

> Spread of the dissipation across starts: **0.413**, that is 41 %.

That is the non-convexity of paper B finally appearing in our own figures. Every
earlier result that quoted "one seed" was measuring a local minimum without
knowing it, and the real spread between basins is of order 40 %, not 1 %.

### 16.5 And a new finding that complicates the story further

Sweep of O\* at λ = 2·λ_eq, nx = 8, measuring the interior only:

| O\*/O_max | interior hypox | interior perim | b₁ | kkt | reliable | cplx | Θ | λ\* |
|---|---|---|---|---|---|---|---|---|
| 0.70 | 0.00 | 0 | 0 | 2.2·10⁻¹ | **no** | 2 | 2.0·10⁻¹ | — |
| 0.90 | **0.00** | **0** | 12 | 1.5·10⁻⁶ | yes | **2** | **2.1·10⁻²** | 3.31 |

> **Θ = 2.1·10⁻² with zero hypoxic nodes in the interior and zero interior
> perimeter**, at a converged fixed point.

The hypoxia is **all on the boundary of the domain**, and it still moves the
dynamics: the morphogen is emitted by the boundary and read by interior vessels.
That is, at these sizes the "interface" that governs the result is the **external
boundary of the domain**, not an internal interface of the tissue. It is the
cleanest refutation of the perimeter hypothesis, and it only appears on measuring
interior and boundary separately, which I was not doing until now.

Consequence: the size problem of §15.2 is worse than I estimated. It is not
enough for the boundary to be a minority; the morphogen field generated at the
boundary must not reach the region where the measurement is made. With
ld_rel = 0.2 and lm_rel = 0.3, the boundary morphogen crosses **a third of the
domain**.

### 16.6 Boundary decision: periodic in the transverse direction

Of the three options (lower lm_rel, periodic boundary, a much larger domain), the
one that solves the problem without falsifying the physics is to close the
**transverse direction**: only two boundaries are left, the arterial inlet and
the outlet, which is what a slice of perfused tissue really has. The other two do
not eliminate the artifact, they only dilute it.

Implemented as `Net(..., periodic_y=True)`, with a minimum-image convention for
the lengths. It is now the **default** of `run_design.py` (`--open-boundary`
recovers the open one). It requires an even ny, because of the parity of the row
shift when closing the cylinder.

| nx = 12 | N | E | boundary fraction | degrees | lengths |
|---|---|---|---|---|---|
| open | 144 | 385 | 0.31 | 2,3,4,5,6 | all 1.000 |
| **periodic** | 144 | **408** | **0.17** | **3,5,6** | all 1.000 |

The boundary falls from 31 % to 17 %, and the interior becomes homogeneous of
degree 6.

### 16.7 First run with everything corrected

nx = 12, periodic, physical O\*/O_max = 0.9, lm_rel = 0.15, b = 1.6:

* healthy reference state **converged** (kkt 4.3·10⁻⁶), b₁ = 138;
* **spread of 35.5 %** across three structurally different starts;
* at λ = 2·λ_eq: interior hypoxic fraction **0.01**, interior perimeter **3**,
  dimensionless perimeter 0.009.

That is, for the first time there are **small, genuine interior hypoxic patches**
instead of boundary hypoxia or saturated hypoxia. That is the regime in which the
interface hypothesis can really be tested.

The cell with λ > 0 **does not converge** with 4000 steps (kkt 6.4·10⁻³,
`trustworthy` false) and so I do not report its Θ. At this size the roughly
200,000 iterations of the default are needed, which is minutes per cell and hours
per sweep: cluster work, not session work.

### 16.8 The sweep that has to be run, and in what order

`run_local.py design` is now the first set of jobs, ahead of `theta`, `reconcile`
and `cooption`:

```bash
python run_local.py design --workers 26 --threads 2 \
    --sizes 12 16 20 24 --o-fracs 0.8 0.9 1.0 1.1 --seeds 4
```

64 cells, each with four values of λ and seven structural starts. It sweeps
**size** and **physical oxygen threshold**, which are the two variables the
audits flagged as uncontrolled, and leaves the hypoxic fraction, the perimeter
and Θ as outputs. Until that is done, no number in these documents below nx = 12
should be quoted.

### 16.6 Status

The protocol is corrected and the code implements it. **I have not measured
anything with it again**, because doing it properly requires nx ≥ 12 with
multistart, which is hours on the cluster and not minutes here. What the
corrected protocol has done, in the two smoke tests that fit, is knock down one
more hypothesis (§16.5) and uncover a 41 % spread between basins that I was not
seeing before.


---

## 17. A confound in the normalization of λ

Throughout the project I have given λ in multiples of
λ_eq = median(shear) / median(|m|). In the physically interesting regime that
breaks: when the hypoxia is a small patch, the **median** of |m| is almost zero
and λ_eq blows up.

| O\*/O_max | hypox | med\|m\| | max\|m\| | λ_eq(median) | λ_eq(maximum) |
|---|---|---|---|---|---|
| 0.85 | 0.236 | 1.4·10⁻⁴ | 1.1·10⁻³ | **52.9** | 6.63 |
| 0.90 | 0.417 | 5.2·10⁻⁴ | 2.0·10⁻³ | 14.2 | 3.70 |
| 0.95 | 0.750 | 1.2·10⁻³ | 3.1·10⁻³ | 5.98 | 2.41 |
| 1.00 | 0.993 | 2.4·10⁻³ | 4.3·10⁻³ | **3.05** | 1.72 |

λ_eq varies by a **factor of 17** with O_frac, which is precisely the control
variable: in sweeping the oxygen threshold I was sweeping the gain at the same
time without knowing it. With λ_eq blown up, the runs applied an enormous push,
the network pruned to b₁ ≈ 49 and **abolished the hypoxia** (0.8 %); the "small
interior patches" of §16.7 were a consequence of that, not a physical regime.

**Correction:** λ is given in absolute terms. `run_design.py` uses `--lams` and
saves the scales (shear_med, |m|_med, |m|_max, both λ_eq) only as a diagnostic.

## 18. First clean cells (nx = 12, periodic, physical O\*, absolute λ)

All converged and with `trustworthy` true. Full table in
`results/design_n12.tsv`.

| λ | O\*/O_max | hypox | perim | b₁ | kkt | cplx | Θ | λ\* |
|---|---|---|---|---|---|---|---|---|
| 0 | 0.90 | 0.300 | 50 | 138 | 2.1·10⁻⁷ | **0** | **0** | **∞** |
| 2 | 0.85 | 0.067 | 15 | 136 | 7.4·10⁻⁸ | 6 | 1.26·10⁻² | 2.28 |
| 2 | 0.90 | 0.108 | 17 | 123 | 2.3·10⁻⁷ | 14 | 9.66·10⁻³ | 0.172 |
| 2 | 0.95 | 0.125 | 19 | 119 | 5.3·10⁻⁷ | 10 | 5.27·10⁻³ | 0.251 |
| 2 | 1.00 | 0.142 | 23 | 113 | 2.0·10⁻⁷ | 8 | 2.87·10⁻³ | 0.292 |

**The λ = 0 control is clean:** Θ = 0 exactly, zero complex eigenvalues, λ\* = ∞,
and that with a hypoxic perimeter of 50, the largest in the whole table. The
variational structure of the reciprocal regime holds at the correct size and
design.

**And the interface hypothesis comes out with the sign reversed.** As the
perimeter grows from 15 to 23, Θ **falls** from 1.26·10⁻² to 2.87·10⁻³,
monotonically. The λ = 0 row finishes it off: perimeter 50, the largest, and
Θ = 0.

The reading that fits all five rows: **the perimeter is not a cause, it is a
consequence**. λ is the only driver; the network responds to the morphogen by
repairing the hypoxia, so that on switching λ on the perimeter falls from 50 to
15 to 23. Within the λ = 2 series, the cells with a more demanding O\* keep more
interface **because the network repairs it less well**, and at the same time they
have fewer loops (b₁ from 136 to 113) and less Θ. Interface and Θ anticorrelate
because both follow how much the network has been able to remodel, not because
one causes the other.

**I do not attribute.** With five cells, one seed and a single non-zero λ, Θ, b₁,
the hypoxia and the perimeter all covary. The only thing established is: (i) the
λ = 0 control gives Θ = 0 with the largest interface in the table, which
**refutes the perimeter hypothesis in its causal form**; (ii) with λ > 0 there is
a robust, converged Θ > 0 in a system of acceptable size.

What is missing in order to attribute: sweep λ at fixed O\* (separates the driver
from the effect), replicate across seeds, and go up to nx = 16, 20, 24. That is
`run_local.py design`.

## 19. The sweep of λ at fixed O\*: the driver identified

nx = 12, periodic, O\*/O_max = 0.90, all converged and reliable:

| λ | hypox | perim | b₁ | kkt | cplx | Θ | λ\* | λ\*/λ |
|---|---|---|---|---|---|---|---|---|
| 0 | 0.300 | 50 | 138 | 2.1·10⁻⁷ | 0 | **0** | ∞ | ∞ |
| 0.5 | 0.275 | 50 | 138 | 3.1·10⁻⁷ | 2 | 1.33·10⁻⁴ | 4.23 | **8.5** |
| 1 | 0.217 | 47 | 136 | 2.3·10⁻⁹ | 10 | 3.68·10⁻³ | 2.62 | **2.6** |
| 2 | 0.108 | 17 | 123 | 2.3·10⁻⁷ | 14 | 9.66·10⁻³ | 0.172 | **0.09** |
| 5 | 0.050 | 11 | 102 | 1.8·10⁻⁶ | 14 | 1.16·10⁻² | — | — |

Four monotone, clean series, with the control variable isolated:

* **Θ rises with λ**: 0 → 1.3·10⁻⁴ → 3.7·10⁻³ → 9.7·10⁻³ → 1.16·10⁻². The
  threshold lies between λ = 0 and 0.5, and Θ saturates above λ = 2.
* **The perimeter FALLS with λ**: 50 → 50 → 47 → 17 → 11. The network repairs the
  hypoxia the stronger the angiogenic push.
* **b₁ falls**: 138 → 138 → 136 → 123 → 102.

> With O\* fixed, Θ and the perimeter of the interface move in **opposite
> directions**. It is the same sign as in the O\* sweep of §18, now obtained by
> the complementary route. The perimeter hypothesis is **refuted in both
> directions**: it is not a cause of Θ, it is a side effect of the same driver,
> λ, which reduces it while increasing Θ.

The driver is λ, and that is all. Interface, loops and hypoxia are all outputs
that decrease with it.

### 19.1 The passivity certificate is lost where Θ takes off

λ\*/λ crosses 1 between λ = 1 (2.6) and λ = 2 (0.09), which is exactly where Θ
goes from 3.7·10⁻³ to 9.7·10⁻³ and the number of complex eigenvalues stabilizes
at 14. The Liapunov certificate is lost just when non-reciprocity stops being
marginal. I do not claim this is causal with five points, but it is the first
time two independent diagnostics, one spectral and one of passivity, point at the
same value of a physical knob.

At λ = 5, λ\* comes out undefined because sym(P·J_s) stops being negative
definite: the shear arm itself is no longer stable in that metric. The criterion
of §13 **is not applicable** there, and it is better to say so than to report a
number.

### 19.2 What this leaves for the draft

The λ ≈ 1 to 2 of this table is the candidate to replace the "factor of 2.5" of
§5.2.2 of the draft, with three differences: it is on a physical knob of the
model and not on an invented scaling factor; it comes out of two independent
diagnostics; and it has a fixed point converged to 10⁻⁹ to 10⁻⁶ behind each cell.


---

## 20. Scaling with size: the signal weakens

Same operating point (O\*/O_max = 0.90, λ = 2, periodic, b = 1.6), two sizes,
both converged:

| nx | N | E | hypox | perim | b₁ | kkt | cplx | max\|Im μ\| | max\|Re μ\| | Θ |
|---|---|---|---|---|---|---|---|---|---|---|
| 12 | 144 | 408 | 0.108 | 17 | 123 | 2.1·10⁻⁶ | 14 | 6.28·10⁻⁴ | 6.50·10⁻² | 9.66·10⁻³ |
| 16 | 256 | 736 | 0.103 | 23 | 229 | 4.1·10⁻⁶ | 10 | **1.64·10⁻⁴** | 4.11·10⁻² | **3.99·10⁻³** |

The hypoxic fraction is the same (0.108 against 0.103), so it is not a hypoxia
effect. And the fall **is not a normalization artifact**: separating numerator
and denominator, max\|Im\| falls by a factor of 3.8 while max\|Re\| falls only
1.6. That is, **the non-reciprocal part of the spectrum weakens faster than the
dissipative part as the system grows**.

Fitting a power law with only two points (which is little, and I say so):
max\|Im\| ~ N^(−2.3), max\|Re\| ~ N^(−0.8), Θ ~ N^(−1.5).

> If that trend holds, **Θ → 0 in the thermodynamic limit** and the
> non-reciprocal phase is a finite-size phenomenon. It is the same direction λ\*
> was going (∞ → 4.62 → 2.40 in §15.1), now in the spectral diagnostic.

**This is the most important thing left to decide**, ahead of the λ or the O\*
sweep: if the signal dies out with size, there is no physical phenomenon to
report, however well converged each cell is. Two points are not a trend; nx = 20
and 24 are needed, which do not fit on a single-core machine (the cost per step
grows as N³) and are hours on the cluster.

And it is worth anticipating the two outcomes:

* **If Θ stabilizes** above nx = 20, there is a genuine non-reciprocal regime and
  the work has an object.
* **If it keeps falling as N^(−1.5)**, the honest conclusion is that the
  non-reciprocity of this model is a small-network effect, and that has to be
  said in the paper instead of sweeping more parameters on 144-node networks.


---

## 21. Scaling with size, with three points and extensive metrics

The third size contradicts the extrapolation of §20, and it is worth recording:
the fit Θ ~ N^(−1.5) came from two points and **does not survive the third**. It
is exactly the error I warned against when presenting it.

O\*/O_max = 0.90, λ = 2, periodic, b = 1.6, all three converged:

| nx | N | modes | cplx | frac cplx | Σ\|Im\| | Σ\|Im\|/n | max\|Im\| | max\|Re\| | Θ |
|---|---|---|---|---|---|---|---|---|---|
| 12 | 144 | 265 | 14 | 0.053 | 1.63·10⁻³ | 6.15·10⁻⁶ | 6.28·10⁻⁴ | 6.50·10⁻² | 9.66·10⁻³ |
| 16 | 256 | 483 | 10 | 0.021 | 6.66·10⁻⁴ | 1.38·10⁻⁶ | 1.64·10⁻⁴ | 4.11·10⁻² | 3.99·10⁻³ |
| 20 | 400 | 793 | **32** | 0.040 | 7.87·10⁻⁴ | 9.92·10⁻⁷ | **1.50·10⁻⁴** | 2.79·10⁻² | 5.38·10⁻³ |

What is seen with numerator and denominator separated:

* **max\|Im\| falls and then flattens**: 6.28·10⁻⁴ → 1.64·10⁻⁴ → 1.50·10⁻⁴. The
  last step is only −9 %.
* **max\|Re\| keeps falling**: 6.50 → 4.11 → 2.79 (·10⁻²), a −32 % in the last
  step.
* That is why Θ **rebounds** at nx = 20: the numerator stabilizes while the
  denominator keeps shrinking.

If that holds, Θ does not die out: it **grows** asymptotically. But these are
three points and the step 16 → 20 is short; I do not claim it.

The extensive metrics do not help as much as I expected: the fraction of complex
modes goes 0.053 → 0.021 → 0.040, with no trend, and Σ\|Im\|/n decays
monotonically. The only indicator with clean behavior is **max\|Im\|**, which
flattens. It would be the candidate order parameter for the size sweep, ahead of
Θ.

## 22. λ\* was fragile, and now we know why

At nx = 16 and 20, λ\* came out undefined because sym(P·J_s) had **one** positive
eigenvalue, of order 10⁻⁶, the size of the convergence residual, not an
instability of the open loop. It is corrected by deflating the nearly neutral
subspace instead of abandoning the criterion.

But in doing so a worse fragility appeared, and I measure it before using it:

| deflation tolerance | λ\* at nx = 12 / 16 / 20 |
|---|---|
| 10⁻³ · scale | 4.52 / 4.69 / 3.63 |
| 10⁻⁴ · scale | 4.52 / **0.189** / 3.63 |
| 10⁻⁵ · scale | **0.172 / 0.189 / 0.123** |
| 10⁻⁶ · scale | **0.172 / 0.189 / 0.123** |

λ\* swings by a factor of 30 depending on how many nearly neutral modes are
deflated. With loose tolerances the criterion deflates **genuinely dissipative**
modes and returns an optimistic margin.

But it converges: below 10⁻⁵ the result stabilizes, and then

> **λ\* ≈ 0.12 to 0.19 at all three sizes**, with N from 144 to 400.

That is, the certified passivity margin **does not depend on size**, against what
the series ∞ → 4.62 → 2.40 of §15.1 suggested, which was contaminated by this
same problem. The default becomes 10⁻⁶ · scale, minimal deflation.

Consequence for §19.1: the crossing λ\*/λ = 1 between λ = 1 and λ = 2 has to be
recomputed with minimal deflation before leaning on it. With a stable λ\* ≈ 0.15,
the operating point λ = 2 is a factor of 10 to 16 above the certified margin, at
any size.


---

## 23. Finite-element tissue: stage one

`src/fem_tissue.py`, option `tissue="fem"`. Up to here the tissue was discretized
with the **unweighted Laplacian of the graph of the vascular network itself**,
which has three consequences already documented (§15.1, §16.2): the diffusion
length is in network steps and not in domain units; the constant relating the
graph Laplacian to −∇² depends on the geometry of the lattice and was never
fixed; and the tissue has no geometry of its own, it inherits that of the
vessels.

With P1 on the triangles of the lattice the tissue equations go to their weak
form:

> oxygen: (k_cons M + D_O K) O = A_ne s
> morphogen: (M + D_m K) m_nodal = **M** h

`A_ne s` is already a load vector: a uniform line source over a segment
distributes S_e/2 to each end, which is exactly the integral of the P1 functions.
The reading `A_en` is the P1 interpolation at the midpoint. The only structural
change in the whole chain is the **M on the right-hand side of the morphogen**,
because h is a field and not a load.

### 23.1 Verification (C15)

| quantity | open | periodic |
|---|---|---|
| K·1 (constants are in the kernel) | 6.7·10⁻¹⁶ | 6.7·10⁻¹⁶ |
| Σ M − area of the domain | 3.6·10⁻¹⁴ | 6.4·10⁻¹⁴ |
| patch test (constant source ⇒ O = f/k) | 5.6·10⁻¹⁶ | 4.4·10⁻¹⁶ |

The analytic Jacobian is still exact with the FEM tissue: against finite
differences it gives 1.5·10⁻⁷ in the worst of the four cases tried (λ = 1, λ = 5,
wall cost, conducted channel), the same floor as with the graph.

### 23.2 How much it improves, measured

A point source, and a comparison with the exact Green function K₀(r/ℓ)/(2πD)
**fitted in the same way in all three cases**, so that the bias of the fit
cancels and what is left is discretization error:

| nx | ℓ requested | ℓ continuum | ℓ graph | ℓ FEM | graph error | FEM error |
|---|---|---|---|---|---|---|
| 12 | 2.20 | 2.434 | 3.817 | 2.690 | **+56.8 %** | **+10.5 %** |
| 16 | 3.00 | 3.332 | 5.421 | 3.773 | +62.7 % | +13.2 % |
| 20 | 3.80 | 4.140 | 6.871 | 4.780 | +66.0 % | +15.4 % |
| 24 | 4.60 | 5.070 | 8.391 | 5.805 | +65.5 % | +14.5 % |

Two things. The error falls from about 65 % to about 14 %, a factor of 4.5. And,
what matters more for the size sweep, **it stops drifting**: the graph goes from
+57 % to +66 % with n, the FEM stays flat between +10 % and +15 %.

### 23.3 What this says about stage two

The residual 10 to 15 % is pure discretization: with mesh spacing 1 and ℓ between
2.2 and 4.6, there are only 2 to 5 elements per diffusion length. To get below
5 % one would need ℓ ≳ 8 spacings, that is nx ≥ 41 with ld_rel = 0.2, or a tissue
mesh **finer than the vascular lattice**.

That is exactly what stage two buys: decoupling the mesh from the network and
coupling the vessels as embedded line sources (the 1D-3D problem of d'Angelo and
Quarteroni). Stage one, besides fixing the units, gives the measure of how much
is needed.

**The runs published so far use `tissue="graph"`**, which remains the default so
as not to invalidate the existing series. Before closing any number it is worth
repeating the size sweep with `--tissue fem`, since that is where the graph was
drifting.


## 24. Angiogenesis: the sprout, and why it would not take

`NoriaModel.sprout` and `NoriaModel.grow`, experiment `grow`.

Up to here the death of edges was absorbing **forever**, so that the network
could only thin out: angiogenesis was structurally excluded from the model, not
by the physics but by that rule, which I introduced myself to fix the zombie-edge
bug. Eight sections of this document were written with it in place.

The new protocol is the staged growth of paper A (reopening the pruned
connections at each stage) carried over to the case with a morphogenic arm:
relax, sprout, relax. Death is still absorbing **within** a relaxation, which is
what is needed for the support to stabilize; between stages, `sprout` can revive
it.

Which edge sprouts: the dead one with the largest morphogen m_e. It is not a new
knob, it is the field the model already computes, and m_e is defined on every
edge, live or not, because it is the tissue field read at its position. With what
caliber: a fraction of the live median. The sprout **is not imposed**; it is
opened thin and the dynamics decides whether it survives.

### 24.1 RETRACTION: the sprout does not take, and my earlier diagnosis was wrong

The retraction first. Two rounds ago I claimed that "more than half of the closed
edges want to reopen" and therefore that "the physics does admit sprouts, it was
my rule that forbade them". **That measurement was an artifact of the
multiplier**, the same one section 14 documents: I made it with a model with
kmin = 1e-14 and no death mask, so that the edges at the floor entered the
denominator of mu, sank it to 0.0077 and left f = dr > 0 almost everywhere. With
mu computed as it should be (the sprout declared live, dead edges excluded), the
fraction with f > 0 at a realistic seeding caliber is 22 %, not 55 %.

It is the third time in this work that a hijacked multiplier produces a
convincing and false result, and all three times I only detected it on trying to
build something on top of it.

### 24.2 The result: the angiogenic signal points where the sprout cannot survive

With everything computed correctly, on a fixed point at nx = 6, b = 1.6,
lambda = 2, with 36 closed edges and a seeding caliber 0.01 times the live
median:

| | median morphogen |
|---|---|
| **viable** edges (f > 0 on seeding), 8 of 36 | 3.08e-4 |
| **non-viable** edges, 28 of 36 | 4.43e-3 |

> **Spearman(morphogen, f) = −0.805, P = 3.3·10⁻⁹.**
>
> The four edges with the largest morphogen are all non-viable; the four with the
> largest f are all viable.

The correlation is strongly **negative**: where the tissue asks most for a vessel
is exactly where a sprout cannot sustain itself. The mechanism is direct and does
not have to be postulated: a region is hypoxic because the flow does not reach
it, and without flow there is no shear to sustain a new vessel. The marginal cost
on seeding is 3.02 while the morphogen is 3.0e-3; for the morphogen alone to
sustain the sprout one would need **lambda ~ 1000**, against the operating value
of 2.

That gives a reading of futile sprouting, which is a described fact of tumor
vasculature: the tumor sprouts massively toward the hypoxic zones and those
vessels regress. The model says **why**, with no extra ingredient: the signal and
the hemodynamic viability are anticorrelated in a resistance-optimal network.

### 24.3 And viability is not a property of each edge

The control `by="viable"` selects by the adaptation field itself, which no vessel
can know: it serves to separate "the model cannot sprout" from "the signal points
in the wrong place". **It also gives zero turnover**, and the reason matters: the
field is evaluated by seeding all 36 candidates at once, but `sprout` opens only
the best 4, and with 4 open the field is a different one (f = −3.1e-2 on the same
edges that scored positive).

That is, **whether a sprout survives depends on other sprouts opening at the same
time**. Viability is not a property of the edge but of the set that opens
simultaneously. It is the non-convexity of paper B said in terms of growth: the
feasible set is not convex, so there is no local opening criterion, and that is
why not even a per-edge oracle manages to make a sprout take.

### 24.4 What remains open

With reversible death, selection by morphogen, by hypoxia, at random or by
oracle, and seeding calibers between 0.003 and 0.5 of the median, the turnover is
**zero in every case**: D identical to five decimals, b1 constant, hypoxic
fraction constant over six stages. The state is a fixed point of the growth
operator too.

Removing absorbing death, which was my candidate for "the remaining change with
the highest return", **is not enough**. The two routes left, and neither is a
screw of this model:

1. **Collective opening.** Open coordinated sets of edges (a complete path toward
   the hypoxic region, not single edges), which is what a real sprout does: it
   grows guided until it anastomoses. That is a search over paths, not a
   perturbation of one edge.
2. **Growing demand.** Add sinks by stages, so that a pressure drop appears where
   there was none. Angiogenesis is triggered by **new demand**, not by the
   reopening of edges in a fixed demand field.

The second is the one that corresponds to the tumor and the one `cooption`
already begins to touch on the budget side; what is missing is to do it on the
geometry side.

---

## 25. Angiogenesis takes: a viability window in tumor consumption

> **Correction (23 Dec 2026).** What follows is kept as a record, but these
> conclusions no longer hold:
>
> * **The window 1.5 to 5 is not general.** It was measured at a single seeding
>   caliber (0.2 × median), with the network frozen and graph tissue. With FEM
>   tissue and a free caliber it does not close at high consumption. What is
>   general is the critical caliber (§26).
> * **Collective opening does not "close three orders of magnitude".** The ×1000
>   of the single edges and the 8 % of the paths were measured at different
>   seeding calibers.
> * **The shear is not constant across the whole range**: at consumption 1 it is
>   0.0139.
> * **"The same path" in §25.6 was not checked**: the path was searched for again
>   in another state.
> * **"It steals perfusion from the rest" is not demonstrated**: in the model the
>   oxygen exchange falls with caliber, and that also raises the hypoxia.
> * **`--domain-seed` changes nothing** when every node is a sink. The
>   independent replicates come from `nucleation.make_net`.
> * `tumor` runs at a single size even if `--sizes` is passed.

The two routes of §24.4 were implemented and measured. The first (collective
opening) is not enough on its own. The second (growing demand) was badly posed by
me, and on correcting it the first sprout that survives in the whole project
appears.

### 25.1 Collective opening: it comes three orders of magnitude closer, and still fails

`NoriaModel.path_candidates` generates anastomotic paths over the subgraph of
dead edges: for each of the most hypoxic nodes touching a closed edge, Dijkstra
over dead edges, and each pair of reached nodes gives a path u ← t → v with
disjoint branches. `sprout_path` seeds each complete path at a caliber `seed_rel`
times the live median, evaluates the adaptation field on it and keeps the one
with the largest min f over the path, because the weakest edge decides whether
the whole path dies. It is an **oracle**, not biology: no vessel can evaluate f
before growing. It serves to separate "the model admits no collective sprouts"
from "the signal cannot find them".

On the reference fixed point (nx = 12, b = 1.6, λ = 2, O_frac = 0.90, graph
tissue, 266 live edges, 142 closed, kkt = 2.4e-6), with 400 paths evaluated at
two seeding calibers:

| seed_rel | n paths | max min f | median | min | with f > 0 |
|---|---|---|---|---|---|
| 0.50 | 400 | −1.474e−3 | −7.744e−3 | −9.613e−3 | 0 |
| 0.10 | 400 | −1.797e−3 | −1.137e−2 | −1.373e−2 | 0 |

No path is viable. But the decomposition of the best path changes the diagnosis
of §24.2 completely:

| seed_rel | shear η⟨Q²⟩/k² | λm | cost ημg′(k) | deficit |
|---|---|---|---|---|
| 0.50 | 0.011 | 0.002 | 0.0140 | 7.1 % |
| 0.10 | 0.016 | 0.002 | 0.0195 | 7.7 % |

With single edges the marginal cost was 3.02 against a morphogen of 3.0e−3: a
factor of a thousand. With an anastomosis the deficit is **8 %**. Collective
opening closes three orders of magnitude. The mechanism was the right one; what
was missing was the last 8 %.

### 25.2 Perfusion demand alone: a hydraulic shunt, not angiogenesis

`Net.set_sink_weights` raises the extraction of the sinks inside the tumor disk.
At amplitude 2 the best path goes to min f = +1.4e−2, and at any larger amplitude
it stays positive. It looks as if it works, and it does not: **the hypoxic
fraction falls to 0.000 as soon as the amplitude passes 1**.

The reason is structural. In this model the oxygen source is s = β|Q| ℓ χ(k),
proportional to the flow. Raising the extraction raises the flow and with it the
oxygenation. The hypoxia switches off, the morphogen switches off, and what is
left is a path that conducts for purely hydraulic reasons. That is a shunt, not a
sprout.

The error was mine and a gross one: I confused **perfusion demand** (the
Kirchhoff sink) with **oxygen consumption** (the reaction term of the tissue). A
tumor is both, and they do opposite things to the angiogenic signal.

### 25.3 Tumor consumption: the missing term

`NoriaModel.set_consumption` makes the consumption a nodal field and refactors
the oxygen operator. In "graph" it is diag(k_cons) + D_O L; in "fem" the symmetry
is kept with D(√k) M D(√k), which with constant k_cons returns exactly
k_cons · M. The tumor disk multiplies the local consumption.

Sweep of the consumption with the perfusion demand unaltered (nx = 12, λ = 2,
seeding at 0.2 × live median, 100 candidate paths per point):

| consumption | hyp_tum | μ | min f | shear | λm | cost | m_path/m_live |
|---|---|---|---|---|---|---|---|
| 1.0 | 0.077 | 0.01295 | −8.243e−4 | 0.0139 | 0.0015 | 0.0169 | 2.714 |
| 1.5 | 0.808 | 0.01487 | **+2.977e−3** | 0.0169 | 0.0048 | 0.0194 | 1.956 |
| 2.0 | 1.000 | 0.01903 | **+3.162e−3** | 0.0169 | 0.0106 | 0.0249 | 1.632 |
| 2.5 | 1.000 | 0.02280 | **+2.496e−3** | 0.0169 | 0.0149 | 0.0298 | 1.484 |
| 3.0 | 1.000 | 0.02573 | **+1.860e−3** | 0.0169 | 0.0182 | 0.0337 | 1.417 |
| 4.0 | 1.000 | 0.02987 | **+8.881e−4** | 0.0169 | 0.0228 | 0.0391 | 1.357 |
| 5.0 | 1.000 | 0.03267 | **+1.692e−4** | 0.0169 | 0.0258 | 0.0427 | 1.326 |
| 6.0 | 1.000 | 0.03469 | −3.917e−4 | 0.0169 | 0.0280 | 0.0454 | 1.307 |
| 8.0 | 1.000 | 0.03745 | −1.222e−3 | 0.0169 | 0.0308 | 0.0490 | 1.283 |
| 12.0 | 1.000 | 0.04052 | −2.267e−3 | 0.0169 | 0.0338 | 0.0530 | 1.256 |
| 16.0 | 1.000 | 0.04222 | −2.911e−3 | 0.0169 | 0.0354 | 0.0552 | 1.240 |

**There is a window.** The sprout is viable between consumption 1.5 and 5 (as
sampled), and it is not viable either below or above. The shear is constant at
0.0169 over the whole range: what pays for the sprout is the morphogen, not the
flow. It is the first point in the project at which the angiogenic arm, and not
the hydraulic one, sustains a vessel.

### 25.4 Why the window closes from above

The morphogen of the path grows with the consumption (0.0015 → 0.0354) but the
cost grows faster (0.0169 → 0.0552), because μ is the price of the budget and
rises with the **mean morphogen over the live edges**. The budget is hard: λm
enters the push of every edge and μ renormalizes it. A global rise of the
morphogen cancels itself.

The column that says it is the last one: the local excess m_path/m_live falls
monotonically from 2.714 to 1.240, and the crossing f = 0 falls where that ratio
is ≈ 1.31. What opens a vessel is not the absolute signal but **the excess of
signal over the mean of the network**. And high consumption, by making the whole
domain hypoxic (hyp_tum and global hypoxia saturate), destroys the contrast that
made it possible.

This is a prediction with content: an intensely hypoxic tumor core must
vascularize worse per unit of VEGF than a moderately hypoxic rim, at fixed total
endothelial mass. It is the known clinical geometry (avascular core, vascularized
rim) coming out of the budget constraint, not put in by hand.

### 25.5 The caliber threshold: f > 0 is not a point, it is a band

At consumption 2, varying only the caliber of the path and reprojecting the rest
onto the budget:

| k/median | min f |
|---|---|
| 0.0187 (floor) | −7.8e−3 |
| 0.05 | −1.67e−3 |
| **0.10** | **+1.42e−3** |
| 0.20 | +3.18e−3 |
| 0.30 | +3.41e−3 |
| 0.50 | +2.76e−3 |
| 1.00 | +1.09e−3 |
| 1.49 | +1.27e−4 |

f is positive between ≈ 0.07 and ≈ 1.5 × the median. There is an **unstable lower
fixed point** at 0.07: below it the path decays to the floor and absorbing death
kills it. Seeding thin is not free, and neither is seeding thick: there is a
band.

### 25.6 The protocol matters, and that is a result

Two dynamical runs, both with the same path and the same seeding
(seed_rel = 0.2), max_steps = 10000:

| protocol | min f on seeding | survive | born | died | turnover |
|---|---|---|---|---|---|
| tumor and sprout at once, consumption 1 (control) | −8.2e−4 | 0/2 | 0 | 0 | 0.0000 |
| tumor and sprout at once, consumption 2 | +3.2e−3 | 0/2 | 0 | 7 | 0.0270 |
| tumor first, sprout afterwards, consumption 2 | +4.1e−5 | **2/2** | **2** | 0 | 0.0077 |

Seeding at the same time as the tumor is switched on kills the sprout even though
f is positive at the seeding: the global transient pushes it below the threshold
of §25.5 and absorbing death absorbs it. Letting the network adapt to the tumor
first (stage A: 266 → 259 live, kkt = 1.7e−5, hypoxia 0.444, hyp_tum 0.827) and
sprouting afterwards (stage B) gives the first sprout that takes.

And it does not merely survive. The two edges seeded at 0.2 × median end at
**2.70 and 1.31 × the median**: they go from capillary to being among the largest
vessels of the network. Hypoxia 0.444 → 0.500, hyp_tum 0.885.

That the hypoxia **rises** after sprouting is a consequence of the hard budget:
the two new vessels are paid for with caliber from all the others. The model
predicts angiogenesis that steals perfusion from the rest, which is the known
inefficiency of tumor vasculature.

### 25.7 What this is and what it is not

It is: the demonstration that the mechanism exists in this model, with the
quantitative diagnosis of why it did not exist before (insufficient signal on
single edges; contrast destroyed at high consumption; caliber threshold).

It is not: a result. n = 1 seed, n = 1 lattice, one operating point, an oracle in
the path selection, graph tissue, and kkt between 1.3e−5 and 1.7e−5, above the
confidence threshold of 1e−5, because the compute service limited each relaxation
to 10,000 steps. Missing: seed replicates, the window under FEM tissue, the
window against size, and replacing the oracle with a rule a vessel could execute
(growth guided by the gradient of m until anastomosis, which is what biology does
and what §24.4 called collective opening).

## 26. Participation bound: which vessels shear can hold

T_e = C_e R_e, with R_e the resistance between the ends of e in the whole
network, and s_e the share of the budget in e. For 0 < γ < 1, in every stable
state and with any load:

* fixed price: T_e ≥ (1−γ)/2
* fixed budget: T_e ≥ (1−γ)/2 + (1+γ) s_e/2
* loops: E − N + 1 ≤ (N − 2)(1+γ)/(1−γ), by Foster's theorem

**Proof.** In x = ln κ, the second variation is H(z) = 2 zᵀMz − (1−γ) Σ p_e z_e²,
with p_e = dissipated power, M_ee = p_e T_e and M·1 = p. Fixed price: z = 1_e.
Fixed budget: z = 1_e − s_e·1, which satisfies Σ p z = 0. The load enters only
through p_e and cancels.

**Local signal** S_e(κ_e), with η = −dlnS/dlnκ and φ = S/(G+S):
2T(1−φ) + ηφ ≥ 1−γ. A vessel below the bound needs η > 1−γ, whatever the
intensity of the signal.

**Checked** (`run_bound.py`, 12 networks per condition): 61,088 vessels, 0
violations; with a signal, 12,413 vessels below the bound and none with
η ≤ 1−γ. In measured networks (`run_real.py`), 380 of 3749 vessels in loops have
T < 1/4.

**Limits.** It is a necessary condition, not a sufficient one. It assumes a
steady state. A signal that is transported or shared by several vessels does not
derive from a potential, and there the bound with a signal is not proved.

### 26.1 Relation with the previous papers (24 Dec 2026)

* **Notation.** Here γ is the exponent called α = b/2 in PRE and JNET. The
  manuscript uses α and w.
* **The bound does not depend on the coefficients c_e** of the cost: it holds for
  c_e = ℓ^(3b/2), for the length-extensive cost and for c_e = 1. Nor does it
  change if each vessel has its own shear target.
* **It holds for any rule that lowers D + λC** (or D at fixed budget). That
  includes the coupled mobility of JNET, symmetric and positive definite, and
  conducted signals as long as the symmetric part of their mobility is positive
  definite.
* **Optima from PRE** (`run_pre_states.py`, release v2.0.0): 13,166 states,
  2,061,888 channels in networks with loops, 0 violations, minimum ratio
  T/bound = 1.16. The 1e-5 cutoff of that code has to be used: below it there are
  numerically dead channels.
* **b = 0.74 in arteries:** bound T = 0.315 and 526 of 3749 vessels below it.
* **T does not forecast early** which vessel survives in a dense plexus
  (`run_fate.py`): AUC 0.61 to 0.66, against 0.75 to 0.77 for the flow.
* **On removing a signal** (`run_removal.py`) 2073 of 2081 vessels below the
  bound close.

### 26.2 Review of the proof (24 Dec 2026)

The core is correct (`check_proof.py`: second derivatives against finite
differences, error below 1e-8). The following were made precise:

* **Stable** means that it attracts every nearby state. From that it follows that
  it is a local minimum.
* A vessel below the bound makes **the network unstable**; it is not always that
  vessel that closes.
* That each vessel has its own shear target only rescales c_e **at fixed price**.
  At fixed budget it is not proved.
* **Prescribed pressures:** the fixed-price bound holds with the fixed-pressure
  nodes set to zero. That resistance is never larger, so T < (1−α)/2 violates it
  too.
* **Signal with a fixed budget:** the exact condition carries a correction of
  order s_e (see Methods).
* A vessel with segments in series counts as one only if there is no load at its
  interior nodes.

## 27. Tumor: metabolic signal, collapse and blockade (24 Dec 2026)

Signal S_e = S0 ln(1 + D/Q_e). If only vessel e changes, Q ∝ w^(1−T), so

    η = (1−T) x / [(1+x) ln(1+x)],   x = D/Q.

* A vessel with a good bypass (T → 0): it satisfies η > 1−α if D/Q < 3.92
  (α = 1/2) or 1.74 (α = 0.37).
* A vessel with no bypass (T = 1): η = 0. The signal can give at most (1+α)/2 of
  its push.
* The signal couples the vessels and does not derive from a potential: these
  conditions are checked, not proved.

**Campaign** (`run_tumor.py`, 48 networks, 21 demands, 1008 states): 6867 vessels
below the limit, all with η > 1−α; on blocking, 6851 close. Above the limit 1403
of 47,586 close.
**Collapse** (`run_collapse.py`, 24 networks): the vessel that takes over has T
between 0.35 and 1 and the signal condition almost at equality (median absolute
difference 0.07 and 0.06).
**Closing threshold:** it is absolute (1e-9 of the largest initial vessel). With
one relative to the largest vessel, the one taking over erased the rest and
disconnected the network.
**Public data** (`run_blockade.py`): loops per vessel in MC38 (DC101) and KPL-4
(bevacizumab).

### 27.1 Whole tumor (REANIMATE, 24 Dec 2026)

`spatialGraph_RIN.am` (OSF ZH9EU): 18,093 nodes, 26,118 vessels,
7.7 x 5.9 x 10.5 mm, voxel of 10.5 µm. Radii point by point, so the resistance is
integrated along each vessel and segments are not merged. 892 vessels return to
their own node and are discarded. Foster gives 18,092 = N − 1, so T is computed
correctly.

**16.2 % of 21,327 vessels in loops are below the bound** (T = 1/4). Controls:
10 % error in diameters, 16.6 to 17.0 %; half a voxel on each radius, 20.3 %;
only vessels wider than 2.5 voxels, 2.0 %; one vessel per parallel group, 13.2 %;
contracting those shorter than two diameters, 16.5 %; constant viscosity, 14.4 %.
**On exchanging conductances: 13.2 % (P = 0.05), that is MORE below the bound
than by chance.** It is the opposite direction to the FaDu one. It is reported as
such.

### 27.2 Precedent of Pries 1998 (24 Dec 2026)

Appendix A of Pries, Secomb and Gaehtgens 1998 already has our bound in its
simplest case. For a segment fed at constant pressure through a fixed resistance
R0, with r = R0/R_e, their stability condition with shear alone is **r > 1/3**.
In our notation the only external path between the ends of the vessel is R0, so
R_eff = R_e R0/(R_e+R0) and **T = r/(1+r)**. Then r > 1/3 is equivalent to
**T > 1/4**, which is exactly (1−α)/2 with α = 1/2. The correspondence is not
accidental: their constant shear target is that of a cost proportional to the
volume, that is α = 1/2.
They also require k_m > 1/4 to stabilize with a metabolic signal at fixed
pressure (there T = 0).

Verified numerically with bound.solve. It has to be cited as a precedent, not as
a novelty of ours. What is ours is: any vessel of any network, any load, any
concave cost, and T computable from the anatomy.
