# Literature review and routes to generalization

Search made on 8 October 2026. Only work that changes something concrete in the
model is listed, not everything that merely sits near the topic.

---

## 1. The finding that should change the framing most: Pries-Secomb

There is a theory of vascular adaptation with **two sensory channels**,
twenty-five years older, which solves the same problem and which the draft does
not cite. It is the work of Pries, Secomb and Gaehtgens on structural adaptation.

Their three claims, and what each one does to the model:

**(i) Shear alone is not enough.** In their simulations, adapting to shear alone
collapses complex network structures into single channels. Responses to
hemodynamic *and* metabolic stimuli are needed to obtain functionally adequate
networks. This is exactly the two-arm dichotomy, formulated in 1998 and validated
on a rat mesenteric network with 576 segments measured *in vivo*.

**(ii) The second channel propagates the signal UPSTREAM along the vessel wall**
("conducted responses", coupled by gap junctions). It is not an isotropic
morphogen diffusing through the tissue: it is a **directional** operator on the
graph, following the flow in reverse.

**(iii) The shunt hypothesis.** Pries, Höpfner, le Noble, Dewhirst and Secomb
(*Nat Rev Cancer* 10:587, 2010) propose that impaired vascular communication in
tumor networks, which leads to functional shunting, is a primary cause of the
dysfunctional microcirculation and local hypoxia in cancer.

### What this does to work C

A great deal, and in our favor. Point (ii) is a source of non-reciprocity
**stronger and better documented** than morphogen diffusion: an upstream
propagation operator is manifestly non-symmetric, not a composition of two
diffusions that almost commute. Point (iii) is the perfusion paradox of the draft
said in another language, and with the mechanism reversed: here the shunt does
not emerge from χ(κ) but from the loss of the communication channel.

The reformulation I suggest, and which is already implemented:

> The tumor is not a failure of the relay between two arms. It is the **loss of
> the upstream channel**. The shear arm survives, the conducted channel degrades,
> and what is left is precisely the dynamics that derives from no potential.

That turns ρ (the gain of the upstream propagation) into the physiological
control parameter the model did not have, with an immediate molecular reading
(gap junction connexins, Cx37/Cx40/Cx43) and with an obvious experiment: block
the gap junctions in a vascularized chip and measure whether Θ crosses.

**Implemented in `noria.py`** as `rho_cond`: S = (I − ρW)⁻¹d, with W the matrix
of upstream flow apportionment. W is row-substochastic and non-symmetric. Its
derivative with respect to κ **is** included in the analytic Jacobian: with W
frozen the Jacobian departs by 2 % from finite differences, and with it
differentiated the error falls to 9.3·10⁻⁸.

References: Pries, Secomb & Gaehtgens, *Structural adaptation and stability of
microvascular networks* (1998); Pries et al., *Nat Rev Cancer* 10:587 (2010);
Secomb, Dewhirst & Pries, *Basic Clin Pharmacol Toxicol* 110:63 (2012); Reglin,
Secomb & Pries, *Front Physiol* 8:813 (2017); Hacking, VanBavel & Spaan, *Shear
stress is not sufficient to control growth of vascular networks*.

---

## 2. Cooption: the missing ingredient is in the literature, and it has a name

The d_max failure documented in the README is no mystery. Compression of the
coopted vessel by the tumor cells themselves is the standard mechanism: the cells
surrounding the vessel compress it and that generates a hypoxic tumor core.

The mechanical machinery is already quantified. Stylianopoulos and coworkers
(*PNAS* 109:15101, 2012; 111, 2014) developed the model of growth-induced solid
stress and measured its magnitude in fresh human and animal tumors; vessel
compression by solid stress is, in their formulation, a hallmark of all solid
tumors, and relieving it decompresses the vessels and improves perfusion. It is a
different strategy from Jain's vascular normalization.

And there is a very recent agent-based model (*PLoS Comput Biol*, 2026) that
simulates exactly the occlusion and pruning of vessels by compression from
neighboring cells, with a non-obvious result: cell-matrix friction is needed for
solid pressure gradients large enough to occlude; with Stokes drag dominant the
gradients dissipate and the compression is negligible.

### What to do

Switching occlusion on stops being "tuning the model to the result I want" and
becomes incorporating a measured mechanism. The code already allows it: `kmax`
accepts a per-edge vector, so a caliber cap decreasing with stage over the free
edges of the tumor region is the occlusion. What the model would then predict,
and it is testable: d_max of the coopted vessel grows **because** the peritumoral
bed closes, not because the host responds to anything. That is, caliber growth
and the drop in length density must be the same event, which is just what the
glioma work reports (volume fraction and mean diameter rise while length density
falls at an advanced stage).

A clinical note relevant to §5.5 of the draft: Jain's 2026 review in *Cell* on
twenty-five years of normalization places cooption as a mechanism of resistance
to anti-VEGF therapy. The absence of a normalization window in the model and the
anti-angiogenic resistance of coopting tumors are consistent; it is worth saying
so.

References: Stylianopoulos et al., *PNAS* 109:15101 (2012) and 111 (2014);
cooption review in *Front Oncol* / *Angiogenesis* (glioblastoma, 2019); ABM of
vascular compression, *PLoS Comput Biol* (2026); Jain et al., *Cell* (2026).

---

## 3. Wall cost: the universal exponent does not exist

Marchesi (arXiv:2603.13687, v2 March 2026, already cited by paper A) proves
something that directly affects the result x = 2 + b.

If wall tissue is added to Murray's cost, with the empirical thickness law
h(r) = c₀r^p and p ≈ 0.77 in mammals, a third term ∝ r^(1+p) appears whose
exponents are incommensurable with the other two. The cost stops being
homogeneous. And by the Cauchy functional equation, homogeneity is **necessary
and sufficient** for a universal bifurcation exponent to exist: without it there
is none. Murray's cubic law is identified as a singular degeneracy of the family
of costs, not as a general principle. The mechanism fixes the symmetric
bifurcation exponent in [2.90, 2.94] from independently measured parameters, and
it also breaks Murray's topological degeneracy, bounding the optimal number of
branches to small integers.

### What this does to work C

The `x = 2 + b` verified to five decimals is correct **and it is a property of
the homogeneity of the chosen cost**, not of the vascular system. With a wall
cost, x comes to depend on the flow: x = x(Q). That has two opposite
consequences:

* **Good.** It explains the measured x ≈ 2.7 without having to postulate b ≈ 0.7.
  The draft's attribution ("the measured x ≈ 2.7 corresponds to b ≈ 0.7") now has
  a competing alternative that has to be ruled out explicitly, because a reviewer
  who knows this preprint will raise it.
* **Bad.** Marchesi bounds the wall mechanism to [2.90, 2.94], which closes only
  a third of the empirical gap. The two effects can coexist, and telling them
  apart requires measuring length, radius and flow in the same vessels, which is
  exactly what Appendix D of paper A already asks for.

**Implemented** as `c_wall` and `p_wall`: g(κ) = κ^γ + c_wall·κ^((1+p)/4), with
κ ∝ r⁴. With c_wall = 0 the previous model is recovered exactly. The
reprojection onto the budget no longer has a closed form and is solved with a
scalar Newton iteration in log s. The generalized analytic Jacobian validates
against finite differences to 2.2·10⁻⁷.

There is also a series by the same author worth looking at before submitting:
arXiv:2603.14691 (unified variational principle with wave impedance),
arXiv:2604.10476 (dynamical origin of Kleiber's law), arXiv:2605.03219
(incommensurability principle). The title of the first overlaps dangerously with
that of draft C; it is worth differentiating explicitly at the very least.

---

## 4. The dynamical route the draft did not try: pulsatility

The draft tried four routes to the oscillatory regime and all four moved away.
There is a fifth that is not on the list, and it is physical, not an invented
factor s.

*Hierarchical Loop Stabilization in Periodically Driven Elastic Networks*
(arXiv:2503.19681) proposes an adaptation rule that incorporates short-term
pulsatility into the long-term remodeling signal, in elastic vessels, and remains
consistent with the minimization of dissipation and metabolic cost. The important
point: when the short-term pulsatile dynamics determines the remodeling signal,
the long-term structures are **fundamentally different** from those obtained with
the quasi-stationary rule, and the loop boundary moves in the range γ > 1/2.

It is, as far as I can see, the only physical knob identified that could move the
distance to the Hopf bifurcation, and the draft has it at a factor of 2.5. The
endothelial delay that was tried (no Hopf up to τ = 1600) is a pure delay;
pulsatility additionally introduces a fast timescale coupled to the remodeling,
which is another thing.

Complementary: *Length-scale selection in adaptive transport networks*
(arXiv:2605.16130, May 2026) identifies an intrinsic scale selection mechanism in
the continuum limit, with critical numbers k_c ≈ 2.655 and R_c ≈ 36.39, and
describes it as a **dynamical** route to network formation that complements the
energy-minimization interpretations. It is the continuum version of the problem
and would allow the linear stability analysis to be done analytically instead of
numerically, which would settle the discussion about spurious eigenvalues once
and for all.

---

## 5. The theoretical framework that generalizes Θ

Θ = max|Im μ| / max|Re μ| is a **local and linear** criterion: it says there is no
potential in a neighborhood of the fixed point. There are two frameworks that
generalize it and that would answer the obvious reviewer objection ("and away
from the fixed point?").

**(a) Helmholtz decomposition and quasipotential.** Every field admits
f = −a∇V + l with ⟨l, ∇V⟩ = 0, where V is the Freidlin-Wentzell quasipotential,
the stationary solution of the Hamilton-Jacobi equation. The field l is
orthogonal to ∇V at every point and makes the trajectories circulate around the
level sets. The ratio of magnitudes between the rotational and the gradient part
is a **global** measure of non-gradientness, and there is numerical machinery
(ordered methods of OLIM type, SOS, sparse identification) to compute it.

This is the natural generalization of Θ: Θ > 0 says there is no potential
**locally**; ‖l‖/‖a∇V‖ says **how much** there is not, over the whole basin. And
it solves the problem the draft declares as uncomfortable, that Θ > 0 has no
measurable dynamical consequence, because the quasipotential does have an
observable consequence: it fixes the transition rates between states and the
shape of the stationary distribution under noise. A system with large l and
negative Re μ does not oscillate, but it **does** have a non-Gibbsian stationary
measure, and that is measurable on an ensemble of networks.

**(b) GENERIC and the macroscopic fluctuation theory approach.** The GENERIC
framework couples a dissipative and a conservative part in a thermodynamically
consistent way. There is a warning that matters: the GENERIC structure appears
only if the underlying microscopic system combines stochastic dynamics in
detailed balance with a deterministic drift, so the class of systems with that
structure is rather limited. Force-based decompositions, by contrast, hold
whenever the quasipotential can be identified. For C that means: trying to fit
the model into GENERIC will probably fail, and the right route is the force
decomposition.

References: Freidlin-Wentzell; Ao and coworkers (arXiv:1204.6496);
arXiv:2103.14384 (variational structures beyond gradient flows); arXiv:1809.09987
and arXiv:2409.06886 (computation of the quasipotential).

---

## 6. Non-reciprocity: the context has moved a great deal since 2021

The draft cites Fruchart-Hanai-Littlewood-Vitelli (2021). There is a 2026 review
by Fruchart and Vitelli, *Nonreciprocal many-body physics* (arXiv:2602.11111),
which is the reference to cite now.

Two specific works are more useful than the review:

* **Brauns & Marchetti, *Nonreciprocal Pattern Formation of Conserved Fields*,
  PRX 14:021014 (2024).** The hard budget of endothelial mass is a
  **conservation law**, and this is the framework for non-reciprocally coupled
  fields *with conservation*. It is literally the case of C, and it changes which
  bifurcations are possible: with conservation, the uniform scaling mode is
  neutral and the relevant bifurcation has a finite wavelength, not a homogeneous
  Hopf. It may be that the Hopf the draft looked for at a factor of 2.5 is not
  the right bifurcation to look for.
* **A topological mechanism for robust global oscillations in biological
  networks**, *Nat Commun* 15:6453 (2024). It touches the topological gate
  directly from the other side: which network structure permits robust global
  oscillation.

Also relevant to the class of the problem: Berner & Yanchuk, *Adaptive dynamical
networks*, *Physics Reports* 1031:1 (2023), the review of networks with adaptive
coupling, which is exactly the mathematical category of C.

---

## 7. The closest work in the exact niche

* Martens & Klemm, *Bifurcations in adaptive vascular networks: toward model
  calibration*, *Chaos* 33 (2023). It is the work closest to C and it has to be
  cited: bifurcations in adaptive vascular networks, with calibration.
* Martens & Klemm, *Transitions from trees to cycles in adaptive flow networks*,
  *Front Phys* 5 (2017), already in paper A as ref. [19].
* *Non-local transitions and ground state switching in the self-organization of
  vascular networks* (arXiv:2407.04120). Non-local transitions and ground state
  switching: it is the phenomenon that explains why the two solvers of C find
  different supports, and it gives the language to report it.
* Haskovec, Markowich & Perthame, and the series on the elliptic-parabolic system
  of biological network formation: the continuum limit of Hu-Cai, with one
  specific paper on the **asymmetry and condition number** of the system. It is
  the framework in which the question of C, when does a functional cease to
  exist, can be posed analytically.

---

## 8. The order of priority I would follow

1. **Reframe C on Pries-Secomb.** It is free, it is implemented, and it turns a
   mathematical result with no consequence into a physiological hypothesis with a
   control parameter (ρ), a molecular reading (connexins) and an experiment. It
   also protects against the novelty objection: without this, C looks like
   reinventing the two arms of 1998.
2. **Replace Θ with the force decomposition.** It answers the objection that
   Θ > 0 is dynamically mute, because the quasipotential does have an observable
   signature.
3. **Switch on the occlusion** with its paired control, citing the mechanics of
   solid stress. It stops being tuning.
4. **Wall cost** as a control: check whether the measured x ≈ 2.7 is explained by
   b ≈ 0.7, by the wall, or by both. If they cannot be told apart, say so.
5. **Pulsatility**, only if 1 to 4 are not enough. It is the only physical knob
   left toward the bifurcation, but adding it with the intention of finding the
   Hopf is exactly the risk §9 of the draft warns against.
