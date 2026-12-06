# Doc 157: Does doc 122's actual deformation have an F-part in dX? (doc 156 open door 1)

**Originator:** Shawn Dykes (doc 156 open door 1). No paid or cloud compute was used, and nothing was posted.

- **Files** (in `experiments/doc157/`):
  - `criteria157.json`: the pre-registered criteria, committed **before** any code;
  - `engine157.py`: the exterior-calculus engine (a copy of doc 156's);
  - `far157.py`: the computation, which writes `results157.json` and `log157.txt` (runtime about 1 s);
  - `run1_first_pass.log`: notes on the first pass (Disclosures, item 1).
- **Tests:** `tests/test_doc157.py` (5 tests, about 1 s).
- **Labels:** [P] proven · [D] computed · [R] literature · [A] assumption · [AN] analogy · [I] heuristic · [U] unknown.

## Question

Doc 156 found one sector of the brane-tube model that fades slowly along the brane: the sector built on Taub-NUT's square-integrable harmonic 2-form F. KL Lemma 4.75 (as used in doc 122 §4) then needs dX to have no F-part on the end, equivalently a zero tail charge. Does the **actual** deformation of doc 122 have that property?

## Verdict: F_PART_ZERO_AT_ORDER_EPS__HIGHER_ORDER_OPEN, as pre-registered. Not significant on its own.

**Plain answer.** At order ε, yes: there is no F-part, and the tail charge is zero. But the first of those holds *by construction* (it is doc 122's bending equation in disguise), and **order ε² is not decided**: it needs the second-order fields, which nobody has written down (doc 155 parked h₂).

| test | result |
|---|---|
| T1: which G₂ type is everything? | F lies purely in Λ²₁₄. The F-sector 3-forms a_i dt^i∧F lie purely in Λ³₂₇ (π₁ = π₇ = 0), so they feed neither f nor X. dt₁₂₃∧F lies purely in Λ⁵₁₄. And the obstruction element ξ itself, being in Λ²₇, has **zero F-component pointwise**. Two ways agree to 2·10⁻¹²; the controls break as they must. |
| T2: what is the F-part of the torsion of a bending form? | For η_F = a_i dt^i∧F, the linearised torsion is exactly **dΘ′ = κ (div a) dt₁₂₃∧F with κ = +1**, with no other component (rest/total 2·10⁻⁸). Formula and nonlinear derivative agree to 2·10⁻¹¹. A coclosed a gives 0. |
| T3: doc 122's actual bending | The F-torsion of the corrected order-ε deformation, κ(div a + s), is **0** (5·10⁻⁶ relative with the geometric source, 6·10⁻¹⁵ in closed form). With the bending switched off it would be s, of size up to 0.15–0.6 (so the test sees it). The monopole tail charge of the actual bending field is **zero** (6·10⁻¹⁰ of a single-kink control, which is the noise in doc 122's I values). The tail that remains is a **dipole 1/r** (exponent −1.0000, profile sin θ to 4·10⁻⁷), living in Λ³₂₇. |

## 1. What "F-part of dX" is [P]

KL's lemma gives d(Θ(φ+η)) = (−7/3 df + dh)∧ψ − 2 dX∧φ, with the 14-part of the torsion equal to *π₁₄(dX) (KL eq. 143). So the F-part of dX is the **F-component of the torsion** on the end: the coefficient c(t) in dΘ = c(t) dt₁₂₃∧F + (rest). Two consequences, both from T1:

- **ξ has no F-part** at all: ξ ∈ Λ²₇ is orthogonal to F ∈ Λ²₁₄ (ξ·F = 3·10⁻¹³ relative; the eigenvalue test *(φ∧ξ) = 2ξ holds to 8·10⁻¹⁶). So the obstruction element, which is function-type (h), cannot itself carry the slow sector.
- An F-part of dX can only enter the torsion through the **14-channel**: dt₁₂₃∧F is purely Λ⁵₁₄ (π₇ part 5·10⁻¹³). It never feeds the θ∧ψ / f channel.

## 2. T2: the F-torsion of a bending form is its divergence [D]

The F-sector 3-form η_F = a_i dt^i∧F is the displacement of the Taub-NUT centre (doc 156 sector iii). Because it is pure Λ³₂₇, the linearised Θ is Θ′ = −*η_F. Checked against the **nonlinear** Θ(φ+εη) = *_{g(φ+εη)}(φ+εη), computed from Joyce's formula g_ij√g = (1/6) ι_iφ∧ι_jφ∧φ (convention verified on φ itself: metric error 2·10⁻¹⁶, Θ(φ) − ψ = 4·10⁻¹⁶). The two agree to 1.8·10⁻¹¹; for a parallel-sector control 3-form, −*η is wrong by 100 %, so the test has teeth.

Then dΘ′ was computed with the finite-difference engine for a = ∇exp(−|t|²) (closed, not coclosed): it is κ (div a) dt₁₂₃∧F with **κ = +1** (rest/total 2.9·10⁻⁹ by the formula, 2.3·10⁻⁸ from the nonlinear derivative). A coclosed a (div a = 0) gives 2.9·10⁻¹¹; a parallel-sector 3-form gives a torsion with no component along dt₁₂₃∧F (rest/total = 1).

**Reading [P/D].** The F-torsion is exactly one scalar equation per brane, and its unknown is the displacement potential ψ_k with a = ∇ψ_k, so removing it is a **Poisson equation on the brane R³**. That is precisely the shape of doc 122's bending equation Δψ_k = −s_k.

## 3. T3: the actual doc 122 deformation [D, with one assumption]

**Setup.** The displaced three-brane configuration of doc 121/122 (the three planes meet pairwise at t = (0, 0, ±√3) on each plane; I = ±3√3/8, opposite for the two partners). Bending ψ_k = −Σ_j (q I_jk/√3)|t − t_jk|.

- **F-torsion = 0 at order ε.** F-torsion = κ(div a_k + s_k). In closed form (Δ|t − t_j| = 2/|t − t_j|) it vanishes to 6·10⁻¹⁵. With a source computed from the geometry (I_jk q / distance to the other plane) and a fully numerical gradient and divergence, it vanishes to 5·10⁻⁶, 3·10⁻⁶ and 1·10⁻⁵ on the three planes. **This is the bending equation, so it is zero by construction.** Controls: without bending the F-torsion is s_k, with max |s_k| = 0.146, 0.595, 0.138 on the three planes; on the undisplaced symmetric configuration the net source is 10⁻¹⁰ (nothing to cancel); for the SU(2)-angle pair I = 0 exactly.
- **Tail charge = 0.** Q_k(R) = ∮_{|t|=R} a_k·n dS through spheres centred on the midpoint of the two intersection points, R = 5…1000: 10⁻⁸ to 10⁻³, against 56 to 2.4·10⁶ for a **single unpaired kink** (ratio at most 6·10⁻¹⁰, which is the 10⁻¹⁰ noise in doc 122's computed I values times R²). The exact flux formula (Gauss, ∫_{B_R} 1/|t − t_j| = 2πR² − (2π/3)|t_j|²) gives zero for the paired field because the two kinks have opposite sign and equal distance from the midpoint (ψ_k is odd under t₃ → −t₃).
- **What the tail is.** a_k decays like **1/r** (fitted exponent −1.0000) with the dipole profile |a|·R ∝ sin θ (spread 4·10⁻⁷ over polar angles 0.3…1.5). In doc 156's language that is μ = −1, ν = −3, the slow sector, but it is a pure **Λ³₂₇** field (T1), so it feeds neither f nor X.
- **A convention warning [I].** The flux through a sphere centred at an intersection point instead is a nonzero 3π = 9.425 (numeric 9.424, exact 9.425), independent of R. A dipole tail has a flux that depends on the centre, so "the charge" of a dipole field is not a centre-free number; the centre-free statements are that the monopole part is zero and the tail is a dipole.

**Assumption [A].** That the source s_k (found by doc 122 from the special Lagrangian condition) is the F-projection of the other branes' torsion, with the same normalisation as κ = +1. Structurally it matches (one scalar equation, one scalar unknown, same operator), but the identification was not tested at the level of the 7D 3-form, because the other branes are not in the one-brane face model.

## 4. What it means for doc 122 §4 and doc 156 [I]

- **Order ε: doc 156's extra condition holds**: ξ has no F-part, and the order-ε F-torsion is cancelled by the bending that doc 122 §2 already solves. So dX has no F-part at this order.
- **The slow tail does not sneak back in through f or X**: the actual bending's slow (1/r) tail is in Λ³₂₇, which has π₁ = π₇ = 0.
- **Order ε² is open.** The same condition reappears as one Poisson equation per brane, solvable on R³, so there is no *structural* obstruction. But its source involves the second-order fields (h₂, parked in doc 155), and the needed bending's tail decays at a rate that depends on that source. That is **not computed**.
- **Not an obstruction to the +1.** It narrows one condition to "order ε done, ε² open".

## Disclosures

1. **Two code-side thresholds were badly scaled and fixed after the first T3 run** (`run1_first_pass.log`): the centred-flux zero test (absolute 10⁻⁶; it should scale like R² and be judged against the single-kink control, now < 10⁻⁸ of it) and the off-centre flux comparison (absolute 10⁻⁴; now relative 10⁻³). Neither number is in the pre-registered file; every measured value was identical in both runs.
2. **The order-ε zero is by construction** (item T3): it re-expresses doc 122's bending equation; the new content is the identification of F-torsion with div a (T2) and the type facts (T1).
3. **Weak spot.** T2 checks the F-sector 3-form only; coupling between the F-sector and the parallel sectors at the level of the full deformation was not computed.
4. **Not computed [U].** Order ε²; the cross terms between the F-sector 4-form Θ_F (tail 1/D) and the non-F parts of dX in the boundary integral of doc 156 (doc 156 enumerated only the F×F term); a full G₂ solve; the identification in the [A] above.
5. **A leftover dead line** in an early draft of T1 was removed before the first run. **Software:** run with the existing interpreter `/workspace/sam3-work/.venv/bin/python` (read-only use).

## Open doors (nothing is closed)

1. The F-torsion source at order ε² (needs h₂; doc 155's parked door), and the decay of the bending it requires.
2. The cross terms Θ_F × non-F dX in doc 156's boundary integral (small, free).
3. The continuum part of Λ²₋ (doc 156 door 2).
4. A proof of the two-weight theory for G₂; watch for FHN's promised paper.
5. Everything listed after docs 148, 150, 153, 155 and 156 stays open. Door one's global solve is paid (only with approval). Doc 139 stays reserved. The doc 125 fourth point stays **parked, not closed**.

Negatives here mean **not found within the tested framework**, never "impossible".

---

## Addendum (doc 161, add-only)

Open door 2, and the T2 coupling listed as a weak spot, were run in doc 161. The mixed F×non-F terms of both integrations by parts of Lemma 4.75 vanish as R → ∞ (tubes and rest), for both the monopole-type 4-form and the dipole 4-form Θ_F = −*η_F of this doc's order-ε bending; a control with an F-component grows like R². The Hodge Laplacian and the linearised torsion do not mix the F-sector with the parallel sectors at the linear level. Quadratic mixing in Θ is order ε² and was not computed. Order ε² stays open. See doc 161.
