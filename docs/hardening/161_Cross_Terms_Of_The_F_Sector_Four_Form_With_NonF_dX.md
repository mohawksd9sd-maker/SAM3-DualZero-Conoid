# Doc 161: Cross terms between the F-sector 4-form and the non-F parts of dX, and the linear coupling of the two sectors

**Originator:** Shawn Dykes (doc 157 open door 2, and the T2 coupling listed as a weak spot there).

- **Number note.** This work was first committed locally as doc 158, before any code. Docs 158–160 were then taken by other sessions, so this one was renumbered to **161** before pushing. The original pre-registration said 158 was the next free number; that sentence is left in the history of the first commit and is recorded here. No paid or cloud compute was used, and nothing was posted. Order ε² and anything that needs h₂ were **not** started.

- **Files** (in `experiments/doc161/`):
  - `criteria161.json`: the pre-registered criteria, committed **before** any code;
  - `far161.py`: the computation (reuses the engines of docs 156–157), which writes `results161.json` and `log161.txt` (about 6 minutes for the first C3 pass, about 5 minutes for the full-angle rerun);
  - `run1_first_pass.log`: notes on the first C3 pass (Disclosures, item 1).
- **Tests:** `tests/test_doc161.py` (5 tests, about 7 s).
- **Labels:** [P] proven · [D] computed · [R] literature · [A] assumption · [AN] analogy · [I] heuristic · [U] unknown.

## Question

Doc 156 checked the F×F terms of KL Lemma 4.75's two integrations by parts, and found that they grow unless the F-component of dX vanishes. Doc 157 showed that at order ε the actual bending has no such F-component (zero tail charge), and that its 4-form is Θ_F = −*η_F (a dipole, pure type 27). What was not checked is the **mixed** pieces: Θ_F ∧ dX_S and the other F×non-F terms, when dX_S comes from a parallel / scalar field. Do those cross terms vanish far out? And do the Hodge Laplacian and the linearised torsion mix the two sectors?

## Verdict: CROSS_TERMS_VANISH_NO_LINEAR_MIXING, as pre-registered. Not significant on its own.

**Plain answer.** The mixed terms vanish, and the two sectors do not mix at the linear level. Combined with docs 156–157, Lemma 4.75's boundary terms are under control in this face model at order ε. Order ε² is still open (not started here).

| test | result |
|---|---|
| C1: when is (cF)∧β∧φ zero? | (cF)∧β∧dt₁₂₃ = −c ⟨F, β⟩ vol, exactly (random β, rel. err. 3·10⁻¹²). So this term vanishes iff β is orthogonal to F. The dt_a∧ω_a channels vanish for TN 2-forms (F∧ω_a = 0). Control: β = F recovers the doc 156 term; β = ω_a gives 0; β = F+ω_a equals the F term only. |
| C2: linear coupling | None. Δ(η_F+η_P) = Δη_F+Δη_P, with no F-component in Δη_P (7·10⁻¹¹) and no parallel component in Δη_F (3·10⁻⁷). Θ'(η_F+η_P) = Θ'(η_F)+Θ'(η_P) (5·10⁻¹²). The F-component of dΘ'(η_P) is 0 (3·10⁻⁹ of the F-sector size); dΘ'(sum) has the same F-component as dΘ'(η_F), which is still κ(div a) dt₁₂₃∧F with κ = +1. The wrong controls fail (0.34 and 21). Quadratic mixing in Θ is order ε² and was not computed. |
| C3: boundary cross terms | Every F×non-F cross term of both integrations by parts vanishes as R → ∞, on the tubes and on the rest, for both the monopole-type 4-form (A) and the dipole-type 4-form (B) of the actual order-ε bending. A Schwartz non-F field is already 0 at R = 10. A harmonic-tail non-F field (leading 1/D⁴) fades at rate **−2.0** (Θ_F∧dX_S and X_F∧dX_S∧φ) to **−3.0** (the swaps), and the dipole 4-form against that tail fades at **−5.8**. The control with an F-component **grows** like R² (slope +2.05, 404 → 3.08·10⁴), so the test has teeth. |

## 1. C1. The 7-form identity [P/D]

On R³ × Taub-NUT, *F = −F, so F∧β = −⟨F, β⟩ vol_TN as 4-forms on TN. Wedging with c dt₁₂₃ gives

  (cF) ∧ β ∧ dt₁₂₃ = −c ⟨F, β⟩ vol.

Checked at random points for a random 2-form (rel. err. 3.3·10⁻¹²). So the "dangerous" F×F volume term of doc 156 appears in a mixed wedge **if and only if** the 2-form β has an F-component. The other channel of φ (Σ dt_a∧ω_a) contributes nothing when β is a TN 2-form (F∧ω_a = 0, and F∧β∧ω_a is a 6-form on 4-dimensional TN).

A non-F 2-form can still have a pointwise F-component: for X_S = I_1 df, |⟨F, dX_S⟩|/(|F||dX_S|) reaches 0.29 (Schwartz) and 0.38 (harmonic tail) at sample points. That does **not** accumulate like F×F, because F is L²-harmonic and dX_S is exact, so ∫_TN ⟨F, dX_S⟩ → 0 at infinity (no net charge). The first C3 pass already saw the leftover 7-form, when restricted to the F-part of dX_S, accounting for essentially the whole single-ray volume; after a proper angular integral that leftover does not grow.

## 2. C2. No linear mixing [D]

On the exact face model the Hodge Laplacian and the linearised torsion both preserve the split.

- Δη_F stays in the span of {dt_i∧F}; Δη_P stays in the span of {dt_i∧ω_c}. Linearity holds to 1.2·10⁻¹⁰. The control (1+r)η_P fails the scalar reduction (rel. 0.34), so the test can see mixing if it is there.
- Θ' is linear (4.9·10⁻¹²). Θ'(η_F+η_P) is not equal to Θ'(η_F) alone (rel. 21), so the test can see a missing piece.
- The F-component of dΘ'(η_P) is 3·10⁻⁹ of the F-sector size. The F-component of dΘ'(sum) matches dΘ'(η_F) to 6·10⁻⁹, and κ = +1 holds to 2·10⁻⁹.

**Reading [I].** At the linear level the two sectors do not talk to each other. The quadratic terms in Θ(φ + ε(η_F+η_P)) are order ε² and were not computed, as pre-registered.

## 3. C3. The mixed boundary terms vanish [D]

**Candidates.** F-sector 4-forms: (A) the monopole / potential type of doc 156, Θ_F = −c V⁻¹ dt₁₂₃∧η with c = (Q/4π)(s²+1)^{−1/2}, which is the "has a tail charge" field; (B) the dipole type of doc 157, η_F = a_i dt^i∧F with a = ∇(t_1 (s²+1)^{−1/2}), Θ_F = −*η_F (this is the 4-form of the actual order-ε bending; it does not itself contribute to X). Non-F fields: (S1) X_S = I_1 df with f a Schwartz Gaussian; (S2) the same, with the Stokes-regularised leading harmonic tail f = (D²+1)^{−2} (same decay as 1/D⁴). Control (FF): dX_S = k F, a pure F-component.

**Two ways.** Way 1: the 6-form flux on S_R, split tube (r < 2) / rest, now with an 8×8 Fibonacci grid on S²_t × S²_x (see Disclosures). Way 2: for the axisymmetric FF control, Stokes (volume vs boundary) agrees to 9·10⁻⁷; for the non-axisymmetric fields, the 7-form equals d of the 6-form pointwise (rel. 6·10⁻⁶), so the decay of the flux is the decay of an exact form. The Hessian formula for d(I_1 df) matches the finite-difference engine (1·10⁻⁸ and 4·10⁻⁸).

Full-angle boundary integrals, R = 10, 20, 40, 80:

| pair | term | slope (total / tube / rest) | \|B\| at R = 10 → 80 |
|---|---|---|---|
| A × S1 (Schwartz) | all four mixed terms | already 0 | ≤ 10⁻⁴⁰ → 0 |
| A × S2 (harmonic tail) | Θ_F∧dX_S and X_F∧dX_S∧φ | **−1.96 / −6.00 / −1.96** | 4.6·10⁻³ → 8.3·10⁻⁵ |
| A × S2 | X_S∧dX_F∧φ and Θ_S∧dX_F | **−2.95 / −5.4–6.0 / −2.95** | 1.5·10⁻⁴ → 3·10⁻⁷ |
| B × S1 | Θ_F∧dX_S | already 0 | ≤ 10⁻⁴⁵ → 0 |
| B × S2 | Θ_F∧dX_S | **−5.83 / −7.00 / −5.83** | 2.0·10⁻⁸ → 1.3·10⁻¹³ |
| **A × FF (control)** | Θ_F∧dX_S and X_F∧dX_S∧φ | **+2.05 / 0 / +2.06** | 404 → 3.08·10⁴ (grows) |

The tube parts fade at −6 to −7, faster than the rest, as in docs 151 and 156. The control, whose dX has an F-component, grows like R² (because ∫ c d³t ~ R² for the monopole c ~ 1/s, times the fixed ‖F‖²), and the full-angle grid reproduces the axisymmetric values exactly. So vanishing is not a failure of the integrator.

**Reading [I].** One decaying non-F factor removes the ‖F‖²∫c² accumulation that made the F×F term grow. For the physically relevant pair — the dipole 4-form of doc 157 against a 1/D⁴ scalar tail — the cross term is already 2·10⁻⁸ at R = 10 and fades at rate −6.

## 4. What it means for docs 122, 156 and 157 [I]

At order ε, in the tested face model:

- F×F is absent, because the tail charge is zero (doc 157);
- F×non-F vanishes by decay (this doc);
- non-F×non-F vanished already (docs 151, 156);
- the linear operators do not mix the sectors (this doc).

So Lemma 4.75's two integrations by parts have no leftover boundary contribution from these mixed terms either. Docs 121–122 stay conditional (no G₂ theorem). Order ε², which would include the quadratic mixing in Θ and a new F-torsion source, was **not** started and still needs h₂.

## Disclosures

1. **The first C3 pass used an axisymmetric reduction that does not apply to I_1 df or the dipole** (`run1_first_pass.log`). The (s,r) quadrature of doc 156 samples one ray in t and one ray in x. That is valid for (A) and for the FF control: Stokes agreed to 9·10⁻⁷. It is not valid for I_1 df or for Θ_F of the dipole, which depend on direction. Consequences in the first pass: Stokes looked like a failure (rel. ~1) for A×S1/S2, even though pointwise d of the 6-form equals the 7-form to 6·10⁻⁶; and B×S1/S2 looked identically zero, which was an artifact of the special ray (at a generic point the 6-form is size 0.02–0.11). The vanishing rates for A×S2 were already visible (−2 to −3). I reran every boundary term with an 8×8 Fibonacci grid on S²_t × S²_x. The FF control reproduced the axisymmetric numbers exactly. This change is a better evaluation of the same integrals, not a change of any pre-registered number.
2. **S2 uses the Stokes-regularised leading tail** f = (D²+1)^{−2}, not a bare 1/D⁴ (singular at the origin) and not the exact doc 151 grid solution. The decay is the same, and both ways use this f consistently. Allowed by the pre-registration ("the leading term is used consistently in both ways").
3. **dX_S = I_1 df has a pointwise F-component** (item C1). The vanishing is after integration, not pointwise.
4. **Not computed [U].** Order ε² and anything that needs h₂, including the quadratic mixing in Θ(φ+ε(η_F+η_P)); a full G₂ solve; the continuum part of Λ²₋; a full-angle volume integral (the Stokes check for the non-axisymmetric fields is the pointwise d(6-form)=7-form identity, plus the axisymmetric FF test of the integrator).
5. **Software.** Run with the existing interpreter `/workspace/sam3-work/.venv/bin/python` (read-only use).

## Open doors (nothing is closed)

1. The F-torsion source at order ε² (needs h₂; doc 155's parked door). Not started here.
2. The continuum part of Λ²₋ (doc 156 door 2).
3. A proof of the two-weight theory for G₂; watch for FHN's promised paper.
4. Everything listed after docs 148, 150, 153, 155 and 156 stays open. Door one's global solve is paid (only with approval). Doc 139 stays reserved. The doc 125 fourth point stays **parked, not closed**.

Negatives here mean **not found within the tested framework**, never "impossible".
