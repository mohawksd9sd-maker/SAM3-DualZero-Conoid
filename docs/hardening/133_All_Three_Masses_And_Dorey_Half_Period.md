# Doc 133 — All three adjoint masses (N=1*) on T⁷/S3: is Dorey's x = −1 our brane circle?

**Originator: Shawn Dykes.** Pre-registered criteria: `experiments/doc133/criteria133.json` (commit 316ed42, pushed before any code).
Script: `experiments/doc133/nstar133.py` → `results133.json`, `log133.txt` (commit 000a74a; free, about 50 s). Tests: `tests/test_doc133.py` (4).

## Questions
- **Q1:** can fluxes on T⁷/S3 give masses to all three adjoints (the knob Φ₁ and the other two brane moduli Φ₂, Φ₃)?
- **Q2:** if so, the theory is N=1* SU(2), whose exact superpotential (Dorey, hep-th/9906011, verified) puts the Higgs vacuum at the half period X = ω₁, i.e. x = −1. Is that X-torus our brane circle?

## Verdict
- **Q1 = MASSES_ALLOWED** (within the doc 130/131 framework).
- **Q2 = X_NOT_BRANE_CIRCLE.**
- Overall **N1STAR_ALLOWED_X_NOT_BRANE**, as predicted. Not significant as new physics.

**Q1, details.**
- Every torus has the same local geometry: three stack lines meeting at 60° at a Z3 point. Offsetting by a_i bounds an equilateral triangle of area 3√3a_i², exactly as in doc 130.
- So the doc 130 "triangle flux" mechanism exists separately in each torus. It gives three independent mass terms N_Δ^{(i)}Φ_i²/T_i (rank 3).
- There is no G-flux tadpole to limit them: G∧G is an 8-form, and the internal space is 7-dimensional.
- **Caveat:** tori 2 and 3 are related by a symmetry of the orbifold, but the B-oriented torus 1 is not related to them by any symmetry. The equivalence of torus 1 rests on its identical local triangle geometry, not on a symmetry.

**Q2, details.** Dorey's x = −1 lives on a different torus from our brane circle, for three reasons, each checked two ways:
1. **Different modulus.**
   - Dorey's torus has modular parameter τ_YM, set by the period of the ι₀-fixed T³. That is T0 only: the fixed T³ is calibrated by Re Ω (value 1) and the three J∧dx₇ forms vanish on it, and its Hitchin-metric volume equals P₀ exactly at random points of the slice.
   - The knob torus has period T1·L: the doc 130 Kähler potential is invariant under Φ → Φ + T₁L, to 4e-16.
   - The Jacobian ∂(τ_YM, τ_knob)/∂(T0, T1) is diagonal, so the two tori could coincide only on a tuned slice of moduli space, never as an identity.
2. **Different circle.** Dorey's X is the Wilson line around a spacetime circle (on R³×S¹) plus the dual photon, so it is not a 4d field. Our knob Φ₁ is a 4d field. The one shared structure is genuine: on both tori the mirror x ↔ 1/x is the same SU(2) Weyl reflection, checked by holonomy conjugation and by Cartan reflection to 1e-16. That is why both have special points at x = ±1.
3. **Where the Higgs vacuum sits on the brane circle.**
   - The Higgs vacuum has polarised, non-commuting vevs Φ_i ∝ √(m_j m_k)J_i. Numerically 29/60 random starts land there, with eigenvalue 0.741620 against the predicted √(m₂m₃) = 0.741620; the fitted scaling exponent is 0.5000000.
   - Inside the regime where the 4d gauge theory is valid (vev ≪ half period), its knob coordinate is near x = +1: for T = 4, 8, 16, 32 the ratio to the half period is 0.35, 0.125, 0.044, 0.016.
   - **Disclosed:** in the crude unit normalisation (N = 1, L = 1, g² = 2/T0), the naive formula reaches the half period (x = −1) only at T ≈ 2. That is order-one moduli, where neither the gauge theory nor supergravity can be trusted. This is not a result; it is an open door that needs a full brane (Myers/DBI-type) description.

**Two extra findings.**
- **With three masses, a = 0 can no longer hold in every vacuum.**
  - The exact condensate differences ⟨Tr Φ₁²⟩ between the three vacua are ∝ m₂m₃(e_j − e_k) ≠ 0. The ℘ half-period values matched the theta-constant formulas to 3e-17, with e₁ + e₂ + e₃ = 0.
  - Classically the two confining vacua keep Φ = 0 (a = 0); the Higgs vacuum is polarised.
  - Absolute values carry Dorey's verified additive ambiguity.
- **Runaway in the compact model.**
  - Once the masses m_i ∝ N_Δ^{(i)}/T_i depend on dynamical moduli, W_eff = m₁m₂m₃(e_k + C(τ)) satisfies ∂W/∂T_i = −W/T_i.
  - So any N=1* vacuum with W_eff ≠ 0 has no supersymmetric point at finite T_i. The moduli run off and the masses flow to zero, back toward the doc 132 situation.
  - Checked analytically (homogeneity error 2e-11) and by numeric F-term searches: 0 solutions in global supersymmetry, 0 in supergravity.
  - A vacuum with W_eff = 0 would need the compact completion to fix C(τ) = −e_k; that is not excluded and not computed.

## Results (each checked two ways)
| Test | Result | Way 1 | Way 2 |
|---|---|---|---|
| N1 triangle in every torus | area 3√3a² in all 3 tori | explicit line intersections | orbifold reflection axes 60° apart, Z3 at 120° in each torus |
| N2 flux allowed | 3 independent mass terms; no tadpole; torus 2↔3 symmetric, torus 1 not | normaliser search (48 elements, permutations (0,1,2) and (0,2,1) only) | local construction (N1) |
| N3 τ_YM vs knob torus | τ_YM ← T0 only, knob ← T1 only | calibration forms | Hitchin-metric volume; Kähler-potential shift invariance |
| N4 Weyl = mirror | x ↔ 1/x on both tori | holonomy conjugation | Cartan reflection |
| N5 Higgs vacuum on brane circle | near x = +1 in the valid regime | numeric F-term solve | Dorey rescaling Φ₁ = 2√(m₂m₃)X, exponent ½ |
| N6 condensates | differences nonzero | ℘ at half periods | theta constants |
| N7 compact runaway | no supersymmetric point at finite T if W_eff ≠ 0 | homogeneity | numeric global and supergravity F-term search |

## Three-zero readout (our own test)
- Shawn's mirror x ↔ 1/x reappears exactly as the SU(2) Weyl reflection on two different tori: the brane circle and Dorey's gauge-coupling torus. Its fixed points x = ±1 are special on both.
- On the gauge-coupling torus the N=1* Higgs vacuum sits exactly at x = −1. That is an exact, verified statement, but it is about the spacetime-circle holonomy (centre-symmetric, Tr U = 0), not about brane position.
- On the brane circle, within the validity of the framework, the vacua sit at or near x = +1.
- So **x = −1 on the brane circle is not found within the T⁷/S3 + N=1 gauge/supergravity framework.**

## Translation and assumptions
**(1) Mapping, checked two ways.**
- Brane moduli Φ_i ↔ the three 1-forms of the ι₀-fixed T³ (one per torus).
- Knob period ↔ T₁L (doc 130 Kähler potential).
- Gauge coupling ↔ T0 (calibration and metric volume).
- Mirror ↔ Weyl reflection (holonomy and Cartan).

**(2) Assumptions this framework adds that Shawn's idea does not require:**
- [A] The doc 130 triangle-flux mechanism, assumed to work the same way in each torus. For torus 1 this rests on local geometry, not symmetry.
- [A] The rigid gauge theory, valid only for vevs ≪ brane-circle period.
- [A] N=1 supergravity on the diagonal slice.
- [A] Dorey's exact result as derived, including its additive ambiguity C(τ).
- [A] Crude unit normalisations in the N5 scan.

**(3) What depends on what:**
- Q1 depends on the doc 130 mechanism.
- Q2 depends on τ_YM ← T0 and knob ← T1, both verified on the diagonal slice only.
- The runaway depends on m_i ∝ 1/T_i and W_eff ≠ 0.

## Open doors (kept open on purpose)
1. **Small-volume / polarised-brane door:** the Higgs vacuum's polarisation reaches the half period only at order-one moduli. That needs a description beyond 4d gauge theory: Myers-type brane polarisation on the full T³, with KK and winding modes.
2. **C(τ) door:** an N=1* vacuum with W_eff = 0 (avoiding the runaway) needs the compact completion to fix Dorey's additive function.
3. **Tuned coincidence:** a slice where τ_YM(T0) equals the knob-torus modulus (T1·L). The tori would coincide there, but the physics identification is still open.
4. Carried over: stabilising the moduli Φ₁, Φ₂, Φ₃ and T_i; a resolved, smooth holonomy-G2 version; frameworks without N=1 supersymmetry; the richer three-zero structure (doc 123). The doc 125 fourth point stays parked, not closed.

Negatives here mean **not found within the T⁷/S3 orbifold + doc 130 flux mechanism + rigid N=1 gauge theory/supergravity framework**, not "impossible".
