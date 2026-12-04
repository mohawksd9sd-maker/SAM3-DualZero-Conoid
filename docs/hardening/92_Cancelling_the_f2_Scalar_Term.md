# 92. Can the f₂Λ² scalar soft term cancel while Newton's constant stays right? (calculation note)

**Date:** 4 December 2026 (America/Chicago)
**Originator of the SAM-3 / Dual-Zero framework and of the question:** Shawn Dykes.
**Status:** calculation note on top of docs 88–90. Not a paper. Nothing in docs 1–91 is changed.

**Labels:** [D] derived/computed here, [R] standard result used (cited), [A] assumption, [U] unknown normalisation, [AN] analogy, [C] calibration borrowed from an earlier doc, [E] estimate.

## 0. Result in one paragraph

Doc 90 showed that the same spectral action that gives Newton's constant forces a universal scalar term −4(f₂/f₀)Λ² ≈ −(1.7×10¹⁸ GeV)², about 29 orders too large. We tried five routes:

1. **Choosing the cutoff function (fails, no-go theorem [D]).** Gravity and the scalar mass term are the *same* heat-kernel coefficient a₂ multiplied by the *same* moment f₂. No choice of f separates them.
2. **SUSY inside the ordinary (fermionic) spectral action (fails [D]).** The Λ² scalar term is −f₂Λ² tr_F(Φ²): negative definite, so nothing inside the fermionic trace can cancel it.
3. **A supertrace (graded, bosons − fermions) spectral action (half works [D]).**
   - It kills the Λ⁴ term and the field-dependent Λ² term exactly, given SUSY and Tr Y = 0. Tr Y = 0 is the gravitational anomaly condition, which the MSSM satisfies.
   - Gravity survives with coefficient ∝ (N_χ − N_V) = 40 > 0, the right sign.
   - **But** the same action makes the gauge kinetic terms proportional to the one-loop β coefficients b = (6.6, 1, −3). The SU(3) kinetic term then has the wrong sign. As a complete action it fails.
4. **Graded action with a separate bosonic cutoff f_B (works formally, under assumptions).** Take f_B(0) = 0 and ∫f_B = ∫f_F.
   - The Λ² scalar term cancels; gravity stays.
   - All four-dimensional terms (gauge, Yukawa, the BvdBvS gaugino-induced soft masses) stay exactly as in docs 88–90.
   - This selects the doc 88 point **δ = 0**.
   - It rests on two ad hoc cutoff conditions and on the scalar potential being supersymmetric [A]. No principle derives them.
5. **The Dual-Zero ladder as a Pauli–Villars sum (fails [D]).** Any signed sum of cutoffs only changes f₂, and f₂ multiplies gravity and the scalar term together. Σε(n) = −ω₀∫₀¹xˣdx ≠ 0 anyway.

**The δ = 0 point, recomputed consistently** (tan β from the spectral H_d condition inside SOFTSUSY, as in doc 90):
- bino LSP 3.51 TeV, τ̃₁ 3.70 TeV [3.11–4.19], tan β = 59.4 [57.7–61.0], g̃ 14.6 TeV, t̃₁ 11.2 TeV, m_A 3.26 TeV, M_h ≈ 125.6 ± 1.0 GeV [C];
- **Bs→μμ = 3.90 [3.72–4.10] × 10⁻⁹**, which is 2.1σ [1.5–2.7σ] above the measured 3.25 ± 0.31;
- thermal Ω_B̃h² = 20, so the point needs the doc 89 gravitino.

That is a falsifiable statement, but it is conditional on mechanism 4 [A] and on the A-term normalisation [U]. **Not significant.**

## 1. Files

- `experiments/doc92/mech92.py`: sections A–F below. Output: `results_mech92.json`, `log_mech92.txt`.
- `experiments/doc92/pt92.py`: the δ = 0 point with variations. Output: `results_pt92.json`, `log_pt92.txt`.
- **Tests:** `tests/test_doc92.py` (5 tests).

## 2. Route 1: cutoff-moment structure [D]

For a Laplace-type P = −(∇² + E), the heat-kernel expansion is

Tr f(P/Λ²) ≃ (16π²)⁻¹ ∫ [ f₄Λ⁴ tr 1 + f₂Λ² tr(E + R/6) + f₀ a₄ + … ]

with f₄ = ∫u f, f₂ = ∫f, f₀ = f(0).

The Einstein–Hilbert term (R/6) and every scalar mass term (E ⊃ −m²) sit in the same bracket and multiply the same f₂.

**Numerical check (exact S⁴ spectra).** On the unit S⁴ (exact eigenvalues l(l+3)) we tested five cutoffs: exponential, Gaussian, compact bump, a sign-changing f, and a smooth step. For each, the curvature coefficient is 2.000 (R/6 = 2) and the mass coefficient is −1.000, both divided by f₂. Their ratio is −0.500 for every f, to within 0.2%.

**The no-go.** Since a₂ multiplies both terms with the same moment, no cutoff choice can make the scalar term vanish and keep G_N. The CCM relation 1/(2κ²) = (96f₂Λ² − f₀c)/(24π²), with c = Tr MM† ≥ 0, makes f₂ ≤ 0 incompatible with attractive gravity.

## 3. Route 2: SUSY inside the fermionic spectral action [D]

In the ordinary Tr f(D²/Λ²) of a SUSY spectral triple (the BvdBvS construction [R], arXiv:1409.5983), the scalar fields enter through the finite Dirac operator Φ. Their Λ² term is −f₂Λ² tr_F(Φ²).

For the off-diagonal (self-adjoint) structure, tr Φ² = 2Σ|A_ij|² > 0. We checked this on 2000 random matrices: the ratio is exactly 2. The term is strictly negative definite, so there are no partners inside the fermionic trace to cancel it. **The literal BvdBvS boundary cannot cancel itself.**

## 4. Route 3: supertrace (graded) spectral action [D]

**The action.** S = ½[Σ_Weyl Tr f(D²/Λ²) − Σ_bosons Tr f(Δ_B/Λ²)]. Ghosts enter with the opposite sign. This is the structure used for super-Yang–Mills in NCG ([R] arXiv:1311.4671) and the sign pattern of the one-loop effective action.

**Per-spin data, computed with explicit Euclidean γ-matrices and su(2) generators:**

| field | gravity units (tr(E+R/6), weighted) | F² units (= β-coefficient) |
|---|---|---|
| real scalar | 1 | complex: 1/3 |
| Weyl fermion | 1 | 2/3 |
| vector + ghosts (Weitzenböck E = −Ric [R]) | −4 | −11/3 |
| **chiral multiplet** | **3** | **T(R)** |
| **vector multiplet** | **−3** | **−3C(G)** |

The scalar and Dirac a₂ values were also checked against the exact S⁴ spectra: 2.0000 and −4.0000.

**What cancels:**
- **Λ⁴:** Str 1 = 0.
- **Λ²·(field-dependent):** this is ∝ Str M²(φ). On a toy model (three chiral fields, a U(1) with Tr Q = 0, Yukawa + mass + cubic superpotential) we computed the full scalar Hessian, the fermion matrix with gaugino mixing, and the vector masses at 25 random field points:
  - exact SUSY: Str M² = 1×10⁻⁸ ± 2×10⁻⁷, i.e. zero;
  - with soft masses, an A-term and a gaugino mass: Str M² = −1.16000, field-independent, equal to 2Σm² − 2M_λ² exactly;
  - with Tr Q = 2 it becomes field-dependent, and equals 2gD·Tr Q to 10⁻⁷.
- **So the cancellation needs Tr Y = 0.** In the MSSM, Tr Y = 0 identically; it is the mixed gravitational anomaly condition. That link is derived, not assumed. Soft terms leave only a constant, which is a cosmological term, not a scalar mass.

**What survives:**
- **Gravity:** units = 3(N_χ − N_V) = 3(52 − 12) = 120 > 0, the right sign. M̄_P² = f₂Λ²(N_χ − N_V)/(32π²), i.e. f₂Λ² ≈ 7.9 M̄_P².
- **Gauge kinetic terms:** these come out ∝ b_i = (6.6, 1, −3) for (U(1), SU(2), SU(3)).

**The failure.** The signs are mixed, so whatever the overall sign or f₀, one gauge group has a ghost-like kinetic term. Restricting the supertrace to chiral multiplets gives (6.6, 7, 6). Those signs are positive, but non-unified, which contradicts the g₁ = g₂ = g₃ at Λ that the whole chain uses. **The full graded action cannot be the complete bosonic action.**

## 5. Route 4: graded action with a separate bosonic cutoff [D, under A1–A3]

**Requirements:**
- **[A1]** The bosonic operators have their own cutoff f_B with f_B(0) = 0. The bosonic trace then has no a₄ term, so the gauge, kinetic, Yukawa and BvdBvS f₀-terms all come from the fermionic trace, as in docs 88–90.
- **[A2]** ∫f_B = ∫f_F, and optionally ∫u f_B = ∫u f_F, which also removes Λ⁴. An explicit example: f_F = e^{−u}, f_B = (2u − u²/2)e^{−u}, with moments (f₀, f₂, f₄) = (0, 1, 1) against (1, 1, 1). A positive f_B = u e^{−u} matches f₂ but not f₄.
- **[A3]** The bosonic operator contains the supersymmetric scalar Hessian (F + D terms + soft terms). That is, the potential produced by the fermionic a₄ is the SUSY one. BvdBvS obtain this only under conditions [R].

**Then:**
- the field-dependent Λ² term is f₂·Str M²(φ) = constant (section 4), so δ ≡ −4(f₂/f₀)Λ²/M² is replaced by **δ = 0 exactly**, up to O(M²/Λ²) ~ 10⁻²³;
- gravity is as in section 4;
- the CCM Higgs μ₀² term cancels by the same mechanism.

**Honest status.** A1 and A2 are two conditions on an extra function, invented to make this work. Nothing in the spectral action principle derives them. It is a consistent model-building assumption, not a first-principles mechanism. The Λ⁴·Str(soft) cosmological term (~M̄_P² TeV²) remains, as in every SUSY theory.

## 6. Route 5: the Dual-Zero regulator as Pauli–Villars [D] / [AN]

**Ladder as a regulator [D].** A ladder cutoff f(u) = Σ ε(n) g(u/s_n) has moments f_k = Σ ε(n) s_n^{k/2} g_k. Section 2 shows that the gravity/scalar ratio does not depend on the moments. So a ladder (Pauli–Villars-like signed sum) can only rescale both together, and setting f₂ = 0 kills G_N too.

**The weights do not sum to zero [D].** Σε(n) = −ω₀∫₀¹xˣdx = −0.72624008 (sophomore's dream, checked to 10⁻¹⁰). With s_n = n², f₂ = −0.258.

**The ±0 grading [AN].** Reading Dual-Zero's ±0 as the boson/fermion Z₂ grading of route 3 is an analogy only. Dual-Zero carries no spin-statistics, so it cannot supply the grading.

## 7. The δ = 0 point, consistently recomputed [D, given A1–A3, U]

**Setup:**
- BvdBvS NCMSSM soft terms at Λ (doc 88, `bc88.coeffs`), with δ = 0;
- trilinear sign s = −1 and normalisation A/M = (1.106, 0.879) [U];
- tan β solved from 11y_b² + y_τ² = (20/3)g₂² at Λ inside SOFTSUSY (doc 90 method B; residual ≤ 1.2×10⁻⁴);
- M₁/₂ fixed so that M_S equals the doc 83 (0.5, 0) value [A, as doc 88].

| quantity | base | threshold variations (m_b±, Δ_b^g̃ ±15%, Δ_τ×0/×2) | A-normalisation ×0 / 0.5 / 1.5 [U] |
|---|---|---|---|
| tan β(M_Z) | 59.40 | 57.69–61.00 | 58.54–60.06 |
| M₁/₂ (GeV) | 7438 | 7428–7446 | 7111–7719 |
| B̃ = χ̃₁⁰ (GeV) | 3511 | 3505–3516 | 3341–3651 |
| τ̃₁ (GeV) | 3701 | 3109–4188 | 3070–4161 |
| LSP | B̃ | B̃, or τ̃ (Δ_b +15%, Δ_τ×2) | B̃, or τ̃ (×1.5) |
| g̃ / t̃₁ (TeV) | 14.59 / 11.22 | ±0.02 | 13.98–15.11 / 11.13–11.33 |
| m_A (GeV) | 3260 | 2989–3594 | 2712–3660 |
| μ (GeV) | 8081 | | |
| M_h (GeV) | SOFTSUSY 127.57 → ≈ 125.6 ± 1.0 after the doc 88 offset [C] | ±0.03 | 126.6–128.1 (raw) |
| Bs→μμ (×10⁻⁹, normalised) | 3.90 | 3.72–4.10 | 3.77–3.94 |
| Ω h² (thermal) | 20.2 | | 35.5 (×0.5), 0.68 (×1.5, τ̃ LSP) |

**Sensitivity:** δ = ±0.05 moves τ̃₁ by ±0.1 TeV and Bs→μμ by ±0.02–0.03.

**Findings:**
1. **Bs→μμ.** At the base point it is 3.90×10⁻⁹, 2.1σ above the measurement (3.25 ± 0.285 exp ± 0.12 th). Across the threshold band it is 1.5–2.7σ. The point sits on the doc 90 limit of 3.87×10⁻⁹. This is the one sharp handle: a factor-2 better Bs→μμ measurement at the current central value would exclude it.
2. **The point needs the doc 89 gravitino.** The thermal bino overcloses (Ω h² = 20). With m₃/₂ ≈ 15 GeV (doc 89 estimate [E]), B̃ → G̃ gives Ω_G̃ ≈ 20 × 15/3511 ≈ 0.09. The bino lifetime is about 0.2 s [E]; BBN for this case is **not checked here**.
3. **Doc 88's s = +1 exclusion does not survive.** With the consistent tan β, s = +1 is valid (m_A = 2.35 TeV, M_h raw 125.9). The trilinear sign is therefore not fixed. The doc 88 H± tachyon came from its inconsistent tan β = 60.5.
4. **The LSP identity is not robust.** B̃ versus τ̃ flips within the threshold and A-normalisation uncertainties, so "τ̃ ≈ bino" (doc 88) becomes "τ̃₁ − B̃ = 0.19 [−0.40, +0.68] TeV".

## 8. Verdicts

| route | status |
|---|---|
| 1 cutoff moments | Fails: proven no-go (same a₂, same f₂). |
| 2 fermionic SUSY triple | Fails: the term is negative definite. |
| 3 full supertrace | Cancels the Λ²/Λ⁴ terms and keeps G (∝ N_χ − N_V = 40). Fails: gauge kinetic terms ∝ b_i have mixed signs. |
| 4 split-cutoff supertrace | Works formally, giving δ = 0. Requires A1–A3, which are not derived. |
| 5 Dual-Zero ladder | Fails as a regulator (it only rescales f₂); the ±0 grading is an analogy only. |
| δ = 0 point | B̃ 3.51 TeV, τ̃₁ 3.1–4.2 TeV, Bs→μμ 2.1σ high. Conditional on [A] + [U]. |

**Significance:** not significant. A cancellation exists only by assuming a second cutoff function with two tuned moment conditions. Its one sharp consequence, Bs→μμ ≈ 3.9×10⁻⁹, is already in 2σ tension and also depends on the unknown A-term normalisation.

## 9. Citation inventory

- [R] heat-kernel coefficient formulas (Gilkey; the a₂ and a₄ forms), checked numerically on S⁴ for spin 0 and ½;
- [R] Weitzenböck identity on 1-forms;
- [R] CCM normalisation (doc 90);
- [R] BvdBvS soft terms (arXiv:1409.5983/5984);
- [R] the supertrace spectral action for super-Yang–Mills (arXiv:1311.4671);
- [R] Bs→μμ world average and SM value (doc 90).

Everything else is computed in `mech92.py` and `pt92.py`.
