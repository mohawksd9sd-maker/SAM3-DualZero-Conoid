# Doc 114: A reverse gluing test: shrinking Bryant–Salamon into the SU(3)/T² cone

**Originator:** Shawn Dykes, who approved doc 113's best next lead ("Run it").

- **Script:** `experiments/doc114/glue114.py`. It reuses the doc 113 engine and writes `results_glue114.json` and `log_glue114.txt`. Runtime is about 1 s.
- **Tests:** `tests/test_doc114.py` (5 tests).
- **Labels:** [D] computed · [R] literature · [A] assumption · [AN] analogy · [C] conjecture · [E] failure · [U] unknown.

**Bottom line.**
- **The shrinking stays balanced.** The gluing error falls exactly as the rate −4 tail predicts: E ∝ C²/R³, i.e. ε⁴ with ε = C^{1/4}/R. All of the error sits in the gluing annulus.
- **It cannot be removed by a local correction.** The ψ-flux through H⁴ of the link equals the volume of the coassociative CP², and dψ = 0 conserves it. So the background has to carry it. That is **one cohomological condition per cone point**: a 1-dimensional cokernel.
- **S₃ toy.** In a toy Y-junction core, three S₃-related points can collapse together only if each uses a different (Weyl-twisted) resolution type. The flux balance then **forces equal CP² volumes**, leaving 1 modulus.
- This is the SU(3)-invariant shadow of known gluing theory. It says nothing about the non-invariant obstructions or about k.
- **Not significant.**

## Model

- **Inner piece:** the Bryant–Salamon family a₁² = b² − C/b², a₂ = a₃ = b, θ = π/2. This is exactly torsion-free (doc 113), with a CP² bolt at b = C^{1/4}.
- **Outer piece:** the background is the exact cone a_i = b.
- **Why the cone is the right background [D]:** doc 113 found that in the SU(3)-invariant sector the cone has no positive-rate perturbations (its exponents are −4, −4, −1). So near its apex, any SU(3)-invariant conically singular background *is* the cone.
- **Gluing:** a₁² = b² − χ(b)C/b², where χ is a C^∞ step from 1 to 0 on [R, 2R]. The gauge is dt/db = b/a₁.
- **Truncation:** this is a non-compact local model. "Background" means everything outside the annulus [R, 2R].

## 0. Validation [D]

- **Exact cases.** The torsion is:
  - 1e-29 on exact Bryant–Salamon (C = 1);
  - 6e-30 on the cone;
  - 2e-20 at b = 2 when computed with the bracket-level engine from doc 113.
- **Flux conservation.** On exact Bryant–Salamon, the flux P₂₃ − P₁₂ = b⁴ − a₁²b² equals C, constant to 9e-13.
- **Scale covariance.** E(λ⁴C, λR) = λ⁵E(C, R) holds exactly.

## 1. Gluing error versus C and R [D]

| C (R = 4) | 1e-1 | 1e-2 | 1e-3 | 1e-4 |
|---|---|---|---|---|
| E = ∫\|T\|² vol | 3.50e-4 | 3.50e-6 | 3.50e-8 | 3.50e-10 |

- **Fitted slopes:**
  - versus C: **2.000** (the rate −4 tail predicts 2);
  - versus R at C = 1e-2 (R = 2, 4, 8, 16): **−3.000** (predicts −3);
  - scale-free sup b|T| versus C: **1.000**.
- **Location:** 100% of the error is in the annulus.
- **Plain words:** as the CP² shrinks, the mismatch shrinks smoothly at exactly the rate the theory's −4 tail predicts. Nothing stalls and nothing blows up.

## 2. The cokernel: why a local fix fails [D]

- **The Stokes argument.** dψ = dt∧Σ D_jk ω_j∧ω_k, with D_jk = P_jk′ − 4V sin θ.
  - The flux then satisfies Φ′ = (P₂₃ − P₁₂)′ = D₂₃ − D₁₂, and Φ must jump from C to 0 across the annulus.
  - Pointwise, |dψ|² ≥ Φ′²/(P₁₂² + P₂₃²).
  - Cauchy–Schwarz then gives **∫|dψ|² vol ≥ C² / ∫_annulus (P₁₂² + P₂₃²)/V² dt**, which is 3C²/(2(R₂³ − R₁³)) on the cone. This holds for any correction confined to the annulus.
- **Numerical check.** I optimized local corrections to all three a_i and θ (6 sine modes each, 24 parameters):

| C | before | after | dψ part after | Stokes floor |
|---|---|---|---|---|
| 1e-1 | 3.50e-4 | 1.72e-4 | 1.18e-4 | 3.35e-5 |
| 1e-2 | 3.50e-6 | 1.76e-6 | 1.20e-6 | 3.35e-7 |

  - The optimum is about half the starting error and stays well above the proven floor, at 3.5–3.6× it.
  - With 3, 6 and 12 modes, the optimum is 1.86e-6, 1.76e-6 and 2.1e-6. The 12-mode run stalled in the optimizer.
- **The flux can only be pushed outward.** Spreading the correction over [4, R₂] lowers the floor to 3.3e-7, 4.6e-9, 7.2e-11 and 1.4e-13 for R₂ = 8, 32, 128 and 1024. So the C → 0 degeneration closes up only if the **far background carries a 4-form class with period C on the link**.
- **That condition is the 1-dimensional cokernel per cone point.** It is the rate −4 Bryant–Salamon mode. Doc 113's exponents −4, −4 span H⁴(L) ≅ R², and −1 is just scaling.
- **What this model cannot see [U]:**
  - doc 111's indicial roots 1.772 (ν = 12) and 3 (ν = 24);
  - Foscolo's obstructed nearly-Kähler deformations (arXiv:1601.04400, Thm 5.10, verified in doc 111).
  These live in non-invariant modes. So this test checks only the invariant part of the gluing problem.
- **Consistency [R, as summarized in doc 111]:** Karigiannis (arXiv:0807.3346) places the obstructions to desingularization in the cohomology of the link (H³, H⁴). H³(L) = 0, and our H⁴ flux is that condition seen directly.

## 3. Three S₃-related points [D within a toy; the core is A/AN]

- **The three resolutions [D].** Their ψ-fluxes in H⁴(SU(3)/T²) = R² are (0, −C), (−C, 0) and (C, C).
  - They sum to zero.
  - They are permuted by the Weyl S₃ like the weights of its 2-dimensional irrep.
- **Y-junction toy core [A].** Assume the core is homotopic to link × (Y graph). Then the three links' H⁴ are identified, and flux is conserved at the junction: Σ C_k w_{type_k} = 0, with every C_k > 0.
- **Result, over all 27 type assignments:**
  - Positive collapse is possible **only** for the 6 assignments with **three different types**, the Weyl-twisted S₃ pattern.
  - There, the 2 flux conditions on (C₁, C₂, C₃) leave 1 modulus with **C₁ : C₂ : C₃ = 1 : 1 : 1**, so the CP² volumes are forced equal.
  - If all three types are the same, or two are, some C_k ≤ 0 is forced, which is obstructed.
  - With the S₃ ansatz imposed from the start, there is 1 parameter and 0 leftover conditions. So doc 111's "one condition instead of three" is consistent, and is even sharpened: without S₃ the flux balance *produces* the symmetric collapse.
- **Three-arm check at junction radius 4.** The forced torsion from flux mismatch is:
  - 0 for the twisted, equal-volume collapse;
  - 3.3e-7 for twisted types with unequal C;
  - 3.0e-6 for same types.
- **Bearing on Koide:** equal CP² volumes would mean equal "self" volumes in doc 112's language. But pair cycles and k are untouched.

## 4. Verdict

- **Balanced?** Yes, at the predicted rate (ε⁴).
- **Fixable locally?** No. One flux condition per cone point has to be met by the background.
- **S₃ toy:** the single condition is consistent. It requires Weyl-twisted resolution types and forces equal volumes.
- **Known versus new:** the invariant-sector flux obstruction is a concrete, computed instance of known gluing theory. The Y-junction result rests on a toy assumption about the core.
- **k:** not addressed.
- **Significance: not significant.**

**Best next lead:**
- Leave the invariant sector. Linearize at the cone in the ν = 12 (su(3) octet) and ν = 24 modes on the link, i.e. a PDE on SU(3)/T² that is feasible with harmonic analysis on the flag. Then check whether the gluing error ever projects onto those obstructed directions. If it never does (by S₃/Weyl selection rules), the degeneration is unobstructed to all orders in the model, which would be a genuinely new statement.
- **Otherwise:** doc 115 (neutrino hardening).

*Scripture, labelled motivation only:* none was needed.
