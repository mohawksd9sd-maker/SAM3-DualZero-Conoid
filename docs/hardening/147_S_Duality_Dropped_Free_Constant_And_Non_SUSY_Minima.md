# Doc 147 — Dropping S-duality on T0: Dorey's constant C left free, tuned double zeros, and non-supersymmetric minima

**Originator: Shawn Dykes.** Pre-registered criteria: `experiments/doc147/criteria147.json` (commit 820fb89, pushed before any code).
Script: `experiments/doc147/sdual147.py` → `results147.json`, `log147.txt` (commit 52699df; free, about 3 min, light). Tests: `tests/test_doc147.py` (4).

## Question
- Doc 134 fixed Dorey's additive constant to C = 0 by assuming S-duality (SL(2,Z) on T0) is a symmetry of the compact T⁷/S3 model. Its open door 1 (repeated after doc 135, item 6): "if the compact model breaks it, the constant is free, and a tuned double zero is still possible."
- (a) With C free, does a tuned double zero exist (W = 0 and ∂W/∂T0 = 0, the only way to a supersymmetric vacuum at finite volume, doc 133–134), for which C, and inside which limits?
- (b) Are there non-supersymmetric minima near the W = 0 points?
- Model: the doc 134 model unchanged except for C. W = A·h(T0)·(e_k(T0) + C)/(T₁T₂T₃), K = −4 log Im T0 − Σ log Im T_i, h holomorphic and nowhere zero (h = 1 and h = η⁻¹² tested). The axion shift T0 → T0 + 1 is kept (it is a large gauge transformation of C₁₂₃, not part of the S-duality being dropped).

## Verdict
- **(a) DOUBLE_ZERO_CONSTANT_C_ONLY_OUTSIDE_VALIDITY**, with tag **TWO_PARAMETER_TUNING_ALWAYS_POSSIBLE**.
  - If C is one free number, a double zero needs a flat point of e_k. In the whole searched strip (Re τ in [−1, 1], Im τ in [0.25, 6]) there is exactly one, up to the axion shift and the mirror τ → −τ̄: **τ* = ±0.38843 + 0.37163i** (in the vacua k = ω₁+ω₂ and, shifted by 1, ω₂), with **C* = 0.09391 ∓ 0.34880i, |C*| = 0.36122**. The Higgs vacuum (k = ω₁) has none.
  - That point is at **Im T0 = 0.372**: the fixed 3-torus is smaller than one unit and the coupling is g² = 4π/0.372 ≈ 34. Both are outside where the framework can be trusted (pre-set limit Im T0 ≥ 1). **Inside the valid region (Im T0 from 1 to 6) no double zero with a constant C was found.**
  - If C has two free numbers (C = c₀ + c₁q with q = e^{2πiτ}, or C = c₀ + c₁E₂), a double zero can be tuned at **any** coupling: all 48 grid points tested in each family. That is a tuning, not a selection; nothing picks the point.
  - **Limits on C:** no flux-quantisation or tadpole limit on C was found within the framework. The framework has no G-flux tadpole (G∧G is an 8-form on a 7-manifold, doc 133) and contains no source for C at all, so it gives no rule. The quantised flux integers N_Δ only multiply the overall factor A; rescaling A (1 → 7) does not move the double zero (F-terms ≤ 3e-16 either way). The binding limit is validity.
  - Any tuned double zero is a **supersymmetric Minkowski point with T0 fixed and T₁, T₂, T₃ completely flat** (Hessian: 2 positive directions, 6 flat ones). The masses m_i ∝ 1/T_i stay unfixed.
- **(b) NO_NONSUSY_CRITICAL_POINT_IN_FRAMEWORK.** Proven within the framework, for any C(τ) and any h: the potential is strictly positive except at exact double zeros, and it always decreases as the three volumes grow together, so it has no minimum, saddle or maximum anywhere. The supersymmetry-breaking gluino condensate makes the volumes run away; it does not trap them.
- **Not significant.** The pre-registered significance rule (a double zero without tuning inside validity, or a non-supersymmetric minimum) is not met. The door is parked, not closed.

## Results (each checked two ways)
| Test | Result | Way 1 | Way 2 |
|---|---|---|---|
| K1 doc 134 at C = 0 | reproduced: \|e′(i)\| = 0.2540785560, F_T0 = 0.0276441 (h = 1) and 0.654241 (h = η⁻¹²), 7 simple zeros at j = 1728 | doc 134 theta-constant code | independent divisor-sum q-series (agrees to 7e-16 for e_k, 6e-15 for e′_k) |
| A1 constant C | 4 flat points in the strip (one point up to shift and mirror), all at Im τ = 0.3716, \|C*\| = 0.3612, f″ = 10.79 (exactly double), j = 2849 (not a special coupling); 0 for ω₁; 0 with Im τ ≥ 1 | mpmath findroot of e′_k from 238 starts per vacuum | argument principle on the q-series e′_k over 72 grid cells: counts agree in every cell |
| A1 F-terms at τ* | all 8 real F-term components ≤ 3e-16 (h = 1, η⁻¹²; A = 1, 7) | doc 134 F-term code | — (direct evaluation) |
| A2 two-parameter C | solvable at all 48 points per family; Im τ from 1 to 3: \|c₀\| 0.04–0.17 and \|c₁\| 4–1.2e4 (q-family), \|c₀\|, \|c₁\| 0.17–516 (E₂-family) | 2×2 linear solve | direct check f = 0 (≤ 3e-32), f′ = 0 (≤ 4e-32), f″ ≠ 0 at 30 digits |
| B potential | V > 0 at all 320 random points; analytic form matches to 7e-16; Euler identity ΣT·∇V = −9V to 3e-9 | analytic bound plus homogeneity (below) | 384 critical-point searches (16 cases × 24 starts, near all doc 134 W = 0 points and the A1 τ*): 0 critical points; nearly all run to the box edge at large volume |

**Why (b) holds (way 1).** For each volume modulus T_i = x_i + iy_i (i = 1, 2, 3), ∂W/∂T_i = −W/T_i, so K^{iī}|D_iW|² = |W|²·|x_i + 3iy_i|²/|T_i|², which is larger than |W|². The three together exceed 3|W|², so V = e^K(K^{00}|D₀W|² + Σ_i K^{iī}|D_iW|² − 3|W|²) > 0 unless W = D₀W = 0, which is the double zero. Scaling all three T_i by a real λ multiplies V by λ⁻⁹. So at any point with V > 0 the slope along that scaling is −9V/λ ≠ 0, and no critical point can exist there.

**Controls.**
- K2: a planted double zero at τ₀ = 0.3 + 1.4i was found by both ways (cell counts agree).
- K3: the critical-point finder found a known KKLT-type supersymmetric AdS minimum at y = 17.676 (6 of 12 starts, V < 0, Hessian positive).
- K4: breaking the homogeneity on purpose (adding W₀ = 0.01) makes the Euler identity fail by a factor 6, so the check has teeth.

**Disclosures.**
- The first full run tagged A2 "NOT_ALWAYS" because the code tested f″ ≠ 0 with an absolute 1e-8. At weak coupling f″ is itself exponentially small; the true values are 1e-14 to 4e-9, nonzero far above the 30-digit noise. The test was changed to f″ > 1e-24 (a million times the noise floor) and rerun. This was a coding threshold, not a pre-registered number, and no outcome rule changed. The first run's output is kept as `results147_firstrun.json`.
- No constant-C double zero fell inside validity, so the pre-registered list of tuned cases for (b) was empty. Three of the four A1 points were run anyway as extra cases (not pre-registered); the fourth is the mirror image of one of them.
- Search limits: Im τ < 0.25 was not searched; more flat points may exist there, all deeper at strong coupling. Above Im τ = 6, e′_k is dominated by its first q-term, which is nonzero.
- C classes tested: a constant, and the two-term families. A general function C(τ) can produce a double zero anywhere trivially (C = −e_k + (τ − τ*)²g), so that case was recorded, not tested.

## Three-zero readout (our own test)
- The only constant-C double zero sits in the two confining vacua, not the Higgs vacuum (x = −1 on Dorey's torus), and at a generic strong coupling (j ≈ 2849), not at a special point.
- **x = −1 is not selected within this framework**, with S-duality dropped.

## Translation and assumptions
**(1) Mapping:** as doc 134 (τ_YM = T0, masses ∝ 1/T_i, W_eff = A·h·(e_k + C)/(T₁T₂T₃)), with SL(2,Z) on T0 no longer assumed.

**(2) Assumptions this framework adds that Shawn's idea does not require:**
- [A] The doc 134 model (unit normalisation, diagonal slice, doc 130 triangle masses, Kähler weights 4, 1, 1, 1).
- [A] The axion shift T0 → T0 + 1 is kept.
- [A] C is a constant or one of the two two-term families.
- [A] N=1 supergravity F-term potential only: no D-terms, no α′/higher-derivative or Kähler corrections, no uplift.
- [A] Validity limit Im T0 ≥ 1.

**(3) What depends on what:**
- (b) depends on the masses scaling as 1/T_i and on the simple Kähler potential for T₁–T₃. Anything that breaks that scaling (corrections to K, other fluxes, extra moduli dependence) breaks the argument.
- "Only outside validity" depends on the constant-C reading and the Im T0 ≥ 1 limit.

## Open doors (parked, not closed)
1. A physical mechanism that breaks S-duality and fixes C (its size and τ-dependence); none was identified here.
2. Strong coupling, Im T0 < 1: the τ* double zero needs a description beyond this supergravity (and Im τ < 0.25 is unsearched).
3. Corrections that break the 1/T_i scaling (Kähler, α′, other fluxes, D-terms, uplift), which could allow non-supersymmetric minima the argument here excludes.
4. Stabilising T₁, T₂, T₃ at a tuned double zero (they are flat there).
5. Carried over: U-dualities and the T0/T1 slice; a wider bulk-flux AdS search with three masses; the polarised brane at small volume (deferred by Shawn); a smooth resolved G2. The doc 125 fourth point stays parked, not closed.

Negatives here mean **not found within the T⁷/S3 + N=1 supergravity framework of doc 134, with S-duality dropped and C in the tested classes**, not "impossible".
