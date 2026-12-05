# Doc 110: Does the junction fix the inter-point ratio β/α?

**Originator:** Shawn Dykes.

- **Script:** `experiments/doc110/junction110.py`. Its outputs are `results_junction110.json` and `log_junction110.txt`.
- **Tests:** `tests/test_doc110.py` (5 tests).
- **Labels:** [D] derived or computed here · [R] literature · [I] measured input · [A] assumption · [AN] analogy · [C] conjecture · [E] failure · [U] unknown.

**Target (doc 109).**
- There is one chiral field Φ_k per conical point, with √m_k = |φ_k|.
- Doc 109 showed Q = −β/α, so Koide holds exactly when β/α = −2/3.
- In symmetric-function language the condition is **e₁² = 6e₂**, i.e. (Σ√m)² = 6 Σ_{k<l} √(m_k m_l).
- The natural single bilinears each miss:
  - e₂ gives Q = 1;
  - e₁² gives Q = 1/3;
  - p₂ gives no constraint.

## 1. Superpotentials

- **(a) Doc 103's junction W = λΦ₁Φ₂Φ₃.**
  - V_F = |λ|²(|Φ₂Φ₃|² + |Φ₁Φ₃|² + |Φ₁Φ₂|²).
  - The vacua are the three branches (one Φ nonzero), where **Q = 1** (two massless leptons), plus the junction, where all masses vanish [D/E].
- **(b) The general S₃-invariant renormalizable W.** This is t·e₁ + m₁e₁² + m₂e₂ + c₁e₁³ + c₂e₁e₂ + c₃e₃, which has 6 couplings.
  - **No-go:** ∂W/∂Φ_k = A + BΦ_k + CΦ_k², with A, B, C symmetric. So every Φ_k is a root of the same quadratic, and a SUSY vacuum has **at most two distinct masses** [D].
  - Numerically: 952 vacua over 150 coupling sets. 0 have three distinct masses, and Q ranges 0.333–0.998 [D/E].
- **(c) Adding the Z₃-only cubic (Φ₁²Φ₂ + cyclic) − (opposite ordering).**
  - Out of 1115 vacua, 823 have three distinct masses, and Q ranges 0.333–0.794.
  - None is within 1e-4 of 2/3. Koide is a codimension-1 tuning of the couplings [D/E].
  - Real couplings give real vacua only 64–67% of the time.
- **(d) Driving field W = X(a e₁² + b e₂ − v²).**
  - This gives exactly doc 107's |B|² structure, and the F-term makes its coefficient positive automatically, **so the doc 107 sign condition comes for free** [D].
  - But Q = (a + b/2)/(b/2), so Koide needs **b/a = −6**. That is a free coupling ratio [A].

## 2. D-terms of the junction U(1)s (doc 103 weights at 120°, sum 0 to 4e-16)

- **Without an FI term [D/E].**
  - In the masses, V_D = (g²/2)·aᵀ(3/2·I − 1/2·J)a, where a_k = m_k. This is an S₃ form in **m**, not √m.
  - With ξ = 0 it forces m₁ = m₂ = m₃, so Q = 1/3.
- **With Fayet–Iliopoulos terms ξ [D/A].**
  - Setting D = 0 gives m_k = s/3 + (2/3)w_k·ξ: a Brannen-like circle, but in the masses.
  - Q ranges 1/3–0.865 over the sampled FI space, and reaches 1 at the corner.
  - It depends on both |ξ|/s and the FI angle: at |ξ|/s = 0.3 it runs from 0.3475 to 0.3536.
  - So Koide is a curve in FI space, not a point fixed by the geometry.

## 3. One-loop Kähler metric near the junction

- At tree level, K = Σ|Φ|² has no cross term.
- At one loop, K₁ = −(1/32π²) Tr M†M log(M†M/Λ²), with M = ∂²W:
  - At the symmetric point the cross/self metric ratio is −0.00134, −0.00126 and −0.00117 for Λ/v = 10, 10³ and 10⁶.
  - At a generic point the metric is not even of the form αI + βJ.
- So this route is loop-suppressed, cutoff- and point-dependent, and nowhere near −2/3 [D/E].

## 4. Atiyah–Witten 0/1/∞ sphere

- The S₃-symmetric points are z = e^{±iπ/3}.
- Atiyah–Witten (hep-th/0107177) does not compute the junction moduli metric beyond the classical limits [U].
- No number there gives 2/3 except by choice; for example, arg/(π/2) = 2/3 is numerology [AN].

## 5. Doc 107's other conditions

- **Sign condition:** automatic in F-term models [D].
- **Real (mirror-respecting) vacuum:** not guaranteed. Only 64–67% of vacua are real for real couplings [D].

## 6. Verdict and look-elsewhere

- **Values the junction models give without tuning:**

| Model | Untuned result |
|---|---|
| W = λΦ₁Φ₂Φ₃ (branches) | Q = 1 |
| Pure S₃ superpotential | at most two distinct masses |
| D-terms with ξ = 0 | Q = 1/3 |
| e₂-driven | Q = 1 |
| One-loop Kähler | O(10⁻³), cutoff-dependent |

- **Accommodate any Q** (each needs one tuned number):
  - the FI parameters;
  - the coupling ratio b/a;
  - the Z₃ cubic.
- No model lands near −2/3, so there is no m_τ prediction to compare with PDG 1776.93 ± 0.09 MeV.
- **Forced:** nothing.
- **Free for the first time:** the doc 107 sign condition, which holds automatically in F-term models.
- **Significance: not significant.**

**Best next lead.** Docs 106–110 have now reduced Koide to one coupling ratio, b/a = −6, i.e. W ∝ X(e₁² − 6e₂), and the local junction does not fix it.

- The last place left in this framework is the **global compact geometry**: in M-theory the ratio of the two driving couplings would be a ratio of membrane-instanton or period integrals over 3-cycles linking the conical points.
- That needs an explicit compact G₂ example with three cones over SU(3)/T². Doc 104 found none is known.
- So the honest recommendation is to **park the Koide thread** until such an example exists, and turn to a different, more testable question. Candidates:
  - the neutrino predictions (Σ = 0.0591 eV, normal ordering, m_ββ ≈ 1.2–3.9 meV), against upcoming DESI/Euclid and 0νββ results;
  - quark-sector structure.
