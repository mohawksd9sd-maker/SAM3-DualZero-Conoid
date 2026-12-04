# Doc 96: Light first. Twistor theory, the three zeros, and a ranked scout of new frameworks (calculation note)

**Date:** 4 December 2026 (America/Chicago)
**Originator of the foundational picture (no true nothing; zero = information loss; three zeros +0, −0 and the central 0∼∞ junction; light inside and outside spacetime) and of the questions:** Shawn Dykes.
**Status:** exploratory calculation note. SAM-3 is set aside after doc 95. **Result: twistor geometry gives an exact home for the three-zeros picture, but no physical number. Not significant.**
**Code:** `experiments/doc96/twistor96.py`. Results are in `results_twistor96.json` and `log_twistor96.txt`.
**Tests:** `tests/test_doc96.py`. The companion doc 97 pursues the top-ranked alternative.
**Labels:** [D] derived/computed here, [R] cited, [A] assumption, [AN] analogy, [U] unknown, [C] convention/choice, [I] measured input, [E] failure.

## Summary in plain words
- **Shawn's picture fits twistor geometry exactly, with no forcing [D]:**
  - A light ray is a *point* of twistor space. A spacetime point is a derived object: a Riemann sphere (CP¹) of light rays.
  - Twistor space splits by the sign of one number, the twistor norm (twice the helicity): PT⁺ (+0 side), PT⁻ (−0 side), and the real null slice PN (the central junction).
  - Real spacetime points are spheres lying entirely inside PN.
  - Complex points with spacelike imaginary part are spheres cut by PN along a circle into a PT⁺ cap and a PT⁻ cap: a literal Riemann sphere with 0 on one side, ∞ on the other, and a junction between.
  - "Light outside spacetime" has a precise meaning: the ray exists as a point before any spacetime point is defined.
- **What does *not* follow [D/E]:**
  - "No true zero" is already built into projective space: the zero twistor is removed by definition.
  - Applied to the infinity twistor I, "not degenerate" is equivalent to Λ ≠ 0. But it fixes neither the sign nor the size of Λ.
  - Mass enters as m² = |I(Z₁,Z₂)|² between two twistors. The value is free.
  - Chirality is built in (the googly problem). Nothing selects three generations.
  - No number comes out.
- **The ranked scout (§4)** puts the CPT-symmetric universe first, because it alone makes sharp numbers. Doc 97 recomputes them; one is now strongly disfavoured by 2025 CMB data.

## 1. Translation of the picture [AN → D]
| Shawn's statement | precise version | status |
|---|---|---|
| true nothing cannot exist; zero = information loss | Twistor space is projective, PT ⊂ CP³ = (ℂ⁴∖{0})/ℂ*. The origin carries no direction (no information) and is excluded by construction. | [D] built in, not a constraint |
| light exists outside spacetime (zero proper time, zero interval) | A null geodesic is a point Z ∈ PN, defined without reference to spacetime points. A point x is the line {Z : ω = i x π} ≅ CP¹, the celestial sphere of rays through x. Two points are null separated exactly when their lines meet (T2: det[Z₁..Z₄] ∝ (x−y)²; numerically det/(x−y)² = 1/2, and 8 × 10⁻¹⁷ for null separation). | [D] |
| three zeros: +0, −0 and the central 0∼∞ | Twistor norm Σ(Z) = ω·π̄ + π·ω̄. On a line, Σ = −2 Im(x)^{AA'} π̄_A π_{A'} (identity checked to 10⁻¹⁰). PT⁺: Σ > 0. PT⁻: Σ < 0. PN: Σ = 0. On each CP¹, 0 and ∞ are the two poles π = (1,0) and (0,1). | [D] |
| planes meet and separate at the junction | Im x timelike: the whole sphere lies in PT⁻ (future) or PT⁺ (past) (T1: fractions 1.00). Im x real: the whole sphere lies in PN. Im x spacelike: the Hermitian form −2X(Im x) has signature (1,1) (eigenvalues ±1.414), so PN cuts the sphere in one circle. | [D] |
| positive and negative meet to give light (e⁺e⁻ → γγ, the m² = 0 boundary) | A massive state needs two twistors, with m² = det p = \|I(Z₁,Z₂)\|² (checked to 10⁻¹⁰). Letting π₂ → π₁ drives m² → 10⁻¹⁵: two twistors collapse to one null direction. A photon is one twistor. | [D] kinematics only; [AN] for "meeting gives light" |

**Honest nuance [D].** PN has helicity 0. A photon of helicity ±1 has norm ±2ħ, so photon *quanta* sit symmetrically just off the junction, in PT⁺ and PT⁻. Only the geometric (spinless) ray lies on PN. So "light = the central zero" holds for rays. For quanta, the two helicities are the +0 and −0 sides.

## 2. What follows in twistor theory
- **Penrose transform [D/R].** A homogeneity-n function on PT gives a massless field of helicity h = −(n+2)/2: n = −4, −3, −2, −1, 0 gives h = 1, ½, 0, −½, −1.
  - Check: f = 1/((A·Z)(B·Z)) (n = −2), with the contour integral done exactly by residue. It solves the wave equation: |□φ| = 2 × 10⁻⁷ against a field scale of 2.1, versus 0.05 for the non-solution φ².
  - The transform maps PT⁺ data to positive-frequency fields [R: Penrose; Eastwood–Penrose–Wells]. **The three regions are exactly the positive-frequency, negative-frequency, and real-ray parts.**
- **Amplitudes [R + D check].** Tree amplitudes localise on curves in twistor space; MHV amplitudes sit on lines [R: Witten 2003; BCFW 2005; Adamo–Mason twistor actions].
  - The helicity weight of Parke–Taylor equals the twistor homogeneity weight: A → t^{−2h}A under λ → tλ, checked to 10⁻¹² for 6 gluons.
  - This is consistency, not a new prediction.
- **Infinity twistor I [D].** I_{αβ} = diag((Λ/6)ε_{AB}, ε^{A'B'}), so det I = (Λ/6)². The rank is 2 at Λ = 0 and 4 otherwise.
  - The postulate "no degenerate infinity twistor" ("no true zero at I") **is equivalent to Λ ≠ 0** [D].
  - The sign is not fixed (the determinant is even in Λ). The size is not fixed either: the ratio Λ/m² is a free relative scale between two uses of I.
  - Observed Λ > 0 [I] is consistent, but it is not predicted [E].
- **Mass generation [D].** m² = |I(Z₁,Z₂)|² is a continuous parameter. No spectrum comes out [E].
- **Chirality, the googly problem, gravity, loops [R].**
  - Twistor space is chiral. Self-dual fields are natural; anti-self-dual ones need the "googly" construction. That is solved only partially, by the twistor action plus an MHV expansion [R: Mason; Boels–Mason–Skinner].
  - Full (non-self-dual) gravity has no complete twistor formulation.
  - Non-supersymmetric loop integrands are not under control.
  - The three-region decomposition does not address any of these [E].
- **Generations [D].** H¹(PT⁺, O(n)) is infinite-dimensional, with one space for each helicity. Nothing in the geometry counts to 3 [E].

## 3. The three zeros on other carriers (untested in doc 95)
- **Internal finite space [D].** Take a three-point spectral triple (+0, centre, −0), with D_F linking each outer point only to the centre (masses m₁, m₂).
  - The Connes distance is d(+0,−0) = 1/m₁ + 1/m₂ (sampled: 2.5000 against 2.5000 exact). Paths from − to + must pass through the junction.
  - Physically this adds two link scalars, Higgs-like fields with free masses. No number [E].
- **Spacetime (bounce / two-sheeted) [AN].** Placing the junction at the Big Bang is the Boyle–Finn–Turok CPT-symmetric universe, pursued in doc 97. A generic bounce with a_min > 0 adds no number beyond doc 95 §3.2.

## 4. Ranked scout of frameworks
Ranked first by the chance of a sharp, testable number, then by how soon it can be tested.

| # | framework | sharp testable number? | when |
|---|---|---|---|
| 1 | CPT-symmetric universe (Boyle–Finn–Turok), Big Bang = junction | **Yes, several.** DM ν_R mass 4.9 × 10⁸ GeV (recomputed, untestable directly); lightest ν massless, so Σm_ν = 0.0588 eV; r = 0; dimension-zero-field tilt n_s = 0.958, **now 3.2–5.5σ from 2025 CMB data** (doc 97) | now (n_s); 2030s (r, Σ) |
| 2 | Twistor light-first (this doc) | No. Exact geometry, no numbers; Λ ≠ 0 only | — |
| 3 | Three zeros on the internal finite space | No. Distance adds through the junction; free scalars | — |
| 4 | Three zeros on spacetime: generic bounce / two-sheeted | No, beyond #1. Small r generically | 2030s (r) |
| 5 | Penrose conformal cyclic cosmology | Claimed "Hawking points" [R: An–Meissner–Nurowski–Penrose 2020], disputed [R: Jow–Scott 2020]. No sharp number derived here [U] | — |
| 6 | Conformal / scale-invariant SM (Higgs–dilaton, agravity) | Model-dependent (n_s, r ~ 10⁻³); not forced by the picture | 2030s |

**Not significant. No paper or post.**
