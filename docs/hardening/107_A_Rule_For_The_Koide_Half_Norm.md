# Doc 107: Is there a rule that forces the Koide half-norm (45°) condition?

**Originator:** Shawn Dykes.

**Files:**
- Script: `experiments/doc107/half107.py`. Its outputs are `results_half107.json` and `log_half107.txt`.
- Tests: `tests/test_doc107.py` (5 tests).

**Labels:**
- [D] derived or computed here
- [R] literature, checked during this run
- [I] measured input
- [A] assumption
- [AN] analogy
- [C] conjecture
- [E] failure

*Motivation only (not part of the math):* the "central zero" between +0 and −0, and "light is time" (doc 105).

## 1. The condition [D]

- **Notation.** Take v = (√m_e, √m_μ, √m_τ).
  - S is the squared length of v's singlet (democratic) part.
  - D is the squared length of its doublet part.
  - Then Q = (S + D)/(3S).
- **Koide, x = ½.**
  - Koide's Q = 2/3 is the same as S = D.
  - In other words, x = S/(S+D) = ½.
  - For the leptons, x = 0.5000017.
- **Koide is a light cone.**
  - Equivalently, v is *null* for the flavour metric g = 2P_singlet − 1, which has signature (1,2).
  - For the leptons, v·g·v/|v|² = 3.3e-6.
  - So the 45° cone is a light cone. Its "time" axis is the singlet (central zero) and its "space" is the +0/−0 doublet. The link to doc 105's "light is time" is an analogy only [AN].

## 2. Candidate rules

| Candidate | What it gives | Verdict |
|---|---|---|
| 50/50 beam splitter / Hadamard between singlet and doublet | x = cos²θ. Swap symmetry and involutions allow any θ; only an extra "mutually unbiased" requirement picks θ = π/4 | accommodates (one chosen angle) [A] |
| Maximum entropy over the 2 classes {singlet, doublet} | x = ½, so Koide | accommodates (choice of coarse-graining) |
| Maximum entropy over the 3 Z3 characters; equipartition per real degree of freedom; a random (Haar) v | x = ⅓, so Q = 1 (two massless leptons) | fails [E] |
| Generic U(3) quartic V = μ²P + aP² + bPT² + cT⁴ (P = TrΦ², T = TrΦ, with M = kΦ²) | Q = −2c/b, so Koide needs c/b = −⅓ | tuned |
| Koide's U(3) potential with the operator λ'[Φ₈Φ₈][Φ]² (arXiv:1809.00425, eqs. 2.3–2.7) [R, verified] | Q = 2/3 for every coupling. Numerically, P/T² = 0.66666665 when λ' < 0. When λ' > 0 the minimum goes to a degenerate endpoint | the operator choice is the input [A]. In (S, D) variables it is f(S+D) + 3λ'SD, i.e. symmetric under S ↔ D |
| Sumino family-gauge mechanism [R, verified: arXiv:0812.2090 and 0812.2103, eq. 40] | Cancels the QED log m correction if α_F = 4α. That correction is real: Koide on running masses is off by 1.1e-3 at m_τ, M_Z and 1 TeV, which is 223× the error on K | one tuned coupling relation; our geometry fixes no couplings [A] |
| RG fixed point | Universal running keeps every Q fixed, and QED running moves Q by 1e-3, so Koide is not singled out | fails [E] |
| Doc 105 twistor pair as the "two flips" | Mass is the antisymmetric spin-0 bracket ⟨12⟩, which vanishes for identical spinors | does not supply the mechanism [E] |
| **Spin-1 coherent state ("two identical flips")** | See below | **conditionally forced, no continuous tuning** |

### The spin-1 coherent-state mechanism [D, given A1–A4]

1. **Why exactly two flips.**
   - Suppose the three generations form an irreducible SU(2) multiplet built from the Atiyah–Witten qubit (CP¹) [A1].
   - Such a multiplet has dimension n + 1, so three generations force n = 2, i.e. spin 1 made of two identical qubits.
2. **Coherent state means a product ξ⊗ξ.**
   - Map the Z3 Fourier components (c₊, c₀, c₋) to spin-1 amplitudes.
   - A coherent state (two coincident Majorana stars) has c₀² = 2c₊c₋.
   - The √m are real only if |c₊| = |c₋|. That holds exactly on the circle |z| = 1, the fixed circle of the 0↔∞ mirror; none of 2000 random z satisfied it.
   - On that circle x = ½ at every azimuth.
   - **So Koide follows, and δ = arg z is left free.** By contrast, the other SU(2) orbit (through |m=0⟩) gives x = cos²θ, which is free.
3. **Extremal readings.**
   - The polarisation |⟨S⟩| = 2√(x(1−x)) is largest at x = ½.
   - The concurrence |2x−1| is zero (an unentangled product state) at x = ½.
   - Among the natural extrema, x = ½ is the only one that gives three distinct, all-positive masses. The others are x = 0 (Σ√m = 0), x = 1 (equal masses) and x = ⅓ (two massless).
4. **Potentials.**
   - The spin-1 invariants are N = ⟨ψ|ψ⟩ and |B|² = |ψ·ψ|².
   - Embed v with the doublet *in quadrature* with the singlet. Then N = S + D and B = S − D, so any SU(2)×U(1)-invariant potential is automatically symmetric under S ↔ D. **This is why Koide's operator has the form it does.**
   - Test: 400 random quartic-plus-sextic potentials. In every case with g₁ > 0 (201 cases), the minimum has |x − ½| ≤ 2.5e-8, i.e. Koide exactly.
   - With g₁ < 0, x lands anywhere from 0 to 1.
5. **Necessary ingredients.**
   - The U(1) is needed: a linear Re B term with κ = 0.05 shifts x by 0.03 (median).
   - The in-phase embedding (B = N) gives no constraint: x is flat across 0–1.

**Choices count.**
- Assumptions:
  - A1: generations = spin 1 of an SU(2) of the AW sphere.
  - A2: the potential is SU(2)×U(1) invariant.
  - A3: the quadrature embedding (1 of 2 options).
  - A4: the vacuum respects the mirror (real √m).
- Plus one sign condition, g₁ > 0, which holds in half of coupling space.
- **No continuous tuning.**
- But A1–A4 are **not supplied by docs 95–105**.
  - In those docs the AW sphere is a coupling/moduli space, not flavour space.
  - Generations came from Z3 orbit counting.
  - The mechanism was found after the target was known.
- **Look-elsewhere:** about 12 rule variants were tried across docs 106–107, and this is the only one that works. One success among a dozen designed attempts is not evidence.

## 3. δ as a dynamical value [D/C]

- **δ is a flat direction.** In the mechanism, δ is the azimuth of the coherent state, which the potential does not fix (a Goldstone direction).
- **Physical range.** All √m ≥ 0 requires δ ∈ [0, π/12 = 0.2618].
  - At δ = 0, m_e = m_μ.
  - At δ = π/12, m_e = 0.
  - The measured δ = 0.2222 sits at 84.9% of this range.
- **Familon problem [C].** A massless familon follows unless the U(1) is explicitly broken, and that breaking would then set δ.
- **τ mass:**
  - Koide on pole masses gives **m_τ = 1776.9690 MeV** (±7e-5 from the e and μ errors), against PDG 1776.93 ± 0.09 (+0.43σ).
  - Koide applied to MS-bar masses at M_Z, without Sumino's cancellation, gives a pole m_τ of 1757.18 MeV. **That is excluded (−219σ).** So the rule must act on pole masses, or needs α_F = 4α.
  - A measurement at the 0.005 MeV level would separate 1776.969 (Koide) from 1776.985 (Brannen with the electron as scale, doc 106).
- **Neutrinos** (null condition, signed √m allowed):
  - Normal ordering with −√m₁ gives m₁ = 0.36 meV and Σ = 0.0591 eV. This is the only solution allowed by the DESI DR2 bound (Σ < 0.0642 eV).
  - Inverted ordering with −√m₃ gives Σ = 0.102 eV, which is excluded.
  - All-positive cases have no solution.
- **Quarks:** Q = 0.887 (up) and 0.748 (down), so the mechanism must be lepton-specific [E].

## 4. Verdict

- **Forced:** nothing, from the docs 95–105 geometry alone.
- **Conditionally forced, no continuous tuning:** the spin-1 coherent / light-cone mechanism, given A1–A4 and g₁ > 0. It explains *why* Koide's U(3) operator is S ↔ D symmetric, and why exactly two flips.
- **Accommodated:** the 50/50 splitter, 2-class entropy, Koide's operator, and Sumino's α_F = 4α.
- **Failed:** 3-class entropy, per-degree-of-freedom equipartition, the in-phase embedding, RG fixed points, the twistor-pair origin, and quarks.
- **Significance: not significant.** The half-norm condition is not forced without chosen inputs.

**Best next lead:** derive A1 and A3 from the geometry, or refute them. Two questions:
- Does the SU(2) of the Atiyah–Witten sphere (or the SU(3)/T² cone of doc 103) act on the three generations as spin 1?
- Does the doc 102 ±π/2 C-field phase put the doublet in quadrature with the singlet?

If both come out of the geometry, the remaining choices are A2 and A4 (symmetry and reality) plus one sign. Separately, a breaking term for the azimuth U(1) would have to give δ ≈ 2/9.
