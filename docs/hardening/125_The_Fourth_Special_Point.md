# Doc 125: Is there a fourth special point that pins down the math?

**Originator of the three-zero picture and of the question:** Shawn Dykes. The picture has +0, −0 and the central 0∼∞ junction; the question was "Look for the fourth special point to pin down the math."

- **Files** (in `experiments/doc125/`):
  - `criteria125.json`: the pre-registered criteria, committed at 14f8427 before any code;
  - `fourth125.py`: the computation, which writes `results125.json` and `log125.txt` (runtime under 1 s).
- **Tests:** `tests/test_doc125.py` (5 tests).
- **Labels:** [P] proven · [D] computed · [A] assumption · [I] heuristic.

## Why look for a fourth point

- Doc 123 showed the three branes map exactly to 0, 1, ∞ under M(w) = k(w−ω)/(w−ω²).
- Three points carry no invariant, because Möbius maps act 3-transitively on them.
- A **fourth** point has one invariant, the cross-ratio λ, or equivalently j(λ) = 256(1−λ+λ²)³/(λ²(1−λ)²).
- Special values:
  - λ ∈ {−1, 2, ½}, the harmonic case, with j = 1728;
  - λ = e^{±iπ/3}, the equianharmonic case, with j = 0.

## Verdict

**Fourth points exist, and they are canonical, but none of them pins anything new.** a/ε is not pinned. **Not significant.**

| candidate | canonical? | cross-ratio with the three branes | constrains |
|---|---|---|---|
| F1: second fixed point of the mirror x ↔ 1/x, at x = −1 (the direction θ = 90°) | yes | **−1, j = 1728**, for *every* mirror angle β (deviation 10⁻¹⁵) | nothing. It is the harmonic conjugate of the junction with respect to ±0, so it is built into the picture itself [P]. |
| F2: fixed points of the 3-cycle 0 → 1 → ∞ (the Z₃ points), x = e^{±iπ/3} | yes | **e^{±iπ/3}, j = 0**, for *every* β | nothing. Any three points have such a 3-cycle [P]. |
| F3: branch points of the Calabi–Yau phase map w ↦ w³ (w = 0, ∞; the centre of the U(1) action) | yes, from standard geometry (Ω) | **λ = −e^{−2iβ}**. It equals e^{iπ/3} (j = 0) exactly when 3β ≡ 0 mod π, i.e. **β = π/3** | the angle, but this is the special Lagrangian condition again. Doc 123 already showed standard geometry forces it. It adds no constraint and contains no scale. |
| F4: tangent direction of the doc 124 probe core at the crossing | probe artefact | θ = 90°, the same point as F1, so −1 | nothing. The backreacted tip is expected to be the C(CP³) cone, which has no tangent plane. |
| F5: data that carry a scale | see notes | see notes | nothing |
| F6: the numbers 3√3/8, 3/16, 3 | no | — | nothing |

**Notes on F5:**
- **The CP³ triangle.** Its three vertices plus the centroid give e^{iπ/3} for every a, since the triangle is equilateral (side 2√3\|a\|). This is tautological.
- **Radial cross-ratio.** Taking the points (0, ∞; κ, d), with κ = ε/2 the core size and d the distance to the partner crossing, gives λ = κ/d = ε/(4√3\|a\|). This varies continuously with a/ε. A special value (λ = 2 at \|a\| = ε/(8√3), or λ = ½ at \|a\| = ε/(2√3)) would have to be **imposed**: a is free at O(ε) (doc 122), and the probe offset 3κ/8 does not depend on a (doc 124).
- **Offset over core.** The ratio 8/3 gives j ≈ 2091.5, not a special value.

**Notes on F6:** these are numbers, not points.
- 3√3/8 = sin³(π/3), which just re-encodes the hexagonal angle.
- 3 = \|1 − ω\|².
- Turning any of them into a point needs an arbitrary convention.

## Reading [P/I]

1. **The two classical special values come out of the three-zero picture itself.**
   - −1 comes from the mirror's second fixed point.
   - e^{±iπ/3} comes from the Z₃ points.
   - Both are automatic for any three points with an involution. That is why they appear and also why they constrain nothing.
2. **The only fourth point that responds to a parameter is the Calabi–Yau phase branch point (F3).** It selects β = π/3, but that is exactly the supersymmetry condition already found in doc 123. A nice consistency check (the hexagonal configuration is equianharmonic with respect to the CY phase), but no new input.
3. **The +1 modulus a/ε stays free.**
   - Every cross-ratio that involves a/ε uses an arbitrary choice of points.
   - No calculation so far (docs 121–124) selects a value of a/ε; the moduli are free through order ε.
   - Pinning it would need a new dynamical ingredient that breaks the modulus, for example a potential at higher order or from fluxes. A point on the sphere cannot do it.
