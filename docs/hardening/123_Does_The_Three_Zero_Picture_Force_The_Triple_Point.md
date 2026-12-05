# Doc 123: Does the three-zero picture *force* the brane triple point?

**Originator of the three-zero picture and of the question:** Shawn Dykes. The picture has +0, −0 and the central 0∼∞ junction (docs 95, 96, 100, 101, 106). The question comes from t1413u: "Let's make it happen."

- **Files** (in `experiments/doc123/`):
  - `criteria123.json`: the pre-registered criteria, committed at 000e23c before any code;
  - `force123.py`: the computation, which writes `results123.json` and `log123.txt` (runtime under 1 s, free).
- **Tests:** `tests/test_doc123.py` (7 tests).
- **Labels:** [P] proven · [D] computed · [A] assumption · [AN] analogy · [I] heuristic.

## Verdict

**Nothing is forced. Not significant.** The three-zero picture *fits* the triple point exactly, but it does not *select* it.

| item | verdict | reason |
|---|---|---|
| (a) three-fold Z₃/S₃ symmetry | **compatible, not forced** | The picture's own symmetry, with the junction kept special, is only Z₂: the mirror x → 1/x. A mirror-symmetric triple with no three-fold symmetry exists (lines at 0, ±0.4 rad). |
| (b) equal angles π/3 | **compatible, not forced** | The picture holds for *every* mirror-symmetric angle β. β = π/3 is forced instead by standard geometry: the special Lagrangian condition 3β ≡ 0 mod π with the same rotation in each factor. |
| (c) circle size, or its ratio to the displacement (the +1 modulus) | **fails** | The picture has no length scale and no continuous invariant (0 = 3 − 3). The two ends of the +1 modulus are not alike: one C(F3) cone (link Euler number 6, isometry SU(3), dimension 8) versus three C(CP³) cones (Euler number 4 each, total 12, isometry Sp(2), dimension 10). So no t ↔ 1/t symmetry can fix a self-dual ratio. |
| (d) intersection numbers (3, 3, −3) | **compatible, as a choice only** | The picture allows (1, 1, −1) and (9, 9, −9) equally well. The 3 is the Eisenstein norm \|1 − ω\|² = \|1 + e^{iπ/3}\|² of the chosen lattice vector. The sign pattern comes from R₆₀³ = −1. |

## 1. The datum and the map [A + D]

**The datum T [A].** The minimal literal reading of the picture, following docs 95, 96 and 101:
- the Riemann sphere with its real line RP¹;
- three marked real points p₊ = 0, p₋ = ∞, and the junction j = 1;
- the involution σ: x ↦ 1/x, which swaps ±0 and fixes the junction.

These data are conformal. Doc 95 already excluded reading σ as acting on the spectral cutoff.

**The map [A].**
- Real lines at angle θ through 0 in one complex factor form an RP¹, coordinatized by w = e^{2iθ} on the unit circle.
- The Möbius map M(w) = k(w − ω)/(w − ω²), with k = (1 − ω²)/(1 − ω), sends the hexagonal lines (θ = 0°, 60°, 120°) to (1, 0, ∞) = (j, p₊, p₋).

**Checks [D].**
- M carries the unit circle onto RP¹ (imaginary part ≤ 6·10⁻¹⁵).
- M carries the brane mirror w ↦ w̄ (complex conjugation, fixing L₀ and swapping L₁ ↔ L₂) exactly to x ↦ 1/x (residual 7·10⁻¹⁴).
- **So the three-zero picture is literally realized** by the triple point: L₀ is the junction and L₁, L₂ are ±0. This is the doc 101 observation, now made explicit at the level of the branes.

**Caveat [D].** x ↦ 1/x fixes *two* points, 1 and −1. The second corresponds to the line perpendicular to L₀, so "the junction" is one of two fixed points.

## 2. Why nothing is forced [P/D]

**Three points carry no information (Möbius 3-transitivity) [P, checked on 2000 random triples].**
- Any ordered triple of distinct lines maps to (1, 0, ∞) by a circle-preserving Möbius map.
- There are exactly 2 classes (cyclic orientation), or 1 if reflections are allowed.
- Hence there are **zero continuous invariants**: T cannot fix an angle, a ratio, or a scale.

**(a) Symmetry.**
- The Möbius maps permuting {0, 1, ∞} form S₃, but for *any* three points, so this is automatic and carries no content.
- Keeping the junction special (labelled T) leaves the stabilizer {id, x ↦ 1/x} = Z₂ [D]. The 3-cycles move the junction.
- The isometric three-fold symmetry of the triple point (θ ↦ θ + 60°) needs equal spacing, which is metric data that T does not have.
- So Z₃ is compatible but not implied. With the junction non-special (doc 101), S₃ is recovered, but it is the S₃ every triple has.

**(b) Angles.**
- Over the mirror-symmetric family (0, +β, −β), T holds for all 301 sampled β [D].
- The special Lagrangian phase with the same rotation β in each of the three factors is 3β. Requiring 3β ≡ 0 mod π gives the unique solution **β = π/3** in (0, π/2) [D].
- Without the diagonal choice there is a 2-parameter family of special Lagrangian triples, for example the SU(2) angles (α, −α, 0).
- So π/3 comes from supersymmetry plus the diagonal SO(3), which is standard geometry, and **not** from the three zeros.

**(c) Scale and the +1 modulus.**
- Dilations fix 0 and ∞; the Möbius orbit has full rank 3 on triples [D].
- T contains no length, so it cannot set the circle size ε or the ratio r = |a|/ε.
- **The natural three-zero reading** would be an inversion r ↔ 1/r whose fixed point sets the ratio. That needs the r → 0 and r → ∞ ends to be the same kind of object. They are not [D, using docs 120–121]:
  - r → 0: a single C(F3) cone point (F3 = SU(3)/T², Euler number 6);
  - r → ∞: three C(CP³) cone points (total Euler number 12).
- **This reading fails.**

**(d) Intersection numbers.** I_jk is the product over the three factors of 2D lattice determinants, computed in the Eisenstein basis with R₆₀ = [[0, −1], [1, 1]] [D]:
- u = ((1,1),(1,0),(1,0)) gives **(3, 3, −3)**;
- ((1,0),(1,0),(1,0)) gives (1, 1, −1);
- ((1,1),(1,1),(1,0)) gives (9, 9, −9).

All three are mirror-symmetric and three-fold, so T cannot choose between them.
- **The 3** is |1 − ω|² = |1 + e^{iπ/3}|², the norm of the ramified Eisenstein prime. It belongs to the hexagonal lattice, not to the count of zeros. Calling it "three zeros" would be numerology [I].
- **The minus sign** is standard geometry [P]: R₆₀³ = −1 on each factor, and −1 on L ≅ R³ has determinant −1. So going round the three crossings returns the first plane with reversed orientation.

**Analogy only [AN].** This orientation flip is the closest thing in the geometry to "+0 versus −0". It is an analogy, not a derivation.

## 3. What this means

- **Clean positive statement [D].** The brane triple point *realizes* the three-zero picture exactly: Riemann sphere, (0, 1, ∞), and a mirror fixing the junction, with explicit maps and residuals at machine precision.
- **Clean negative statement [P].** Three marked points on a circle with an involution carry no numbers. Every quantitative feature (π/3, Z₃, the +1 ratio, the 3) comes from supersymmetry, the lattice choice, or the dynamics.
- **Status of the picture.** It remains *motivation* (as in doc 106), now with a precise statement of why. It would have to be enriched with a metric or a fourth point (giving a cross-ratio) before it could force anything. Any such enrichment would be a new assumption.
- **Significant: no.**

## 4. Caveats

- T is the *minimal* literal reading. A richer three-zero structure, for example with a metric on the sphere or the twistor norm of doc 96, could carry more. None was specified in docs 95–106, and adding one here would be invention.
- Item (c) uses the endpoint identification of the +1 modulus from docs 120–121, which is itself conditional [A].
