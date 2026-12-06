# Doc 158: Leftover doors of docs 131–133 in the T⁷/S3 orbifold: mixed periods, instanton rigidity, stabilising Φ₁ and Φ₂, matter vevs

**Originator:** Shawn Dykes ("Gonna do all the smaller tests first").

- **Files** (in `experiments/doc158/`):
  - `criteria158.json`: pre-registered questions, two-way methods, controls, predictions and rules, committed and pushed (f65e587) before any code;
  - `part_geom.py`, `part_sugra.py`, `flux158.py`: the computation, writing `results158.json` and `log158.txt` (free, local, about 8 minutes, 2 BLAS threads).
- **Tests:** `tests/test_doc158.py` (6 tests).
- **Numbering:** first drafted locally as doc 156, then 157; renumbered to 158 because other executors pushed docs 156 and 157 first. Neither earlier number was ever pushed for this work.
- **Labels:** [P] proven · [D] computed · [A] assumption · [U] unknown.
- **Framework:** the T⁷/S3 flat G₂ orbifold of doc 131 (orbifold limit, no resolution), N=1 supergravity with the doc 130/131 Kähler potential, and doc 133's per-torus triangle fluxes. Negatives mean **not found within this framework**, not "impossible".

## Verdict: one toy-level positive (matter-vev supersymmetric points at x = −1, in global supersymmetry only); everything else is a clean negative or a parked piece. Not significant.

| item | result | label |
|---|---|---|
| M1a: the 3 mixed untwisted periods | The 7 invariant 3-forms split as 4 slice forms plus 3 mixed. The derivative of log Vol₇ along each mixed form is 0 on the slice (numeric gradient 0; Hitchin first-variation ⟨ψ,φ⟩ ≈ 10⁻³¹), so the doc 130/131 diagonal slice is a **consistent truncation** at the level of the volume. The Hessian of −3 log Vol₇ on all 7 directions is positive definite at 4 random points (smallest eigenvalue 0.33). | [D] |
| M1b: twisted periods off the slice | Each of the 3 reflections fixes 2 T³ components, counted two ways (lattice index and a 1/24 grid): 6 components. The order-3 rotation permutes the three reflections, so they form 2 classes of 3 [sketch, not enumerated]. That matches doc 131's 2 loci and 3 twisted 3-forms per locus. The twisted Kähler potential away from the orbifold point **needs the resolution, which is not built: PARKED**. | [D]/[A] |
| M2: membrane instanton on the triangle | The three vertices are fixed by the plane intersections: the 18×18 vertex system has rank 18, and no pair of planes has a zero Kähler angle (60°, 60°, 60° and 120°, 120°, 120°), so the **planar triangle has no moduli**. In each torus the angles sum to 180°. b₁(S³) = 0. With the knob on, only the identity of the 6 group elements fixes the displaced triangle (6 when undisplaced). 54 coordinate-lattice calibrated flat 3-planes exist, all flat T³ with b₁ = 3, so they are **not** rigid. A full McLean zero-mode count (Dirac kernel on the lifted 3-sphere, corner modes) **was not computed: PARKED** [U]. | [D] |
| M3: stabilising Φ₁ and Φ₂ (3 brane moduli, W = c + N₀T₀ + ΣN_aT_a + ΣN_{D,i}Φᵢ²/Tᵢ) | (a) With only N_{D,3} on (docs 131/132 set-up): Φ₃ is fixed at 0 and **Re Φ₁, Re Φ₂ are exact flat directions** (null weight 1.0). (b) With all three N_{D,i} on (doc 133 says this is allowed): **all three Φᵢ are fixed at 0**, max \|Φ\| 4·10⁻¹⁴. (c) With the 3-vacuum term A/(T₁T₂T₃) alone (doc 133's runaway) there is **no** solution; adding the untwisted flux gives one distinct supersymmetric vacuum at finite volumes (1.77, 1.33, 0.97) [toy numbers]. Control: with no N_D every Re Φᵢ is flat. | [D] |
| M4a: invariant matter monomials | With the doc 131 corner charges the only gauge-invariant monomials are powers of M = Q₁Q₂Q₃ (integer kernel of dimension 1, and brute force up to degree 9). | [D]/[A] |
| M4b: Euler argument | If Φ enters the matter couplings only through X = Y(Φ)·M, then ΣQᵢ∂W/∂Qᵢ = 3M·∂G/∂M = 0 at any supersymmetric point, and F_Φ = 2N_DΦ/T forces Φ = 0. Numerically: 27 solutions over random polynomial G, max \|Φ\| 1.2·10⁻¹⁶. Control: a Φ-dependent prefactor breaks the argument and gives Φ = 1/b exactly (1.25 for b = 0.8). | [P]/[D] |
| M4c: image-sum triangle Yukawa (global SUSY) | With the sum over image triangles, Y(Φ) = Σ_m e^{i(Φ+mTL)²/T} = e^{iΦ²/T} θ₃(LΦ \| TL²/π). Y has a zero at Φ* = π/(2L) + TL/2 (predicted and found numerically to 4·10⁻¹⁴). There the F-terms are solved with **M ≠ 0**: M* = −2N_DΦ*/(T Y′(Φ*)) (matches to 6·10⁻¹⁷). All 18 solves with M ≠ 0 sit at **y/L = ½, i.e. x = −1**; the other 22 are at Φ = M = 0. Control: a single image (no zeros) gives Φ = 0 only. | **FOUND_WITHIN_TOY** [D] |
| M4d: the same in the doc 131 supergravity toy | Single image: 16 solutions, all at Φ = 0, q = 0 (this is doc 131's J4). Image sum: 10 solutions, all Φ = 0, q = 0. **No point at x = −1 was found.** With untwisted flux and complex c there are 3 solutions, all at Φ ≈ 0, one with q ≠ 0 (\|q\| = 0.88); I did not analyse its origin [U]. | NOT_FOUND |

**Controls:** all pass. C1: the diagonal-slice volume (P₀⁴P₁P₂P₃)^{1/3} is reproduced to 4·10⁻¹⁶. C2: a parallel plane pair shows 3 zero angles, so the rigidity finder does detect non-rigidity. C3: N_D = 0 leaves every Re Φᵢ flat. C4: a single image gives Φ = 0, and the Φ-dependent prefactor breaks the Euler conclusion as it should.

## What the one positive does and does not say
- In global supersymmetry, with a unit prefactor and T held fixed, the image-summed triangle Yukawa **does** have supersymmetric points with a matter vev, and they sit exactly at the half-period position x = −1, the point doc 131 found no flux choice to select. The mechanism is the θ₃ zero at z = π/2 + πτ/2.
- It does **not** survive in the supergravity toy I tested: there the only points found have Φ = 0.
- It rests on assumptions: a unit prefactor on every image, a CIM-type image sum that I did not re-read from the paper this session, U(1)³ corner charges taken from doc 131, and a fixed T (so the zero's position moves with T, though y/L = ½ does not).
- So this is a **concrete lead for the doc 125 fourth point, not a result**. That point stays **parked, not closed**.

## Disclosed
- The criteria record that the θ₃-zero mechanism was found analytically while writing them, before any code. The prediction for M1a-way-2 (a symmetry of the lattice automorphisms flipping the mixed forms) was **not realised**: 96 normaliser elements were checked and none flips the mixed forms while fixing the slice. I added the Hitchin first-variation check as the second way after seeing that. The truncation holds numerically both ways, but is **not** explained by a symmetry I could find.
- Before the recorded run, the parts were run once each at the same seeds. While doing so I found that my first fixed-T³ count (a gcd of a column) gave [2, 4, 2]. It was wrong because it did not count the lattice index correctly. I replaced it with the index count and added the independent grid count, and both give [2, 2, 2].
- The M3 null-space dimensions (5 or 6, and 3) include other axion-type directions that I did not analyse; only the Re Φᵢ weights are claimed.
- M3(c) was pre-registered as "uncertain". The supersymmetric vacuum there has W ≠ 0 and Φᵢ flat (N_D = 0), so it is a toy-level statement.
- Numbers use illustrative fluxes and normalisations (T = 0.3 + 2i, N_D = 1, k = ¼, L = 1).

## Open doors after doc 158
1. **Resolution:** the twisted periods and Kähler potential beyond the orbifold point (not built).
2. **McLean zero modes** of the lifted triangle 3-sphere and its corners.
3. **Matter-vev points in supergravity:** whether any compact completion keeps the x = −1 points once T is dynamical and the Kähler potential includes |Q|²; and a re-read of CIM for the true image-sum prefactors.
4. **Origin of the q ≠ 0 point** in the untwisted-flux case.
5. Everything left open after docs 126–133 and 150–157 stays open. The doc 125 fourth point stays **parked, not closed**.
