# Doc 119: Free 2D test of the three-brane collision lift, with a go/no-go for the cloud run

**Originator:** Shawn Dykes: "Do the free version first. Before I commit to a cloud computer, I wanna know that we have something … worth spending the money."

- **Where things are.** Everything runs on the box, with no cloud compute. Scripts are in `experiments/doc119/`:
  - `lift119.py` (parts A and B);
  - `reduce119.py` (part C);
  - `pde119.py` (part D);
  - `asym119.py` (part E);
  - `run119.py`, which evaluates the criteria and writes `results119.json` and `log119.txt` (runtime about 10 s).
  - Tests: `tests/test_doc119.py` (7 tests).
- **Labels:** [P] proven · [D] computed · [A] assumption · [AN] analogy · [I] heuristic · [U] unknown · [E] failure or correction.

## 0. Pre-registration

The go/no-go criteria are in `criteria119.json`. They were committed (af1613b, 00:18 CST) **before** any doc 119 code was written or run. The test suite asserts that the results were evaluated against exactly that file.

**GO for the USD 40–200 3D run requires all of:**

| criterion | requirement |
|---|---|
| C1 | The tuned triple point lifts to three charge-1 D6 loci of C(SU(3)/T²), permuted by a Z₃, with residual SO(3), near-brane law h ∝ 1/r⊥, and metric −B/12 with Ric = 5g |
| C2 | The same for the pairwise point with C(CP³): two loci |
| C3 | Chiral count 9 = 9 |
| C4 | The displaced configuration reduces to ≤ 3 dimensions, so a 128³ grid can represent it at all |
| C5 | The 2D solver is second order (observed order ≥ 1.5 over 128²/256²/512²) and residuals ≤ 1e-8 |

**NO-GO** if C1–C3 fail (the shape is not plausible), if C4 fails (a 3D run cannot answer question (b)), or if C5 fails (the pipeline is not trustworthy).

## Verdict: NO-GO for the 3D cloud run (C4 fails); C1, C2, C3, C5 pass

**Plain version:**
- The **shape check passes**. The collision point is exactly what we hoped: the flag cone seen from type IIA is three D6-branes through a point. The split pieces are CP³ cones, which are two D6-branes each. The chiral count is 9 before and 9 after.
- **Moving one brane destroys the symmetry.** The resulting geometry is a genuinely **5-dimensional** PDE, and that is proven, not estimated. A 3D cloud run cannot represent it, so paying USD 40–200 would not answer the question. Doc 118's "2D on the box / 3D in the cloud" plan was wrong for the displaced configuration [E]. The only 2D (cohomogeneity-two) problem is the tuned point, and that is already known exactly: it is the cone.
- **Nothing here is significant.** The checks are consistency checks on known geometry plus a proven dimension count.

## A. Tuned triple point = C(SU(3)/T²)/U(1) [D, exact; identification with IIA after Acharya–Witten, AN]

**Setup.**
- The link is F3 = SU(3)/T² with the doc 118 NK structure.
- Metric check: g = −½ tr = **−B/12** (B(X,Y) = 6 tr XY), deviation 0. Besse 7.38 gives **Ric = 5g** (deviation 0).
- Circle: X = i·diag(1,1,−2)/3 acting on the left. exp(2πX) = ω·1 is central, so the effective period is 2π.

**Circle length.** In closed form, |K|² = p₁p₂ + p₂p₃ + p₃p₁, where p = |row 3 of g|² lies in the 2-simplex. That simplex is the orbit space F3/U(2). Engine versus closed form agree to 2e-16. So h = 1/|K|² on the cone is h = 1/(r²σ₂(p)).

**D6 loci.**
- |K| = 0 exactly at the **3 vertices** (each an orbit P¹, so a cone R³). There are no other zeros (60 random starts).
- Isotropy weights at each vertex are |w| = (0, 0, 1, 1, 1, 1): the fixed P¹ is 2-dimensional, and the normal C² has weights ±1. So the quotient is smooth (C²/U(1) = R³) and **each locus is a charge-1 D6**.
  - Relative to the NK J, the signed weights are (−1, 0, +1).
- Near each locus, d log h / d log r⊥ = **−0.999995**, with base metric g₆ = |K|·g₇ and 8 geodesic directions per vertex. That is the D6 law h ∝ 1/r⊥.

**Symmetry.**
- The residual symmetry is the centralizer of X modulo the circle: dimension **3**, i.e. U(2)/U(1) ≅ SO(3).
- R_c (the φ-preserving right multiplication, which commutes with the circle) **cycles the three loci**: 0 → 2 → 1 → 0.

**IIA match [AN].** The SO(3)-symmetric triple of special Lagrangian planes e^{iθ}R³ (θ = 0, π/3, 2π/3) has the same residual SO(3). Its orbit space S⁵/SO(3) is a disc with the three branes on the boundary, which matches the simplex with branes at its vertices. Its pairwise Kähler angles are all π/3.

**C1 passes.**

## B. Pairwise point = C(CP³)/U(1) [D]

- CP³ = Sp(2)/U(1)Sp(1). Metric −B/12 (deviation 4e-15) and Ric = 5g (deviation 2e-14).
- Circle: X = i·diag(1,1,−1,−1)/2 ∈ sp(2) (exp(2πX) = −1 is central).
- |K|² = 2t(1−t) − s² in orbit-space coordinates (t = |a|², s = |aᵀb|).
- **Two** fixed P¹s, each with weights (0, 0, 1, 1, 1, 1), so charge-1 D6. Near-brane exponent −0.999997. Residual symmetry dimension 3.

**C2 passes.** In IIA language this is a pair of D6-branes meeting at a point: the local model at every pairwise intersection.

## C. The decisive count: what dimension is the M-theory PDE? [P + D]

**Method.** Symmetries of a IIA configuration lie in the similarity group of C³ preserving the SU(3)-structure: su(3) + C³ + dilation (15 generators). The G₂ equations are scale covariant. The stabiliser algebra and its generic orbits give the cohomogeneity, which is the dimension of the reduced circle-invariant PDE [A: the M-theory lift has no more symmetry than the IIA configuration].

**Computed cohomogeneities [D]:**

| configuration | stabiliser | cohomogeneity (PDE dim) |
|---|---|---|
| tuned symmetric triple e^{iθ}R³ | so(3) + dilation | **2** |
| one brane displaced (any direction) | so(2) | **5** |
| generic concurrent triple | dilation | 5 |
| generic non-concurrent (20 random) | 0 | 6 |
| doc 118 toy triple point | dilation | 5 |
| hexagonal toy triple point (below) | so(3) + dilation | 2 |

**Theorem [P].** If three affine SL 3-planes meet pairwise transversally at three distinct points, their continuous symmetry group has dimension ≤ 1, so the reduced PDE has dimension ≥ 5.

*Proof.*
1. A connected symmetry group fixes each of the finitely many intersection points. A similarity fixing two distinct points has scale 1, so the group consists of isometries.
2. Put p₁₂ at 0. The group then lies in SU(3) and fixes u = p₂₃ − p₁₂ and v = p₃₁ − p₁₂.
3. If span_C(u, v) = C², the group fixes a C² pointwise; with det = 1 it is trivial.
4. Otherwise the group lies in the SU(2) acting on (Cu)^⊥ ≅ C². A subgroup of dimension ≥ 2 is all of SU(2), which acts irreducibly on R⁴. An invariant 3-plane direction W meets C² in a subspace of dimension ≥ 1 that is invariant, hence equal to C² (dimension 4 > 3). Contradiction. ∎

**Cost consequence.** The displaced configuration needs a 5D grid:
- 32⁵ ≈ 1.2e9 unknowns (35 fields): about 9 GB of state, about 94 GB with solver work vectors. That is already above one A100 and far too coarse for three cone points plus asymptotics.
- 64⁵ needs about 300 GB of state.

**C4 fails → NO-GO.** Doc 118's 2D/3D estimates were made for a reduction that exists only at the tuned point [E].

## D. The 2D problem that does exist: refinement study [D; IIA weak-coupling model = AN/A]

**Reduced operator.** For the tuned symmetric triple, the weak-coupling harmonic function is V = R⁻¹g(a, b) on the orbit disc, with a = (|x|²−|y|²)/R² and b = 2x·y/R². It was derived symbolically from the R⁶ Laplacian in the invariants (|x|², |y|², x·y) and cross-checked on test functions:

  L g = 4(1−a²) g_aa − 8ab g_ab + 4(1−b²) g_bb − 12a g_a − 12b g_b − 3g.

- It is rotation invariant, elliptic inside the disc (det = 16(1−a²−b²)), and degenerate on the boundary where the branes sit.
- The exact superposition Σₖ 1/(√2 √(1 − nₖ·(a,b))) solves it to 2e-14.

**Solver.** Second-order finite differences with Dirichlet data on the disc of radius 0.85:

| N | unknowns | rel. residual | max error | time |
|---|---|---|---|---|
| 128 | 11 304 | 3e-15 | 2.76e-4 | 0.08 s |
| 256 | 45 524 | 3e-15 | 6.56e-5 | 0.4 s |
| 512 | 182 932 | 6e-15 | 1.60e-5 | 3 s |

Observed orders are **2.06 and 2.03**, and memory stays far below the 4 GB budget. **C5 passes.** This validates the pipeline only. It is not a new M-theory solution: the tuned M-theory solution is the cone, known exactly (part A).

## E. The displaced chiral count, the toy triple points, and asymptotics

**Chiral count [D].**
- In the doc 118 toy: tuned has 3 triple points × 3 = **9**. Moving stack c gives 9 distinct pairwise points and 0 triple points, so 9 × 1 = **9**.
- Locally, each pairwise point is the C(CP³) model of part B (two charge-1 D6s) [AN via Acharya–Witten].
- **C3 passes.** The global displaced solution is exactly the 5D problem of part C, and it is not computed.

**New refinement: the hexagonal Z₃ toy [D].**
- The doc 118 toy's triple points are *not* the symmetric triple. Their pairwise Kähler angles are (0.10, 0.40, 0.50)π, (0.40, 0.69, 0.92)π and (0.50, 0.69, 0.81)π, and the cohomogeneity is 5. If the lift of a triple point is a cone over the flag, it must carry the residual SO(3), so only the symmetric triple can match C(F3)/U(1) [I].
  - A non-symmetric triple would correspond to rate-0, circle-invariant deformations of C(F3). Docs 115–116 show those are obstructed at second order [I].
- On hexagonal tori, the stacks u, R₆₀u, R₁₂₀u with u = ((1,1), (1,0), (1,0)) give:
  - a common SL phase π/6 (mod π);
  - **I = (3, 3, −3)**;
  - **3 triple points, each exactly the SO(3)-symmetric triple** (all Kähler angles π/3, cohomogeneity 2);
  - after displacing one stack, 9 pairwise points.
- So a three-generation, Z₃-symmetric toy whose collision points are precisely of flag-cone type does exist [D]. The orientifold tadpoles are not imposed [A].

**Asymptotics (informational, I1) [D + I].**
- No eigenmode of C(F3) has rate −1 in the scanned irreps: the rate a weak-coupling dipole would need, linear in the displacement a.
- In the displacement sector (U(1)-charge 0, spin 1 of the residual SU(2)), the slowest decaying non-gauge rate is **−7**. It comes from the adjoint γ-modes: the L² partners (λ₋ = −7) of doc 115's eight rate-0 NK modes.
- That sector holds exactly 3 states, matching the 3 relative positions of one brane [AN; real-structure count not checked].
- Heuristic consequence: if a displaced family exists asymptotic to C(F3), it is not C¹ in a at infinity, and enters at order a⁷/r⁷.

## Failures and corrections, honestly

- **[E] Doc 118's compute plan.** The cohomogeneity-2 and -3 estimates do not apply to the displaced configuration, which is cohomogeneity 5.
- **[E] Bugs during this run, fixed before the final results:**
  - The first reduced-operator extraction missed the mixed term (sympy derivative ordering). It was replaced by evaluation on test monomials plus independent checks.
  - The first finite-difference stencil doubled the mixed term, giving O(1) truncation. Fixed.
  - The first evaluation of C1's "Z₃ cycles the loci" check used a wrong test: it reported FAIL even though the data showed the 3-cycle 0→2→1. The *data* were unchanged; only the evaluation logic was fixed, and that test now has its own unit test.
- **[U] Untested.** Nothing here tests whether the displaced global G₂ solution exists. That is a 5D nonlinear problem.

## Best next lead (free)

1. **Analytic deformation count on the box.** Karigiannis–Lotay-type index for circle-invariant conically singular, asymptotically conical (CS/AC) G₂ spaces asymptotic to C(F3) at rate −7, with three CP³ cone points. All needed spectra are in docs 115/118/119. A positive count would be real evidence that the displaced family exists.
2. **Use the hexagonal Z₃ toy** as the IIA starting point from now on: exact symmetric triple points, I = (3, 3, −3).
3. **Paid compute only after (1) is positive.** It would then need a 5D or neural ansatz (doc 118's rough figure: about USD 250–3000, not re-derived here), not the 3D run.
