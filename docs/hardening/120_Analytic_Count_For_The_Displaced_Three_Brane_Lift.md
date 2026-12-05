# Doc 120: Analytic deformation count for the displaced three-brane lift

**Originator:** Shawn Dykes: "Continue, also write this up on github please", after doc 119's no-go on the cloud run. No paid or cloud compute was used.

- **Files** (in `experiments/doc120/`):
  - `criteria120.json`: the pre-registered criteria, committed at 0d5950b (00:40 CST) **before** any doc 120 computation;
  - `count120.py`: the count itself, which writes `results120.json` and `log120.txt` (runtime about 18 s).
- **Tests:** `tests/test_doc120.py` (5 tests).
- **Labels:** [P] proven · [D] computed · [R] literature (KL = Karigiannis–Lotay arXiv 1212.6457; text read this session) · [A] assumption · [AN] analogy · [I] heuristic · [U] unknown · [E] correction.

## Question

Can there be a circle-invariant torsion-free G₂ conifold M with the following properties?
- It is asymptotically conical (AC) to C(SU(3)/T²) at rate −7+ε, so the leading displacement term decays like r⁻⁷.
- It has three conical singularities (CS points) modelled on C(CP³).
- It is the M-theory lift of the hexagonal (3, 3, −3) toy's symmetric triple point with one stack displaced (doc 119).

The method is a Karigiannis–Lotay-style count, deformations against obstructions, with no grid.

## Verdict

**Strictly, by the pre-registered rule: INCONCLUSIVE.** The positive test needs P1 and P2, defined in step 4 below. P2 passes; P1 fails.
- The count rests on two ingredients the criteria name as unproven:
  - the **mixed CS/AC extension** of KL (KL treat purely AC or purely CS conifolds);
  - the **IIA topological model** of M.

**Inside that framework the count is clearly negative**, and none of the terms I could not pin down can flip the sign:

| equivariance | requirement any solution must meet | best-case excess at rate −7+ε | best case at any AC rate in (−4, 0) |
|---|---|---|---|
| U(1) (circle-invariant) | 3 (dilation + 2 rotations of the displacement direction) | **−9** | **−1** |
| SO(2)×U(1) | 1 (dilation) | **−3** | +1 (only with the topological term at its upper bound 2) |

In plain words: the family Shawn wanted, asymptotic to the flag cone with the displacement showing at rate −7, has more constraints than parameters, by at least 9 in the circle-invariant count. Even dropping the −7 requirement, the circle-invariant count is short by at least 1.

**Not significant.** No fresh cost estimate is produced, because the verdict is not positive (pre-registered rule). The heuristic reading is that the displaced configuration does not live in the AC regime at all; see step 6.

## 1. Critical rates from first principles [P + D]

**Homogeneous solutions.** A homogeneous 3-form of order λ on a G₂ cone is η = r^λ(r³α + r²dr∧β), with α a 3-form and β a 2-form on the link Σ.
- dη = 0 gives dα = 0 and (λ+3)α = dβ.
- d*η = 0 gives d*β = 0 and (λ+4)β = d*α.
- So for λ ≠ −3, −4: β is a coclosed eigenform with Δβ = μβ, μ = **(λ+3)(λ+4)**, and α = dβ/(λ+3).
- λ = −4 gives β harmonic. λ = −3 gives α harmonic.
- This is KL Prop 6.1 [R], re-derived. The roots are λ± = (−7 ± √(1+4μ))/2, symmetric about −7/2.

**AC end, C(SU(3)/T²).** Going from the reference window (−4, −3) down to −7+ε crosses λ ∈ (−7, −4], i.e. μ ∈ [0, 12):

| mode | μ | rate crossed | real dim | U(1)-inv | SO(2)×U(1)-inv | displacement sector |
|---|---|---|---|---|---|---|
| harmonic 2-forms (b₂ = 2) | 0 | −4 | 2 | 2 | 2 | 0 |
| (1,1), two copies | 10.456 | **−6.772** | 16 | **8** | **4** | 6 |
| (1,1) γ (the NK modes) and trivial | 12 | −7 (endpoint, allowed) | 8+1 | 4+1 | 2+1 | **3** |

**CS ends, C(CP³)** [D]:
- No γ-modes for λ ∈ (−3, 0] (**good**, KL Def 6.12).
- The window holds only (0,1) at −0.725, (2,0) at −0.228 and the scaling mode at 0.
- Killing fields: 10 in total, 4 commuting with the circle, 2 commuting with the 2-torus.

## 2. Real structure of the rate −7 displacement sector [D + P]

- The adjoint (1,1) has a conjugate-linear intertwiner J with J² = +1, so it is a **real** representation.
- J preserves the (charge 0, spin 1) sector, and the fixed real subspace has dimension **3**.
- So the 3 states are 3 real modes forming a real spin-1 (vector) representation of the residual SO(3). This matches the 3 directions a brane can be displaced in [D; the identification is AN].
- **P2 passes.**

## 3. Topology of M from the IIA picture [D under A]

- **The model [A].** M is the circle fibration over R⁶ minus three balls (around the three pairwise points). It degenerates on the brane locus F: three 3-planes, each punctured twice.
- **Inputs:**
  - Thom and Lefschetz duality give b(Y) = (1, 0, 3, 0, 3, 0, 0) for the brane complement Y.
  - The local cup product u_a u_b = ±g comes from the join S⁵ = S² ∗ S² [P].
- **Result.** For any signs the Euler class gives e∪: H²(Y) → H⁴(Y) with determinant 2·s_ab·s_bc·s_ca ≠ 0, so the map is injective. The Gysin sequence and Mayer–Vietoris then give:
  - **b₂(M) = 2**, matching the two U(1)s of the flag cone;
  - **b₃(M) = 0**;
  - for the topological term, **T₀ ≤ dim H³(M, ∂_∞) ≤ 2**, with expected value 0.
- The local model reproduces b₂ = 1 and b₄ = 1 for the CP³ boundary.

## 4. The count [D under A]

**Base count.** At AC rate (−4, −3) with good CS points, the mixed analogue of KL Thm 6.13 [A] gives:

  dim M = T₀ + Σᵢ dim Kill(CP³) (equivariantly).

- **Framings cancel.** The Killing terms are framings, i.e. rotations of how each cone point is identified with its model. Any solution carries them automatically, and they leave the geometry unchanged. So they appear on both sides and cancel.
- **What any solution must carry:**
  - the dilation, always in the moduli (KL Remark 5.37);
  - the 2 rotations of the displacement direction by the residual SO(3) of the asymptotic cone, which a displaced solution breaks to SO(2). Rotating by g gives g*φ, still asymptotic to the cone at the same rate.
- **Constraints from the rate.** Going down to −7+ε subtracts the AC crossings, as in KL Cor 5.35 (index change is per end, KL Thm 4.55): im Υ⁴ ∈ [0, 2] and the 8 (U(1)) or 4 (SO(2)×U(1)) modes at −6.772.
- **Higher rates.** For AC rates in (−3, 0), KL Prop 6.4 adds im Υ³ = 0 (since H³(F3) = 0) and m_Σ(λ) = 0 for λ < 0, so nothing new.

**Excess = T₀ − crossings − required:**
- U(1): at most 2 − 8 − 3 = **−9**.
- SO(2)×U(1): at most 2 − 4 − 1 = **−3**.

**P1 fails.**

## 5. Correction to doc 119 [E]

- Doc 119 called −7 the slowest decaying non-gauge rate in the displacement sector, because it kept only γ-type modes.
- In fact the λ₋ = −6.772 partners of the f-type modes carry **6** displacement-sector states and decay *more slowly* than −7. KL's AC count treats them as genuine critical rates for ν ∈ (−7, −4).
- They are not removed by the gauge argument that applies to their λ₊ = −0.228 partners. Requiring −7 decay forbids them, which is part of why the count at −7+ε is so negative.

## 6. What it means and what could change it

**Reading [I].**
- In flat-space IIA, D6-branes lift to geometries whose M-circle stays **finite** at infinity: asymptotically locally conical (ALC), like Taub-NUT. Being AC to C(F3) is the infinite-coupling limit.
- A negative AC count fits the displacement being a finite-coupling (ALC) phenomenon. It also fits docs 115–116: the flag cone is rigid.

**What could flip it:**
1. A proof that the mixed CS/AC deformation theory differs from the per-end bookkeeping by more than the margins: 9 (U(1)), 3 (SO(2)×U(1)). Only global constant terms such as KL's "+1" and "n−1" can differ, and those are of size ≤ n = 3. So the SO(2)×U(1) margin is the fragile one.
2. A failure of the IIA topological model. T₀ would need to be ≥ 5 (SO(2)×U(1)) or ≥ 11 (U(1)).

## Best next lead (free)

The same count in the **ALC** setting (Foscolo–Haskins–Nordström-type circle-invariant G₂ with a finite circle at infinity) with three good CP³ points. It would use the same CP³ spectra plus the ALC asymptotic model. This is analytic, free and fits the box.
