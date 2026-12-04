# Doc 102: Can the middle point of the G₂-conifold sphere become special?

**Question: Shawn Dykes** (follow-up to doc 101).
- Script: `experiments/doc102/mid102.py`, with output in `results_mid102.json` and `log_mid102.txt`.
- Tests: `tests/test_doc102.py` (5 tests).
- Labels: [D] derived or computed here; [R] literature; [A] assumption; [U] unknown; [AN] analogy; [C] conjecture; [E] failure.
- Main source: Atiyah–Witten, hep-th/0107177, sec. 6. I recomputed its formulas rather than citing them.

## 1. What breaks S₃ → Z₂, and the curve that results

- [D] **Possible breakers.** Y = S³×S³ has Betti numbers (1,0,0,2,0,0,1).
  - **H⁴ = 0, so no G-flux at infinity can break the symmetry.**
  - What remains is quotients and the C-field periods (H³ = Z²).
- [R → D] **The quotient curve.** Dividing one S³ factor by Γ = Z_N gives (AW eq. 6.14) η₂ = η₁^{−N}(η₁−1)^N and η₃ = (1−η₁)^{−N}. I checked:
  - η₁^N η₂ η₃ = (−1)^N (defect 2e-16);
  - the Z₂ map η₁ → 1/η₁ with (η₂, η₃) → (1/η₃, 1/η₂) (defect ≤ 1e-14);
  - the zero/pole table, numerically.
- The classical limits sit at **P₁ = 1, P₂ = ∞ and P₃ = 0** in the η₁ coordinate.
- [D] **Symmetry of the zero/pole data:** 6 symmetries for N = 1 (the full S₃), and **only 2 (Z₂: swap 2↔3) for every N ≥ 2**. So the Z_N quotient is exactly an S₃ → Z₂ breaker.
- [D] **Fixed points of the Z₂:** η₁ = +1 (P₁, a classical limit: **the middle**) and η₁ = −1 (a purely quantum point with η₂ = 2^N and η₃ = 2^{−N}, no classical description [U]).

## 2. What sits at the middle: yes, it becomes genuinely special

- [D] **Fixed-point geometry.** Let Γ act on factor j. In the classical limit X_i = R⁴ × S³:
  - if i = j, the fixed locus is the zero section S³: dim 3, **codim 4**, an A_{N−1} singularity, which gives an **SU(N) gauge group**;
  - if i ≠ j, the action on the base S³ is free (no fixed directions), so X_i is smooth.
- **The gauge group appears at exactly one of the three points.** A quotient that keeps the Z₂ has to act on the factor the Z₂ fixes. That **forces the gauge point to be the Z₂-fixed middle point P₁**.
- **The ends are smooth.** X₂ and X₃ are (S³/Z_N) × R⁴, with b₂ = 0 and H₁ = Z_N: no U(1), only a discrete Z_N.
- [D/R] **Physics at the middle:** 4D N=1 SU(N) super-Yang–Mills.
  - It confines and has a mass gap.
  - It has **N vacua** (Witten index h = N).
  - Going once around P₁ rotates the gluino condensate by 360°/N, i.e. 180°, 120° and 72° for N = 2, 3, 5. The local parameter is u^{1/N}, matching the order-N zero of η₂ at P₁.
- **So the junction is where the non-abelian force and confinement live, while the two mirror ends are smooth geometries.**

## 3. Higgs or chiral matter at the middle? No [D/E]

- **No chiral matter.** Chiral fermions need codim-7 (point) singularities. This family has none (only codim 4), so there are **no chiral fermions** [D].
- **No Higgs field from the modulus.** The deformation of the S³×S³ cone falls off as (r₀/r)³ [R]. Its L² norm grows linearly (9, 99, 999, 9999 for R = 10…10⁴), so it is **not normalisable**.
  - The modulus is therefore a fixed coupling, not a field, and cannot be a Higgs [D].
  - For comparison, the cones over CP³ and SU(3)/U(1)² fall off as (r₀/r)⁴, and their norm converges (→ 1). There the modulus is a dynamical field, but it is a gauge singlet, not a doublet [D/R].
- **No Higgs field from the gauge sector.** With N = 2 the middle carries SU(2), but pure super-Yang–Mills has **no doublet scalar**. The SU(2) confines instead of being Higgsed, which is unlike the weak force [D/E].
- **No bridge between the ends.** The three points are **different theories** (points in a space of couplings), not regions that coexist. No field can bridge X₂ and X₃ the way doc 100's Higgs bridges the L and R sheets [E].
  - Matching doc 100's picture would need both sheets in one geometry. This setup does not provide that; it is an analogy only [AN].

## 4. What a "no true zero" condition forces

- [D/A] **The condensate cannot vanish.** P₁ itself is u = 0: infinite S³/Γ volume, zero coupling, zero condensate.
  - Forbidding that exact point forces u ≠ 0, so ⟨λλ⟩ = Λ³e^{2πik/N} ≠ 0. The theory is always confining.
  - The **phase is quantised** (N choices); the **magnitude is free** (set by the volume).
- [D, given R: AW eq. 6.7] **The C-field periods are quantised.** The fermion anomaly shifts the constraint to Nα₁′ + α₂′ + α₃′ = Nπ.
  - At the middle α₁′ = 0. With the Z₂-symmetric choice α₂′ = α₃′ = a, this gives a ∈ {π/2, 3π/2} for **odd N**, and {0, π} for even N.
  - For odd N the periods are therefore **forced to be nonzero and quantised**: a genuine "no true zero" at the junction.
- **Not forced:** N itself (the quotient order is a choice), any number of generations, mass values, or the Weinberg angle [E].

## 5. Significance

**Not significant as new physics** (pure super-Yang–Mills, no Standard Model content).

The geometric answer to the question is clean and positive:
- once S₃ → Z₂ by a Z_N quotient, the middle point is the **only** place with a non-abelian gauge group;
- it confines, with N vacua and a nonzero condensate;
- for odd N the C-field periods there are forced to ±π/2.

The Higgs and chiral-matter hopes fail in this family:
- the modulus is a non-dynamical coupling;
- there are no doublets and no codim-7 points;
- the three points are alternative theories, not coexisting regions.

**Next step, if pursued [C]:** a family that has *both* a Z₂-fixed middle point and codim-7 singularities. Candidates are quotients of the cones over CP³ or SU(3)/U(1)², which have dynamical moduli and three branches. There, check whether matter localises at the Z₂-fixed branch.
