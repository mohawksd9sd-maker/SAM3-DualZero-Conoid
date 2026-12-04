# Doc 103: G₂ cones with point-like singularities (CP³ and SU(3)/T²)

**Question: Shawn Dykes** (follow-up to docs 101–102).
- Script: `experiments/doc103/cones103.py`, with output in `results_cones103.json` and `log_cones103.txt`.
- Tests: `tests/test_doc103.py` (6 tests).
- Labels: [D] derived or computed here; [R] literature (Atiyah–Witten hep-th/0107177, secs 2.2–2.3, 3.1, 3.7; Acharya–Witten hep-th/0109152); [A] assumption; [U] unknown; [AN] analogy; [C] conjecture; [E] failure.

## 1. Moduli-space structure, recomputed

| Cone on Y | Betti(Y) | Core M | C-field symmetry | Classical limits | Moduli space |
|---|---|---|---|---|---|
| CP³ | 1,0,1,0,1,0,1 | S⁴ (b₂ = 0) | U(1) → nothing | **1** | the Φ-plane: Φ = 0 (U(1) restored) and Φ = ∞ (classical); **two special points, no middle** |
| SU(3)/T² | 1,0,2,0,2,0,1 (χ = 6) | CP² (b₂ = 1) | U(1)² → U(1) | **3** (Weyl S₃) | **three branches meeting at one junction** |
| S³×S³ (docs 101–102) | 1,0,0,2,0,0,1 | S³ | none | 3 | smooth CP¹ (0, 1, ∞), no phase transition |

[D] Notes on the table:
- K = U(1)^{b₂(Y)} is broken to U(1)^{b₂(M)}.
- For SU(3)/T², the unbroken U(1)s are the weights w_i, rotated by 120°, with w₁+w₂+w₃ = 0 (|sum| = 2e-16).
- The mirror τ_i sends w_i → −w_i and w_{i+1} → −w_{i+2}.
- The superpotential W = λΦ₁Φ₂Φ₃ has exactly **three branches (lines) meeting at Φ = 0**. On branch 1 the other two fields pair up with mass |λv|.

**So the SU(3)/T² cone has precisely the three-regions-plus-junction shape.** The junction is the only S₃-fixed point: all U(1)s are restored there, extra massless fields appear, and it is a phase transition. Each mirror τ_i fixes branch i.

## 2. Chiral matter from Z_n quotients

The IIA dual of a Z_n quotient is a set of D6-brane stacks meeting at a point [R]:
- [D] **Cone over CP³:** 2 stacks, U(n)×U(n), one chiral (n, n̄). Its SU(n) cubic anomalies are (+3, −3) for n = 3. It is **anomalous** and survives only because its stacks are non-compact.
- [D] **Cone over SU(3)/T²:** 3 stacks in a ring, U(n)³, with chiral (n,n̄,1) ⊕ (1,n,n̄) ⊕ (n̄,1,n). This is **anomaly-free at a single point**.
- [D] **Three stacks is the minimum** for a chiral, anomaly-free set at one point:
  - a single bifundamental between two stacks is anomalous;
  - a pair of bifundamentals between two stacks is vector-like (not chiral);
  - rings of k ≥ 3 stacks work.
  - This **3 counts stacks** (colour, L, R), not generations.

## 3. n = 3: SU(3)³ trinification, and where the Higgs sits

- [D] **One conical point = one generation** of 27 states, with Tr Q = Tr Q³ = 0.
- [D] **Weinberg angle.** sin²θ_W = Tr T₃L²/Tr Q² = **3/8** at the unification point.
- [D] **The Higgs lives in the bridge.** The field stretched between the L and R stacks, (1, 3̄_L, 3_R), contains SU(2)_L doublets with Y = +1/2 (H_u-like) and Y = −1/2 twice (the lepton doublet and an H_d-like doublet).
  - **So the Higgs quantum numbers sit exactly in the field that bridges the L and R stacks.**
- [D given R] **The mirror fixes that bridge.**
  - τ_i fixes Φ_i, which connects stacks D_{i−1} and D_{i+1}, and swaps those two stacks.
  - Taking D_i = colour, **the mirror that fixes colour fixes the L–R bridge** and swaps quarks with antiquarks.
- [R] **Geometrically**, a vev of the bridge field recombines the L and R branes into one smooth brane of shape S²×R: a literal neck joining the two sheets. The colour brane is untouched.
- [D] **Breaking patterns** (starting from U(3)_L×U(3)_R, dim 18):
  - full vev → diagonal U(3) (dim 9). All 9 quark–antiquark pairs become massive and **chirality is lost** [E];
  - rank-1 vev → U(2)_L×U(2)_R×U(1) (dim 9), a left–right symmetric model, with 6 pairs still massless;
  - reaching the SM needs further vevs [R].

**Verdict on Shawn's picture.**
- This is the first place where doc 100's "two mirror sheets plus a Higgs bridge" has a **concrete, computed counterpart**:
  - the L and R brane stacks are the mirror pair;
  - the field joining them carries the Higgs doublets;
  - that field is fixed by the mirror;
  - its vev is a geometric neck between the sheets.
- The **junction** (origin, all Φ = 0) is a different object: the S₃-symmetric phase-transition point.

## 4. What "no true zero" forces

- [D] **It selects one branch.** Forbidding the junction (all Φ = 0) puts every conical point on a branch, which breaks S₃ → Z₂ spontaneously.
- [D given A] **It forces multiples of 3.**
  - The assumption: a compact G₂ manifold whose global S₃ induces the local Weyl S₃ at its conical points.
  - A point's stabiliser must fix its branch: S₃ and Z₃ do not; Z₂ and the trivial group do.
  - So orbits have size **3 or 6**, and the number of S₃-related conical points (generations) is **3k, minimum 3**.
  - Whether such compact G₂ manifolds exist is [U].
  - The same symmetry makes the copies identical. Their masses then come out degenerate (1+2) unless the symmetry is broken (doc 99) [D].
- [D, matching R: Ma–Mondragón–Zoupanos] **Scale-free running picks exactly 3.** For N=1 SU(3)³, b = 9 − 3n_g:
  - asymptotically free for n_g ≤ 2;
  - a Landau pole for n_g ≥ 4;
  - **exactly zero (one-loop finite, scale-free) only for n_g = 3**.
  - "No running" combined with orbit counting therefore gives exactly 3 generations [C: requires both assumptions].

## 5. Forced numbers versus PDG 2024

- [D] sin²θ_W = 3/8 at M_U, followed by one-loop MSSM running, gives:
  - M_U = 2.0e16 GeV and α_U⁻¹ = 24.3;
  - **α_s(M_Z) = 0.1168** against 0.1180 ± 0.0009 (1.3σ, before two-loop/threshold corrections of ~1–3% [R]);
  - **sin²θ_W(M_Z) = 0.2309** against 0.23122 ± 0.00004 (0.1% off, within the theory error).
- [E] This is the standard SUSY-unification success. It assumes equal stack couplings [A] and is **not specific to G₂**.
- No mass ratio or mixing angle is forced.

## 6. Significance

**Not significant as new physics.** The pieces are known: trinification, Atiyah–Witten / Acharya–Witten geometry, finite SU(3)³.

What is new here is a computed, consistent chain linking Shawn's picture to known physics:
- the SU(3)/T² G₂ cone has the three-regions-plus-junction structure;
- its Z₃ quotient gives one chiral, anomaly-free SU(3)³ generation per point;
- the Higgs sits in the mirror-fixed L–R bridge field, whose vev is a geometric neck;
- "no true zero" plus a global S₃ gives generations in multiples of 3, and scale-free running picks exactly 3.

The weak links are labelled:
- compact G₂ realisations with a global S₃ are unknown [U];
- equal masses unless the symmetry is broken [E];
- the generation count needs two assumptions [A].

**Next test [C]:** construct, or find in the twisted-connected-sum / Joyce G₂ literature, a compact example with three S₃-related cone-over-SU(3)/T² points, and compute its mass-breaking pattern.
