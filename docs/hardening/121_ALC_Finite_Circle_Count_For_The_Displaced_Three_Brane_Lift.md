# Doc 121: Finite-circle (ALC) count for the displaced three-brane lift

**Originator:** Shawn Dykes. He approved the doc 120 next lead (t1408u: "And we're working on the finite circle count now, is that correct?"). No paid or cloud compute was used.

- **Files** (in `experiments/doc121/`):
  - `criteria121.json`: the pre-registered criteria, committed at 89cdaf9 **before** any doc 121 script was written or run;
  - `count121.py`: the count itself, which writes `results121.json` and `log121.txt` (runtime about 18 s).
- **Tests:** `tests/test_doc121.py` (5 tests).
- **Labels:** [P] proven · [D] computed · [R] literature, read this session · [A] assumption or extension · [AN] analogy · [I] heuristic · [U] unknown.
- **Literature:**
  - FHN17 = Foscolo–Haskins–Nordström, arXiv 1709.04904 (Duke 2021);
  - FHN26 = Foscolo–Haskins–Nordström, *Complete noncompact G₂-manifolds with ALC asymptotics*, arXiv 2604.14704 (April 2026);
  - KL = Karigiannis–Lotay, arXiv 1212.6457.

## Question

Doc 120 found the cone-at-infinity (AC) version over-determined. This doc asks the same question with a **finite** M-theory circle at infinity (ALC).

Is there a circle-invariant G₂ family with the following properties?
- It is ALC at infinity.
- It has three conical singularities modelled on C(CP³).
- It is the lift of the symmetric triple point of the hexagonal (3, 3, −3) toy with one brane stack displaced.

## Verdict

**Pre-registered outcome: POSITIVE-CONDITIONAL.** All three tests pass (P1, P2 and P3, defined in the criteria file).

| | U(1) (circle-invariant) | SO(2)×U(1) |
|---|---|---|
| ALC-end modes in the FHN rate window (−3, −1) | 9 | 3 |
| topological term T₀ (doc 120) | 0 expected, ≤ 2 | 0 expected, ≤ 2 |
| required (automatic for any solution) | 8 = 6 translations + 2 rotations | 2 translations |
| **excess** | **+1** (up to +3) | **+1** (up to +3) |
| doc 120 AC excess at rate −7, for comparison | −9 | −3 |

- **What the +1 is.** It is the displacement relative to the circle size, |a|/ℓ: one genuine free parameter beyond everything that is automatic. Adding ℓ as a parameter and dilation as a requirement leaves the excess unchanged.
- **Strict doc 120 reading: INCONCLUSIVE.** That rule counts only proven inputs. No theorem covers an ALC end whose circle collapses along branes that run off to infinity (details below).
- **Not significant.** The count agrees with what the IIA brane picture leads one to expect, since BPS D6-branes have position moduli. It is conditional and leading-order, and it proves no existence.
- **Cost estimate.** A positive outcome triggers the pre-registered conditional cost estimate (final section). I still recommend one more free step first.

## 1. The IIA local model [D; IIA identification is AN, as in doc 119]

**The planes.**
- C³ = R³ ⊗ C carries three planes L_k = e^{iθ_k}R³ with θ = 0, π/3, 2π/3. This is the symmetric triple point of the hexagonal toy (doc 119, all Kähler angles π/3).
- **Checks** (all D):
  - each plane is Lagrangian (max |ω| = 3·10⁻¹⁷);
  - all three have the same special Lagrangian phase (Ω = 1 on each oriented plane);
  - each pair is transverse with principal angles (π/3, π/3, π/3), so the oriented angles sum to π: the supersymmetric, Lawlor-type pair;
  - each pair is the two-D6 configuration that doc 119 identified with C(CP³).
- Residual symmetry: SO(3) on the R³ factor, Z₃ (z → e^{2πi/3}z permutes the planes), and the M-circle.

**Brane translations [D].**
- Each plane can be translated along its 3 normal directions, giving **9** parameters.
- Translations of the whole of R⁶ act on these through a rank-**6** map.
- The **3** relative directions are n_k = i e^{iφ_k} a with a ∈ R³ (φ = 0, 4π/3, 2π/3).
- They form a **real spin-1** representation of SO(3) (Casimir eigenvalues 2, 2, 2) and are **Z₃-invariant** (Z₃ acts on them as the identity).
- This matches doc 120 P2 representation for representation: 3 real states, spin 1 [AN].
- Moving only one stack, as in doc 119, is the same displacement up to an overall translation.

**Displaced geometry [D].**
- For a ≠ 0 the triple point splits into **three distinct pairwise points** at the corners of an **equilateral triangle** in the complex line a ⊗ C (side 2|a|/√3).
- No point lies on all three planes (residual 0.577|a|).
- So the displaced configuration has exactly three C(CP³) points and keeps SO(2)×Z₃×U(1) symmetry.

**SO(2)-invariant part [D].** Fixing the displacement axis leaves 3 invariant brane translations and 2 invariant global translations, so **1** relative parameter.

## 2. The ALC end and its asymptotic spectrum

**Leading-order picture [AN/I, standard].**
- At finite coupling the M-circle has length ℓ at infinity.
- Far out, the geometry is a circle fibration over flat R⁶ governed by a harmonic function h = 1 + Σ q/ρ_k (ρ_k = distance to plane k).
- Near each brane ray it is locally R³ × Taub-NUT, where the circle collapses.

**Circle-invariant asymptotic modes:**

| sector | ALC rate | U(1) | SO(2)×U(1) | meaning |
|---|---|---|---|---|
| bounded harmonic h | 0 | 1 | 1 | the circle length ℓ |
| brane modes: ψ harmonic of degree 1 on each plane | **−2** | **9** | **3** | translations |
| brane modes, degree 2 | −1 | 15 | 3 | rotations inside SU(3)/SO(3) (change the asymptotic planes) |
| brane modes, degree m ≥ 3 | m − 3 ≥ 0 | 3(2m+1) | 3 | growing |
| decaying h with no new sources | < 0 | 0 | 0 | none (Liouville; bounded harmonic functions extend across codimension 3) [P] |
| decaying Ricci-flat deformations of flat C³ | < 0 | 0 | 0 | none (Bishop–Gromov rigidity) [P] |
| flat connections on C³ minus the planes | — | 0 | 0 | none (the complement is simply connected) [P] |

- Brane deformations are special Lagrangian (McLean), i.e. dψ with ψ harmonic on the plane. Harmonic polynomial dimensions 1, 3, 5, 7, 9 and one SO(2)-invariant per degree were computed by linear algebra [D].
- **Rates checked numerically [D].** A log-log fit of δh along a generic ray far from the planes gives slopes **−2.0000** (translation) and **−1.0000** (rotation).
- **The window.** FHN26 Theorem D works at rates ν ∈ (−3, −1). Only the translations fall inside it.
  - The circle size (rate 0) and the brane rotations (rate −1) change the asymptotic model. They are not deformations at fixed asymptotics.
  - So the window modes are 9 (U(1)) and 3 (SO(2)×U(1)).

## 3. The cone points [D]

These use the doc 118 spectral engine, extended to μ ≤ 36. The relation μ = (λ+3)(λ+4) is from doc 120.

- **C(CP³) is good.** No γ-modes for λ ∈ (−3, 0], so KL Theorem 6.13 applies locally.
  - Framings: 4 per point in the U(1) count. They cancel as in doc 120.
  - KL's n−1 = 2 conical obstructions are **ineffective**. KL's proof uses only behaviour at the ends plus Lemma 4.75. Extending it to an ALC end is [A].
- **C(F3) is not good**, because of the NK modes at λ = 0. This is why the *undisplaced* triple point stays rigid (docs 115–116).
- **Seeds for switching on a finite circle.** Both cones have homogeneous closed and coclosed 3-forms of positive order that are invariant under the configuration symmetry, i.e. the 4-dimensional centralizer of the M-circle:

  | cone | lowest found | at λ = 1 (μ = 20) | at λ = 2 (μ = 30) |
  |---|---|---|---|
  | F3 | μ = 18, λ = 0.772 | yes | yes |
  | CP³ | μ = 16.753, λ = 0.623 | yes | yes |

  - So **P3 passes**.
  - The IIA heuristic predicted a finite-circle rate of λ = 2, because the base distance scales like the square of the cone radius [I]. Invariant modes exist exactly there on both cones, but lower invariant modes exist too, so the prediction is consistent rather than confirmed.
  - The "lowest found" values cover only the irreps scanned (listed in `results121.json`).
- **Comparison [R].** FHN26 Example 10.5, the only known conically singular ALC G₂ space (with a C(S³×S³) point), has cone rate (√145 − 7)/2 ≈ 2.52, which is a λ₊ value of the same kind.

## 4. The count

- **Inputs.** Geometric moduli at fixed ℓ = (ALC window modes) + T₀. Framings and the ineffective KL obstructions do not change this.
- **Required.** Global translations of the base (6, or 2 SO(2)-invariant), which are asymptotically isometries of the ALC end, plus the 2 SO(3)/SO(2) rotations in the U(1) count.
- **Topology [D under A].** M has the same topology as in doc 120: b₂ = 2, b₃ = 0, T₀ ∈ [0, 2].
- **Result.** Excess = T₀ + 1 ≥ **+1** in both counts. **P1 passes.**

**Why ALC differs from AC [I].**
- At finite coupling the base translations become asymptotic symmetries of the end. Brane translations then decay at rate −2, inside the window.
- At infinite coupling (AC, doc 120) there is no such regime. The displacement has to show up through the cone's own spectrum, and the count is over-determined.
- **AC limit.** As ℓ → ∞ at fixed |a|, the free parameter |a|/ℓ → 0. The family runs into the undisplaced, non-good C(F3) point. This fits doc 120's negative count.
- **Range of validity.** The family is expected only for |a|/ℓ above some threshold, where the cone points are well separated compared with the circle [I].

## 5. Where FHN applies and where this extends it

| ingredient | covered by | status here |
|---|---|---|
| ALC moduli = closed, coclosed 3-forms of rate ν ∈ (−3, −1) | FHN26 Theorem D, for principal or Seifert circle-bundle ends (Definition 1.3, §4.5) | **extended [A]**: our circle *collapses* along the brane rays out to infinity, which those ends do not allow |
| collapsed ALC moduli ↔ base data with c₁ ∪ [ω] = 0 | FHN26 Theorem E, FHN17 Theorem 1.1: principal bundles over smooth AC Calabi–Yau 3-folds | **extended [A]**: base data enlarged by the special Lagrangian brane locus; c₁ ∪ [ω] = 0 holds trivially ([ω] = 0 on R⁶) [P] |
| Fredholm and Hodge theory with conical points plus an ALC end | FHN26 §10 (stated there **without proof**) | used for the structure of the count [A] |
| CS deformation theory, good singularities, ineffective n−1 | KL Theorem 6.13 (purely CS) | extended to CS plus ALC [A] |
| existence of the lift near the collapsed limit with conical cores | none (FHN17 has no singular fibres; only one CS ALC example is known, FHN26 Example 10.5) | **open [U]** |

## Caveats

1. **The count is not a construction.** A positive excess only says the family is not over-determined.
2. **Everything above rests on an unproven extension.** It is an analogue of FHN Theorems D/E for ALC ends whose circle collapses along special Lagrangian branes reaching infinity, with C(CP³) cores.
3. **The margin is +1.** If KL's two CS obstructions were *effective* in the CS-ALC setting, the sign would flip (+1 − 2 = −1). KL's proof that they are ineffective is local to the ends and should carry over, but that is not proven.
4. **Leading order only.** Higher adiabatic orders (ℓ/|a|) could in principle obstruct. No obstruction appears at leading order.
5. **The topology rests on the IIA model** (doc 120).
6. **Partial irrep scan.** The cone-spectrum scan covers the irreps listed. The "lowest" rates are the lowest found, not the lowest proven.

## Conditional cost estimate for the paid next step (pre-registered rule: POSITIVE-CONDITIONAL)

**Target.** Numerically construct the SO(2)×Z₃×U(1)-invariant ALC lift in the adiabatic regime. This is a 5D elliptic system for the circle-invariant G₂ data (doc 119: the displaced problem is 5D):
- 28 fields;
- Newton–Krylov solver with about 40 vectors;
- Z₃ fundamental domain.

**Prices:** H100 at $3.57–$4.69 per GPU-hour on demand (gpueconomy.com median for H100 SXM; Lambda $4.69, RunPod Secure $4.39; read 2026-12-05).

| stage | grid | memory | GPUs | wall time | cost |
|---|---|---|---|---|---|
| 1, feasibility | 32⁵/3 ≈ 1.1·10⁷ points | ≈ 125 GB | 8 H100 | 10–30 h | ≈ $290–$1,130 |
| 2, resolution check | 48⁵/3 ≈ 8.5·10⁷ points | ≈ 950 GB | 16 H100 | 48–96 h | ≈ $2,740–$7,200 |
| **total** | | | | | **≈ $3,000–$8,300** |

This is an order-of-magnitude estimate with a factor of about 3 uncertainty, and it is conditional on the extension above.

**Recommended free step first.** Solve the first adiabatic correction (order ℓ/|a|) on the box. It is a linear elliptic problem on flat R⁶ with explicit sources, and it tests for an obstruction at the first order beyond this count. Spend money only if that also comes out clean.

---

## Addendum (doc 148, add-only): the far-region assumption checked

Doc 148 tested caveat 2 above.
- **Literature:** no theorem covering circle actions whose fixed set reaches infinity was found in the sources searched. FHN17 defers even compact fixed sets to "a future paper".
- **Rates:** the brane translations decay at rate −2 **away from** the branes, as found here. **Along** each brane they do not decay (rate 0); what remains after removing that brane's rigid shift decays at rate −3. So the window count above holds only in a two-weight (quasi-fibred-boundary-type) framework, which is not yet a theorem for G₂.
- **Compact branes:** a compact-brane variant with net D6 charge does not reproduce the +1 within the tested framework.
- **Status of this doc:** unchanged (POSITIVE-CONDITIONAL), with the assumption stated more precisely in doc 148 §5.
