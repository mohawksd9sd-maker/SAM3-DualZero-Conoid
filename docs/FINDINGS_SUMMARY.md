# SAM-3 / three-cone project: complete summary of tests and findings

**Originator: Shawn Lee Dykes.** No company affiliation.
**Last updated:** 5 December 2026 (America/Chicago). Some items below are still in progress. They are marked as such, and this page will be updated when they finish.
**Update, 6 December 2026 (America/Chicago):** docs 151–162 and the finished level 5 of the three-brane test are added in [section 7](#7-update-of-6-december-2026-docs-151162-and-three-brane-level-5) at the end of this page. Where section 7 differs from an earlier status line above (for example "in progress", "queued" or "paused"), section 7 is newer.

This page gathers every test and finding in one readable place. It adds nothing new and changes no result. Each verdict is copied from its own doc, and each doc remains the authority on its own result. The running status page, with more detail, is [`THREE_CONE_SHAPE_STATUS.md`](THREE_CONE_SHAPE_STATUS.md). If this summary and a doc ever disagree, the doc wins.

**Bottom line, in one sentence:** *not constructed, not disproven.* No compact G₂ space with Shawn's three cones has been built here or anywhere else. Many pieces of it have been tested carefully, and nothing found so far rules it out. **No result on this page is called significant**, because no doc's verdict supports that word.

---

## 1. Plain-language overview

### The idea
Shawn's picture has **three zeros**: a "plus zero" (+0), a "minus zero" (−0), and a central point where zero meets infinity (**0∼∞**). The +0 and −0 are mirror images of each other, and the central point joins them.

In geometry, that picture becomes a seven-dimensional shape with **three special points, each shaped like the tip of a cone**, related to each other by a three-fold symmetry. In the language of string/M-theory, the meeting point is a place where sheets called branes cross:
- Near a crossing of **two** branes, the space looks like the Atiyah–Witten cone over CP³ (written C(CP³)). Here the two branes play the roles of +0 and −0, and the place where they meet plays the role of 0∼∞ (made exact in doc 140).
- Near a crossing of **three** branes, the space looks like the cone over the "flag manifold" SU(3)/T². That is the three-cone version Shawn ultimately wants.

### Why it would matter
M-theory, the leading candidate for a single theory that includes gravity, uses seven-dimensional shapes with a special property called **G₂ holonomy** to turn its eleven dimensions into the four we see. Acharya and Witten showed that cone-shaped points in such a space can carry **chiral matter**, the kind of matter the Standard Model is made of. A compact G₂ space with three such cones would be a natural geometric home for "three of something", for example three generations of particles.

The catch: **nobody has ever built a compact G₂ space with isolated cone points of any kind.** The literature notes this (Lotay; Sá Earp–Stein 2025), and doc 111 confirms that standard constructions can't produce one. So even partial progress has to be judged carefully.

### What has been shown, honestly
- **Right at the tip of the two-brane cone, one particular way of bending (the "rate-1 squashing mode") keeps working at every level checked, from level 2 through level 5.** At level 4 it needs one small extra "log" term, at exactly the spot a formula predicted, and nothing new at level 5 (docs 137c–137f).
- **An argument that it keeps working at *every* level is proven, conditional on one hypothesis (H).** H has been checked numerically in every case built so far, but it is not proven in general (doc 146).
- **The actual three-brane (three-cone) tip passes levels 2–4** with its one symmetric bending mode, with no log terms needed (doc 145). Level 5 is in progress.
- **Many side questions have been settled within their tested frameworks.** Each closed off one route or confirmed one detail (docs 138–150).

### What has *not* been shown
- **These checks are local:** they look only at a tiny neighbourhood of the tip, as a formal series. They don't show that a full, finite-size shape exists. That needs a global solve, and the only one attempted so far, a cheap free trial (doc 143), ran out of resolution.
- **Nothing forces a specific number yet.** The "fourth point" that could lock a free ratio has not been found within any framework tested (docs 125–135, 144). The light-first (twistor) picture fits the three zeros exactly but fixes no number (docs 96, 123, 140).
- **The earlier particle-physics programme (docs 1–95)** did not derive the Standard Model's numbers from the conoid geometry (see [`../BOTTOM_LINE.md`](../BOTTOM_LINE.md)).

---

## 2. Headline results table: the three-cone / G₂ line (docs 136–150)

Verdict labels are the exact labels registered in each doc. "Within the framework" means exactly that: a negative is "not found within the tested framework", never a proof that something can't exist.

| Doc | Question | Verdict (registered label) | What it means in plain words | Key limits | Link |
|---|---|---|---|---|---|
| **136** Backreacted two-brane crossing, conical limit | Is the fully backreacted two-brane crossing known exactly? | CONICAL_LIMIT_EXACT_ALC_OPEN | Yes, in the cone limit: it is the Atiyah–Witten cone C(CP³), and its smoothing is the recombined brane. Our earlier probe branches match it. | The finite-circle (ALC) version is not built. This is a known solution, newly matched. | [136](hardening/136_Backreacted_Two_Brane_Crossing_Conical_Limit.md) |
| **137** E1 proper, finite circle | Can the crossing with a finite M-theory circle be reduced to something simple? | E1_STRUCTURE_MAPPED_NOT_DECIDED | No simple (ODE) reduction exists: the best symmetry leaves a 3-variable problem. An expansion around the cone was set up. | Not decided. Full solve costed at about $20–150 per attempt and not run. | [137](hardening/137_E1_Proper_ALC_Two_Brane_Crossing.md) |
| **137b** Rate-2 deformations | Does the cone have a genuine rate-2 deformation with the circle symmetry? | NO_GENUINE_RATE2 | No: every rate-2 deformation is pure gauge (a change of coordinates). This corrected doc 137. It identified the allowed tip modes, the lowest being one free coefficient at rate 1. | Later docs found that some modes listed here are not torsion-free (rates 2.6235 and 3 in doc 143; the rate-5 (6,0) mode in doc 146). | [137b](hardening/137b_Rate2_Deformations_Of_The_AW_Cone.md) |
| **137c** Level 2 | Does the rate-1 squashing mode survive at second order? | SURVIVES_SECOND_ORDER | Yes. A correction exists in all four sectors the source reaches, with no log terms. Controls show the test has teeth. | Local formal expansion at the tip only. (Its finite-difference Hessian was later found to limit precision; see 137e.) | [137c](hardening/137c_Second_Order_Survival_Of_The_Tip_Modes.md) |
| **137d** Level 3 | Does it survive at third order, at the rate-3 resonance? | SURVIVES_THIRD_ORDER | Yes. The resonant obstruction coefficient is zero to round-off (about 7e-15 against a source of norm 0.18), with no logs. | Third order only, only the rate-1 mode switched on, local only. | [137d](hardening/137d_Third_Order_Survival_Of_The_Tip_Mode.md) |
| **137e** Level 4 | Does it survive at fourth order, at the predicted rate-4 resonance? | SURVIVES_WITH_LOG_4 (by the literal pre-registered rule: UNDETERMINED) | Yes, with one extra term: a pure r⁴ is blocked, but r⁴(A + B·log r) solves it (1.1e-14). The log appears exactly at the predicted (4,0) resonance. | **Disclosed deviation:** reproduction of doc 137c's numbers reached 5e-9, missing the 1e-10 target, because 137c used a finite-difference Hessian. With exact derivatives the match is 2e-14. | [137e](hardening/137e_Fourth_Order_Survival_Of_The_Tip_Mode.md) |
| **137f** Level 5 | Does it survive at fifth order, allowing log terms? | SURVIVES_ORDER_5 | Yes. All 12 reached sectors are solvable with the same single log power (residuals ≤ 4.3e-12), and both methods agree. All 9 pre-registered checks pass. | Local formal expansion, log-polynomial ansatz, rate-1 mode only. | [137f](hardening/137f_Fifth_Order_Survival_Of_The_Tip_Mode.md) |
| **138** Dynamical selection of the coincidence slice | Does anything dynamical pick the special T0 = T1 slice? | SELECTION_NOT_FOUND_WITHIN_TESTED_FRAMEWORKS | Five frameworks were tested (flux, gluino condensate, racetrack, corrected Kähler, uplift). None selects it, and the potential pushes away from it. | The census found no interior vacua in 240 starts, so it was uninformative (redone in 138b). | [138](hardening/138_Dynamical_Selection_Of_The_Coincidence_Slice.md) |
| **138b** Duality search and vacuum census (door two) | Does a duality swap T0 and T1, or does a powered census land on the slice? | NOT_FOUND_WITHIN_TESTED_FRAMEWORKS | 96 of 645,120 signed permutations preserve the volume, and 0 of them send T0 to T1. The census found 34 vacua, 0 within 0.05 of the slice (nearest 0.076), and 32 of 34 at the mirror point. | Untwisted linear dualities only. Twisted-sector moduli, non-linear U-dualities, other dual frames and non-geometric fluxes are untested. | [138b](hardening/138b_Duality_Search_And_Vacuum_Census.md) |
| **139** | (Reserved: the smooth, resolved G₂, "door three".) | — | Not yet run. | — | — |
| **140** Light-first and infinitesimals (door four) | Does Shawn's light-first (twistor) picture, or a hyperreal "infinitely small numbers" reading, single out the mode or fix a number? | (a), (b) NOT_FOUND_WITHIN_FRAMEWORK; (c) CLEAN_RESTATEMENT | **Exact fit:** the two branes sit at the poles (Σ = ±1, i.e. +0 and −0) of each light-ray sphere, and the junction (0∼∞) is the equator. Swapping branes is exactly swapping +0 and −0. But the rate-1 mode is only 2/7 a "squash", and no size, sign or fourth point is fixed. The hyperreal reading reproduces the forced log coefficient exactly but predicts nothing new. | Identifying doc 96's twistor norm with this one is a stated assumption. A metric-only version on the three points alone was not separately tested. | [140](hardening/140_Light_First_And_Infinitesimals_On_The_Cone.md) |
| **141** Literature search | Has this rate-1 mode, unobstructed through third order and used at a brane crossing, been studied before? | Ingredients known; exact combination not found in the sources searched | The building blocks are standard. The specific combination was not found on arXiv, INSPIRE, Semantic Scholar, Google Scholar or in the papers read. | A report on sources actually searched, not proof that nothing exists anywhere. | [141](hardening/141_Literature_Search.md) |
| **142** Symmetric cousin | Is the mode inside a simpler, more symmetric (ODE) sector? | NOT_IN_INVARIANT_SECTOR | No: it sits in a 14-dimensional irrep (Casimir 20), with exactly U(2) symmetry. The honest reduced problem has three variables, not one. | Within this framework. Controls reproduce Bryant–Salamon to 1e-12. | [142](hardening/142_Cohomogeneity_One_Symmetric_Cousin.md) |
| **143** U(2) three-variable trial solve | Does a cheap, free, low-resolution march away from the cone show where the shape goes? | UNDETERMINED (pre-registered) and RESOLUTION_LIMITED | Up to t ≈ 0.5 the two resolutions agree to ≤ 1% and match the formal series. Beyond that, the runs break down in a resolution-dependent way. No ending (settling, ALC end, or singularity) is reached. | Evidence only. A Bryant–Salamon control failed at one setting. The real solve needs a boundary-value method on rented compute ($20–150), only with approval. | [143](hardening/143_U2_Cohomogeneity_Three_Trial_Continuation.md) |
| **144** Fourth point, by symmetry | Which brane positions can *any* symmetric potential pin? | NOT_FOUND_WITHIN_FRAMEWORK (F144) | Only the mirror point x = +1 is pinned by symmetry, which explains why earlier docs all landed there. The half-period x = −1 is symmetric only with tuned flux. | Non-symmetric pinning, U-dualities and non-geometric symmetries were not covered. | [144](hardening/144_Fourth_Point_Symmetric_Criticality.md) |
| **145** Three-brane analogue (flag cone) | Does the actual three-cone tip have a symmetric bending mode that survives order by order? | SURVIVES_ORDER_4 | Yes. Exactly one symmetric mode exists, at rate (−7+√129)/2 ≈ 2.179. It survives orders 2, 3 and 4 with pure powers (no logs), two ways. The same code catches Foscolo's known obstruction (control). | Local only. **Order 5 is in progress, currently paused** to give the small tests priority; no result yet. The finite-circle version is paid and not run. | [145](hardening/145_Three_Brane_Analogue_Flag_Cone_Tip_Modes.md) |
| **146** All levels | Can survival be shown at every order, not one at a time? | PROVEN_CONDITIONAL_ON_H | Proven: every order works **if** hypothesis H holds (no extra compatibility conditions). H holds in all 21 sectors built (rates 1–12), which re-derives levels 2–5. | H is not proven in general. Formal expansion only (no convergence). **Not pre-registered (extra scan):** the observed root formula (λ+3)(λ+4) = Casimir, which predicts the next resonance at **order 13** if it holds beyond the 21 sectors (not verified). | [146](hardening/146_All_Levels_Argument_For_The_Tip_Mode.md) |
| **147** S-duality dropped | With Dorey's constant C left free, is there a tuned "double zero" or a non-supersymmetric minimum? | (a) DOUBLE_ZERO_CONSTANT_C_ONLY_OUTSIDE_VALIDITY, tag TWO_PARAMETER_TUNING_ALWAYS_POSSIBLE; (b) NO_NONSUSY_CRITICAL_POINT_IN_FRAMEWORK | One double zero exists, but only at strong coupling (Im T0 = 0.372, g² ≈ 34), outside where the framework can be trusted. None was found in the trustworthy range. With two free numbers it can be tuned anywhere (a tuning, not a selection). There are no non-supersymmetric resting points (proven within the framework, and 384 searches agree). | Needs physics beyond this supergravity to test the strong-coupling point. Im T0 < 0.25 was not searched. | [147](hardening/147_S_Duality_Dropped_Free_Constant_And_Non_SUSY_Minima.md) |
| **148** Far-region assumption | Is the unproven far-out step behind docs 121–122 (the "+1") already a theorem, and do its steps hold? | SHARPENED_CONDITIONAL (sub-results: STEPS_HOLD_ONLY_WITH_MULTI_WEIGHT; NOT_REPRODUCED_WITHIN_TESTED_FRAMEWORK) | No covering theorem was found. The steps hold only in a two-weight sense: decay rate −2 off the branes and rate 0 along them (−3 after removing the rigid shift). Compact branes don't reproduce the +1. Docs 121–122 keep their conditional status. | Needs a G₂ theory of the "quasi-fibred boundary" type, which doesn't exist yet. Some numerical checks were adjusted after the first runs, all disclosed in the doc. | [148](hardening/148_Far_Region_Assumption_Branes_Reaching_Infinity.md) |
| **149** Unequal sizes, Z₃ broken | Without the three-fold symmetry, can the three cones have unequal sizes? | NOT_FOUND_WITHIN_F149 (doc 114's toy); UNEQUAL_SIZES_FOUND_WITHIN_F149 (loosened toys) | In doc 114's own toy the flux balance alone forces equal sizes, checked on all 46,656 configurations two ways. Unequal sizes appear only with a reversed arm, four or more cones, or a flux-carrying core. | Whether any real compact model has those loosened features is untested. | [149](hardening/149_Unequal_Sizes_With_The_Z3_Broken.md) |
| **150** Lower-symmetry classes | Could a multi-cone G₂ space hide in a less symmetric class than doc 113 searched? | CONTINUOUS_CLASSES_EMPTY_PROVEN_CONDITIONAL_ON_A1; DISCRETE_CLASSES_PARKED_HEAVY | A compact torsion-free G₂ space with even one cone point can't have any continuous symmetry (Bochner argument), given one stated assumption at the tip. Finite-symmetry classes need a full 7D computation (about 75 GB per copy). | Conditional on assumption A1. Finite classes are parked as heavy (rented memory, needs approval). | [150](hardening/150_Lower_Symmetry_Classes_For_Multi_Cone_G2.md) |

No row above is called significant in its own doc.

### The tip-survival chain at a glance (two-brane cone C(CP³), rate-1 squashing mode)

| Level (order) | Result | Extra terms needed | Doc |
|---|---|---|---|
| 1 | Genuine first-order torsion-free deformation | — | 137b, 137c |
| 2 | Survives | none | 137c |
| 3 | Survives (resonant coefficient ≈ 7e-15) | none | 137d |
| 4 | Survives at the predicted (4,0) resonance | one r⁴ log r term | 137e |
| 5 | Survives | the same single log power, nothing new | 137f |
| all | Proven if H holds; H verified in all 21 built sectors | at most floor(k/4) log powers | 146 |
| 13 | Next resonance *predicted* by the non-pre-registered formula (λ+3)(λ+4) = Casimir | to be tested | 146 (open door) |

Three-brane flag cone, symmetric mode at rate ≈ 2.179: levels 2, 3 and 4 survive with no logs (doc 145). Level 5 is in progress (paused).

---

## 3. Earlier docs (1–135), grouped by theme

One line per theme. Full details are in each doc and in [`../BOTTOM_LINE.md`](../BOTTOM_LINE.md), [`../PUBLIC_STATUS_SUMMARY.md`](../PUBLIC_STATUS_SUMMARY.md) and [`../STATUS_CLAIMS_AND_RESIDUALS.md`](../STATUS_CLAIMS_AND_RESIDUALS.md) (the single source of truth for the core).

| Theme | Docs | Finding in plain words |
|---|---|---|
| **Locked conoid geometry (the core)** | hardening 1–46; math notes | Proved on the locked conoid: the metric f = √(u² + 4ℓ₀² cos²(2v)), an exact C₄ symmetry, C₀ = 2π ln 2, exact E₀(m) formula, and APS index **0** (not 3). The tip is a geodesic boundary with four nodes, not a cone ([44](hardening/44_E0_Exact_APS_Index_Unification_Attempts.md), [46](hardening/46_Singular_Tip_Analysis.md)). |
| **Dual-Zero as a definition** | 18, 51–54 | Dual-Zero is kept as a definition and as exact residual arithmetic. It doesn't select flux or moduli, and re-running the old numbers found no hidden derivation ([18](hardening/18_DualZero_Definition_Lock.md), [52](hardening/52_DualZero_Axiom_Selection_Test.md), [54](hardening/54_DualZero_Rerun_of_All_Models.md)). |
| **Unification attempts and the missing principle** | 44–50, 55–64 | Derivation attempts failed for the quantities that would make a model. Pati–Salam meets at two loops, but as a consistency check with zero free parameters. Simple spectral top and Higgs relations miss (about 186 and 168 GeV, docs 55–58). The flux "3" is put in by hand ([45](hardening/45_Almost_Commutative_CCM_Product.md), [47](hardening/47_Alternative_Geometries_Exploratory.md)–[49](hardening/49_Missing_Principle_Survey.md), [55](hardening/55_Two_Loop_Unification.md), [58](hardening/58_Higgs_and_Mass_Relations.md)). |
| **Top/Higgs routes and supersymmetric extensions** | 65–95 | Under stated assumptions (SUSY, universal soft terms, μ > 0), doc 75 gets M_t ≈ 171.3–171.7 and M_h ≈ 125.0–127.2 GeV, both within about 1σ. **This is conditional and not a derivation of Standard Model masses.** Follow-ups (76–95) on the stau, gravitino and BBN are calculation notes, each "not significant" ([75](hardening/75_Higgs_Zero_Dial_Routes.md)). |
| **Shawn's physical intuitions tested against data** | 71, 74, 78, 79, 91, 97 | Time-as-a-medium, sound/chirp ideas and the figure-eight layer: nothing significant. Dual-Zero alone can't give Sen's black-hole log coefficient. The conoid Dirac spectrum does **not** match zeta-zero statistics (Hilbert–Pólya test, [79](hardening/79_Hilbert_Polya_Spectral_Statistics_Test.md)). In doc 97 (CPT-symmetric universe) the n_s = 0.958 tilt is disfavoured at 3.2–5.5σ ([97](hardening/97_CPT_Symmetric_Universe_Recomputed.md)). |
| **Light-first and the three zeros** | 96, 100, 105, 123 | Twistor geometry gives an exact home for the three zeros but no physical number ([96](hardening/96_Light_First_Twistors_and_the_Three_Zeros.md)). "Light is time" is not significant ([105](hardening/105_Light_Is_Time_Mass_As_Flip_Rate.md)). The data supports "two mirror sheets plus a Higgs bridge" ([100](hardening/100_Bottom_Up_Geometry_From_Data.md)). The three-zero picture fits the brane triple point but doesn't force it ([123](hardening/123_Does_The_Three_Zero_Picture_Force_The_Triple_Point.md)). Continued in doc 140. |
| **Generations, octonions, Koide, neutrinos** | 98, 99, 101, 106–110, 117 | No rule forces the number three. Octonion/triality routes are not significant. Koide r = √2 and Brannen δ = 2/9 are not forced. The neutrino predictions are generic to normal ordering, and the Koide part can't be tested by any planned experiment ([98](hardening/98_Why_Three_Generations.md), [106](hardening/106_Deriving_Koide_And_Brannen_Delta.md), [117](hardening/117_Hardening_The_Neutrino_Predictions.md)). |
| **G₂ cones with chiral points: where the three-cone shape came from** | 102–104, 111–118 | The CP³ and SU(3)/T² cones give a concrete version of the mirror-pair picture ([103](hardening/103_G2_Cones_With_Chiral_Points.md)). A compact home for three cones can't currently be built or ruled out ([104](hardening/104_Compact_G2_and_S3_Mass_Textures.md), [111](hardening/111_Attempting_A_Compact_G2_With_Three_Flag_Cones.md)). The computer search found no space with more than one cone in the only computable class ([113](hardening/113_Searching_For_A_Three_Cone_G2_By_Computer.md)). Flux balance forces equal sizes in a toy ([114](hardening/114_Reverse_Gluing_Test_For_The_Flag_Cone.md)). The flag cone's bending modes are blocked at second order, reproducing Foscolo ([115](hardening/115_Non_Symmetric_Modes_And_Selection_Rules_At_The_Flag_Cone.md), [116](hardening/116_Second_Order_Obstruction_On_The_Surviving_Directions.md)). |
| **Branes: the collision point and the "+1"** | 119–124 | The tuned collision is exactly three D6-branes through a point. The problem is genuinely 5-dimensional, so a 3D cloud run was a NO-GO ([119](hardening/119_Free_2D_Test_Of_The_Three_Brane_Collision_Lift.md)). The conical count was INCONCLUSIVE ([120](hardening/120_Analytic_Count_For_The_Displaced_Three_Brane_Lift.md)). The finite-circle count gives **+1** spare parameter, POSITIVE-CONDITIONAL ([121](hardening/121_ALC_Finite_Circle_Count_For_The_Displaced_Three_Brane_Lift.md)), and it survives the next order, SURVIVES-CONDITIONAL ([122](hardening/122_Next_Order_Adiabatic_Correction_And_Cone_Point_Obstructions.md)). Both are conditional on the far-region assumption examined in doc 148. The two-brane core was INCONCLUSIVE ([124](hardening/124_Two_Brane_Core_At_Finite_Circle_Size.md)). |
| **The fourth point and the +1 knob** | 125–135 | Can anything pin the free ratio (brane shift ÷ circle size)? Fourth points exist but pin nothing new ([125](hardening/125_The_Fourth_Special_Point.md)). The answers were ENDPOINT_ONLY ([126](hardening/126_What_Fixes_The_Plus_One_Knob.md), [129](hardening/129_DGKT_Fluxes_And_The_Brane_Position.md)), INTERIOR_FOUND_CONDITIONAL but not pinned ([127](hardening/127_Toy_Compact_Embedding_And_The_Plus_One_Modulus.md)), NOT_FOUND ([128](hardening/128_Consistent_Orientifold_Toy_And_The_Halfway_Point.md)), A0_CRITICAL_ONLY ([130](hardening/130_M_Theory_Brane_Position_Test.md)), A0_SURVIVES ([131](hardening/131_Explicit_G2_Orbifold_Instantons_And_The_Singular_Point.md)), A0_SURVIVES_FULLY ([132](hardening/132_Strong_Dynamics_Of_The_Leftover_SU2_At_The_Singular_Point.md)), N1STAR_ALLOWED_X_NOT_BRANE ([133](hardening/133_All_Three_Masses_And_Dorey_Half_Period.md)), W0_VACUUM_EXCLUDED_IN_FRAMEWORK ([134](hardening/134_Dorey_Constant_And_The_W0_Vacuum.md)) and SHAPE_COINCIDENCE_ONLY ([135](hardening/135_Tuned_Coincidence_Slice.md)). Wherever a vacuum exists it picks the mirror point a = 0 (x = +1). The fourth point stays **parked, not closed**. |

---

## 4. Method and integrity rules

These rules were followed for the three-cone line, and each doc states any place where they were not met.

1. **Pre-registration before code.** The question, the possible outcomes, the pass/fail rules and the controls are committed to the repository *before* any code, scratch included. Each computational doc names the commit (for example cad8660 for 137f, 2dbd1c7 for 146).
2. **Two independent ways, plus controls.** Every key number is computed two different ways, often also in high-precision arithmetic (mpmath). Every test includes a **must-pass** control (a known solution, such as Bryant–Salamon or pure-gauge modes) and a **must-fail** control (random sources, or a known obstruction such as Foscolo's), so a "pass" is never automatic.
3. **Add-only edits.** Earlier docs are never rewritten. Corrections are added as new notes, for example 137e correcting 137c's precision, and 143/146 correcting modes listed in 137b.
4. **Deviations disclosed.** When a result misses a pre-registered rule, the literal label is reported next to the explanation (for example, 137e reports both SURVIVES_WITH_LOG_4 and "by the literal rule: UNDETERMINED"). Extra analyses that were not pre-registered are labelled as such (for example, the root formula in 146).
5. **Negatives are bounded.** A negative means "**not found within the tested framework**". It never means "impossible". The door is **parked, not closed**, and the untested frameworks are listed.
6. **No overclaiming.** Nothing is called significant unless the pre-registered significance rule is met. So far, none has been.
7. **No paid compute without the originator's approval.** All results here used free local compute.

---

## 5. Open doors, ranked

Ranked by how much each could change the picture. Nothing here is closed.

1. **The full-shape (global ALC) solve, door one.** This is the only test that could show the shape actually exists beyond the tip. It needs a boundary-value method on rented compute (about $20–150 per attempt; docs 137, 143). **On hold by the originator's decision. Not run.**
2. **Condition H and the order-13 test (doc 146).** Build the larger sectors (p + q = 12), test H there, and check whether the predicted resonance really appears at order 13 in (4,8). Alternatively, prove H in general, or prove the root formula (λ+3)(λ+4) = Casimir. Free.
3. **The other tip modes switched on together with the rate-1 mode.** All survival checks so far switch on only one mode. Free.
4. **Three-brane level 5 (doc 145).** In progress, paused. Free. Other three-brane modes (the swap-odd rate-1 mode, the second symmetric mode at 3.685, several together) and the paid finite-circle three-brane solve come after it.
5. **The smooth / resolved compact G₂, door three (reserved doc 139).** Not yet run.
6. **The fourth point (doc 125).** Parked. Remaining routes: a non-symmetric pinning in a consistent model with justified instanton terms, U-dualities and non-geometric symmetries, and the strong-coupling double zero of doc 147.
7. **The far-region two-weight test (doc 148).** A linear test on the brane-tube model R³ × Taub-NUT (free, next), plus a compact variant with b₁ ≥ 1.
8. **Door two leftovers (doc 138b):** twisted-sector moduli and their dualities, non-linear U-dualities, IIA and heterotic dual frames, non-geometric fluxes, and a larger census.
9. **Finite-symmetry (S₃ / Z₃) classes (doc 150):** a 7D computation needing rented memory and approval. Also non-compact multi-cone spaces, and a proof of the tip assumption A1.
10. **Loosened toys (doc 149):** whether a reversed arm or a flux-carrying core occurs in a real compact model.
11. **Light-first, door four (doc 140):** reopens if a light-first rule bringing in a real scale or a sign rule is stated and tested. A metric-only version on the three points was not separately tested.
12. **Corrections that break volume scaling (doc 147):** Kähler or α′ corrections, other fluxes, D-terms or uplift could allow minima excluded there.

---

## 6. How to cite

- **Author:** Shawn Lee Dykes (originator). No company affiliation.
- **Concept DOI (all versions):** [10.5281/zenodo.24868109](https://doi.org/10.5281/zenodo.24868109)
- **Latest version DOI:** [10.5281/zenodo.24869806](https://doi.org/10.5281/zenodo.24869806)
- **Newer version (6 December 2026, v2026.12.06, includes section 7):** [10.5281/zenodo.24887495](https://doi.org/10.5281/zenodo.24887495). The concept DOI above always points to the newest version.
- Repository: https://github.com/mohawksd9sd-maker/SAM3-DualZero-Conoid (see also [`../CITATION.cff`](../CITATION.cff)).

Suggested form: *Dykes, S. L. (2026). SAM3-DualZero-Conoid: three-cone G₂ tests and findings. Zenodo. https://doi.org/10.5281/zenodo.24868109*

---

*Last updated 5 December 2026 (America/Chicago). In progress at this date: three-brane level 5 (doc 145, paused), the order-13 / condition H test (doc 146, queued), and the remaining small leftover tests. This page will be updated, add-only, as they finish.*

---

## 7. Update of 6 December 2026: docs 151–162 and three-brane level 5

**Originator: Shawn Dykes.** This section is add-only. Nothing above it was changed except the one pointer line near the top. Every verdict below is copied from its own doc, and the doc wins if this page and a doc ever disagree. Negative results mean only "not found within the tested framework", never "impossible". All of this used free, local compute, and **nothing here is called significant**: no doc's pre-registered rule supports that word. The bottom line stays the same: *not constructed, not disproven.*

### 7.1 What changed since the section above was written

- **Three-brane level 5 (doc 145) is finished.** It now reads **SURVIVES_ORDER_5** (addendum 4). The earlier level-5 attempt was undecided, because one cross-check missed its rule by about one part in a hundred million. A rerun that was written down before it started, using extended-precision arithmetic with every tolerance unchanged, passed. A same-code rerun in ordinary precision still missed that one rule (1.8e-10 against 1e-10). That miss is reported, and by the pre-stated rule it does not override the extended-precision pass. This is still a local statement at the tip of the cone, through fifth order, with one mode switched on. It says nothing about whether the full finite-size three-brane shape exists.
- **The order-13 test (doc 162) has run.** Details in 7.3. It was listed above as "queued".
- **Condition H (doc 146)** has now been checked in 7 more sectors, 28 in all (the 21 earlier ones plus the seven with p + q = 12). It holds in all of them. It is still not proven in general.
- **The far-region chain (docs 151, 156, 157, 161) narrowed the "if" under docs 121–122.** See 7.2. Docs 121 and 122 **stay conditional**.
- Docs 146–150 are in the table in section 2 above and are not repeated here.

### 7.2 The far-region chain: docs 151, 156, 157, 161

**Why these were run.** Docs 121–122 count one spare adjustable setting (the "+1") for the three-brane collision. That count rests on an assumption about how all the leftover edge effects fade far from the branes (examined in doc 148). The four tests below chip away at that one assumption. They use a linear model, the space of one brane (Taub-NUT times three flat directions, called the "brane tube"), not the full G₂ equations.

| Doc | Question | Verdict (registered label) | Plain words | Limits |
|---|---|---|---|---|
| **151** Two-speed fading test | Along a brane, fields fade at a different speed than away from it. Is there a consistent rule with two speeds that reproduces doc 121's count, and do doc 122's leftover boundary terms on the brane tubes vanish? | WINDOW_EXISTS_AND_TUBE_TERMS_VANISH | Yes in the model tested. The allowed fading speeds leave room for exactly the 3 rigid shifts per brane, 9 in all, which matches doc 121's count. The boundary terms on the tubes fade fast (rate −7.1 against −4.0) and add nothing in the limit. Two ways agree, and the controls fail as they must. | Linear model only. The two-speed theory for the full G₂ equations is not built. Docs 121–122 stay conditional. |
| **156** Remaining sectors | Do all the other pieces of doc 122's argument fade fast too? | SLOW_SECTOR_FOUND_CONDITION_NEEDED | All but one do. The exception is a single pattern tied to the brane itself (the brane's own "gauge field", a harmonic 2-form on Taub-NUT). It fades only like 1/distance. Any field whose torsion carries that pattern leaves a boundary term that does not shrink. So doc 122 needs **one extra condition**: that pattern must be absent from the actual deformation (zero "tail charge"). | Whether the real deformation has that pattern was not computed here. A small remaining sector (the continuum part) was predicted to fade fast but not solved. |
| **157** Does the real deformation carry it? | Does doc 122's actual deformation have that pattern? | F_PART_ZERO_AT_ORDER_EPS__HIGHER_ORDER_OPEN | At first order in the small parameter ε: no. The tail charge is zero, to about 1e-9 of a single-kink control. What is left is an ordinary dipole tail that fades normally. | Part of that zero holds by construction (it is doc 122's bending equation in another form), so it is a consistency check more than brand-new evidence. **Order ε² is undecided**, because the second-order fields have never been written down. |
| **161** Cross terms | Do the slow pattern and the ordinary fields mix, so that a mixed boundary term could appear? | CROSS_TERMS_VANISH_NO_LINEAR_MIXING | No linear mixing. Every mixed boundary term vanishes far out, for both types of 4-form of the actual first-order bending. A control that does carry the slow pattern grows like R², so the test can see a problem. | First order only. Quadratic mixing, and order ε², were not computed. |

**Effect on docs 121–122, in one sentence:** in the model tested, at first order, every edge effect that sat under the far-region "if" is now accounted for, but the full G₂ theory behind it and order ε² are still open, so both docs **stay conditional**.

### 7.3 Doc 146's open door: order 13 (doc 162)

**Why it was run.** Doc 146 proved that the rate-1 mode survives at every order *if* hypothesis H holds. It also noted, with a formula that was **not pre-registered**, (λ+3)(λ+4) = Casimir, that the next special order (a "resonance") after order 4 should appear at order 13, in the sector (4,8). A prediction made before computing is stronger than a fit made afterwards, so it was tested, with the criteria committed before any code.

| Doc | Question | Verdict | Plain words |
|---|---|---|---|
| **162** The p + q = 12 sectors | Does H hold in all seven sectors with p + q = 12? Does the order-13 resonance appear in (4,8) as predicted? | **H holds in all seven sectors.** For the resonance: **no registered label applies.** It is **not** CONFIRMED. | The resonance **is found, exactly where predicted**: the root 13 in (4,8), to 1e-14, with the kernel jumping from 7 to 10 at 13 and not at 12, 12.37 or 13.37. Both ways agree, there is no grey rank call, and it is not pure gauge. **But** the registered CONFIRMED needed the multiplicity (the excess) to be 1, and it came out as 3, in both ways. MISSED needed 0, and UNDETERMINED needed a disagreement or a failed control, and none of these happened. So the pre-registered list has no label for "present, with multiplicity 3". It was not relabelled CONFIRMED after the fact. The second prediction also holds: the root 12 appears in (6,6), again with multiplicity 3, and (6,6) is not reached by swap-even sources. There are no other integer roots up to 60 in any sector, and all 14 finite roots match the formula to about 1e-14. |

**Disclosed:** a builder fix was needed along the way (it is in the doc). **Pending:** the reason for multiplicity 3 is **not explained**. A small, free follow-up on that is running at the time of writing. A group of three in a setup built on three branes may have a simple reason, but nobody has checked yet, so no claim is made. The result stands as: location predicted correctly, multiplicity not predicted. H is still proven only through the sectors built, not in general.

### 7.4 The fourth-point lead: doc 160 (with docs 158 and 159)

The fourth special position (doc 125), which could turn a free ratio into a forced number, is still **parked, not closed**.

| Doc | Question | Verdict | Plain words | Limits |
|---|---|---|---|---|
| **158** Leftover doors of docs 131–133 | Mixed periods, instanton rigidity, stabilising the brane positions, matter vevs | One toy-level positive: matter-vev supersymmetric points at x = −1, in global supersymmetry only. Everything else is a clean negative or parked. | With matter fields switched on and a sum over image triangles, supersymmetric points showed up exactly at the half-period spot x = −1, the point earlier docs found no way to select. In the supergravity model there was no such point. | Rests on assumptions: unit prefactor on every image, a sum taken from the literature but not re-read, fixed T. A **lead, not a result**. |
| **159** Matter at the mirror-fixed branch | Does matter live at the mirror-fixed branch (doc 102's next step)? | MATTER_AT_JUNCTION_ONLY | In the doc 103 model, no chiral matter sits on the mirror-fixed branch (0 massless chiral fields for every size tested). Chirality sits at the three-way junction. So doc 102's two hopes do not coincide at one point in this family. The mirror is a symmetry of the quotient model. | Formalises doc 103 rather than finding something new. D-terms and the M-theory resolution are not modelled. |
| **160** Why the x = −1 points vanish in supergravity | Why does doc 158's point disappear in the fuller model, and can it come back? | x = −1 returns only with **one tuned flux relation**, and is not selected over x = +1. | Two things break it: the position modulus was held fixed in the simple model, and in supergravity a matter vev at the zero forces the superpotential W to vanish too. With one tuned relation between two settings, x = −1 returns, but x = +1 appears alongside it. That relation is exactly what gives the model an extra symmetry. If something deeper forces that symmetry, x = −1 could still turn out to be forced. Nobody has checked that, or whether the relation can happen with whole-number settings. | **Tentative.** A planted-solution control failed as registered (0 of 6 recovered by coordinates; 4 of 6 by invariant quantities), so the pass rule was not met. Tuned only, not forced. **Parked, not closed.** |

### 7.5 Small checks: docs 149, 150, 152, 153, 154, 155

These are leftover doors from the audit. All were run as small free tests, and each is "not significant".

| Doc | Question | Verdict | Plain words | What stays open |
|---|---|---|---|---|
| **149** Unequal sizes, Z₃ broken | See the table in section 2. | (as in section 2) | Equal sizes are forced in doc 114's toy. Unequal sizes appear only when the toy is loosened (reversed arm, flux-carrying core). | Whether that occurs in a real compact model. |
| **150** Lower-symmetry classes | See the table in section 2. | (as in section 2) | Continuous classes empty, conditional on A1. Discrete classes parked. | A memory-heavy 7D computation, and a proof of A1. |
| **152** Hidden brane in a different volume class | Does a hidden brane in another allowed class push on our brane's position? | NOT_FOUND_WITHIN_F152 | Across the 24 other allowed classes, no new force on our brane without matter vevs. | Matter vevs, N = 2-sector thresholds, fluxes, non-factorizable branes, K-theory constraints. |
| **153** Periodic K-flux branches, orbifolds, N = 2 sectors | Is the half-period position special on any flux branch, and can mixed moduli couple to our brane? | Q1 NOT_FOUND_WITHIN_F153; Q2 no coupling (parked); Q3 FOUND_WITHIN_TOY | Half-periods are never symmetric points on a flux branch. Mixed moduli do not couple to our brane. In a toy with an N = 2 sector, half-periods (and Z₃ points on a hexagonal torus) are supersymmetric positions, but that toy was never built as a consistent orbifold. | A consistent orbifold with those features is the concrete next test for the fourth point. |
| **154** Symmetry breaking and the second-order block | Can breaking the symmetry, or deforming the links, remove the second-order block? Can a finite-circle annulus cancel it? | Q1 OBSTRUCTED_FOR_ALL_TESTED; Q2 NOT_FOUND_WITHIN_SELECTION_RULE_UP_TO_RATE_11 | All tested deformations stay blocked at second order. No rate-and-representation pair up to rate 11 could cancel the block. | Rates above 11, an actual finite-circle metric, other singularity models, the global compact background. |
| **155** Interactions at order ε² and ε³ | Does moving the branes produce an interaction that could pin the +1 knob? | No interaction found through O(ε²) or in the bending part of O(ε³). The h₂ part of O(ε³) is parked. | Through second order the only effect is a regulator (cut-off) term. At third order the bending term depends on the cut-off and is exactly zero for a cut-off that moves with the branes. | The second-order equations with planar brane sources are not written anywhere, so the h₂ part was not attempted and nothing is claimed about it. |

### 7.6 Doc 145 and the other updated statuses, in short

| Item | Earlier status on this page | Status now |
|---|---|---|
| Three-brane flag cone, symmetric mode at rate ≈ 2.179 (doc 145) | SURVIVES_ORDER_4; level 5 in progress, paused | **SURVIVES_ORDER_5** (addendum 4), no logs, local formal expansion at the tip only |
| Condition H and order 13 (doc 146) | Open door 2, queued | H checked in 28 sectors, holds in all. Order-13 resonance found where predicted, multiplicity 3, no registered label. Multiplicity follow-up pending |
| Far-region assumption under docs 121–122 (doc 148) | Sharpened but conditional | Docs 151, 156, 157, 161 narrow it at first order in ε. Still conditional |
| Small leftover tests (docs 149–150, 152–155, 158–159) | Listed as open | Run. All "not found within the tested framework", or parked, as above |
| Fourth point (doc 125) | Parked | Still parked. Doc 160: x = −1 only with a tuned relation |

### 7.7 What is still open after this update

1. **The full-shape (global ALC) solve (door one)**: the only test that could show the shape exists beyond the tip. **On hold; not run.**
2. **The reason for multiplicity 3 in doc 162**: follow-up running, not yet explained. A general proof of H, or of the root formula, is also still missing.
3. **Order ε² in the far-region chain**, and the full G₂ version of the two-speed theory.
4. **Other tip modes switched on together** with the rate-1 mode, and the rest of the three-brane list (orders 6 and up, the other modes).
5. **The smooth, resolved compact G₂ (door three)**, **door two leftovers (138b)**, and a higher-resolution retry of doc 143's free trial.
6. **The fourth point**, including whether the tuned relation of doc 160 can be forced.

*Last updated 6 December 2026 (America/Chicago). Originator: Shawn Dykes.*
