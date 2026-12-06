# The three-cone shape: where it stands (docs 113–120)

*Plain-language status, December 2026. Originator of the line: Shawn Dykes. Nothing here is a solution, and no claim of one is made.*

## What the shape is

The target is a seven-dimensional space with **G₂ holonomy**, the kind of space M-theory uses to turn eleven dimensions into four. It should have three special points.

- **Each point is a cone.** Near it the space looks like a cone whose cross-section is the "flag manifold" SU(3)/T². That is the six-dimensional space of all ways to pick a line inside a plane inside ordinary 3-dimensional complex space.
- **The three cones are related by a three-fold symmetry** (a Weyl-twisted S₃ pattern).
- **Fluxes balance.** Each cone has three ways to be smoothed out, and the "fluxes" through the cones add up to zero (doc 114).

**Why anyone wants it [AN, physics motivation].** Acharya and Witten showed that a cone over the flag manifold carries chiral matter, the kind of matter the Standard Model is made of. Three such cones in one space is a natural geometric home for "three of something".

## Why it is hard

- **There are no examples.** Nobody has ever written down a compact G₂ space with isolated conical singularities of any kind. This is noted in the literature (Lotay; Sá Earp–Stein 2025). Doc 111 also showed that the standard orbifold constructions cannot produce such points.
- **The flag cone is rigid.** A cone can only be glued into a larger space if it can bend a little. Docs 115–116 showed that the flag cone's 8 bending directions are all blocked at second order, reproducing Foscolo's theorem. So the cones cannot adjust to fit.
- **The computations get big fast.** The only cases small enough to compute directly are very symmetric ones (doc 113), and those turned out to be too symmetric to show three cones.

## What was proven or computed (docs 113–120)

| doc | result | status |
|---|---|---|
| 113 | Computer search in the only computable symmetry class: no nearly torsion-free space with more than one cone. Code validated on the exact cone and on Bryant–Salamon. | computed |
| 114 | Shrinking a smoothed piece back into the flag cone: the error behaves exactly as predicted. Each cone point carries one flux condition. In a symmetric toy, the three-fold balance forces equal sizes. | computed |
| 115 | The 8 bending modes of the flag cone; the three-fold symmetry leaves 5 of them. | computed |
| 116 | All 5 are blocked at second order, with the same strength in every direction (Foscolo's theorem reproduced; a factor-4 typo in his paper corrected). | proven, given his framework |
| 117 | (Neutrinos; a separate line.) | — |
| 118 | Six routes scouted. No single homogeneous cross-section is chiral, unobstructed and three-fold symmetric at once. No free "Heisenberg" quotient of the flag exists. A three-generation brane toy has exactly three triple points. | proven / computed |
| 119 | The tuned collision point is exactly three D6-branes through a point. Its split pieces are CP³ cones (two D6-branes each). The chiral count is 9 before and after. Moving a brane makes the problem **5-dimensional** (proven), so a 3D cloud run cannot answer the question. A hexagonal toy has exactly symmetric triple points. | proven / computed |
| 120 | Analytic count for the moved-brane family asymptotic to the flag cone: constraints outnumber parameters by at least 9 (circle-symmetric count). This rests on an unproven mixed version of the Karigiannis–Lotay theory, so strictly it is inconclusive. | computed under stated assumptions |
| 121 | The same count with a *finite* M-theory circle at infinity: the parameters exceed the constraints by +1, the brane displacement relative to the circle size. This rests on an unproven extension of the Foscolo–Haskins–Nordström theory. | computed under stated assumptions |
| 122 | The next correction in the small-circle approximation: no obstruction. Hexagonal brane pairs bend (kink) at their meeting point, but in the triangle the bends cancel far away. The three cone-point obstructions are harmless, so the +1 survives (still conditional). | computed / argued under stated assumptions |
| 123 | Does the three-zero picture force the triple point? It fits it exactly but forces nothing: the three-fold symmetry and the π/3 angles come from standard geometry, it sets no scale, and the 3 is a lattice choice. | computed; not significant |
| 124 | The two-brane crossing at finite circle size: the far-field kink of 3/16 is reproduced, but matching forces it; the core itself is a hard 3D problem and was not solved within budget. | computed; inconclusive |
| 125 | Search for a fourth special point: natural ones exist (−1 and e^{iπ/3}), but every one is automatic or just repeats the 60° angle; the +1 ratio is not pinned. | computed; not significant |
| 126 | What fixes the +1 ratio? In the local model, nothing: it is boundary data. Torsion, volume and charge are flat; the one handle is a triangle 3-sphere of volume 6√3πε\|a\|². Flux on it would pin only the endpoint a = 0. | computed two ways; no interior value found |
| 127 | Toy compact embedding: the ratio becomes a real modulus, and flux plus an assumed instanton give an interior minimum. A harmonic ½ appears in the simplest treatment but not in a supergravity check; the ratio is not pinned. | computed two ways; conditional; not significant |
| 128 | Consistent orientifold toy (hexagonal Z3 orientifold, tadpole cancelled, real Kähler potential with the brane-position modulus). The tadpole allows exactly our brane plus one hidden brane. The strip instanton gives no superpotential, no hidden group condenses, and supergravity runs away. The halfway point (½) and the other special cross-ratios were not found. | computed two ways; NOT_FOUND by these methods; doc 125 stays parked |
| 129 | DGKT type IIA fluxes added to the Z3 orientifold. The flux tadpole allows at most one mobile brane (ours), so the hidden brane is excluded. A stable vacuum exists (DGKT spectrum reproduced) and pins our brane on the orientifold plane, a = 0: the symmetric endpoint, not an interior value. No special cross-ratio (½, 2, e^{iπ/3}) found within the BGK/DGKT framework. | computed two ways; ENDPOINT_ONLY within BGK/DGKT; doc 125 stays parked |
| 130 | The brane-position test done directly in M-theory (G2/ALC: no orientifold, no smearing). Flux through the triangle 3-sphere fixes a = 0 (supersymmetric, flat space). The doc 129 AdS mechanism does not carry over, because it needs the Romans mass. a = 0 is always a symmetric critical point. The periodic form allows one other symmetric position, the half-period point, but only with tuned flux. | computed two ways; a = 0 selected wherever a vacuum was found; doc 125 stays parked |
| 131 | The triple placed in an explicit compact G2 orbifold, T⁷/S3 (the M-theory lift of the doc 128 orientifold). Its real periods reproduce the doc 130 model exactly on the diagonal slice. Membrane instantons do not move the vacuum off a = 0. At a = 0 a light SU(2)×SU(2) appears; with the flux mass the leftover SU(2) is asymptotically free, and its strong dynamics is not computed. Tuning for x = −1 makes the brane position flat, so x = −1 is not selected. | computed two ways; a = 0 survives at the level of W; open issue at a = 0; doc 125 stays parked |
| 132 | Strong dynamics of the leftover SU(2) at a = 0. Exact R and flavour symmetries rule out any generated superpotential (checked two ways: symmetry/holomorphy and Dorey's exact elliptic superpotential, which vanishes with one mass). So ⟨Tr Φ₃²⟩ = 0 exactly: the knob stays at a = 0 in the full quantum theory. The origin is the conformal Leigh–Strassler point, not a runaway. The other two brane moduli stay flat. | a = 0 survives fully (rigid N=1 framework); doc 125 stays parked |
| 133 | All three adjoint masses (N=1*). Fluxes can give all three masses within the doc 130/131 framework: the same triangle in every torus, no tadpole. Dorey's exact Higgs vacuum at x = −1 lives on the gauge-coupling torus (spacetime-circle holonomy, set by T0), not on our brane circle (set by T1). On the brane circle the vacua sit at or near x = +1 within the valid regime. With three masses a = 0 no longer holds in every vacuum, and vacua with W_eff ≠ 0 run away once the moduli are dynamical. The mirror x ↔ 1/x is the SU(2) Weyl reflection on both tori. | masses allowed; x = −1 not on the brane circle within the framework; doc 125 stays parked |
| 134 | Dorey's additive constant fixed in the compact model. With the gauge coupling τ = T0 and S-duality acting on T0 (assumed), modularity forces C = 0. Then W = 0 only at isolated j = 1728 couplings, where the gluino condensate keeps the T0 F-term nonzero. No supersymmetric W = 0 vacuum at finite volumes, so the all-three-masses vacua run away back to the doc 132 situation. | W = 0 vacuum excluded within the framework (S-duality assumed); doc 125 stays parked |
| 135 | The tuned-coincidence slice. The gauge-coupling torus (T0) and the brane torus (T1) have the same shape on a codimension-1 slice. There, the brane-circle half period lands on Dorey's Higgs point (x = −1) for only 2 of the 6 ways to identify the tori; the other 4 land on the two confining vacua. No orbifold symmetry exchanges the T0 and T1 cycles, and the volumes run through the slice. | shape coincidence only; not a physical selection; doc 125 stays parked |
| 136 | Doc 124 E1, the fully backreacted two-brane crossing. It is exactly known in the conical regime: Atiyah–Witten's G2 cone on CP³ reduces to two D6-branes crossing at the 60° supersymmetric angles, and its Bryant–Salamon smoothing gives the recombined S²×R brane. The doc 124 probe branches match these: C = 0 is the crossing (the cone), C < 0 is the recombination (the smoothing). The finite-circle (ALC) interpolation is still not built. | conical limit exact; E1 proper open; doc 125 stays parked |
| 137 | E1 proper, the crossing with a finite circle at infinity. No ODE reduction: the most symmetry possible, U(1)×Sp(1), leaves a 3-variable PDE. As stated, E1 is outside the FHN ALC class, because the branes (where the circle collapses) run to infinity. The 1/R expansion about the Atiyah–Witten cone is set up: the finite circle is a rate-2 mode. Matching needs a U(1)×Sp(1)-invariant rate-2 G2 deformation of C(CP³); that is not decided here, and it is a free next step. Paid compute is not needed yet; only the final full solve is costed (about $20–150 per attempt), and nothing was started. | structure mapped, not decided; doc 125 stays parked |
| 137b | The rate-2 deformation test for door one. On the Atiyah–Witten cone C(CP³), every rate-2 G2 deformation is pure gauge in every symmetry sector (checked two ways; the scan is provably complete). So doc 137's rate-2 matching condition, as stated, fails, but this does not rule E1 out. The allowed tip modes (invariant under U(2) and even under the brane swap) sit at rates 1, 2.18, 2.62 and 3 (complete below 3.40). That gives the tip boundary condition for any later solve: one free coefficient at rate 1. | no genuine rate 2; doc 137 corrected; doc 125 stays parked |
| 137c | Second-order check of the rate-1 squashing mode at the crossing (doc 137b's lowest allowed tip mode). It is a true first-order torsion-free deformation (two ways), and a homogeneous rate-2 correction exists in all four sectors the quadratic source reaches, including the critical (2,2) sector. No logs are needed. Pure-gauge controls pass and random sources fail, so the test has teeth. The next possible obstruction is third order (rate 3, resonant with a genuine (2,2) mode), not yet checked. | survives second order; third order open; doc 125 stays parked |
| 138 | Is anything dynamical selecting the T0 = T1 slice and the x = −1-on-Higgs identification? Five frameworks: flux, gluino condensate, racetrack, corrected K, uplift. No Kähler isometry fixes the slice (curvatures −1/2 vs −2, two ways). The potential pushes off it (normal-gradient share 0.53–0.82). x = −1 is critical only with doc 130's flux tuning. The vacuum census found no interior vacua in 240 starts (all runaway), so it had no data. One exploratory AdS point lies off the slice. Controls pass. | selection mechanism not found within frameworks FA–FE; census uninformative; doors open |
| 137d | Third-order check of the rate-1 squashing mode at the crossing (the rate-3 resonance with a genuine (2,2) mode). A homogeneous rate-3 correction exists in all six sectors the cubic source reaches, including the resonant (2,2) sector, where the obstruction coefficient is zero to round-off (about 7e-15, against a source of norm 0.18). No logs are needed. Checked with exact and finite-difference derivatives, with a gauge shift, and with pure-gauge controls that pass while random sources fail. Limits: third order only, only the rate-1 mode switched on, local formal expansion at the tip. | survives third order; all-orders and global (ALC) solve open; doc 125 stays parked |
| 141 | Literature search for the exact combination in docs 137c–137d: a rate-1 squashing mode of the Atiyah–Witten cone, unobstructed through third order, used as a brane-crossing boundary condition. The ingredients (the cone and its two-D6 picture, linear conifold deformation theory, flag-cone rigidity at second order, ALC G₂ families, circle quotients) are in the standard literature. The specific combination was not found in the sources searched (arXiv, INSPIRE, Semantic Scholar, Google Scholar, and the fetched papers listed in the doc). Closest prior work: Karigiannis–Lotay; Atiyah–Witten; Foscolo 2016; Foscolo–Haskins–Nordström; Cvetič–Gibbons–Lü–Pope. | ingredients known; exact combination not found in the sources searched; doc 125 stays parked |
| 142 | The cohomogeneity-one "symmetric cousin" of the rate-1 squashing mode. The mode is **not** in the Sp(2)-invariant (ODE) sector: it sits in a 14-dimensional irrep (Casimir 20) and its symmetry is exactly the circle's U(2) (dimension 4, checked two ways). No cohomogeneity-one ansatz containing both the cone and the mode was found within this framework (the only group transitive on CP³ that preserves the cone is Sp(2)). The largest symmetric ansatz is U(2), cohomogeneity three on the cone. Controls: the Sp(2) ODE was derived from the repo forms, matches Bryant–Salamon/CGLP exactly, reproduces Bryant–Salamon to 1e-12 with two integrators, is torsion-free directly to 3e-10, and a wrong ODE fails (0.14–0.42). | not in any ODE sector within this framework; the honest reduced problem is cohomogeneity three; doc 125 stays parked |
| 138b | Door two, both halves. (U) Duality search on the 7-dimensional untwisted period space of T⁷/S3 with the exact Hitchin volume. The continuous automorphisms form a 10-dimensional algebra (gl(3)+gl(1), two ways), and all of them keep the T0 line fixed. 96 of 645,120 signed permutations preserve the volume (numeric and exact Q(√3)), and 0 send T0 to T1. Doc 135's 48 normaliser maps (24 tori-2/3 swaps, the control) are all among them. A direction-degree invariant (T0: 12, T1: 3, two ways) separates T0 from T1 under every linear volume automorphism. (V) Dedicated census: 280 parameter sets and 1,400 starts with a scale-invariant search. It found 34 vacua (mpmath-verified), so it is powered. 0 lie within 0.05 of the slice by both distance measures (nearest 0.076); identification hits 0; 32 of 34 sit at the Φ = 0 mirror point. The doc 138 AdS control is re-found. | selection mechanism not found within untwisted linear dualities and the FB–FE census; doors open |
| 143 | Low-resolution U(2)-invariant (cohomogeneity-3) trial continuation of the rate-1 squashing mode from the cone (Hitchin flow, Casimir ≤ 60 and ≤ 110, order-7 log-aware series as inner data). Up to t ≈ 0.5 the two resolutions agree to ≤ 1% and the solution equals the formal series; beyond that, compatibility drift and resolution-dependent breakdown (end radii 132% / 57% apart). Bryant–Salamon control fails at C ≤ 110 with Radau; must-fail controls pass. Correction: doc 137b's rate-2.6235 and rate-3 modes are not torsion-free. Evidence only, not proof | UNDETERMINED (pre-registered) and RESOLUTION_LIMITED; settling, ALC end or singularity not found within this framework; paid boundary-value solve ($20–150) needs approval |
| 137e | Fourth-order (level 4) check of the rate-1 squashing mode at the crossing, at the pre-identified rate-4 resonance (genuine (4,0) mode). A homogeneous rate-4 correction exists in 8 of the 9 sectors the quartic source reaches (≤ 5e-13, two ways). In the resonant (4,0) sector the pure power r⁴ is obstructed (cokernel share 0.57, also 0.573 in mpmath), but r⁴(A + log r·B) solves it (1.1e-14; mpmath 5.9e-14). Outcome **SURVIVES_WITH_LOG_4**, with one disclosed deviation: the literal validation against doc 137c's recorded numbers misses 1e-10 (5e-9) because doc 137c used a finite-difference Hessian. Rerunning doc 137c with exact derivatives matches to 2e-14. By the literal rule: UNDETERMINED. Level 5 is not run; it needs a new pre-registration with log-carrying sources. Not significant on its own. | not constructed, not disproven |
| 144 | The doc 125 fourth point re-opened by symmetric criticality: which positions of our brane on its circle are critical for every potential the model's symmetries allow? The full affine normaliser of the DGKT orientifold (order-54 group from DGKT's generators; 1,458 normalising maps, index 27, two ways) acts on the knob only as t → ±t, so there are no fractional-shift points (no e^{iπ/3} or e^{2πi/3}). The half-period (x = −1) is not symmetric for untuned flux: going once around the circle changes W by −2pk(2ΦL + t₁L²), nonzero because the tadpole forces p ≠ 0 (sympy, plus a positivity argument that no periodic Kähler potential exists); the doc 131 tuning is reproduced as the only exception. The two off-mirror doc 138b vacua drift (Δκ up to 1.4e-3 and 4.7e-3 for 1% changes; linear response agrees). Not significant. | NOT_FOUND_WITHIN_FRAMEWORK (F144); x = +1 is the only symmetry-pinned point; doc 125 stays parked |
| 140 | Door four: Shawn's light-first (twistor) picture and an infinitesimal (hyperreal) reading, tested on the new cone results. Exact: the twistor norm Σ = −i·GEN (the Atiyah–Witten circle) puts the two brane links at Σ = ±1, antipodal on the light-ray spheres over one great S², with the junction Σ = 0 as each sphere's equator; spheres over the s = 0 circle lie entirely in the junction (two ways, ≤ 2e-14). But the rate-1 mode is only 2/7 a fiber-vs-base squash (rest: tilt 10/21, base reshaping 5/21; the rate-4 mode squashes more, 0.336), and its +2/−3/zero-at-s² = 3/5 profile is forced by the circle symmetry. Σ cannot fix the size of t (zooming), does not fix its sign (the sign is meaningful), and gives no fourth-point match. The hyperreal reading reproduces the forced log coefficient exactly (three ways, ≤ 1.3e-15) but, by transfer, predicts nothing new. | light-first: not found within framework (a, b); hyperreal: clean restatement (c); door four parked; doc 125 stays parked |
| 145 | The three-brane analogue (doc 136 door 2): the Atiyah–Witten flag cone C(SU(3)/T²), three branes. Full mode list for rates in (−3, 4] (complete below 4.33). The one tip mode that keeps the circle's U(2) and all three-brane permutations is at rate (−7+√129)/2 ≈ 2.179 in (2,2); it survives orders 2, 3 and 4 with pure powers (no logs), two ways, plus a third route at order 2. The same code reproduces Foscolo's known obstruction (control). Also records that doc 115's "1.772 is gauge" mixed a function rate with a form rate (the gauge modes are at 0.772). Finite-circle version not run (paid; needs Shawn's approval). | computed two ways; not significant on its own |
| 145 (level 5 addendum) | Order 5 of the flag-cone main mode (rate 10.8945, irrep (2,2)), pre-registered before code (86b071b, amendments c262f8c and d700237 also before their runs). Way 1: every sector (0,0)…(10,10) solves with pure powers, worst residual 6.4e-10; gauge and scaling controls solve; random sources fail (min 0.085). Way 2 passes for the main mode (agreement 1.46e-9, a reported precision deviation) but fails for the gauge control (agreement 9.6e-9, contour 1.3e-10, three sectors just over 1e-8). By the rules: **UNDETERMINED**, no threshold moved; diagnosis: not N convergence, consistent with round-off and conditioning. A free addendum-4 rerun is possible (about 15 min) but not registered or run. | not constructed, not disproven |
| 145 (level 5, addendum 4) | Pre-registered rerun L5d of the gauge-control way 2 (f6f4c47, before any L5d code): 250 sample points, extended precision (X) if feasible, all tolerances unchanged. Addendum 4 named X as the registered way 2 when feasible; D is reported and cannot override. X was feasible. Gauge X passes (agreement 2.77e-10, contour 3.5e-12, fit 9.7e-14, condition 174, all 11 sectors). Gauge D misses the contour check (1.8e-10 vs 1e-10) and is disclosed. Optional main D and X also pass. Together with the existing way-1 solve (worst residual 6.4e-10) and controls: **SURVIVES_ORDER_5**. Attempt-1 validation test-setup (N=16 vs N=32) disclosed and kept. | not constructed, not disproven |
| 137f | Fifth-order (level 5) check of the rate-1 squashing mode with a log-carrying (polyhomogeneous) ansatz, pre-registered (cad8660) before any code. The level-5 source carries one power of log r (d_S = 1, measured two ways). All 12 reached sectors are solvable with J = d_S = 1, so no additional log power is needed (residuals ≤ 4.3e-12; mpmath way 2 agrees on every sector's minimal J, coefficient difference ≤ 4.4e-12). The only genuine rate-5 mode among the 21 reached irreps is the swap-odd U(2)-invariant one, which swap-even sources cannot reach. Controls pass: gauge modes (levels 2–5), random sources, log teeth (real level-4 resonance and a synthetic L¹ source), gauge shift. Outcome **SURVIVES_ORDER_5**: an obstruction was not found within the tested log-polynomial framework. Not significant on its own. | not constructed, not disproven |
| 146 | All-levels argument for the rate-1 squashing mode, pre-registered (2dbd1c7) before any code. Proven: a Kronecker log lemma (any level is solvable with log degree ≤ d_S + m iff the source meets every polynomial compatibility condition) and source compatibility from d∘d = 0 and the G₂ identity (ι_Xφ)∧dψ = −(ι_Xψ)∧dφ (fitted constant −1, residual 1e-15). The remaining hypothesis H (no other compatibility conditions) holds numerically in all 21 built sectors at rates 1–12 with no grey call, which re-derives levels 2–5 with log degree ≤ floor(k/4). Outcome **PROVEN_CONDITIONAL_ON_H**: continuation to every order holds if H holds in the larger sectors reached from level 6 on, which is not proven within the tested approach. Side finding: doc 137b's rate-5 (6,0) 'genuine' mode is not a torsion-free mode (d(Θ′x) relative 8.0). In all 21 sectors the true roots obey (λ+3)(λ+4) = Casimir (integer roots only at 1 and 4). | not constructed, not disproven |
| 148 | The far-region assumption of docs 121–122 (doc 137 door 2), pre-registered (818e506) before any code. (a) No theorem covering circle actions whose fixed set (branes) reaches infinity was found in the sources searched; FHN17 defers even compact fixed sets to "a future paper", and FHN26's ALC ends are circle bundles. (b) Doc 121's brane translations decay at rate −2 off the branes (reproduced two ways), but along each brane they do not decay (rate 0); after removing that brane's rigid shift the rest decays at rate −3. The tube error decays at rate −2, and the collapse set is a fraction ~R⁻³ of each sphere. So the steps hold only in a two-weight (quasi-fibred-boundary-type) framework, which has no G₂ theorem yet. (c) Flat C³ has no compact special Lagrangian (two ways); compact branes move only by b₁ (McLean), and the known compact example has none, so the +1 is not reproduced within the tested framework. Goal 2: the doc 97 n_s tension was not found in the literature searched. | SHARPENED_CONDITIONAL: docs 121–122 unchanged; door parked; not significant |
| 147 | Doc 134 open door 1: S-duality on T0 dropped, so Dorey's constant C is free (pre-registered, 820fb89). (a) With C one free number, a tuned double zero (W = 0 and ∂W/∂T0 = 0) needs a flat point of e_k: exactly one exists in the strip Im T0 ∈ [0.25, 6], up to shift and mirror, at T0 = ±0.388 + 0.372i with C = 0.094 ∓ 0.349i (two ways: findroot and argument principle, agreeing cell by cell). It sits at Im T0 = 0.372 (g² ≈ 34), outside validity; none for Im T0 ≥ 1. With two free numbers (c₀ + c₁q or c₀ + c₁E₂) a double zero can be tuned anywhere, so nothing is selected. No flux-quantisation or tadpole limit on C found within the framework. A tuned double zero is supersymmetric Minkowski with T₁–T₃ flat. (b) Proven within the framework for any C(τ): V > 0 except at double zeros and V scales as λ⁻⁹ in the volumes, so no non-supersymmetric critical point; 384 numeric searches agree. Doc 134 reproduced at C = 0. | computed two ways; not significant; door parked |
| 151 | Doc 148 next step, pre-registered (f6f8e60) before any code. (1) Two-weight test on the model around one brane: fading rate along the brane μ = m − 1 for a bending of degree m (and −2, −3, … singular), rate away from it ν = μ − 2, no root in (−2, 0); the FHN window holds exactly μ = 0, the 3 rigid shifts per brane, 9 in all, as doc 121 counted (quadrature vs closed form 3e-15; non-harmonic control breaks). (2) On R³ × Taub-NUT, decaying harmonic functions fade at the bulk rate −4 along the brane too (flat control 7e-4; the infinite-circle control differs, −5 vs −2.5). Doc 122's boundary terms on the tubes fade at rate −7 against −4. | WINDOW_EXISTS_AND_TUBE_TERMS_VANISH in the tested linear model; docs 121–122 stay conditional (no G₂ theorem); not significant |
| 156 | Doc 151 follow-up on the remaining form sectors and doc 122's boundary leftovers, pre-registered (b258825, amended at b20636b with a corrected control prediction, both before any code). (1) Every sector reducible to a scalar problem (all parallel-form sectors and the 1-forms I_a df) fades at −4 along the brane; the one sector built on Taub-NUT's single square-integrable harmonic 2-form F fades only like 1/D (rate −1 along the brane, −3 on generic rays, the lower end of the FHN window), exactly (Δ(cF) = (Δ_t c)F, two ways). (2) Both integrations by parts of KL Lemma 4.75 checked term by term (boundary vs volume 7e-7): on the tubes every term vanishes (slopes −1, −3, ≤ −9), but on the bulk of the end any deformation with an F-component in dX leaves a boundary term that grows like R or tends to a constant. The continuum part of Λ²₋ was not solved. | SLOW_SECTOR_FOUND_CONDITION_NEEDED: tubes fine, one extra condition in the F-sector (no F-component of dX / zero tail charge, not computed); docs 121–122 stay conditional; not significant |
| 157 | Doc 156 open door 1, pre-registered (55cf9e0) before any code: does doc 122's actual deformation have an F-part in dX (is the tail charge zero)? The obstruction element ξ has no F-part (it is pure Λ²₇, F is pure Λ²₁₄; two ways to 2e-12). The F-part of dX is the F-component of the torsion, and for the bending form a_i dt^i∧F that torsion is exactly (div a) dt₁₂₃∧F (coefficient +1, checked against the nonlinear Θ to 2e-11). Doc 122's order-ε bending cancels it by its own equation (zero by construction); the actual bending has zero monopole tail charge and a dipole 1/r tail that sits in Λ³₂₇, so it does not feed f or X. | F_PART_ZERO_AT_ORDER_EPS__HIGHER_ORDER_OPEN: doc 156's extra condition holds at order ε; order ε² needs the second-order fields (parked); docs 121–122 stay conditional; not significant |
| 161 | Doc 157 open door 2, first committed locally as doc 158 (before any code) and renumbered because 158–160 were taken; criteria on this branch at facbaf2. F×non-F cross terms of both Lemma 4.75 integrations by parts, and the linear coupling of the F-sector with the parallel sectors. (cF)∧β∧dt₁₂₃ = −c ⟨F,β⟩ vol (3e-12); this term vanishes iff β is orthogonal to F. The Hodge Laplacian and the linearised torsion do not mix sectors (Θ' linearity 5e-12; F-component of dΘ'(parallel) is 3e-9 of the F-sector size; wrong controls fail). Every tested mixed boundary term vanishes as R→∞ (Schwartz already 0 at R=10; harmonic tail slopes −2.0 to −3.0; dipole 4-form against that tail −5.8), on the tubes and the rest; a control with an F-component grows like R² (Stokes 9e-7). Order ε² was not started. | CROSS_TERMS_VANISH_NO_LINEAR_MIXING: at order ε, Lemma 4.75's mixed boundary terms vanish in the tested face model; no linear mixing; docs 121–122 stay conditional; not significant |
| 162 | The p+q = 12 sectors of C(CP³), pre-registered (0b52ab6) before code. All seven built (dims 455–2415) and tested two ways with controls. H holds in all seven (no grey call), and every root obeys (λ+3)(λ+4) = Casimir. The predicted integer roots are present: 13 in (4,8) (reached type) and 12 in (6,6), nothing extra. In (4,8) the excess at 13 is 3 (both ways, genuine 3, not gauge), not the 1 the registered CONFIRMED wording needs, so **no registered outcome label applies** (not relabelled). Disclosed: the first lean builder overflowed (noise columns) and was fixed with a relative threshold. | not constructed, not disproven |
| 162 (addendum 1, POST_HOC) | Why the excess is 3 (pre-registered ff723c3; doc 162's verdict is unchanged). Not an artifact, a semisimple triple (three independent simple zeros). It is not specific to order 13: the excess is 3 at both formula roots of all 10 sectors with full-fibre Hom dimensions [1,6,15,20,15,6] and 0 or 1 elsewhere (28 sectors, two ways), so it follows the Hom-space size. The registered symmetry detector failed its own planted control, so no symmetry is claimed. As the source sees it: (4,8) 3 U(2)-invariant and 3 swap-even; (6,6) 3 invariant, 0 swap-even. | not constructed, not disproven |
| 163 | Doc 162 follow-up, pre-registered (6b98502) before any code. (A) The excess-count rule, written down in advance, holds on all 10 new sectors with p+q ≥ 14: e = 3 at both roots in the three full-fibre sectors (12,2), (14,2), (10,4), and e = 1 at both roots in the other seven, including the predicted integer roots 24 in (0,18) and 17 in (2,12); two ways, controls passing, no grey call; (14,4) remains NOT_FEASIBLE as registered. (B) An explicit-group irrep detector, which first passed its planted controls (including the no-symmetry control that failed in doc 162a1), gives NO_SYMMETRY on (4,8) at 13 and (6,6) at 12: no candidate other than the identity preserved the pencil. A 3-fold symmetry was not found within this candidate set; other hidden symmetries are not excluded. (C) ALL_3_REAL in both sectors, both ways (real dimension 3), so a real source can use all 3 modes. Doc 162's verdict and doc 162a1's POST_HOC status are unchanged. | not constructed, not disproven |

## What was ruled out

- **Orbifold shortcuts** (doc 111) and **free quotients of the flag**: no free Heisenberg action exists, and the free Z₃ quotients kill the chiral structure (doc 118).
- **Absorbing the obstructions by bending the cones:** blocked at second order (docs 115–116).
- **A 3D cloud computation of the brane collision:** the problem is genuinely 5D (doc 119).
- **The moved-brane family as an asymptotically conical space with the displacement at rate −7:** negative within the only available framework, though not proven (doc 120).

## Honest current status

- **Not constructed. Not disproven.** No compact or complete G₂ space with three flag cones is known, and none has been built here.
- **The picture that survives** [AN/I]: in brane language, the three-cone shape is a special collision point of three D6-branes. The geometry near the collision is understood exactly (doc 119). The way the branes come apart probably needs a *finite* M-theory circle at infinity (asymptotically locally conical, ALC), rather than the purely conical setting tested in doc 120.
- **No paid compute is justified yet.** The pre-registered go/no-go in doc 119 came out no-go. Doc 120 gave no positive count, so no cost estimate was produced.

## Next step

A free analytic count in the **ALC** setting: a circle-symmetric G₂ space with a finite circle at infinity and three CP³ cone points, starting from the hexagonal (3, 3, −3) brane toy. A positive count there would be the first real evidence that the family exists, and only then would paid computation be worth pricing.

## Labels used

- **Proven:** a mathematical argument given in the doc.
- **Computed:** a numerical or symbolic result from the scripts, with tests.
- **[AN]:** an analogy, for example the brane picture.
- **[I]:** a heuristic.

Every doc lists its own assumptions and failures. Tests for docs 88–120 run with `pytest tests/test_doc*.py` (scripts under `experiments/docNNN/`).

## Update, doc 121: the finite-circle count (December 2026)

**What was asked.** Doc 120 found the "circle grows forever" version of the moved-brane shape over-determined: more conditions than free parameters. Doc 121 redid the count with the M-theory circle staying a fixed size far away. Mathematicians call this ALC; physicists call it finite string coupling.

**What came out.** With a finite circle the bookkeeping balances the other way.
- **The free parameters.** Each of the three branes can slide sideways in 3 directions, which gives 9 parameters.
- **What every solution has anyway.** Six of those just move the whole picture, and 2 more just rotate it.
- **The genuine freedom.** That leaves exactly **one** parameter, plus up to two more from topology: how far the brane is moved compared with the circle size.
- **Doc 120 comparison.** The same count came out −9 there.
- **The geometry it describes.** With the brane moved, the single triple meeting point splits into three meeting points of two branes each, at the corners of an equilateral triangle. Each one looks locally like the CP³ cone.
- **Checks that passed:** this cone is the well-behaved kind the theory needs, and both cone types have the right kind of mode for a finite circle to attach to.

**Verdict.** By the pass/fail rules committed before the computation it is **positive, but conditional**.
- **Why conditional.** The theorems that would make this rigorous are Foscolo–Haskins–Nordström 2017 and 2026. They cover circles that never shrink to zero far away. Here the circle does shrink, along the branes, all the way out to infinity, so the count uses an extension of their theory that nobody has proven. Under doc 120's stricter rule (proven inputs only) it would still be inconclusive.
- **Not significant.** It is the answer the brane picture leads you to expect, since branes like these can move freely, and nothing has been constructed.
- **Thin margin.** The margin is one parameter. If two particular obstructions that are known to be harmless in the older theory turned out to matter here, the sign would flip.

**What it would cost to go further.** A first, conditional estimate for actually computing the shape numerically on rented GPUs is about **$3,000–$8,300** (order of magnitude; details in doc 121).

**Next step (free).** Before spending anything, compute the next correction in the small-circle approximation on the box. It is one linear equation on flat space. If it shows no obstruction, the paid step becomes worth considering.

*Still: not constructed, not disproven.*

## Update, doc 122: the next correction (December 2026)

**What was asked.** Does the +1 from doc 121 survive the next level of approximation? And are the cone-point obstructions really harmless?

**What came out.**
- **The first approximation is exact.** Adding up the three branes' fields solves the leading equations exactly (checked to 2·10⁻¹⁰).
- **At the next level, branes that cross at the hexagonal angle push on each other.** Each brane gets a small kink where it meets another, about 3/16 of the circle size, and must bend.
  - The bending can always be solved for, it stays bounded, and in the triangle the kinks from the two meeting points on each brane cancel far away (the bend fades like 1/distance).
  - The sliding freedom is untouched, so the +1 is unchanged.
  - With the brane not moved, the bends cancel exactly, as the symmetry requires.
  - Branes at the more symmetric "SU(2)" angle do not bend at all, which is the known check.
- **The cone-point obstructions are harmless.** With a finite circle there are three of them (one more than doc 121 said), but the standard argument shows none of them actually restricts anything. The argument needs nothing beyond the assumption already made in doc 121.

**Verdict.** The +1 survives this order: **survives, still conditional**. Not significant, since no sign changed and nothing was constructed.

**Next free target.** The local solution around one crossing point: two branes at finite coupling, whose far field must show exactly this kink. It is a 3-dimensional problem.

*Still: not constructed, not disproven.*

## Update, doc 123: does the three-zero picture force the shape? (December 2026)

**What was asked.** Does Shawn's three-zero picture (+0, −0 and the central junction) *force* the structure of the brane meeting point, or only fit it?

**What came out.**
- **It fits exactly.** An explicit map sends the three branes to 0, 1 and ∞ on a Riemann sphere. The middle brane is the junction, and the brane mirror becomes exactly the swap x ↔ 1/x that exchanges +0 and −0.
- **It forces nothing.** Three marked points on a circle carry no numbers: any three can be moved to 0, 1, ∞.
  - (a) The three-fold symmetry: fits, not forced. The picture's own symmetry is only two-fold.
  - (b) The 60° angles: fit, not forced. They come from supersymmetry, not from the zeros.
  - (c) The circle size and the +1 ratio: fail. The picture has no scale, and the two extremes of the +1 modulus are different objects, so no "self-dual" midpoint exists.
  - (d) The intersection numbers (3, 3, −3): fit, but only as one choice. (1, 1, −1) and (9, 9, −9) fit equally well, and the 3 comes from the hexagonal lattice.

**Verdict.** The picture remains motivation. It is not significant as a derivation.

*Still: not constructed, not disproven.*

## Update, doc 124: the two-brane crossing up close (December 2026)

**What was asked.** Does the local shape exist where two branes cross with a finite circle, and does it reproduce doc 122's kink?

**What came out.**
- **The kink comes out at exactly 3/16 of the circle size.** But any such crossing shape would give the same number, because it is fixed by the far field. So this is a consistency check, not evidence that the shape exists.
- **Even with all its symmetry, the crossing is a 3-dimensional nonlinear problem**, not a simple one-variable equation. Solving it would take a long iterative computation, which was not attempted under the usage budget.

**Verdict.** Inconclusive. Doc 122 stays "survives, conditional". Not significant.

*Still: not constructed, not disproven.*

## Update, doc 124 addendum: the crossing solved at probe level (December 2026)

**What changed.** With the usage limit lifted, one brane was treated exactly and the other as a light "probe" in its field. The crossing shape then has an exact formula.
- **The probe brane is smooth through the crossing.** Far away it is shifted by exactly 3/16 of the circle size, which is the doc 122 kink, now valid to all orders in the first brane's field.
- **Near the crossing the kink is smoothed out** over about half a circle size: the brane meets the other brane at a right angle, then turns to 60°.

**Verdict.** The crossing exists at probe level. The full version, with both branes pulling on each other, is still open; it needs mathematics (a well-posed formulation of the full 3D equations) that is not yet available. Doc 122 is partly upgraded. Not significant on its own.

## Update, doc 125: the fourth special point (December 2026)

**What was asked.** Three points can always be moved to 0, 1, ∞, so they carry no numbers. Does the geometry single out a *fourth* point whose position (cross-ratio) pins something down?

**What came out.**
- **Yes, natural fourth points exist.**
  - The mirror's second fixed point gives the classic value −1.
  - The three-fold symmetry points give e^{±iπ/3}.
  - The branch point of the Calabi–Yau phase gives e^{iπ/3} exactly at the 60° angle.
- **None of them pins anything new.** The first two take the same value for every configuration, so they are automatic. The third just repeats the 60° supersymmetry condition already found in doc 123.
- **The +1 ratio (displacement over circle size) is not pinned.** Any fourth point that involves it is an arbitrary choice, and nothing computed so far selects a value.

**Verdict.** Not significant. Pinning the +1 would need a new physical ingredient, such as a potential for the modulus, not a new point.

## Doc 125 status: the fourth point is parked, not closed (December 2026)

At Shawn's request: doc 125 did **not** rule out a fourth special point. It found that the natural candidates (the mirror point −1, the three-fold points e^{±iπ/3}, and the Calabi–Yau phase point) are automatic or repeat the 60° angle.

- **The question is parked, not closed.** It reopens if any later work finds a *preferred value* of the +1 ratio (displacement over circle size). Such a value would be a physically selected fourth point, and its cross-ratio would then be computed and tested.
- **Doc 126 is the first attempt** to find such a preferred value.

## Open doors (kept up to date; nothing here is closed)

1. **The fully backreacted crossing (doc 124, test E1).** Does the finite-coupling two-brane core with a C(CP³) point exist when both branes act on each other? It exists at probe level; the full version is open.
2. **The far-region assumption (doc 121).** That the ALC deformation theory of FHN26 extends to ends where the circle collapses along branes at infinity. Used in docs 121 and 122; not proven.
3. **The fourth point via energy or dynamics (doc 125 → doc 126).** A preferred value of the +1 ratio would supply a physically selected fourth point.
4. **Higher orders in the circle size (ε², ε³).** Docs 122 and 124 go to order ε, and to all orders in one brane's field at probe level. Interaction effects could first appear at higher order.
5. **Embedding in a compact space.** In the local model, the ratio is boundary data. In a compact G₂ space it becomes a genuine modulus, which flux or instantons could fix (see doc 126).
6. **A richer three-zero structure.** Doc 123 tested the minimal reading only: three points and an involution. A version with a metric, or with the twistor norm of doc 96, was not tested.

## Update, doc 126: what fixes the +1 ratio? (December 2026)

**What was asked.** Is there an energy, volume, flux or stability effect that picks a preferred value of the +1 ratio (displacement over circle size)? A preferred value would reopen doc 125's fourth point.

**What came out** (each result checked two independent ways):
- **In the local model, the ratio is a setting, not a moving part.** Changing it changes the geometry all the way out to infinity, at infinite cost (the size of the change grows like R³). So it is fixed by whatever larger space the model sits inside, not by anything local.
- **The tested quantities do not depend on the ratio:** the torsion potential (zero), the volume through second order (only a cutoff artefact), and the brane charges.
- **New handle.** The triangle between the three crossing points lifts to a calibrated 3-sphere of volume 6√3·π·ε·|a|². It is the only quantity found that depends on the displacement.
- **If flux can thread that 3-sphere** (in a compact embedding, an assumption), it gives the displacement a mass and pins **a = 0**, the undisplaced triple point. That is an endpoint, not an interior value. The triangle's membrane instanton gives a Yukawa coupling, not a potential.

**Verdict.** No interior preferred value found by these methods. Not significant. The doc 125 fourth point stays **parked, not closed**.

**Open doors added by doc 126:**
- a compact embedding with flux plus a pure-moduli instanton or gaugino condensate, which could give an interior value;
- interaction effects at third order in the circle size;
- matter vevs acting through the triangle Yukawa.

## Update, doc 127: a toy compact space (December 2026)

**What was asked.** Put the three-brane crossing inside a toy compact space, a six-torus, so the +1 ratio becomes a genuine moving part. Then test whether flux on the triangle 3-sphere, plus an instanton on a different 3-cycle away from the matter, gives the ratio a preferred value.

**What came out** (each result checked two ways):
- **In the compact toy the ratio is a real modulus.** Its kinetic term is finite.
- **With assumed ingredients, an interior minimum exists:** flux plus a non-perturbative term on a strip between our brane and a hidden parallel brane.
- **If the circle size is also allowed to move, the minimum sits where the hidden brane is exactly halfway** between the triple point and our brane. That is a classical "harmonic" cross-ratio of ½, a candidate fourth point.
- **But this needs the simplest (global-SUSY) treatment.** In a toy supergravity check, the halfway point was not found by two methods. The ratio itself is never fixed to a pure number: it changes with the input strengths.

**Verdict.** Conditional; not significant. The doc 125 fourth point was **reopened conditionally, then parked again**: a dynamically selected point with a special cross-ratio does exist in the simplest treatment, but it has not survived a consistent supergravity check.

## Open doors (updated after doc 127; nothing is closed)
1. The fully backreacted crossing (doc 124, E1).
2. The far-region assumption (doc 121).
3. **The fourth point via dynamics:** the doc 127 harmonic point a* = 2D. It needs a consistent supergravity treatment, plus a justification of the strip instanton (its zero modes) or a hidden gaugino condensate.
4. Higher orders in the circle size (ε², ε³) and the interactions they bring.
5. A consistent compact model: tadpoles and the real Kähler potential, which the doc 127 toy skipped.
6. Matter vevs acting through the triangle Yukawa coupling.
7. A richer three-zero structure (metric or twistor norm; doc 123).

## Update, doc 128: a consistent version of the toy (December 2026)

**What was asked.** Make the doc 127 toy consistent. Embed the crossing in a real orientifold with tadpoles cancelled, and derive the actual supergravity Kähler potential, including the brane-position coupling. Then re-test the halfway point and any other special cross-ratio. In parallel, check whether the strip instanton can contribute at all, with a hidden gaugino condensate as the backup.

**What came out** (each result checked two ways):
- **The crossing fits naturally into a known orientifold:** the hexagonal T⁶/(Z3×ΩR) model of Blumenhagen–Görlich–Körs (hep-th/9912204). The three branes are one brane plus its two Z3 images. The orientifold reflection is exactly doc 123's mirror.
- **Tadpole cancellation leaves room for exactly two dynamical branes:** ours and one hidden brane. The hidden brane of doc 127 is required, and there is no room for anything more.
- **Kähler potential derived.** Its closed-string weight matches M-theory (7), and the brane-position metric has the expected DBI scaling.
- **The strip instanton does not contribute to the superpotential.** Not found by zero-mode counting: it has an extra one-form zero mode, and it comes in a 2-dimensional family, so it is not rigid.
- **Backup:** no hidden gauge group is asymptotically free (beta coefficients −12 or 0), so no gaugino condensate was found.
- **Supergravity retest:** there is no supersymmetric vacuum (an algebraic contradiction, confirmed by a numerical root search). The potential is positive and runs away to weak coupling. No critical point was found, and none of the special cross-ratios ½, −1 or 2 appears.

**Verdict.** NOT_FOUND by these methods, as pre-registered. Not significant. The doc 125 fourth point stays **parked, not closed**.

## Open doors (updated after doc 128; nothing is closed)
1. The fully backreacted crossing (doc 124, E1).
2. The far-region assumption (doc 121).
3. **The fourth point via dynamics, now through fluxes:** IIA flux stabilization (DeWolfe–Giryavets–Kachru–Taylor, hep-th/0505160; checked; same Z3 orientifold family). Fluxes give W a dependence on S and T, which removes the doc 128 runaway, and they change the brane count allowed by the tadpole. Add the open brane modulus and re-test the cross-ratios. **This is the best next free step.**
4. Orbifolds with N=2 sectors, where one-loop corrections depend on brane positions.
5. A hidden brane in a different minimal-volume class (not parallel to ours), so that the strip becomes a rigid disk.
6. Higher orders in the circle size (ε², ε³) and the interactions they bring.
7. Matter vevs acting through the triangle Yukawa coupling.
8. A richer three-zero structure (metric or twistor norm; doc 123).

## Update, doc 129: adding fluxes (December 2026)

**What was asked.** Add the type IIA fluxes of DeWolfe–Giryavets–Kachru–Taylor (hep-th/0505160) to the Z3 orientifold. Recheck the tadpole and the number of mobile branes. Include our brane's position, then re-test for a stable vacuum and a special cross-ratio, and compare with the three-zero map.

**What came out** (each result checked two ways):
- **With flux, the tadpole allows at most one mobile brane: ours.** The hidden brane that doc 127's strip needed is excluded.
- **A stable vacuum exists** (supersymmetric AdS, all closed-string moduli fixed). Its mass spectrum matches DGKT's own formula, which is an independent check of the setup.
- **The fluxes do not depend on the brane position directly.** But in this vacuum supersymmetry forces the brane to sit on the orientifold plane, so the triangle size a = 0 and the three branes meet at one point. The position mode is stable (m²L² = −2, above the stability bound). The Wilson line stays flat.
- **No special interior cross-ratio** (½, 2, e^{iπ/3}) was found within the BGK/DGKT framework. A flipped-sign non-supersymmetric branch also sits at a = 0.

**Three-zero test (our own test, not decided by the borrowed tools).** a = 0 is the fixed point of the doc 123 mirror (the +0 ↔ −0 swap). The vacuum picks the mirror-symmetric configuration, which is an endpoint, not a new number. −1 is automatic (doc 125), so it carries no information.

**Translation and assumptions.** The doc lists exactly how the three-cone / three-zero setup maps into the borrowed framework (checked two ways). It also lists every assumption the framework adds that Shawn's idea does not need: the orientifold, N=1 supersymmetry, the specific flux quanta, smeared sources, type IIA instead of the M-theory lift, the local open-string Kähler potential, and classical W only. Each conclusion is tied to the assumptions it uses.

**Verdict.** ENDPOINT_ONLY within BGK/DGKT. Not significant. The doc 125 fourth point stays **parked, not closed**.

## Open doors (updated after doc 129; nothing is closed)
1. **Frameworks without the borrowed assumptions:** the M-theory G2/ALC description directly (no orientifold, no smeared sources), localized-source flux solutions, and non-supersymmetric settings. The doc 129 result does not reach these.
2. The fully backreacted crossing (doc 124, E1), and the far-region assumption (doc 121).
3. The periodic / multi-branched open-string Kähler potential (Carta–Marchesano–Staessens–Zoccarato, 1606.00508): other symmetric brane positions on other flux branches.
4. Position lifting by worldsheet instantons or backreaction (Marchesano–Regalado–Zoccarato, 1410.0209), and matter vevs through the triangle Yukawa coupling.
5. Orbifolds without DGKT's second Z3, where fluxes couple to the brane position directly.
6. Orbifolds with N=2 sectors (position-dependent loop corrections).
7. Higher orders in the circle size (ε², ε³).
8. A richer three-zero structure (metric or twistor norm; doc 123).

## Update, doc 130: the brane position in M-theory itself (December 2026)

**What was asked.** Redo the brane-position test directly in the M-theory G2/ALC description (no orientifold, no smeared sources). Does the +1 knob get fixed, and where? Is doc 129's a = 0 point also preferred here? Does the periodic form of the position's Kähler potential allow other symmetric positions?

**What came out** (each result checked two ways):
- **Without flux, the knob is not fixed** (local G2/ALC: no potential at all).
- **With M-theory flux through the triangle 3-sphere, the knob is fixed at a = 0.** This is supersymmetric flat space with the other moduli left free. It is a second, independent route to the same point as doc 129.
- **Doc 129's AdS mechanism does not carry over.** It relies on the Romans mass, which M-theory does not have. With flux on every cycle and a real Freund–Rubin constant, no supersymmetric vacuum was found within this toy framework. A control run with a complex constant finds one, again at a = 0, which confirms the solver works.
- **a = 0 is always a critical point by symmetry**, because it is the mirror's fixed point. Whether it is the actual vacuum depends on the setting; so far it is in every case where a vacuum exists.
- **The periodic form gives exactly one other symmetric position:** the half-period point, where the brane is halfway around its circle and the triangle is non-degenerate. It is symmetric only if the fluxes are tuned (N_Δ = −kN₀). Without tuning it is not even a critical point.

**Three-zero test (our own test).** Mapping the brane's circle by x = e^{2πiy/L} turns the mirror into Shawn's x ↔ 1/x. The two symmetric positions land at its fixed points: x = +1 (a = 0) and x = −1 (the half-period point, doc 125's automatic harmonic value). This follows from the symmetry and gives no new number. The physics is which point a vacuum picks: x = +1 every time so far.

**Translation and assumptions.** The doc lists the mapping (checked two ways) and the assumptions this framework still adds: N=1 supergravity, the toy period space instead of an explicit compact G2, illustrative fluxes and normalisations, the Heisenberg periodic form, and no membrane instantons or light states at the singular a = 0 point. Each conclusion is tied to what it needs.

**Verdict.** a = 0 is selected wherever a vacuum was found (DGKT AdS; M-theory with triangle flux), by different mechanisms. It is a symmetric critical point in any mirror-invariant setting. Not significant as new physics. The doc 125 fourth point stays **parked, not closed**.

## Open doors (updated after doc 130; nothing is closed)
1. **An explicit compact G2** (Joyce or twisted connected sum) containing the hexagonal triple, with true periods instead of a toy, and frameworks without N=1 supersymmetry.
2. Membrane instantons, and light states at the singular a = 0 point (where the triangle 3-sphere collapses).
3. The tuned half-period point x = −1 (N_Δ = −kN₀): does a full vacuum sit there?
4. The fully backreacted crossing (doc 124, E1), and the far-region assumption (doc 121).
5. Position lifting by worldsheet instantons or backreaction, and matter vevs through the triangle Yukawa coupling.
6. Orbifolds without DGKT's second Z3, and orbifolds with N=2 sectors.
7. Higher orders in the circle size (ε², ε³).
8. A richer three-zero structure (metric or twistor norm; doc 123).

## Update, doc 131: a real compact G2 space, instantons, and the a = 0 point (December 2026)

**What was asked.** Put the brane triple in an explicit compact G2 space so the periods are real. Add membrane instantons on the triangle 3-sphere. Analyse the singular a = 0 point, and test whether a vacuum can sit at the tuned point x = −1.

**What came out** (each result checked two ways):
- **An explicit compact space works:** T⁷/S3, a flat G2 orbifold built from the hexagonal tori and the brane reflections. It is the M-theory version of the doc 128 orientifold (Kachru–McGreevy correspondence).
- **Its real periods reproduce doc 130's model exactly** on the diagonal slice (to 1e-12). So doc 130's results no longer rest on a toy there. There are 7 untwisted periods, not the 10 predicted; the prediction was wrong and is disclosed.
- **a = 0 is the orbifold point**, and moving the brane = resolving a singular locus. The counts match the string picture: 2 mobile branes, SU(2)×SU(2) = SO(4), 3 moduli each.
- **Membrane instantons do not move the vacuum off a = 0.** They always come with the intersection matter, so with that matter at zero they do nothing. 10/10 numerical runs stay at a = 0.
- **Open issue at a = 0.** The instanton action vanishes there and a light SU(2)×SU(2) gauge sector appears. The flux gives one adjoint field a mass; the remaining SU(2) is asymptotically free (b = +2), and its strong dynamics could in principle change things. Not computed.
- **x = −1 is not selected.** The flux tuning that would make it symmetric actually makes the brane position completely flat, so every position is equally good. With the physical real constant, no vacuum was found at x = −1.

**Verdict.** a = 0 survives membrane instantons at the level of the superpotential, now in an explicit compact G2 orbifold. Not significant as new physics. The doc 125 fourth point stays **parked, not closed**.

## Open doors (updated after doc 131; nothing is closed)
1. **Strong dynamics at a = 0:** SU(2) with 2 adjoints after the flux mass. Does it shift or lift the a = 0 vacuum?
2. A smooth, resolved holonomy-G2 version (Joyce-type resolution of the singular loci and the 6 S3 points, or a twisted connected sum).
3. The 3 mixed untwisted periods and the twisted periods off the diagonal slice.
4. Membrane-instanton rigidity and zero modes, and other associative cycles.
5. Frameworks without N=1 supersymmetry; the fully backreacted crossing (doc 124, E1); the far-region assumption (doc 121).
6. Position lifting by worldsheet instantons or backreaction; matter vevs through the triangle Yukawa coupling.
7. Higher orders in the circle size (ε², ε³).
8. A richer three-zero structure (metric or twistor norm; doc 123).

## Update, doc 132: strong dynamics at a = 0 (December 2026)

**What was asked.** Doc 131 left one issue: at a = 0 the leftover SU(2) is asymptotically free. Could its strong dynamics move or lift a = 0?

**What came out** (each result checked two ways):
- **No superpotential can be generated.** The leftover theory has an exact R-symmetry and an exact flavour symmetry, and no allowed function has the right charges.
- **The exact (Seiberg–Witten-type) superpotential agrees.** Dorey's exact superpotential for mass-deformed N=4 also vanishes when only one adjoint is massive. As a validation, the code reproduces Dorey's 3 known vacua when all masses are on.
- **So the knob stays exactly at a = 0** in the full quantum theory: ⟨Tr Φ₃²⟩ = 0.
- **The strong coupling at a = 0 is harmless:** it is a conformal fixed point (Leigh–Strassler), not a runaway or a gap.
- The other two brane moduli remain flat; nothing new is selected among them.
- **Three-zero test:** with one mass, neither x = +1 nor x = −1 is newly selected on the leftover branch. Recorded, not claimed: if all three adjoints were massive, Dorey's Higgs vacuum sits exactly at the half period, x = −1. It is not yet known whether our fluxes can do that, or whether that torus is our brane circle.

**Verdict.** a = 0 survives fully within rigid N=1 gauge theory. Not significant as new physics. The doc 125 fourth point stays **parked, not closed**.

## Open doors (updated after doc 132; nothing is closed)
1. **N=1* door:** can fluxes mass all three adjoints? If so, does Dorey's Higgs vacuum at x = −1 map onto our brane circle?
2. Stabilising the leftover flat brane moduli Φ₁, Φ₂.
3. Gravity-suppressed and symmetry-breaking corrections in the compact model.
4. A smooth, resolved holonomy-G2 version (Joyce resolution or twisted connected sum); periods off the diagonal slice; instanton zero modes.
5. Frameworks without N=1 supersymmetry; the fully backreacted crossing (doc 124, E1); the far-region assumption (doc 121).
6. Position lifting by worldsheet instantons or backreaction; matter vevs through the triangle Yukawa coupling.
7. Higher orders in the circle size (ε², ε³).
8. A richer three-zero structure (metric or twistor norm; doc 123).

## Update, doc 133: all three masses, and Dorey's x = −1 (December 2026)

**What was asked.** Can fluxes on the G2 orbifold give masses to all three brane moduli? If so, the exact theory has a vacuum at x = −1. Is that our brane circle?

**What came out** (each result checked two ways):
- **Yes, the masses are allowed** within this framework. The same triangle exists in every torus, and there is no flux limit (tadpole). Torus 1 is equivalent to the others by its local geometry, not by a symmetry.
- **But Dorey's x = −1 is not on our brane circle.** It lives on a different torus: the one set by the gauge coupling (T0) and by a Wilson line around a spacetime circle. Our brane circle is set by T1. The two can only coincide by tuning.
- **On our brane circle the vacua sit at or near x = +1**, as long as the gauge-theory description is valid. A crude extrapolation reaches x = −1 only at very small volumes, where the description breaks down. That is recorded as an open door, not a result.
- **A genuine shared structure:** Shawn's mirror x ↔ 1/x is the same SU(2) Weyl reflection on both tori. That is why x = ±1 are special on both.
- **Two cautions.** With all three masses, a = 0 can no longer hold in every vacuum. And any vacuum with nonzero W runs away once the volumes are dynamical, so the masses shrink back toward the doc 132 situation.

**Verdict.** Masses allowed; x = −1 on the brane circle not found within the T⁷/S3 + N=1 framework. Not significant as new physics. The doc 125 fourth point stays **parked, not closed**.

## Open doors (updated after doc 133; nothing is closed)
1. **Polarised-brane / small-volume door:** a full brane (Myers-type) description of the polarised Higgs vacuum at order-one volumes, where it could reach the half period.
2. **C(τ) door:** an N=1* vacuum with W_eff = 0 that avoids the runaway (needs the compact completion).
3. **Tuned coincidence:** where the gauge-coupling torus and the brane torus have the same shape.
4. Stabilising all brane moduli and volumes; gravity-suppressed corrections.
5. A smooth, resolved holonomy-G2 version (Joyce resolution or twisted connected sum); periods off the diagonal slice; instanton zero modes.
6. Frameworks without N=1 supersymmetry; the fully backreacted crossing (doc 124, E1); the far-region assumption (doc 121).
7. Position lifting by worldsheet instantons or backreaction; matter vevs through the triangle Yukawa coupling.
8. Higher orders in the circle size (ε², ε³); a richer three-zero structure (metric or twistor norm; doc 123).

## Update, doc 134: is there an all-three-masses vacuum with W = 0? (December 2026)

**What was asked.** Doc 133 left one escape from the runaway: a vacuum with zero superpotential, which depends on an undetermined constant in Dorey's exact result.

**What came out** (each result checked two ways):
- **The constant is fixed to zero** if the S-duality of the gauge sector (which acts on the volume T0 of the fixed 3-torus) is a symmetry of the compact model.
- **With that, W vanishes only at special couplings** (the j = 1728 points). The Higgs vacuum, the one at x = −1 on Dorey's torus, has W = 0 only at strong coupling, τ = (±1 + i)/2.
- **At every such point the gluino condensate keeps the T0 F-term nonzero,** so none of them is a supersymmetric vacuum. The all-three-masses vacua run away, and the masses flow back to zero, where doc 132's a = 0 holds.

**Verdict.** No supersymmetric W = 0 vacuum within the T⁷/S3 + N=1 supergravity framework, assuming S-duality on T0. Not significant as new physics. The doc 125 fourth point stays **parked, not closed**.

## Open doors (updated after doc 134; nothing is closed)
1. **S-duality assumption:** if the compact model breaks it, the constant is free, and a tuned double zero is still possible.
2. Non-supersymmetric minima near the W = 0 points; a wider bulk-flux AdS search with three masses.
3. **Tuned-coincidence slice** (doc 135, next).
4. **Fully backreacted two-brane crossing** (doc 124, E1; queued).
5. **A dynamically fixed fourth point** that survives a supergravity check (queued).
6. **A smooth, resolved compact G2 version** (Joyce resolution or twisted connected sum; queued).
7. **Richer three-zero structure:** a metric or the doc 96 twistor norm on +0, −0, 0∼∞ (queued).
8. Polarised brane at small volume (deferred by Shawn); stabilising brane moduli and volumes; frameworks without N=1 supersymmetry; the far-region assumption (doc 121); higher orders in the circle size.

## Update, doc 135: when the two tori have the same shape (December 2026)

**What was asked.** On the special slice where the gauge-coupling torus and the brane torus have the same shape, does Dorey's x = −1 land on our brane circle's x = −1?

**What came out** (each result checked two ways):
- **The slice exists.** It is one complex condition on the volumes.
- **On it, there are 6 ways to identify the two tori.** In 2 of them the brane's half period lands on the Higgs point (x = −1); in the other 4 it lands on one of the two confining vacua.
- **Nothing picks the slice or the identification.** No symmetry of the orbifold swaps the two cycles, and the volumes keep running through the slice.
- **Recorded as a parallel only:** the 6 identifications permute the three half periods as S3, the same abstract group as the orbifold and as permutations of the three zeros. No map between them was found.

**Verdict.** A shape coincidence, not a physical selection, within the T⁷/S3 + N=1 framework. Not significant as new physics. The doc 125 fourth point stays **parked, not closed**.

## Open doors (updated after doc 135; nothing is closed)
1. **Fully backreacted two-brane crossing** (doc 124, E1). Next.
2. **A dynamically fixed fourth point** that survives a supergravity check. Queued.
3. **A smooth, resolved compact G2 version** (Joyce resolution or twisted connected sum). Queued.
4. **Richer three-zero structure:** a metric or the doc 96 twistor norm on +0, −0, 0∼∞. Queued.
5. U-dualities that could exchange the T0 and T1 cycles; moduli stabilisation that lands on the slice.
6. The S-duality assumption behind C = 0 (doc 134); non-supersymmetric minima near the W = 0 points.
7. Polarised brane at small volume (deferred by Shawn); stabilising brane moduli and volumes; frameworks without N=1 supersymmetry; the far-region assumption (doc 121); higher orders in the circle size.

## Update, doc 136: the fully backreacted two-brane crossing (December 2026)

**What was asked.** The open item from doc 124: the exact geometry where two branes cross, including their full gravitational backreaction.

**What came out** (each result checked two ways):
- **In the conical regime it is known exactly.** Atiyah and Witten showed that a known G2 cone (the cone on CP³) reduces to exactly two branes crossing at the supersymmetric 60° angles our docs use. Its smooth version gives the recombined brane, shaped like a sphere times a line.
- **Our doc 124 probe matches both.** Its "through the crossing" branch is the cone, and its "recombined" branch has the same S²×R shape as the smoothing. The symmetry also matches (U(1)×Sp(1)).
- **Bonus:** Atiyah and Witten's next example (the cone on SU(3)/U(1)²) is exactly the three-brane case, with the triangle superpotential Φ₁Φ₂Φ₃ we found in docs 129–131.
- **Still open:** the version with a finite circle at infinity. That is E1 proper, a hard 3-dimensional problem.

**Verdict.** The conical limit is exact and matches the probe; E1 proper stays open. Not significant as new physics. The doc 125 fourth point stays **parked, not closed**.

## Open doors (updated after doc 136; nothing is closed)
1. **A dynamically fixed fourth point** that survives a supergravity check (doc 137, next).
2. **A smooth, resolved compact G2 version** (Joyce resolution or twisted connected sum). Queued.
3. **Richer three-zero structure:** a metric or the doc 96 twistor norm on +0, −0, 0∼∞. Queued.
4. **E1 proper:** the finite-circle (ALC) interpolation of the crossing; the three-brane analogue (cone on SU(3)/U(1)²) at finite circle.
5. U-dualities exchanging the T0 and T1 cycles; the S-duality assumption behind C = 0 (doc 134); non-supersymmetric minima.
6. Polarised brane at small volume (deferred by Shawn); stabilising brane moduli and volumes; frameworks without N=1 supersymmetry; the far-region assumption (doc 121); higher orders in the circle size.

## Update, doc 137: E1 proper, the crossing with a finite circle (December 2026)

**What was asked.** Shawn's top priority: the two-brane crossing with a *finite* M-theory circle at infinity, attacked with free methods only (ODE reduction, the FHN ALC theory, and perturbing the Atiyah–Witten cone).

**What came out** (each result checked two ways):
- **No shortcut to ODEs.** Keeping the circle allows at most a 4-dimensional symmetry, so the problem stays a PDE in 3 variables.
- **The standard ALC theory doesn't cover it as stated.** FHN's theory assumes the circle never shrinks far away. Here it shrinks along branes that go out to infinity. It would need extending, or a variant with compact branes.
- **The small-crossing expansion is set up.** The finite circle shows up as one clean correction of size (r/κ)², checked against Taub-NUT and against our doc 124 probe.
- **What decides it next (free):** whether the cone on CP³ has the right kind of rate-2 deformation with the reduced symmetry. That is a representation-theory calculation, not a compute job.
- **Cost if we ever go all the way:** only the final 3-variable nonlinear solve might need paid compute. That is about $20–150 per attempt in the cloud, and only worth it after the free steps. Nothing paid was started.

**Verdict.** Structure mapped; E1 proper is not decided. Not significant. The doc 125 fourth point stays **parked, not closed**.

## Open doors (updated after doc 137; nothing is closed)
1. **E1 proper, next free step:** the rate-2 deformation (indicial-root) test on the cone on CP³ with U(1)×Sp(1) symmetry. After that, extend ALC theory to branes reaching infinity, or use a compact-brane variant with net brane charge. The full solve is costed; ask before any paid run.
2. **A dynamically fixed fourth point** that survives a supergravity check (doc 138, next).
3. **A smooth, resolved compact G2 version** (Joyce resolution or twisted connected sum). Queued (doc 139).
4. **Richer three-zero structure:** a metric or the doc 96 twistor norm on +0, −0, 0∼∞ (doc 140), with an optional hyperreal reading kept separate.
5. The three-brane analogue (cone on SU(3)/U(1)²) at finite circle; U-dualities exchanging the T0 and T1 cycles; the S-duality assumption behind C = 0 (doc 134); non-supersymmetric minima.
6. Polarised brane at small volume (deferred by Shawn); stabilising brane moduli and volumes; frameworks without N=1 supersymmetry; the far-region assumption (doc 121); higher orders in the circle size.

## Update, doc 137b: the rate-2 test at the crossing (December 2026)

**What was asked.** Doc 137 said the finite circle must show up near the crossing as a "rate-2" deformation of the Atiyah–Witten cone, with the circle's symmetry. Does such a deformation exist?

**What came out** (each result checked two ways):
- **No.** Every rate-2 deformation of the cone is just a change of coordinates (pure gauge), in every symmetry sector. A proven bound shows the search was complete.
- **So doc 137's rate-2 condition was too strong.** It came from a 4-dimensional analogy that doesn't carry over to the G2 cone. This does not rule out the finite-circle crossing.
- **What is actually allowed near the crossing:** deformations at rates 1, 2.18, 2.62 and 3 that respect the circle symmetry and the swap of the two branes. Each has one free coefficient, and the lowest is at rate 1.
- **Why it helps:** it gives the exact boundary condition at the crossing for any future full solve. It is free, and no paid compute is needed for it.

**Verdict.** No genuine rate-2 mode; doc 137 corrected; the tip boundary condition is set up. Not significant as new physics. Exploratory runs preceded the criteria file, and this is disclosed. The doc 125 fourth point stays **parked, not closed**.

## Open doors (updated after doc 137b; nothing is closed)
1. **E1 proper:** the global finite-circle solve with the doc 137b tip condition (one free coefficient at rate 1); whether the allowed modes are obstructed at second order; extending ALC theory to branes reaching infinity. The full solve is costed in doc 137; ask before any paid run.
2. **A dynamically fixed fourth point** that survives a supergravity check (doc 138, next).
3. **A smooth, resolved compact G2 version** (Joyce resolution or twisted connected sum). Queued (doc 139).
4. **Richer three-zero structure:** a metric or the doc 96 twistor norm on +0, −0, 0∼∞ (doc 140), with an optional hyperreal reading kept separate.
5. The three-brane analogue (cone on SU(3)/U(1)²) with the doc 137b method; U-dualities exchanging the T0 and T1 cycles; the S-duality assumption behind C = 0 (doc 134); non-supersymmetric minima.
6. Polarised brane at small volume (deferred by Shawn); stabilising brane moduli and volumes; frameworks without N=1 supersymmetry; the far-region assumption (doc 121); higher orders in the circle size.

## Update, doc 137c: does the crossing's lowest mode survive at second order? (December 2026)

**What was asked.** Doc 137b found that the gentlest allowed change to the crossing is a "rate-1 squashing" of the Atiyah–Witten cone. A finite-circle solution would likely need it. Does it still work once nonlinear (second-order) effects are included?

**What came out** (each result checked two ways):
- **Yes, through second order.** The needed second-order correction exists in every piece of the problem, without any logarithmic terms.
- **The test is real, not automatic.** Random made-up sources fail it, and pure coordinate-change modes pass it, as they must.
- **Next hurdle:** third order, where a genuine mode at the same rate could cause trouble. That is still free to check but needs more code.
- The criteria file was committed before any code this time, per Shawn's rule.

**Verdict.** Survives at second order; door one stays open. Not significant on its own. The doc 125 fourth point stays **parked, not closed**.

## Open doors (updated after doc 137c; nothing is closed)
1. **E1 proper:** third-order check of the rate-1 mode (rate 3, resonant with a genuine (2,2) mode); the other allowed modes at second order; then the global finite-circle solve (costed in doc 137; ask before any paid run).
2. **A dynamically fixed fourth point** that survives a supergravity check (doc 138, next).
3. **A smooth, resolved compact G2 version** (Joyce resolution or twisted connected sum). Queued (doc 139).
4. **Richer three-zero structure:** a metric or the doc 96 twistor norm on +0, −0, 0∼∞ (doc 140), with an optional hyperreal reading kept separate.
5. The three-brane analogue (cone on SU(3)/U(1)²) with the doc 137b method; U-dualities exchanging the T0 and T1 cycles; the S-duality assumption behind C = 0 (doc 134); non-supersymmetric minima.
6. Polarised brane at small volume (deferred by Shawn); stabilising brane moduli and volumes; frameworks without N=1 supersymmetry; the far-region assumption (doc 121); higher orders in the circle size.

## Wording audit (add-only, after doc 137c; Shawn's rule: no assumptions, no door closed prematurely)

Some earlier lines on this page read as closed ("ruled out", "no", "coincidence", "forces", "fail", "not pinned"). Nothing above has been deleted or edited. Each such line is restated here as **"not found within framework X"**, together with the frameworks that have not been tested and that keep the door open.

| Earlier wording | Restated as | Untested frameworks that keep it open |
|---|---|---|
| "What was ruled out": orbifold shortcuts (doc 111) | Isolated cone points were not found within standard Joyce/Kummer-type orbifold resolutions. | Twisted connected sums with singular pieces; Joyce–Karigiannis-type gluing; conically singular gluing via FHN ALC theory; non-orbifold constructions. |
| "What was ruled out": free quotients of the flag (doc 118) | Not found within free homogeneous quotients (Heisenberg, free Z₃). | Non-free quotients; inhomogeneous nearly-Kähler links (Foscolo–Haskins); other cross-sections. |
| "What was ruled out": bending the cones is blocked at second order (docs 115–116) | Blocked within Foscolo's second-order obstruction framework for the homogeneous flag link with Z₃ symmetry. | Symmetry-breaking deformations; ALC (finite-circle) matching instead of conical gluing; replacing flag cones by other singularity models (e.g. the CP³ cones of doc 119). |
| "What was ruled out": a 3D cloud computation (doc 119) | Not decidable within a 3D reduction, because the problem is 5D. | The full 5D problem; other symmetry ansätze. |
| "What was ruled out": moved-brane family at rate −7 (doc 120) | Negative within the AC (growing-circle) count using an unproven mixed Karigiannis–Lotay theory. | The ALC count (doc 121: positive, conditional); other rates; a proven version of the theory. |
| Doc 113: "no space with more than one cone" | Not found within the only computable symmetry class. | Lower-symmetry classes, which have not been computed. |
| Doc 114 row: "the three-fold balance forces equal sizes" (the balanced state) | Equal sizes are forced within the symmetric toy only. | Unequal sizes with the Z₃ symmetry broken; non-toy compact models. |
| Doc 119: "go/no-go came out no-go" | No paid run is justified within doc 119's pre-registered criteria. | Later free results (docs 121–137c) can re-open the question; the doc 121 and doc 137 cost estimates stand. |
| Doc 123: "forces nothing"; "(c) the +1 ratio: fail" | Not forced within the Möbius three-point framework, which has no scale. | Metrics or twistor norms on the three zeros (doc 140); hyperreal readings; dynamics. |
| Docs 125–127: "the +1 ratio is not pinned" | Not pinned within the local model, the toy compact embedding, and BGK/DGKT. | Non-supersymmetric potentials; supergravity/higher-derivative corrections; U-duality; other fluxes; finite-circle three-brane dynamics. The fourth point stays parked, not closed. |
| Doc 128: "no supersymmetric vacuum; runaway" | Not found within the BGK orientifold toy with N=1 supergravity and the listed sources. | Further non-perturbative effects; uplifts; non-supersymmetric minima. |
| Doc 130: "no supersymmetric vacuum within this toy" | Not found within the M-theory G2 toy with real Freund–Rubin constant and flux on every cycle. | Complex or other flux choices; instanton corrections beyond doc 131; non-supersymmetric minima. |
| Doc 131: "x = −1 is not selected" | Not selected within T⁷/S3 with membrane instantons at superpotential level. | Other fluxes; non-supersymmetric effects; U-duality; Kähler-potential corrections. |
| Doc 134: "no supersymmetric W = 0 vacuum" | Not found within T⁷/S3 + N=1 supergravity, **assuming S-duality on T0**. | Dropping that assumption (C ≠ 0); non-supersymmetric minima; supergravity corrections. |
| **Doc 135: "a shape coincidence, not a physical selection"** | **Doc 135 found no selection mechanism within its framework** (orbifold normaliser symmetries plus the doc 134 runaway F-term). **It did not prove that the slice is a coincidence.** | U-dualities exchanging the T0 and T1 cycles; flux potentials with moduli stabilisation; the gluino condensate together with stabilisation; supergravity corrections; non-supersymmetric minima. Doc 138 tests several of these. |
| Doc 137b: "doc 137's rate-2 condition fails" | No genuine rate-2 mode within the Karigiannis–Lotay linear framework on the Atiyah–Witten cone. E1 itself stays open, with allowed modes at other rates. | Non-homogeneous gauges; the global ALC solve. |

Negatives on this page should be read in this sense throughout: **"not found within the stated framework"**, never "impossible".

## Update, doc 138: is the coincidence slice selected by dynamics? (December 2026)

**What was asked.** Doc 135 showed no selection within its framework; it did not prove a coincidence (see the wording audit above). Doc 138 asked whether anything dynamical picks the slice where the gauge-coupling torus and the brane torus have the same shape, or the identification that puts Dorey's Higgs vacuum on the brane half period.

**What came out.**
- **No symmetry does it.** The two directions have different curvature in moduli space, and the tested corrections never equalise them, so no symmetry has the slice as its fixed set. Checked two ways, and a symmetric control model passes.
- **The potential does not do it.** In every framework (flux, gluino condensate, racetrack, corrected Kähler potential, uplift), most of the force at slice points points off the slice.
- **x = −1 on the brane circle is special only with tuned flux** (doc 130's condition), not generically.
- **The vacuum census had no data.** All 240 searches ran away to large volume, so this check could neither confirm nor rule out clustering on the slice. One exploratory vacuum found separately sits off the slice.

**Verdict.** Selection mechanism **not found within the five tested frameworks**. Not significant. Not a proof of coincidence: U-dualities, a dedicated vacuum census, derived quantum corrections and non-geometric fluxes are untested.

**Open doors after doc 138:**
1. Door one (E1): third order at rate 3 (doc 137c).
2. U-dualities exchanging the T0 and T1 cycles.
3. A dedicated vacuum census (free, hours).
4. Doc 139: a smooth resolved G2 (Joyce resolution or TCS).
5. Doc 140: a metric or twistor norm on the three zeros.
6. The doc 125 fourth point stays **parked, not closed**.

*Still: not constructed, not disproven.*

## Update, doc 137d: the rate-1 squashing mode at third order (December 2026)

**What was asked.** Doc 137c showed the rate-1 squashing mode of the crossing survives at second order. At third order the equations are resonant: a genuine rate-3 mode exists in the same symmetry sector, so the cubic source could in principle have hit an obstruction.

**What came out.**
- **No obstruction at third order.** A rate-3 correction exists in every sector the cubic source reaches, with no log terms. In the resonant sector the obstruction coefficient is zero to round-off (about 7e-15).
- **The test has teeth.** The source there is clearly nonzero, pure-gauge controls pass, and random sources fail.
- **A bug was found and fixed during development** (a stray complex conjugate in the cubic restriction). With it, the controls failed; after the fix, they pass to round-off. This is disclosed in the doc.
- **Limits.** Third order only (all orders not shown), only the rate-1 mode switched on, and a local expansion at the tip. A finite-difference tolerance in one sub-check was just above the pre-registered value (1.06e-5 vs 1e-5); the exact derivatives were verified independently.

**Verdict.** The rate-1 mode survives through third order within the local formal-expansion framework. Not significant on its own; the global solve is still open.

**Open doors after doc 137d:**
1. Door one (E1): fourth and higher orders, other tip modes switched on together, and the global ALC solve (paid compute, $20–150 per attempt, not run).
2. Door two: dualities exchanging the T0 and T1 cycles, and a dedicated vacuum census (doc 138b).
3. Doc 139: a smooth resolved G2. Doc 140: a metric or twistor norm on the three zeros.
4. The doc 125 fourth point stays **parked, not closed**.

*Still: not constructed, not disproven.*

## Update, doc 141: literature search for the rate-1 mode (December 2026)

**What was asked.** Docs 137c–137d found that the rate-1 squashing mode of the Atiyah–Witten cone survives a local formal expansion through third order, with no log term, including in the resonant sector. Has this exact combination — that mode, unobstructed through third order, used as a brane-crossing boundary condition in the three-cone picture — appeared in the literature?

**What came out.**
- **The ingredients are known.** The cone and its two-D6 crossing (Atiyah–Witten), the linear deformation theory of G₂ conifolds (Karigiannis–Lotay), the second-order rigidity of the flag cone (Foscolo), and ALC G₂ families with squashing parameters (Cvetič–Gibbons–Lü–Pope; Bogoyavlenskaya; Foscolo–Haskins–Nordström) are all in the standard literature.
- **The specific combination was not found in the sources searched.** Those sources were arXiv, INSPIRE, Semantic Scholar, Google Scholar, and the papers whose abstracts or texts were fetched (listed in doc 141). This is not a claim that no such discussion exists anywhere.
- **Closest prior work:** Karigiannis–Lotay (linear theory on this cone); Atiyah–Witten (the cone and the crossing); Foscolo 2016 (second-order obstruction, but for the flag’s nearly Kähler structure); Foscolo–Haskins–Nordström (the ALC setting); Cvetič–Gibbons–Lü–Pope (squashed cohomogeneity-one metrics).

**Verdict.** Ingredients known; exact combination not found in the sources searched. Not a significance claim.

**Open doors after doc 141:** the mathematical doors after doc 137d are unchanged (higher orders, other tip modes, the global ALC solve, doc 138b, docs 139–140). A paper not among those fetched could still be relevant.

*Still: not constructed, not disproven.*

## Update, doc 142: is there a simpler, symmetric version of the crossing mode? (December 2026)

**What was asked.** The full shape is a hard three-variable problem. Very symmetric versions of G₂ spaces reduce to one-variable equations (ODEs) that can be solved completely on the box, as for the Bryant–Salamon space. Does the rate-1 squashing mode from docs 137b–137d live inside such a symmetric version? If so, its ODE would give a real preview of the full shape.

**What came out.**
- **No.** The mode is not symmetric under the big Sp(2) symmetry that the ODE needs. Its own symmetry is exactly the U(2) of the M-theory circle (checked two independent ways).
- **No smaller one-variable shortcut either, within this framework.** The only symmetry that keeps the cone and gives ODEs is Sp(2) itself. The largest symmetry the mode keeps, U(2), leaves a three-variable problem, the same size doc 137 estimated for the global solve.
- **The controls work.** The Sp(2) equations were derived from scratch, match the literature exactly, and reproduce the Bryant–Salamon space to about 1e-12 with two different solvers and a direct torsion check. A deliberately wrong equation fails. That sector contains only known things (the cone, Bryant–Salamon at every size, and singular solutions), and the squashing mode is not among them.

**Verdict.** Not in any ODE sector within this framework. Not significant on its own and not a setback for door one: it says the cheap shortcut does not exist, so the real preview has to be a (low-resolution) three-variable U(2) computation.

**Open doors after doc 142:**
1. Door one: a free low-resolution U(2)-invariant three-variable trial on the box (Bryant–Salamon as the exact control); the full solve on rented compute ($20–150) only with approval; higher orders (doc 137e).
2. Doors two to four (docs 138b, 139, 140).
3. The doc 125 fourth point stays **parked, not closed**.

*Still: not constructed, not disproven.*

## Update, doc 138b: a duality search and a dedicated vacuum census (December 2026)

**What was asked.** Doc 138 left door two open in two halves. Is there a duality that swaps the gauge-coupling torus (T0) and the brane torus (T1), so the "same shape" slice becomes its fixed set? And if a vacuum census is designed so the searches don't run away, do the vacua cluster on the slice?

**What came out.**
- **A swapping duality was not found within the linear dualities of the untwisted sector.** Among the linear maps of the seven untwisted periods that preserve the exact volume, we found the full 10-dimensional continuous family and all 96 sign-and-swap maps (including doc 135's 48 symmetries). All of them leave the T0 direction where it is. A separate invariant explains why: the polynomial that defines the volume has degree 12 along T0 but degree 3 along T1, and every linear volume-preserving map keeps that degree, including the ones outside these two families. Each count was checked two ways (finite differences vs exact derivatives; numeric vs exact arithmetic).
- **The census now has data, and the vacua do not sit on the slice.** In 280 parameter sets (1,400 starts), 34 vacua were found and all were re-verified at high precision. That is above the 20 needed for the test to count. 0 of them lie within 0.05 of the slice by both distance measures; the closest is 0.076. None realises the x = −1 Higgs identification. Most (32 of 34) sit at the automatic mirror point x = +1, so the fourth point stays parked.
- **Disclosed.** The pre-registered 40-point version of the continuous check was too small to decide anything on its own (40 equations, 50 unknowns), so a 160-point run decides it, giving the same answer. A bug in one exact re-check was caught by a test and fixed before the recorded run. The census was interrupted once and resumed from its saved per-job log. 62% of searches still ran to the edge of the box.

**Verdict.** Selection mechanism **not found within the untwisted linear dualities and the FB–FE census**. Not significant, and not closed.

**Open doors after doc 138b:**
1. Door one (E1): fourth and higher orders, several tip modes together, and the global ALC solve (paid, $20–150 per attempt, not run).
2. Door two, still untested: twisted-sector (blow-up) moduli and their dualities, non-linear or non-perturbative U-dualities (E7(ℤ)-type, T → γ(T)), IIA and heterotic dual frames, non-geometric fluxes, landscape measures, and a larger census in the frameworks where this census found zero vacua (FC, FD_loop, FE_uplift_race).
3. Doc 139: a smooth resolved G2. Doc 140: a metric or twistor norm on the three zeros.
4. The doc 125 fourth point stays **parked, not closed**.

*Still: not constructed, not disproven.*

## Update, doc 143: a cheap three-variable trial of the crossing mode (December 2026)

**What was asked.** Start on the cone, push off along the rate-1 squashing mode (using the formal series from docs 137c–137d, now taken to seventh order), and march outward in the three-variable U(2)-symmetric class on the box. Does the shape settle down (AC), look like it has a fixed-size circle at infinity (ALC), or break?

**What came out.**
- **Out to t ≈ 0.5 (in units where the mode reaches order one at t ≈ 1) the computation is trustworthy.** Two resolutions agree to about 1%, and the result is the formal series itself: the cheap trial adds nothing the series did not already give.
- **Past that, it breaks down in a way that depends on resolution.** The runs stop at t ≈ 2.7 / 2.0 at the low resolution and t ≈ 1.2 / 1.3 at the higher one, and the stopping point moves inward as resolution rises. That is the method failing, not evidence of a real singularity.
- **Controls.** The Bryant–Salamon control passes at the low resolution and with one integrator at the higher one, but fails with the second integrator at the higher one (marching outward amplifies tiny errors like a growing power of t). The deliberately broken runs are caught.
- **Side finding.** Two of doc 137b's growing modes (rates 2.62 and 3) turn out not to be genuine torsion-free modes; doc 137d's conclusion is unaffected. A δ⁴ log δ term appears at fourth order (a log, not an obstruction; relevant to doc 137e).

**Verdict.** UNDETERMINED / RESOLUTION_LIMITED by the pre-registered rules. Settling, an ALC end, or a singularity: not found within this framework. Evidence only, not proof; not a setback for door one, but it shows that free marching on the box cannot go further.

**Open doors after doc 143:**
1. Door one: the real solve needs a boundary-value (not marching) method at higher resolution, on rented compute ($20–150) and only with approval; higher orders (doc 137e), now with the order-4 log term.
2. Door two's untested parts after doc 138b; docs 139 and 140.
3. The doc 125 fourth point stays **parked, not closed**.

*Still: not constructed, not disproven.*

## Update, doc 137e: the rate-1 squashing mode at fourth order (December 2026)

**What was asked.** Docs 137c and 137d showed the rate-1 squashing mode survives at second and third order. At fourth order there is a known resonance: a genuine rate-4 mode in the (4,0) sector, named in advance in the criteria. Does the expansion continue?

**What came out.**
- **It continues, but needs a log term.**
  - In 8 of the 9 sectors the quartic source reaches, an ordinary rate-4 correction exists.
  - In the resonant (4,0) sector, the plain r⁴ correction does not exist: 57% of the source sits in the obstruction direction.
  - A correction of the form r⁴(A + log r·B) does exist, to round-off. The criteria registered this in advance as "survives with log", not as an obstruction. It is the usual way a resonance shows up.
- **Checked two ways.** The source was recomputed with independent code, high-precision arithmetic (mpmath), finite differences in t and a fresh sample set: it agrees to 8e-13. The obstruction test was redone in high precision. Pure-gauge controls pass through fourth order, random sources fail, and a random shift of the third-order term leaves the verdict unchanged. A scan of all 15 reached symmetry sectors, including previously unscanned large ones, found no other rate-4 resonance. Doc 143, using its own series code, independently reported a fourth-order log term, which agrees with this result.
- **Disclosed.**
  - One pre-registered validation rule failed literally: the new method agrees with doc 137d to 6e-14 but with doc 137c's recorded numbers only to 5e-9. The reason is that doc 137c used finite-difference derivatives; rerun with exact derivatives, it agrees to 2e-14. So the verdict is stated as SURVIVES_WITH_LOG_4 with this deviation, or UNDETERMINED by the literal rule.
  - Three small coding bugs were caught and fixed before any recorded run. One crash in the high-precision step was fixed and rerun.
  - The run was restructured into short saved stages after repeated interruptions.
- **Limits.** Fourth order only, only the rate-1 mode switched on, a local formal expansion at the tip, and minimum-norm choices for free coefficients. Level 5 was not run: because of the log term, its sources carry log r factors, so it needs a new pre-registration with a log-carrying ansatz.

**Verdict.** The rate-1 mode survives through fourth order within the local formal-expansion framework, with an r⁴ log r term at the predicted resonance. An obstruction to the expansion was not found within this framework. Not significant on its own.

**Open doors after doc 137e:**
1. Door one (E1): level 5 and beyond with a log-carrying (polyhomogeneous) ansatz (new pre-registration needed; free compute). Also several tip modes together, and the global ALC solve (paid, $20–150 per attempt, not run).
2. Door two, still untested: twisted-sector (blow-up) moduli and their dualities, non-linear or non-perturbative U-dualities, IIA and heterotic dual frames, non-geometric fluxes, landscape measures, and a larger census in the frameworks where doc 138b found zero vacua.
3. A boundary-value (not marching) global solve at higher resolution, as doc 143 recommends (paid, only with approval). Docs 139 and 140.
4. The doc 125 fourth point stays **parked, not closed**.

*Still: not constructed, not disproven.*

## Update, doc 144: the fourth point, checked by symmetry (December 2026)

**What was asked.** Shawn asked to re-open the parked fourth point. Every vacuum so far put our brane at x = +1. Instead of trying one more potential, doc 144 asked which positions on the brane's circle *any* potential with the model's exact symmetries must treat as special (critical). This covers all such potentials at once.

**What came out.**
- **No new special position from symmetry.** Every symmetry of the DGKT model moves the brane by whole periods or reflects it, so no third-of-a-period or sixth-of-a-period point (e^{2πi/3}, e^{iπ/3}) appears. Checked two ways (an exhaustive exact search and an independent torus-by-torus solve; the same 1,458 maps).
- **x = −1 is not special unless the fluxes are tuned.** Taking the brane once around its circle shifts the superpotential in proportion to the H-flux, which the model needs to be nonzero. Checked two ways (symbolic algebra and a positivity argument). This reproduces doc 131's tuned exception.
- **The two census vacua away from x = +1 are not pinned.** Their positions move when the model's constants change by 1%, while the automatic x = +1 vacua do not move at all.
- **Disclosures.** One registered control (odd deformation with complex coefficient) found no solutions, so it was vacuous; a supplementary real-coefficient control, labelled as not pre-registered, moves the vacuum as expected. Two comparison bugs were fixed before the recorded run. DGKT's generators give a group of order 54, not the 18 a code check had assumed.

**Verdict.** Within this framework, x = +1 is the only position that symmetry pins, which explains why docs 129–138b all landed there. A different pinned value would need a mechanism that is not a symmetry. **Not found within F144. Not significant.**

**Open doors after doc 144:**
1. A non-symmetric pinning (doc 127's degree-ratio type) in a consistent model with justified instanton terms.
2. U-dualities and non-geometric symmetries; the T⁷/S3 normaliser acting on its resolution moduli.
3. Door one (E1) and the paid global solve are unchanged (approval needed). Docs 139 and 140 are still reserved.
4. The doc 125 fourth point stays **parked, not closed**.

*Still: not constructed, not disproven.*

## Update, doc 140: door four, light-first and "infinitely small numbers" on the new cone (December 2026)

**What was asked.** This morning's door four: does Shawn's light-first picture (light rays come first; the three zeros +0, −0 and the central 0∼∞) do any work now that the crossing is known to be the Atiyah–Witten cone on CP³, which is the twistor space of S⁴? Docs 96 and 105 had tested light-first only on its own. Also: does reading the tip, the r⁴ log r term and "zero meets infinity" with infinitely small numbers predict anything?

**What came out.**
- **The three zeros really are on the cone, exactly.**
  - Using the circle's twistor norm Σ, the two branes sit at Σ = +1 and Σ = −1. On each light-ray sphere over them they are opposite poles, and the junction Σ = 0 is the sphere's equator.
  - The spheres over one special circle lie entirely inside the junction.
  - Checked two ways, to 2e-14. Identifying doc 96's norm with this one is a listed assumption.
- **But it doesn't single out the rate-1 squashing mode.**
  - Only 2/7 of that mode is "squash the light-ray spheres against the base". Most of it tilts the spheres or reshapes the base.
  - The rate-4 mode squashes more (0.336).
  - The mode does tell the three zeros apart (+2 on the brane spheres, −3 on the junction spheres, zero in between), but any mode with the same circle symmetry would do the same.
- **No free number gets fixed.**
  - The size of the rate-1 coefficient can't be fixed this way, because zooming the cone keeps everything light-first.
  - Its sign is real (the two signs are different shapes), but nothing light-first picks one.
  - The fourth point gets no match.
- **The infinitely-small reading is exact but adds nothing.**
  - At the resonance, the infinitely large piece is exactly the free part, and the finite leftover is exactly the forced log coefficient (three ways, agreement to 1e-15).
  - A theorem (transfer) guarantees that infinitesimals can never predict an ordinary number that standard math doesn't already give.
- **Disclosures.**
  - In one comparison mode's random-sampling check, one block landed 3.17 standard errors off. A larger independent rerun is reported.
  - A detuned version of the resonance is consistent only to first order, so the registered fallback (the residue formula) was used.

**Verdict.** Light-first, (a) and (b): not found within the tested framework. Hyperreal, (c): a clean restatement. Not significant. Door four is **parked, not closed**.

**Open doors after doc 140:**
1. Door four reopens if a light-first rule that brings in a real scale or a sign rule (for example, through the finite circle of E1 proper) is stated and tested.
2. The sign of the rate-1 coefficient is geometrically meaningful. A global solution might prefer one sign; that is the paid global solve, only with approval.
3. The rate-4 mode (the partner of the log term) has the largest squash share found (0.336). Noted, not interpreted.
4. "Richer three-zero structure (metric or twistor norm)" is now tested in its twistor-norm form (doc 140). A metric-only version on the three points alone was not separately tested.
5. Carried over from doc 144: a non-symmetric pinning (doc 127's degree-ratio type) in a consistent model with justified instanton terms; U-dualities and non-geometric symmetries; door one (E1) and the paid global solve (approval needed). Doc 139 is still reserved; doc 137f (level 5) and doc 145 (the three-brane analogue) are pre-registered as separate docs.
6. The doc 125 fourth point stays **parked, not closed**.

*Still: not constructed, not disproven.*


## Update, doc 145: the three-brane analogue, the flag cone (December 2026)

**What was asked.** Doc 136 named the three-brane version of the crossing: the Atiyah–Witten cone on the flag manifold SU(3)/T², where the M-theory circle gives three branes through one point. Docs 137b–137e had only done the two-brane case. Which ways can this cone start to bend while keeping the three-brane symmetry, and does the first one survive order by order?

**What was found (pre-registered before any code, commit 4246b91; code and results 1290e22; write-up 27c2348).**
- **The full list of bending modes** at rates up to 4 was computed. It is complete below 4.33 and every count was checked two ways.
- **Only one mode keeps all the symmetry.** It must keep the circle's symmetry and be unchanged when the three branes are permuted. Exactly one such mode exists, at rate ≈ 2.179 (= (−7+√129)/2).
  - A rate-1 mode exists too, but it flips sign when two branes are swapped. It would fit only if the branes had unequal charges, which is the same pattern as in the two-brane case.
- **That mode meets no obstruction through fourth order.** In the local expansion at the tip, orders 2, 3 and 4 all solve with ordinary powers of r and no log terms.
  - Residuals are ≤ 2e-10, with two independent ways and a third route at order 2.
  - Random sources fail, so the test has teeth.
- **The method catches a real obstruction.** The same code finds Foscolo's known obstruction of the flag's own shape-changes, which serves as a control.
- **A wording correction to doc 115 (add-only).** Doc 115 said the rate 1.772 modes are pure gauge. They are genuine; the gauge modes are at 0.772. Doc 115 took the rate of the harmonic function, which is one more than the rate of its 3-form. Its conclusions are unaffected.
- **Disclosed.**
  - The rule for a sector whose source is already zero up to round-off was added after the first runs and then tightened. Everything was rerun from order 2.
  - The second way's contour settings were changed twice to reach the pre-registered accuracy.
  - One copied prediction (P4, from doc 115) failed.
  - All first-pass numbers are kept.
- **Limits.** Fourth order only, one mode switched on, a local formal expansion at the tip, and minimum-norm choices. Level 5 was skipped because it needs about 3 GB of memory and the shared box did not have it free. The finite-circle (ALC) three-brane geometry was **not** built; it is a paid-scale solve and needs Shawn's approval.

**Verdict.** SURVIVES_ORDER_4: within the local formal-expansion framework at the flag-cone tip, no obstruction to the symmetric three-brane mode was found through fourth order. Not significant on its own.

**Open doors after doc 145:**
1. Door two of doc 136 (the three-brane analogue): level 5 and beyond for the flag-cone mode (free, when about 3 GB of memory is free); the other modes (the swap-odd rate-1 mode for unequal charges, the second symmetric mode at 3.685, several modes together).
2. The finite-circle three-brane (ALC) solve: paid, only with Shawn's approval; a free low-resolution trial first if wanted (doc 143 shows such trials are resolution-limited).
3. A proof that the trivial-sector source is exactly closed (removes one disclosure).
4. Everything listed after doc 140 stays open (door one E1 and its paid global solve, door two of doc 138b, door four). Doc 139 is still reserved; doc 137f (level 5 of the two-brane mode) is separate.
5. The doc 125 fourth point stays **parked, not closed**.

*Still: not constructed, not disproven.*

## Update, doc 137f: the rate-1 squashing mode at fifth order, with logs (December 2026)

**What was asked.** Doc 137e found that fourth order needs an r⁴ log r term. So the fifth-order source carries log r, and the test needs a log-carrying ansatz (powers of r times powers of log r). Does the expansion still continue at fifth order, including where a rate-5 resonance could meet those log terms? The ansatz, the pass/fail/undetermined rules, the two-way check, the controls and a finite-difference-aware tolerance rule were all registered before any code (commit cad8660).

**What came out.**
- **It continues, with no extra log power.**
  - The level-5 source carries log r to the first power (measured two ways).
  - All 12 sectors it reaches are solvable using at most that first power. Residuals are ≤ 4.3e-12.
  - The log term from fourth order carries through; nothing new is forced at fifth order.
- **No new resonance.** Among the 21 symmetry types reached, the only genuine rate-5 mode is the one doc 137b already listed (U(2)-invariant, swap-odd). Swap-even sources cannot reach it.
- **Checked two ways.** The source was recomputed with separate code in high-precision arithmetic (mpmath), with finite differences in t, at different log values and on a fresh sample set. It agrees to 4.4e-12, and the solvability test agrees in every sector. The new log solver reproduces docs 137c, 137d and 137e (to ≤ 1e-13 against exact-derivative references) before it is trusted.
- **Controls.** Pure-gauge modes pass through level 5, and random sources fail (residual ≥ 0.35). A log term is required where it must be: it fails without it and passes with it, both in the real level-4 resonant sector and in a synthetic test. A random shift of the fourth-order term leaves the result unchanged.
- **Disclosed.**
  - A phase bug in how the first-order mode was recomputed in each stage was found and fixed before any recorded result; the earlier outputs were discarded.
  - One `FAIL` line in the log comes from a redundant duplicate of a control solve that was killed. Its output had already been saved by the parallel run.
  - The synthetic log test ran in one sector.
  - The finite-difference error estimate came out at exactly 0 in float64.
- **Limits.** Fifth order only, only the rate-1 mode switched on, a local formal expansion at the tip, U(2)-invariant sections, and minimum-norm choices for free coefficients.

**Verdict.** SURVIVES_ORDER_5: within the local formal-expansion framework, an obstruction was not found within the tested log-polynomial framework. Not significant on its own.

**Open doors after doc 137f:**
1. Door one (E1): level 6 and beyond (each level needs its own log-power check), several tip modes together, and the global ALC solve (paid, $20–150 per attempt, not run).
2. Everything listed after docs 140, 144 and 145 stays open; doc 139 stays reserved.
3. The doc 125 fourth point stays **parked, not closed**.

*Still: not constructed, not disproven.*

## Update, doc 146: does the expansion continue to every order? (December 2026)

**What was asked.** Docs 137c–137f checked orders 2 to 5 one at a time. Can we show the local formal expansion of the rate-1 squashing mode continues to every order, allowing powers of log r? The claim, the routes and the pass rules were committed before any code (2dbd1c7).

**What came out.**
- **The core argument is proven.** At any order, the equations are finite linear systems in each symmetry sector.
  - A standard linear-algebra fact (the Kronecker form of a matrix pencil) shows they can always be solved with log terms, as long as the right-hand side meets every consistency condition. It also gives the number of extra log powers needed.
  - Two identities guarantee that the right-hand side meets the known conditions at every order: d∘d = 0, and a G₂ identity checked to 1e-15.
- **One piece is not proven in general (H):** that these known conditions are all the conditions there are.
  - H holds in all 21 symmetry sectors we have built, at every integer rate from 1 to 12, with no borderline calls. That covers every sector reached up to fifth order, so orders 2–5 are re-derived this way, with at most floor(k/4) log powers (0, 0, 1, 1, matching the data).
  - From sixth order on, larger sectors appear that were not built (the box is shared with doc 145's heavy run).
- **Verdict in plain words.** The expansion continues to every order *if* H holds in those larger sectors. It is not proven within the tested approach, and nothing found points the other way.
- **Side finding.** Doc 137b's rate-5 mode in the (6,0) sector is not a real torsion-free mode: it fails the exact equations by a relative 8.0. This is the same kind of correction doc 143 made for two other doc 137b modes, and nothing in docs 137e/137f relied on it.
  - In all 21 sectors the real resonant rates follow one formula, (λ+3)(λ+4) = Casimir. That gives integer resonances only at rate 1 (the mode itself) and rate 4 (doc 137e's log).
  - If the formula holds beyond the 21 sectors (not verified), the next resonance would be at order 13.
- **Disclosed.** One pre-registered data-consistency check disagreed at that (6,0) rate-5 point, and the disagreement is explained by the side finding. The root-formula scan was an extra, not pre-registered.
- **Limits.** Conditional on H; a formal expansion only (no convergence); only the rate-1 mode switched on.

**Verdict.** PROVEN_CONDITIONAL_ON_H: continuation to every order inside the log-polynomial ansatz is proven given H, and H is verified wherever tested. In general it is not proven within the tested approach. Not significant on its own.

**Open doors after doc 146:**
1. Prove H in general: through ellipticity of the linearised G₂ complex with analytic Fredholm theory, or by proving the root formula (λ+3)(λ+4) = Casimir for all sectors. Free.
2. Build the p + q = 12 sectors when the box is free and test H plus the predicted order-13 resonance in (4,8). Free.
3. Door one's global ALC solve (paid, $20–150 per attempt, only with approval); everything listed after docs 140, 144, 145 and 137f stays open; doc 139 stays reserved.
4. The doc 125 fourth point stays **parked, not closed**.

*Still: not constructed, not disproven.*

## Update, doc 149: unequal sizes with the Z₃ broken (December 2026)

**What was asked.** Doc 114 found that three cone points meeting at a junction must have equal sizes, but only inside a toy with the three-fold (Z₃) symmetry. The wording audit kept "unequal sizes with the Z₃ broken" open. Doc 149 dropped the symmetry and checked every way of gluing the arms. Questions, controls and rules were committed before any code.

**What came out.**
- **In doc 114's own toy, sizes are still forced equal without Z₃.** All 27 type choices were tested with every orientation-preserving gluing. Each one either fails to balance or gives equal sizes, so the balance itself forces equality, not the symmetry. Checked two ways (an exact test and linear programming) on all 46,656 configurations, and they agree on every one.
- **Unequal sizes appear when the toy is loosened.** This happens in any of three ways: one arm glued in with its orientation reversed, four or more cone points, or a junction core that carries its own flux class.
- **Unequal sizes cost energy.** In the strict toy, the forced mismatch grows as the square of the size difference.

**Verdict.** Unequal sizes were **not found within doc 114's toy with Z₃ dropped**. They were **found within the three loosened versions**. Whether any real compact model realises those is untested. **Not significant.**

**Open doors after doc 149:**
1. Whether a reversed arm or a flux-carrying core occurs in an actual compact G₂ model.
2. The non-invariant sector.
3. The lower-symmetry classes from doc 113 (next).


## Update, doc 148: the far-region assumption, branes that reach infinity (December 2026)

**What was asked.** Docs 121–122 (the "+1" and its survival at the next order) rest on one unproven step: that the Foscolo–Haskins–Nordström theory of spaces with a finite circle far out still works when the circle shrinks along branes running off to infinity. Is that already a theorem? If not, do the specific steps hold? Does a compact-brane version give the same +1? Criteria committed before any code (818e506); code and results 9aedb2e; write-up e44d3d2.

**What was found.**
- **No covering theorem was found in the sources searched.** FHN's own 2017 paper defers even the *compact* brane case to "a future paper", and nothing newer from them treats it, through their 2026 papers.
- **The steps hold, but only in a two-weight sense.**
  - Away from the branes, doc 121's rate −2 for brane shifts is reproduced exactly, two ways.
  - Along each brane, shifting that brane never fades out (rate 0), because its core moves rigidly all the way to infinity. Once that rigid shift is removed, the rest fades fast (rate −3).
  - The same pattern appears in a hyperkähler control (rate −2 there), and a compact control fades everywhere, so the test tells the cases apart.
  - The geometry far out is the ordinary kind except in thin tubes around the branes (a shrinking fraction ~R⁻³ of each sphere). Inside the tubes the small-circle error fades at rate −2.
  - So docs 121–122 need a two-weight theory (the "quasi-fibred boundary" kind studied by Kottke and Rochon), which does not yet exist for G₂.
- **Compact branes do not reproduce the +1 within the tested framework.**
  - Flat space has no compact branes of the needed kind (checked two ways).
  - Compact branes move only through their loops (McLean's theorem), and the known example, a 3-sphere, has none.
- **Goal 2 (doc 97).** Whether the n_s tension of the Boyle–Turok mechanism was already discussed: not found in the sources searched (19 citing papers, 5 full texts, the ACT DR6 paper, 2 reviews).
- **Disclosed.** Several numerical checks were adjusted after the first runs: a threshold, a finite-size correction, a tolerance, and a faster-than-predicted remainder rate (−3 vs −2). All are listed in doc 148.

**Verdict.** SHARPENED_CONDITIONAL: the far-region assumption is now stated precisely; docs 121–122 keep their conditional status; nothing found contradicts the +1. Not significant.

**Open doors after doc 148:**
1. The two-weight linear test on the brane-tube model R³ × Taub-NUT (free, next).
2. Watch for FHN's promised paper on Dirac-type fixed loci, and any G₂ result in the quasi-fibred-boundary class.
3. A compact variant with branes crossing at the hexagonal angle and b₁ ≥ 1; doc 122's boundary terms on the brane tubes.
4. Everything listed after docs 146 and 149 stays open; door one's global solve is paid (ask first); doc 139 stays reserved.
5. The doc 125 fourth point stays **parked, not closed**.

## Update, doc 147: what if S-duality is dropped and the constant is free? (December 2026)

**What was asked.** Doc 134 found no zero-superpotential vacuum, but only by assuming a symmetry (S-duality on the gauge coupling T0) that forces Dorey's constant C to zero. Without that assumption C is free. Can C then be tuned to make a "double zero" (W = 0 with a flat slope, the supersymmetric case)? And are there non-supersymmetric minima near the W = 0 points?

**What came out** (each result checked two ways, doc 134 reproduced exactly at C = 0):
- **With C as one free number, a double zero exists, but only at strong coupling.** There is one such point (up to the axion shift and a mirror), at Im T0 = 0.372, with C = 0.094 ∓ 0.349i. There the fixed 3-torus is smaller than one unit and the coupling is large (g² ≈ 34), so the framework can't be trusted. In the trustworthy range (Im T0 from 1 to 6) none was found. It is in the two confining vacua, not the Higgs vacuum (x = −1).
- **With C allowed two free numbers, a double zero can be tuned anywhere,** so it is a tuning, not a selection. The framework gives no flux or tadpole limit on C, because it has no source for C at all.
- **A tuned double zero leaves three volumes completely flat,** so even then the masses are not fixed.
- **No non-supersymmetric minima, proven within the framework for any C:** the potential is positive everywhere except at the double zeros and always falls as the volumes grow, so it has no resting points at all. 384 numeric searches agree.

**Verdict.** (a) Double zero with a constant C only outside validity; with two free numbers, always possible by tuning. (b) No non-supersymmetric critical point within the framework. **Not significant.** The door is parked, not closed. The doc 125 fourth point stays **parked, not closed**.

**Open doors after doc 147:**
1. A physical mechanism that breaks S-duality and fixes C; the strong-coupling point Im T0 = 0.372 (needs physics beyond this supergravity; Im T0 < 0.25 unsearched).
2. Corrections that break the volume scaling (Kähler or α′ corrections, other fluxes, D-terms, uplift), which could allow minima excluded here; stabilising the three flat volumes at a tuned double zero.
3. Carried over: U-dualities and the T0/T1 slice; a wider bulk-flux AdS search with three masses; everything listed after docs 146, 148 and 149.
4. The doc 125 fourth point stays **parked, not closed**.

*Still: not constructed, not disproven.*

## Update, doc 150: doc 113's lower-symmetry classes (December 2026)

**What was asked.** Doc 113 searched for a space with more than one cone only in the one symmetry class small enough to compute (SU(3)). The wording audit kept "lower-symmetry classes, which have not been computed" open. Questions, controls and rules were committed before any code.

**What came out.**
- **Every class a computer could reduce by symmetry is empty.** This covers any continuous symmetry, at any number of cones. A compact, torsion-free G₂ space with even one cone point cannot have any continuous symmetry, by a short standard argument (Bochner). It rests on one stated assumption about how symmetries behave right at a cone tip, which is exactly true on the cones themselves. This turns doc 113's §5(2) assumption into a result, conditional on that one assumption.
- **Checked two ways.** First the proof, then numerical checks of each ingredient on doc 113's engine. All passed, including two controls: Bryant–Salamon, which is non-compact and keeps its symmetry, and a flat torus, which has no tip and keeps its symmetry. These show both compactness and the tip are really used.
- **The remaining classes (only finite symmetries, like S₃ or Z₃) are fully 7-dimensional.** They need about 75 GB per copy at the smallest useful grid. **Parked as heavy.**

**Verdict.** Continuous lower-symmetry classes: **empty, proven conditional on one assumption**. Finite-symmetry classes: **parked (heavy, would need rented memory and approval)**. **Not significant.** This narrows where a three-cone space could be. It neither finds nor rules one out.

**Open doors after doc 150:**
1. The finite-symmetry (S₃/Z₃) classes, a 7D computation (rented memory, needs approval).
2. Non-compact multi-cone spaces (the argument does not apply there).
3. A proof of the tip assumption for cones approached at a rate.

## Update, doc 152: the hidden brane in a different volume class (December 2026)

**What was asked.** Doc 128's consistent orientifold has room for exactly one more brane, B, besides ours. Doc 128 put B parallel to ours. Its open door 3 asked what happens if B sits in a different class instead. Questions, controls and rules were committed before any code.

**What came out.**
- **B can go in 24 other places.** All of them have the same smallest size. A bigger class, or two branes, never fits. Checked two ways, which agree on all 102 classes scanned.
- **No new push on our brane's position.** In 18 of the 24 classes, B crosses our brane, so triangle-shaped instantons exist. But every one has matter fields at its corners and does nothing unless that matter is switched on, which is item 7. The parallel pieces only shift gauge couplings.
- **No hidden group can condense.** B is a single brane, so its group is U(1), which never condenses.

**Verdict.** A new force on the brane position was **not found within doc 152's framework**. **Not significant.** The doc 125 fourth point stays **parked, not closed**.

**Open doors after doc 152:**
1. Matter vevs through the triangle couplings (item 7).
2. Fluxes, which change the brane budget, and N=2-sector orbifolds (item 4, next).
3. Non-factorizable branes; K-theory constraints.

## Update, doc 153: periodic Kähler potential, the orbifold without the second Z₃, and N=2 sectors (December 2026)

**What was asked.** Three leftover doors from docs 128 and 129, building on doc 144:
1. Can the brane's half-period position be special on a different flux branch?
2. Does dropping DGKT's extra Z₃ symmetry let fluxes push on our brane?
3. In orbifolds with "N=2 sectors", where one-loop effects depend on brane positions, which positions are picked?

Questions, controls and rules were committed before any code.

**What came out.**
- **The half period is not special on any flux branch.** Going around the brane's circle shifts the superpotential by a term no flux can cancel. Checked two ways, with a control that is cancelled as it should be.
- **Without the extra Z₃, new moduli appear, but they don't couple to our brane.** Checked two ways. The reason is simple: our brane runs parallel to the orientifold plane, so those couplings vanish by symmetry.
- **In an N=2-sector toy, the half-periods are always picked. The one-third points are picked too, but only when the relevant torus is hexagonal.** This is the kind of mechanism that could pin a fourth point. But it rests on assumptions no consistent model has been built for yet, and in the DGKT vacuum the relevant torus is rectangular, where the one-third points are not picked.

**Verdict.** Doors 1 and 2: **not found within doc 153's framework** (the full search with the new moduli is parked as a model build). Door 3: **found within a toy only**. **Not significant.** The doc 125 fourth point stays **parked, not closed**, now with one concrete lead.

**Open doors after doc 153:**
1. A consistent orbifold with an N=2 sector, a condensing group and a hexagonal torus: the concrete next test for the fourth point.
2. The vacuum search with the new moduli of the orbifold without the second Z₃.
3. Branes not parallel to the orientifold plane (doc 152's classes), where the new couplings switch on.

## Update, doc 151: the two-speed test on the brane tube (December 2026)

**What was asked.** Doc 148 found that the brane-shift modes fade away from the branes but not along them, so the far-region step needs a "two-speed" theory. Does such a window exist on the model shape around one brane, and does it give doc 121's count? And does doc 122's leftover boundary step work on the brane tubes? Criteria committed before any code (f6f8e60); code and results c1083a6; write-up 43bfc6d.

**What was found.**
- **A two-speed window exists and counts exactly right.**
  - Along the brane, a bending of degree m fades (or grows) at rate m − 1. Away from the brane it fades at a rate two lower. This is checked two ways, agreeing to 3·10⁻¹⁵, and a deliberately wrong profile breaks the check as it should.
  - The window where the far-region theory works holds only the rigid shifts: 3 per brane, 9 in all. That is exactly doc 121's count, and no other rate lands in between.
- **Nothing fades slowly along the brane at finite circle size.** On the exact one-brane shape (R³ × Taub-NUT), decaying solutions fade at the normal rate along the brane too. A flat control matches the exact answer to 0.07 %. An infinite-circle control behaves differently, so the test has teeth.
- **Doc 122's leftover step works on the tubes.** The boundary terms there fade much faster than elsewhere (rate −7 vs −4), so the tubes add nothing.
- **Disclosed.** The infinite-circle control's outer wall was too close in the first pass and was moved. An extra longer-distance check was added. Both are in doc 151.

**Verdict.** WINDOW_EXISTS_AND_TUBE_TERMS_VANISH within the tested linear model. Docs 121–122 stay conditional (no G₂ theorem yet), but the assumption is narrowed to building the two-speed theory for the full equations. Not significant on its own.

**Open doors after doc 151:**
1. The same two-speed test for the 1-form and 3-form parts of the brane-tube model (free, small).
2. A proof of the two-speed (quasi-fibred-boundary) theory for G₂; watch for FHN's promised paper.
3. Everything listed after docs 148, 150 and 153 stays open; door one's global solve is paid (ask first); doc 139 stays reserved.
4. The doc 125 fourth point stays **parked, not closed**.

*Still: not constructed, not disproven.*

## Update, doc 154: does breaking the symmetry, or a finite circle, unblock the cone bending? (December 2026)

**What was asked.** Docs 115–116 found that the cones' cross-sections cannot bend at second order. That was checked inside a symmetric framework with ordinary cone gluing. The wording audit kept two untested frameworks open: bending that breaks the symmetry, and a finite circle (ALC) instead of plain cones. Questions, controls and rules were committed before any code.

**What came out.**
- **Breaking the symmetry does not help.** Every possible bending of a cone's cross-section is blocked by the same amount, in every direction. Bending the three cones differently does not help either: each cone is blocked on its own. Checked two ways.
- **A finite circle does not offer a way around, within our test.** For the block to be cancelled on a finite circle, two bending modes would need speeds that add to zero and shapes that fit together. We listed every mode up to speed 11 (the list is complete there) and found no such pair. A control pair we planted was found, so the search works.

**Verdict.** Symmetry-breaking bends: **blocked in every case tested**. Finite-circle cancellation: **not found within the selection rule up to speed 11**. This is a necessary-condition test, not a full finite-circle computation. **Not significant.**

**Open doors after doc 154:**
1. Modes above speed 11.
2. A real finite-circle (ALC) metric computation.
3. Other singularity models (the CP³ cones).
4. The global compact background.

## Update, doc 155: do the branes interact in the volume at the next two orders? (December 2026)

**What was asked.** Doc 126 found nothing that fixes the +1 knob. Its volume test was flat through order ε², and order ε³ was left uncomputed. Questions, controls and rules were committed before any code.

**What came out.**
- **Order ε², checked again:** flat. A new direction, a new seed and two regulator sizes give only the single-brane cutoff term, with no brane–brane term. Checked two ways.
- **Order ε³, the bending part:** the planes bend because of each other (doc 122), but that reaches the volume only through the regulator. With a regulator that moves with the branes it is exactly zero. Checked two ways.
- **Order ε³, the h₂ part:** **parked.** The second-order equations with brane sources have not been written down by anyone we can use (FHN defer them to a future paper). Deriving them is new work, not a light test.

**Verdict.** No knob-fixing interaction found through ε², nor in the bending part of ε³; h₂ parked. **Not significant.**

**Open doors after doc 155:**
1. Derive and compute h₂ (with a co-moving regulator).
2. Compact embedding and matter vevs (doc 126 doors).
3. The doc 125 fourth point stays **parked, not closed**.

## Update, doc 156: the other form sectors of the brane tube, and doc 122's leftover boundary terms term by term (December 2026)

**What was asked.** Doc 151 tested only the function part of the brane-tube model and only the main boundary term. The proof step in doc 122 uses a 1-form, a 4-form and the 3-form φ, and two integrations by parts. Do the other parts also fade at the normal rate along the brane, and does every boundary term vanish on the tubes? Criteria committed before any code (b258825), with one correction also before any code (b20636b); code and results 221b972; write-up 9b6f0e9. (First committed locally as doc 155, renumbered because another session pushed a different doc 155.)

**What was found.**
- **Almost everything fades at the normal rate.** All parts that reduce exactly to scalar problems fade at −4 along the brane, as in doc 151. This was checked two ways (exact symbolic and a separate numeric engine, to 10⁻¹⁰), with deliberately wrong controls failing.
- **One part fades slowly.** The shape has exactly one square-integrable harmonic 2-form F. Fields built on it behave like a field living on the brane and fade like 1/D along it (rate −1, and −3 in generic directions: the lower end of the allowed window, not inside it). The count of 9 rigid shifts in doc 151 is untouched.
- **The tubes are fine, term by term.** Both boundary terms of the lemma fade on the tubes in every case tested. Only one term in the whole expansion contributes at all.
- **But one extra condition appears.** Away from the brane, any deformation whose dX has an F-part leaves a boundary term that grows (slow tail) or tends to a nonzero constant (fast tail), because F's potential cannot decay. So doc 122 §4 needs that F-part to be absent (equivalently, zero tail charge). Whether the real deformation meets it was **not** computed.
- **Disclosed.** One pre-registered control prediction was wrong and was corrected, in the open, before any code; the volume integration was refined after a first pass disagreed by 4.7 % with the boundary integral; one test-code bug. All in doc 156.

**Verdict.** SLOW_SECTOR_FOUND_CONDITION_NEEDED within the tested linear model: the tubes add nothing, and one condition is added to what doc 122 §4 assumes. Docs 121–122 stay conditional. Not significant on its own.

**Open doors after doc 156:**
1. Does the actual doc 122 deformation have an F-part in dX (is the tail charge zero)? Small and free.
2. Solve the one part not reduced to a scalar problem (the continuum part of the anti-self-dual 2-forms) to confirm its predicted rate −4.
3. A proof of the two-speed (quasi-fibred-boundary) theory for G₂; watch for FHN's promised paper.
4. Everything listed after docs 148, 150, 153 and 155 stays open; door one's global solve is paid (ask first); doc 139 stays reserved.
5. The doc 125 fourth point stays **parked, not closed**.

*Still: not constructed, not disproven.*

## Update, doc 157: does doc 122's actual deformation carry the slow F-part? (December 2026)

**What was asked.** Doc 156 found that one sector of the brane-tube shape fades only like 1/D, and that doc 122's proof step needs the deformation to have no part in it. Does the real deformation have such a part? Criteria committed before any code (55cf9e0); code and results 757b776; write-up ad68ef0.

**What was found.**
- **The obstruction element has no such part.** By type, the slow sector and the obstruction element are orthogonal at every point (checked two ways).
- **The slow part of the torsion is exactly the brane-bending equation.** For a bending of the brane position, the torsion in the slow sector is exactly the divergence of the displacement (coefficient 1, checked against the full nonlinear formula to 2·10⁻¹¹). A bend that is divergence-free produces none.
- **Doc 122's actual bending cancels it at order ε, and its tail is harmless here.** It cancels because doc 122's bending equation says so (so this is a consistency check, not new evidence). The bending's tail has zero monopole charge (the two kinks are mirror images with opposite sign); what remains is a dipole tail 1/r that lies in a type of form which does not feed the quantities the lemma uses.
- **Not decided.** At order ε² the same condition is again one Poisson equation per brane, which can be solved, but its source needs the second-order fields that nobody has written down (doc 155 parked them). The cross terms between the slow part and the other parts in doc 156's boundary integral were not checked. The step that identifies doc 122's source with this torsion is an assumption.
- **Disclosed.** Two badly scaled thresholds in the test code were fixed after the first pass (numbers unchanged); the order-ε zero is by construction.

**Verdict.** F_PART_ZERO_AT_ORDER_EPS__HIGHER_ORDER_OPEN within the tested linear model. Docs 121–122 stay conditional. Not significant on its own.

**Open doors after doc 157:**
1. The F-torsion source at order ε², which needs h₂ (doc 155's parked door).
2. The cross terms between the F-sector 4-form and the other parts of dX (small, free).
3. The continuum part of the anti-self-dual 2-forms (doc 156 door 2).
4. A proof of the two-speed theory for G₂; watch for FHN's promised paper.
5. Everything listed after docs 148, 150, 153, 155 and 156 stays open; door one's global solve is paid (ask first); doc 139 stays reserved.
6. The doc 125 fourth point stays **parked, not closed**.

*Still: not constructed, not disproven.*

## Update, doc 158: the leftover doors of docs 131–133 in the orbifold model (December 2026)

**What was asked.** Docs 131–133 left four things open in the explicit compact model: the periods we had not used, whether the triangle membrane instanton is rigid, how to fix the other two brane moduli, and what happens when the matter fields get vevs. Questions, controls, predictions and rules were committed before any code. (Numbered 158 because 156 and 157 were taken while this was being written.)

**What came out.**
- **The unused periods do not matter for the volume.** The three mixed periods leave the volume unchanged along the slice we used, checked two ways, so that slice is a consistent truncation. The twisted periods beyond the orbifold point need a resolution we have not built (parked).
- **The triangle itself is rigid.** Its three corners are pinned by the planes, so the planar triangle has no moduli. A full zero-mode count on the lifted 3-sphere was not done (parked).
- **The other two brane moduli can be fixed.** With a flux mass on only one brane modulus, the other two stay flat; with a flux mass on each, all three are fixed at zero. Adding the untwisted flux removes doc 133's runaway.
- **Matter vevs: one toy-level lead.** If the triangle coupling is summed over all its images, a zero of a theta function gives supersymmetric points with a matter vev, exactly at the half-period position x = −1. This holds in global supersymmetry only. It did not appear in the supergravity toy we tested.

**Verdict.** Mostly negatives and parked pieces, plus one toy-level lead at x = −1 that rests on stated assumptions. **Not significant.**

**Open doors after doc 158:**
1. The resolved geometry: twisted periods and the full zero-mode count.
2. Whether the x = −1 matter-vev points survive with dynamical moduli in supergravity; re-read the image-sum prefactors.
3. The doc 125 fourth point stays **parked, not closed**.

## Update, doc 159: does matter live on the mirror-fixed branch? (December 2026)

**What was asked.** Doc 102 ended with one loose end: in the cones over CP³ or SU(3)/T², does matter sit at the branch the mirror fixes? Reading docs 103–111 first showed that doc 103 already gave the three-branch picture and the chiral quiver; nothing had counted the matter on the mirror-fixed branch. Questions, controls and rules were committed before any code.

**What came out.**
- **On the mirror-fixed branch there is no chiral matter left.** Giving the mirror-fixed bridge a vev joins two stacks, and the cubic coupling then gives every remaining field a mass. Counted two ways for rings of 1 to 5 branes per stack. At the junction, chirality is intact.
- **The mirror survives the quotient.** It is an antiholomorphic symmetry of the quotient quiver: it fixes one branch and swaps the other two.
- **The CP³ quotient keeps no chiral matter at its branch point** (the check there is weaker, see the doc).

**Verdict.** Matter at the junction only, within the doc 103 model (couplings only; no D-terms or resolution). The Z₂-fixed branch and the chiral sites do not coincide. **Not significant**; it formalises doc 103.

**Open doors after doc 159:**
1. A model with the geometry's D-terms and FI parameters.
2. Other singularity families that put both at the same point.
3. The doc 125 fourth point stays **parked, not closed**.

## Update, doc 161: do the mixed F×non-F boundary terms vanish, and do the sectors mix? (December 2026)

**What was asked.** Doc 156 checked the F×F terms of the leftover boundary step and found they grow unless dX has no F-part. Doc 157 showed that the actual order-ε bending has no such F-part, and that its 4-form is a dipole. Do the mixed terms — that 4-form against a non-F field — vanish far out? And do the linear operators mix the two sectors? Criteria were committed before any code (first as a local doc 158, then as facbaf2 after a renumber because docs 158–160 had been taken). Order ε² was not started.

**What was found.**
- **The mixed 7-form is present only when the 2-form has an F-part.** (cF)∧β∧dt₁₂₃ equals −c ⟨F, β⟩ times the volume, checked two ways to 3·10⁻¹². The other channel of φ contributes nothing for TN 2-forms.
- **The two sectors do not mix at the linear level.** The Laplacian and the linearised torsion both preserve the split (to 10⁻⁷ or better). A parallel field produces no F-torsion. The deliberately wrong controls fail, so the test can see mixing if it is there. Quadratic mixing is order ε² and was not computed.
- **The mixed boundary terms vanish.** Against a rapidly decaying non-F field they are already 0 at radius 10. Against a 1/D⁴ harmonic tail they fade at rate −2 to −3 (and −6 for the dipole 4-form of the actual bending). The tubes fade faster still. A control whose dX has an F-part grows like R², so the test has teeth. The first pass used an axisymmetric quadrature that does not apply to every field; every boundary term was rerun with a full angular grid (disclosed in doc 161).
- **Not started.** Order ε², which needs the second-order fields parked in doc 155.

**Verdict.** CROSS_TERMS_VANISH_NO_LINEAR_MIXING within the tested linear model. At order ε, the leftover boundary step of doc 122 has no extra mixed contribution. Docs 121–122 stay conditional. Not significant on its own.

**Open doors after doc 161:**
1. The F-torsion source at order ε², which needs h₂ (doc 155's parked door).
2. The continuum part of the anti-self-dual 2-forms (doc 156 door 2).
3. A proof of the two-speed theory for G₂; watch for FHN's promised paper.
4. Everything listed after docs 148, 150, 153, 155, 156 and 159 stays open; door one's global solve is paid (ask first); doc 139 stays reserved.
5. The doc 125 fourth point stays **parked, not closed**.

*Still: not constructed, not disproven.*

## Update, doc 145 addendum: order 5 of the three-brane (flag-cone) mode (December 2026)

**What was asked.** Doc 145 reached order 4 and skipped order 5 for memory. Run order 5 for the main symmetric flag-cone mode, pre-registered, two ways, with controls.

**What was found.** The order-5 equation (rate 10.8945) was solved in every sector by the first way, with ordinary powers of r and no log terms (worst residual 6.4e-10). The pure-gauge and scaling controls also solved there, and random sources failed as they should. The second way agrees on every main-mode sector but, for the gauge control, misses the registered precision limits (largest coefficient difference 1e-8; three sectors at 1.2e-8 to 3.8e-8 against a 1e-8 line).

**Verdict.** **UNDETERMINED** by the pre-registered rules, not "survives order 5" and not an obstruction. The first registered run (60 sample points) also failed its own control because the fit was rank-deficient; two pre-registered amendments (more sample points, then more contour points) were committed before their reruns, with no tolerance moved. The diagnosis is that the second way is round-off and conditioning limited, not a mismatch (not proven). Not significant.

**Open doors after the doc 145 level-5 addendum.**
1. A free addendum-4 rerun of the gauge-control second way (about 250 sample points, about 15 minutes, needs Shawn's decision and a new pre-registration); order 5 would then stand or not by the same rules.
2. Order 6 and beyond (needs irreps up to (12,12) and more memory).
3. Everything listed after docs 148, 150, 153, 155, 156, 159 and 161 stays open; the finite-circle ALC solve is paid (ask first); doc 139 stays reserved.
4. The doc 125 fourth point stays **parked, not closed**.

*Still: not constructed, not disproven.*

## Update, doc 160: why the x = −1 matter points vanish in supergravity (December 2026)

**What was asked.** Doc 158 found points with matter vevs at x = −1, but only in a simplified (global) version with one modulus held fixed. Follow-up: why do they vanish with gravity, and does a minimal, stated change bring them back without tuning? What would count as "forced" and "only with tuning" was committed before any code.

**What came out.**
- **Two reasons.** Letting the modulus move removes the points. With gravity, a matter vev at the special position would also need the superpotential to vanish, which fixes several flux parameters at once.
- **Gravity has its own matter points.** They exist for every flux choice we tried, but sit at x = +1 or at arbitrary positions, never at x = −1.
- **What brings x = −1 back:** one tuned relation between two fluxes, the one that makes the model shift-symmetric. Then x = −1 appears, together with x = +1, so it is not singled out. Changing the matter metric does not help, and D-terms remove the points.
- **Control not fully met:** one planted-solution control failed as registered (see the doc), so the classification is tentative.

**Verdict.** x = −1 only with tuning (one real condition), not selected over x = +1. **Not significant.**

**Open doors after doc 160:**
1. Whether flux quantisation allows the tuned relation, and anything that would choose x = −1.
2. A derived matter metric; a better planted-solution control.
3. The doc 125 fourth point stays **parked, not closed**.

## Update, doc 145 addendum 4: the gauge-control way-2 rerun, order 5 confirmed (December 2026)

**What was asked.** The earlier level-5 work left order 5 UNDETERMINED because the second way missed its precision limits on the gauge control. Shawn asked for a free, pre-registered rerun: about 250 sample points, extended precision if feasible, every tolerance unchanged. A pass would give SURVIVES_ORDER_5; a fail would leave UNDETERMINED.

**How the two evaluations were treated (stated before the run).** Addendum 4 (commit f6f4c47) required a double-precision run (D) and an extended-precision run (X). X is used only if a feasibility check passed. **The registered way 2 is X if feasible, otherwise D.** The other variant is reported and cannot override the designated one. X was feasible, so X is the registered way 2.

**What was found.**
- The designated gauge-control check (X) passes every unchanged rule: agreement 2.77e-10, contour 3.5e-12, fit 9.7e-14, condition 174, all 11 sector verdicts agree with the first way (worst residual 5.8e-11).
- The first way, already on record, solves every sector of the main mode at order 5 with ordinary powers of r and no log terms (worst residual 6.4e-10). The scaling and random-source controls still stand, and the earlier main-mode second way still passes.
- **Disclosed.** The double-precision gauge run (D) misses the contour check, 1.8e-10 against 1e-10. By the pre-stated rule it does not override X. An earlier feasibility test failed because it compared X and D at different contour-point counts; that file is kept, and the test was rerun with matching counts (no tolerance changed) and passed.

**Verdict.** **SURVIVES_ORDER_5**: within the local formal-expansion framework at the flag-cone tip, no obstruction to the symmetric three-brane mode was found through fifth order. Not significant on its own.

**Open doors after doc 145 addendum 4.**
1. Order 6 and beyond (needs irreps up to (12,12) and more memory); the other flag-cone modes listed after the original doc 145.
2. The finite-circle three-brane (ALC) solve: paid, only with Shawn's approval.
3. Everything listed after docs 148, 150, 153, 155, 156, 159, 160 and 161 stays open; door one's global solve is paid (ask first); doc 139 stays reserved. Doc 162 is separately pre-registered.
4. The doc 125 fourth point stays **parked, not closed**.

*Still: not constructed, not disproven.*

## Update, doc 163: the excess-count rule on new sectors, a working symmetry test, and the real 3 modes (December 2026)

**What was asked.** Doc 162 addendum 1 had found, after the fact, that the excess 3 follows the size of the Hom space. This follow-up, pre-registered before any code, asked three things: whether that count-of-three rule holds on new, larger sectors; whether a new symmetry detector, one that has to pass planted controls first, finds a 3-fold symmetry of the resonance modes; and whether a real source can use all 3 modes.

**What came out.**
- **The advance test of the count-of-three rule holds.** All 10 new sectors (p+q ≥ 14) match the predicted excess, both ways: 3 where the fibre is full, 1 otherwise. The new integer roots 24 in (0,18) and 17 in (2,12) both have excess 1, as predicted. (14,4) was left unbuilt, as registered, for memory.
- **A 3-fold symmetry was not found within the tested candidates.** The new detector correctly reads a planted multiplet and a planted pencil with no symmetry. On (4,8) and (6,6) only the identity passed. Other hidden symmetries are not excluded.
- **The 3 modes are real.** Both ways give real dimension 3 in (4,8) and in (6,6). A real source can use all 3.

**Verdict.** Part A PASS; part B NO_SYMMETRY (not found within the tested framework); part C ALL_3_REAL. Doc 162's verdict is unchanged. Not significant on its own.

**Open doors after doc 163.**
1. Why the excess is 3 (the rule is a tested pattern, not a proof); the unbuilt full-fibre integer-root sector (14,4).
2. Symmetries outside the registered candidate set.
3. Everything listed after docs 148, 150, 153, 155, 156, 159, 160, 161 and 162 stays open; door one's global solve is paid (ask first); doc 139 stays reserved.
4. The doc 125 fourth point stays **parked, not closed**.

*Still: not constructed, not disproven.*
