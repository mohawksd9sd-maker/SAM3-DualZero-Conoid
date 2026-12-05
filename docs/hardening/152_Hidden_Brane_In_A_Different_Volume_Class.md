# Doc 152: The hidden brane in a different volume class (doc 128 open door 3)

**Originator:** Shawn Dykes. This is one of the small leftover tests flagged by the audit.

- **Pre-registration:** `experiments/doc152/criteria152.json`, committed before any code (first committed locally as doc 151; renumbered to 152 because another task took 151 at the same time, and the script was re-run with output identical apart from the number).
- **Script:** `experiments/doc152/hidden152.py`, which reuses doc 128's orientifold bookkeeping and writes `results152.json` and `log152.txt`. Runtime under 1 s.
- **Tests:** `tests/test_doc152.py` (4 tests).
- **Labels:** [D] computed · [R] literature · [A] assumption · [U] unknown.

**Bottom line.**
- **The second brane B fits in 24 other classes.** In doc 128's consistent orientifold, the tadpole leaves room for exactly one more brane B. Besides doc 128's own choice, B can sit in **24 other classes**. All 24 have the same, minimal, volume. A bigger-volume class, a stack of two, or two separate B branes never fit.
- **None of them gives a new term that pushes on our brane's position.** In 18 of the 24 classes, B crosses our brane A at points, so rigid triangles exist. But each one has charged matter at its corners, so its term needs those matter fields switched on (that is item 7, the triangle Yukawa coupling). In every class, some images of B run parallel to A in one direction. Those pieces only shift gauge couplings, and every group here is a single U(1), so nothing condenses.
- **Not found within F152. Not significant.** The doc 125 fourth point stays parked.

## Framework F152 [A]
- Doc 128's T⁶/(Z₃ × ΩR) hexagonal orientifold (Blumenhagen–Görlich–Körs) with zero background flux.
- Factorizable D6-branes with wrapping numbers up to 3.
- A in π₀ (doc 128), with doc 128's Kähler potential and SUGRA machinery.
- O6 planes of the usual negative type, so one brane on an O6 carries SO(2) ≅ U(1).
- Fluxes (doc 129's framework) are not included.

## Results [D]

**Controls (all pass).**
- C1: B in π₀ reproduces doc 128: the tadpole is saturated and the strip family has dimension 2.
- C2: a non-calibrated triple is rejected.
- C3: I(π₀, π₀) = 0, and |I(π₀, θπ₀)| = 3, matching docs 119 and 125.

**Q1. Where can B go?** I scanned 102 calibrated classes; the minimum volume is √3 = vol(π₀).
- 27 classes satisfy the tadpole with N_B = 1: the 3 in π₀'s own Z₃ orbit and **24 different ones**, e.g. wrappings (−2,1)(−1,0)(0,−1).
- Way 1 (integer homology) and way 2 (intersection pairings with the 8 basis cycles, plus the calibrated-volume budget) agree on all 102.
- N_B ≥ 2, or two B branes, exceeds the volume budget in every class.

**Q2. How does B meet A?** Intersection numbers agree two ways (integer determinants, and lengths times angles in lattice units) for all 24 × 6 pairs:
- **18 classes:** 4 of B's 6 images cross A at points (chiral matter, rigid triangles possible). The other 2 run parallel to A in one torus (N = 2 sectors).
- **6 classes:** all 6 images run parallel to A in exactly one torus.
- **No new superpotential term at zero matter vevs.** A holomorphic disk with its boundary only on A has zero area on a flat torus, so every rigid disk or triangle touching A has open-string fields at its corners. Its term has the form Y(Φ_A)·QQQ and vanishes unless those fields get vevs (rule P3; intersecting-brane Yukawa structure [R: Cremades–Ibáñez–Marchesano, hep-th/0302105, not re-verified this run]).
- **The parallel (N = 2) pieces** give position-dependent gauge thresholds (corrections to the gauge kinetic function), not W [A: standard non-renormalisation].

**Q3. Is there a hidden group that could condense?** No, checked two ways:
- the rank budget allows only N_B = 1, so B carries U(1);
- an abelian group is never asymptotically free (b ≤ 0).

So gaugino condensation is not found.

**Q4.** No Φ_A-dependent term was found at zero matter vevs, so there was nothing new to retest. Doc 128's B6 runaway stands.

## Disclosures
- The scan is limited to factorizable branes with wrappings up to 3. Non-factorizable or larger-wrapping classes have larger volume and would fail the budget, but only the scanned set was computed.
- K-theory charge constraints were not checked [U].

## Verdict
- **NOT_FOUND_WITHIN_F152.** Moving the hidden brane into any of the 24 other allowed classes creates no new force on our brane's position without matter vevs.
- **Not significant.**

**What stays open (parked, not closed):**
- matter vevs through the triangle couplings (item 7, docs 131–133);
- N = 2-sector thresholds together with a non-abelian sector, on orbifolds that allow one (item 4, doc 129);
- fluxes, which change the brane budget (doc 129);
- non-factorizable branes;
- K-theory constraints.
