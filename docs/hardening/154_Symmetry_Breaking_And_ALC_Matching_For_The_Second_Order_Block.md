# Doc 154: Symmetry-breaking deformations and ALC matching for doc 116's second-order block

**Originator:** Shawn Dykes. This doc covers small leftover tests from the wording audit. The audit row "bending the cones is blocked at second order (docs 115–116)" listed two untested frameworks: symmetry-breaking deformations, and ALC (finite-circle) matching instead of conical gluing.

- **Pre-registration:** `experiments/doc154/criteria154.json`, committed before any code.
- **Script:** `experiments/doc154/symalc154.py` → `results154.json`, `log154.txt`, `progress154.txt`. Runtime about 40 s with 2 BLAS threads.
  - It runs doc 116's engine in a scratch copy, so doc 116's files are untouched.
  - It extends doc 145's mode machinery to higher rates.
- **Tests:** `tests/test_doc154.py` (4 tests).
- **Labels:** [D] computed · [R] literature · [A] assumption · [I] heuristic · [U] unknown.

**Bottom line.**
- **Breaking the symmetry does not help.**
  - Every link deformation is obstructed at second order by the same amount (44.3405 per unit size), with or without any symmetry.
  - Deforming the three cones independently does not help: each cone's obstruction vanishes only if that cone is not deformed.
  - Doc 145's complete mode list has no other rate-0 direction to pair with.
- **ALC matching: no cancelling pair found up to rate 11.** On a finite-circle geometry, a second-order term could cancel the obstruction only if two modes have rates that add to zero and their symmetry types combine correctly. No such pair exists up to rate 11 (the list is complete below rate 12.04).
  - This is a necessary-condition heuristic, not a computation of the actual ALC metric.
- **Not significant.** Doc 116's block stands in both new frameworks, within these tests.

## Q1. Symmetry-breaking deformations [D]

**Q1a, generic link deformations.** I took 2000 random unit ξ in su(3), with no symmetry imposed.
- **Way 1** (doc 116's obstruction tensor): |Ob| = 44.34050067 ± 1e-14, the same in every direction.
- **Way 2** (equivariance): |Ob|/|(ξ²)₀| = 76.8000000 ± 2e-14, and |(ξ²)₀|² = 1/6 in Frobenius norm to 1e-16, so |Ob| must be constant.
- **Control C1:** Ob(0) = 0, and doc 116's value is reproduced.

**Per-cone deformations (the Z₃/S₃ tie dropped).** In 500 random triples with some cones undeformed, each cone's obstruction vanished exactly when that cone's ξ was zero. The obstruction is a per-link statement, so tying or untying the cones changes nothing.

**Q1b, any other rate-0 direction?** Doc 145's complete list (rates in (−3, 4], two ways) has exactly one genuine rate-0 mode: the (1,1) nearly-Kähler family. Besides that there is only the scaling, which is gauge. No other symmetry-breaking rate-0 partner exists.

## Q2. ALC matching selection rule [D for the scan, I for the reading]

**The heuristic.**
- In a finite-circle geometry, the tip region and the outer region meet on an annulus. There, both roots of each indicial pair are allowed: λ₊, and λ₋ = −7 − λ₊ (from μ = (λ+3)(λ+4)).
- A second-order term lands at rate 0, where the obstruction lives, only if λ_a + λ_b = 0. That means a tip-side mode at λ₊ times an outer-side mode at λ₋ = −λ₊, i.e. λ₊(a) − λ₊(b) = 7.
- The product must also contain the (1,1) representation, the obstruction's sector.

**The scan.**
- 25 irreps (k ≡ l mod 3, Casimir ≤ 300) give 96 indicial pairs with 0 < λ₊ ≤ 11.
- Genuine counts agree two ways (first-order system against gauge image, two gauge methods) at both roots.
- The list is complete below λ₊ = 12.04 by doc 145's Weitzenböck bound.

**The integer-rate modes.** An exact sum of 7 needs rational rates. The integer-rate genuine modes are:
- (1,1) at rates 0 and 1;
- (k,k) at rate 2k − 1 for k = 2…6 (rates 3, 5, 7, 9, 11). This is a pattern seen in the data, not proven;
- (3,0) at rate 3, (6,0) at rate 5, and (10,1) at rate 11.

**Result.** **No pair** satisfies both the rate sum and the (1,1) containment.
- The only rate-sum match is (4,4) at rate 7 with the rate-0 mode's partner at −7. But (1,1) is not in (4,4) ⊗ (1,1).
- The containment test agrees two ways: a direct root-shift rule, and Racah–Speiser on explicit weight multisets.
- Requiring a U(2)-invariant outer mode (a circle-symmetric background) leaves none as well.

**Controls.**
- C2: the conical case (only λ₊ at the apex) gives no pair, reproducing doc 116.
- C3: a planted fake rate-7 (1,1) mode is found to pair with the partner at −7, so the finder works.

## Disclosures
- **The pre-registered identity check had a units slip, fixed before recording.** The first run checked |(ξ²)₀|² = 1/6 in doc 116's inner product (−½ tr) instead of the Frobenius norm the criteria specify. In that inner product the constant is 1/3, so the check showed an error of 0.17. It was fixed to the Frobenius norm, as pre-registered, before the recorded run. The way-2 ratio (constant to 2e-14) was unaffected.
- A weight-multiset bug (an empty sum) crashed the first run before any result. It was fixed.
- Q2 is a heuristic about which terms are allowed. It does not compute amplitudes or the ALC metric, and it covers only modes up to rate 11. Pairs could exist at higher rates (for example, the (6,0) rate-5 mode's partner at −12 would need a rate-12 mode, which is beyond the cutoff) [U].

## Verdict
- **Q1: OBSTRUCTED_FOR_ALL_TESTED.** Symmetry-breaking and per-cone link deformations are all blocked at second order.
- **Q2: NOT_FOUND_WITHIN_SELECTION_RULE_UP_TO_RATE_11.** No rate-and-representation pair could cancel the block on a finite-circle annulus.
- **Not significant.**

**What stays open (parked, not closed):**
- rates above 11;
- an actual ALC metric computation, where amplitudes and non-homogeneous terms enter;
- other singularity models (the CP³ cones, doc 119);
- the global compact background (doc 116's best next lead).
