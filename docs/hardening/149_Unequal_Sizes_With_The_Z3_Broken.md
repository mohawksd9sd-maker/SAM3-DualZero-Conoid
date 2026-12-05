# Doc 149: Unequal sizes with the Z₃ broken (doc 114 open door)

**Originator:** Shawn Dykes. This is one of the small leftover tests from the wording audit (row "Doc 114: the three-fold balance forces equal sizes", untested framework "unequal sizes with the Z₃ symmetry broken").

- **Pre-registration:** `experiments/doc149/criteria149.json`, committed before any code. It was first committed locally as doc 148 (0347f8b, before the script existed). Another task took doc 148 on GitHub first, so the identical criteria were re-committed as doc 149 and the script was re-run under the new number with output identical apart from the doc number (that local commit was never pushed).
- **Script:** `experiments/doc149/unequal149.py` → `results149.json`, `log149.txt`. Runtime about 80 s, almost all of it the way-2 linear programs.
- **Tests:** `tests/test_doc149.py` (5 tests, independent brute-force re-checks).
- **Labels:** [D] computed · [R] literature · [A] assumption · [U] unknown.

**Bottom line.**
- In doc 114's toy (three arms, no extra class in the core, every arm glued the same way round), **unequal sizes were not found** even with the Z₃ dropped. Every type assignment gives either no solution or equal sizes. So doc 114's "equal sizes" did not depend on imposing Z₃: the flux balance alone forces it.
- Unequal sizes **do appear** as soon as the toy is relaxed in any of three ways:
  1. one arm glued with its orientation reversed (then the three fluxes are collinear, two against one);
  2. four or more cone points;
  3. a junction core that carries its own 4-form class β ≠ 0 (a non-toy core).
- Breaking the balance has a cost that grows like the square of the size mismatch.
- **Not significant.** This is linear algebra inside a toy whose core is an assumption.

## Framework F149 [A]

Doc 114's invariant-sector flux balance: Σ_k C_k g_k w_{t_k} = β.
- C_k > 0 is the CP² volume at cone point k. w₀ = (0, −1), w₁ = (−1, 0), w₂ = (1, 1) are doc 114's three resolution-type fluxes in H⁴(SU(3)/T²) = R², reproduced exactly from doc 114's formula.
- g_k is the identification map of arm k into the core. It is any lattice automorphism preserving {±w}: a group of order 12, the Weyl S₃ times the orientation flip (computed, not assumed).
- β is the class carried by the core (β = 0 in doc 114).
- Invariant sector only. The non-invariant obstructions (doc 111 roots 1.772 and 3, Foscolo's obstructed deformations) are not seen [U].

## Results [D]

**Controls (all pass).**
- C1: reproduces doc 114 exactly (6 all-different assignments positive, all 1:1:1).
- C2: the planted 4-arm case (0,1,2,0) recovers the family C₁ + C₄ = C₂ = C₃ (dimension 2), both ways.
- C3: all-same-type never balances, n = 3–6.
- C4: zero mismatch gives a zero floor.

**Q1, three arms with every map (27 × 12³ = 46,656 configurations).**
- 6,480 balance with positive sizes.
- 3,888 of them allow unequal sizes, and every one of those is collinear and uses an orientation-reversing map, e.g. fluxes (0,−1), (0,−1), (0,+1) with C₃ = C₁ + C₂.
- With orientation-preserving maps only (1,296 positive configurations), **none** allow unequal sizes.
- Way 1 (exact rational cone test) and way 2 (linear programming) agree on every configuration.

**Q2, n arms with identity maps.**

| n | type multisets | balance | unequal allowed | family dimension (max) |
|---|---|---|---|---|
| 4 | 15 | 3 | 3 | 2 |
| 5 | 21 | 6 | 6 | 3 |
| 6 | 28 | 10 | 10 | 4 |

Both ways agree everywhere.

**Q3, a core class β ≠ 0** (7×7 lattice of β, both ways agree):
- three different types balance for every β. Sizes are then C = particular + s(1,1,1): unequal, with differences fixed by β and one free modulus;
- (0,0,1) balances for 9 of 48 β;
- (0,0,0) balances for 3 of 48 β.
- β is a free parameter here [A]; no compact model was used to derive it.

**Q4, cost of unequal sizes in the β = 0 toy.**
- For C_k = C(1 ± d), the forced torsion floor is 6.7e-9, 6.7e-11, 6.7e-13 and 6.7e-15 for d = 1e-1 down to 1e-4.
- The slope is exactly 2.000, so the cost goes as d². The closed form and the quadrature agree to 7e-16.

## Disclosures
- **The verdict text was fixed before recording.** The first draft of the script had a hard-coded verdict line written before the results. It said unequal sizes needed four arms or β ≠ 0, which turned out to be wrong: the run also found the three-arm orientation-flip family. The verdict is now computed from the data, and the Q1 classification (collinear, flip or no flip) was added before the recorded run. The pre-registered questions, methods, controls and rules were not changed.
- Way 2 uses bounds 1 ≤ C ≤ 100, which is a normalisation; way 1 has no bounds.

## Verdict
- **UNEQUAL_SIZES_FOUND_WITHIN_F149** via three relaxations: an orientation-reversed arm (collinear), four or more arms, or a core class β ≠ 0.
- **NOT_FOUND_WITHIN_F149** for doc 114's own toy with Z₃ dropped (three arms, β = 0, orientation-preserving maps). There the flux balance itself forces equal sizes, with no symmetry needed.
- **Not significant.** It sharpens doc 114's statement: equal sizes come from the balance, not from Z₃.

**What stays open (parked, not closed):**
- whether an orientation-reversed arm or a core class β is realised in any actual compact G₂ model (non-toy cores);
- the non-invariant sector;
- lower-symmetry classes (doc 113 door, next).
