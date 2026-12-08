# Doc 166 — Survival test of the Z₃-symmetric rate-1 triplet on the S³×S³ cone: the test cannot start, because the triplet fails the first-order check

**Originator: Shawn Dykes.** Follows doc 165. Code: `experiments/doc165/survive166.py`, which reuses the doc 137c/137e/146 machinery with the geometry swapped to S³×S³. Results: `results166.json`, log `log166.txt`. Free, local, light (about 5 seconds of CPU per run). Not pre-registered; run as a quick follow-up, so read it as exploratory.

## Question
Doc 165 listed a rate-1 closed-and-coclosed 3-form on C(S³×S³) in each of the irreps (2,0,0), (0,2,0), (0,0,2), a triplet permuted by the Z₃ shift. Does the Z₃-symmetric combination survive the formal series at levels 2–4, as the CP³ rate-1 mode does (docs 137c–137f, 146)? How does the outcome compare?

## Verdict: NOT FOUND to be a first-order mode within the framework tested, so the survival test has no input. Undetermined for the S³×S³ cone as a whole.

## What happened
1. **First-order check fails for all three triplet members.** This is the same check doc 137c ran on the CP³ rate-1 mode, which passed.

   | Member | closed | equivariant | π₁ part | **π₇ part** | **dΘ′(a)** | pass |
   |---|---|---|---|---|---|---|
   | (2,0,0) | 5e-15 | 4e-16 | 2e-15 | **3.6** | **7.6** | no |
   | (0,2,0) | 1e-14 | 1e-15 | 1e-15 | **3.6** | **9.8** | no |
   | (0,0,2) | 2e-14 | 5e-16 | 9e-16 | **3.0** | **7.9** | no |

   - Each member is closed and coclosed, but it has a large component in the 7 of G₂. It is therefore not a solution of the linearised torsion-free equations.
   - This is the same pattern doc 146 reported for some of doc 137b's candidates (rates 2.62, 3 and 5 on CP³).
2. **Second check, the full pencil of doc 146.** The true linearised system is M(λ) = [D₃(λ); D₄(λ)Θ′]. A genuine tip mode at rate λ needs the kernel of M(λ) to jump above its generic size at that λ.
   - I ran this on every sector reachable from V^⊗k with k ≤ 4. These are the irreps (a,b,c) with a,b,c even and a+b+c ≤ 8, taken in sorted order.
   - **No kernel jump at any integer rate 1 to 4 in any sector.** That includes (2,0,0) at rate 1, (2,2,0) at rate 3 and (2,2,2) at rate 4, the three places doc 165 listed.
   - The pencil does detect extra kernel when it exists: (4,4,0) jumps from 3 to 4 at rate 5. That is a control inside the same run.
   - Hypothesis H of doc 146 holds in every sector tested (rankY equals the left-null dimension, no grey cases). Sectors (6,0,0) and (8,0,0) have no equivariant forms at all.
3. **Explicit level-2 solve.** I ran it anyway (a port of doc 137c with the Casimir-isotypic split of V⊗V). Its residuals are not meaningful, because the starting mode is not a first-order solution. They are in `results166.json` for the record and are **not** used for any conclusion.

## Comparison with the CP³ rate-1 mode
| | CP³ rate-1 (14 of Sp(2), U(2)-invariant) | S³×S³ rate-1 triplet |
|---|---|---|
| closed and coclosed | yes | yes |
| first-order torsion-free check | **passes** (doc 137c) | **fails** (π₇ ≠ 0, dΘ′ ≠ 0) |
| pencil kernel jump at rate 1 | yes (genuine mode) | **no** |
| survival through formal levels | levels 2–5 survive; log at rate 4 (docs 137c–137f, 146 conditional on H) | not applicable: no first-order mode |

So the "numerical coincidence of rate 1" noted in doc 165 is weaker than stated there. The S³×S³ rate-1 object is a candidate that does not solve the torsion-free equations. It is not a rate-1 relative of Shawn's CP³ mode.

## Disclosures and limits
- Orientation: with the nearly Kähler structure used in doc 165 the cone form φ_C was not positive. Here I use the opposite J (sign −1), for which φ_C = r³ReΩ − r²dr∧ω is a positive G₂ form with identity metric; I checked the other three sign combinations. Θ(φ_C) = −ψ_KL holds to 7e-16, and Θ′ has the expected eigenvalue types (4/3, 1, −1 with multiplicities 1, 7, 27).
- The doc 165 scan used the other J. Its rates agreed across all orderings of the factors, and the closed-and-coclosed condition does not depend on J, so the doc 165 *candidate list* stands. What it lacks is this first-order filter.
- I applied the pencil test only at integer rates 1–6 and only to the sorted even-label sectors. The other candidate rates in doc 165 (1.405, 1.424, 2, 2.52, …) were **not** filtered. Some may pass the first-order check. That has not been tested.
- Sectors with half-integer spins cannot be reached from the triplet, so they were not tested here.

## Consequence for doc 165
Doc 165's headline stands: no hidden match to Shawn's modes was found within the framework tested. But the "genuine modes" in its table are closed-and-coclosed *candidates*. At least the rate-1, 3 and 4 entries in the irreps reachable from the triplet fail the stricter test. An addendum has been added to doc 165.

## Next check (free, light)
Apply the first-order check and the pencil jump test to the remaining doc 165 candidates, rate by rate (1.405, 1.424, 2, 2.52, 2.57, 2.72, 2.76, 3.23, 3.32, 3.56). Then list which S³×S³ tip modes are real. Only a real mode would be worth a survival test.

*Not constructed, not ruled out: the S³×S³ rate-1 triplet was not found to be a first-order mode within the framework tested.*
