# Doc 165 — Mode scan on the Atiyah–Witten S³×S³ cone, compared with the known families and with Shawn's modes

**Originator: Shawn Dykes.** Follows doc 164 (next check). Code: `experiments/doc165/s3s3_165.py` (geometry), `scan165.py` and `scan165_allperms.py` (scan). Results: `results165.json`, `results165_allperms.json`; logs `log165.txt`, `log165_allperms.txt`. Free, local, light (about 1 minute of CPU). Not pre-registered: a quick follow-up, run once with no tuning, so read it as exploratory.

## Question
List the genuine (non-gauge) tip/deformation modes of the G₂ cone over the nearly Kähler S³×S³ = SU(2)³/ΔSU(2), using the same scan as docs 137b and 145. Compare them to the known FHN, Brandhuber–Gomis–Gubser–Gukov (BGGG) and Bryant–Salamon parameters, and to Shawn's modes (CP³ rate 1, U(2)-invariant, doc 137b–f; flag rate 2.178908, doc 145). Could any S³×S³ mode be a hidden match?

## Verdict: NOT FOUND to be a match, within the framework tested. Undetermined for the deeper question.

## Method
- The scan is doc 145's `stageA145.analyse`, with the flag geometry replaced by S³×S³.
  - Cone modes at rate λ correspond to coclosed 2-forms on the link with eigenvalue (λ+3)(λ+4), minus pure gauge.
  - Each SU(2)³ irrep (a,b,c) is analysed separately.
  - The nearly Kähler structure uses the cyclic Z₃ shift of the three SU(2) factors, the same way the flag used its order-3 element.
- Window: rates in (−3, 4]. Irreps are included up to Casimir 93, and the Weitzenböck completeness bound (t = 4, min P₀ = 0) puts the threshold at Casimir 94.98. So the list is complete for rates up to 4, inside this approach.

## Checks (all passed)
| Check | Result |
|---|---|
| Nearly Kähler identities | metric scale c = 1/3 gives \|ReΩ\|² = 4.000000, dReΩ = 0, dImΩ = 2ω² to 4e-15, J² = −1 to 0 |
| d² = 0 on every H-equivariant space | max 1.4e-13 over 104 irreps |
| Weitzenböck formula against the direct Laplacian | agrees to ≤ 6e-14 (checked on all irreps of dimension ≤ 60) |
| Laplacian on functions | lowest nonzero eigenvalue 9, in (1,1,0); it matches the Casimir |
| Two independent ways to count genuine modes | agree for every mode |
| Permutation consistency | all ordered triples (104 irreps) give the same rates as the sorted ones, so the list does not depend on factor ordering |
| Pattern from doc 137b | no genuine modes at rates in (−3, 0], as found for CP³ and the flag |

Not done: no positive control on a known S³×S³ result, no re-run of the CP³ or flag scans in this session, and the modes' own formal-series survival was not tested.

## The mode list (genuine, non-gauge; each row is one Z₃/S₃ orbit of irreps)
| rate λ | SU(2)³ irreps (doubled spins, all orderings) | genuine modes per irrep |
|---|---|---|
| **1** | (2,0,0) | 1 |
| 1.405125 | (1,1,0) | 1 |
| 1.424429 | (2,2,0) | 1 |
| **2** | (2,1,1) | 1 |
| 2.520797 | (4,0,0) | 1 |
| 2.567764 | (3,1,0) | 1 |
| 2.720153 | (2,1,1) | 1 |
| 2.764982 | (3,2,1) | 1 |
| 3 | (2,2,0) | 1 |
| 3.226812 | (3,3,0), (4,1,1) | 1 each |
| 3.324555 | (2,2,2) | 2 |
| 3.557439 | (3,2,1) | 1 |
| 4 | (2,2,2), (4,1,1) | 1 each |

- **The fully symmetric sector (0,0,0) has no genuine mode in the window.**
- No mode sits at rate 2.178908.
- There are genuine modes at rate 1 and at rate 2, but they are not in the invariant sector.

## Comparison with the known families
| Known family | Symmetry | Where it sits in this scan | Match? |
|---|---|---|---|
| S³×S³ smoothings (three, related by triality; FHN Example 3.14, BGGG) | SU(2)³-invariant (cohomogeneity one) | the (0,0,0) sector. Its parameters (p,q), i.e. the scale r₀, are not in the window (see below) | not found to match: every listed mode breaks SU(2)³ |
| FHN B₇ and related ALC families | SU(2)³ | same sector, same conclusion | not found to match |
| Bryant–Salamon on the other two cones | Sp(2) / SU(3) | different link | not applicable |

- On the S³×S³ cone the known parameters are all SU(2)³-invariant. The only SU(2)³-invariant sector is (0,0,0), and it has no genuine mode in (−3, 4].
- By the same pattern as the CP³ case (doc 142), I expect these parameters to sit at rates below −3. I did not recompute that here.
- So none of the listed modes is the (p,q) deformation or the circle length. Every listed mode breaks the cohomogeneity-one symmetry.

## Comparison with Shawn's modes
- **Flag-cone rate 2.178908 (doc 145).** No S³×S³ mode has this rate, and the cone is different anyway.
- **CP³ rate 1 (docs 137b–f).** S³×S³ does have a genuine rate-1 mode: one per irrep (2,0,0), (0,2,0) and (0,0,2), a triplet permuted by the Z₃ shift.
  - The equal number 1 is a **numerical coincidence of the eigenvalue 20 = (1+3)(1+4)**, not an identification. The two modes live on different links, and their symmetry groups differ (U(2) inside Sp(2) on CP³; one SU(2) factor adjoint on S³×S³).
  - Nothing in this scan identifies one with the other, so I did not find a hidden match.
- **What is left open.** Two cones with different links cannot be re-parameterizations of each other as local germs. The only remaining door is a global or duality relation (for example through the circle quotient and the brane picture), and this scan does not test that.

## Next check (free, light)
Take the Z₃-symmetric rate-1 mode on S³×S³ (the sum over the three orderings of (2,0,0)). Run the same formal-series survival test as docs 137c–137e (levels 2–4). The outcome would say whether this mode is obstructed, survives with a log, or survives cleanly. Compare that with the CP³ mode's survival pattern.

*Not constructed, not ruled out: no hidden match to the S³×S³ cone was found within the framework tested.*

## Addendum (doc 166, same day)
The modes in the table above are **closed-and-coclosed candidates**. They have not yet been filtered by the first-order torsion-free check or by the pencil kernel-jump test of doc 146. Doc 166 applied both to the rate-1 triplet, and to the rate-3 and rate-4 entries in the same irreps. They were **not found to pass**. The other rates are untested. The conclusion "no hidden match found within the framework tested" is unchanged, but the table should be read as a candidate list.
