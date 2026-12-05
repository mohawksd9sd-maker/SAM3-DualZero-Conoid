# Doc 138b: a duality search for maps exchanging T0 and T1, and a dedicated vacuum census

**Originator: Shawn Dykes.** Pre-registered criteria: `experiments/doc138b/criteria138b.json` (commit 7f6b710, pushed before any doc 138b code).
Scripts: `experiments/doc138b/duality138b.py` → `duality138b.json`, `duality138b_log.txt`; `census138b.py` → `census138b.json`, `census138b_log.txt`, per-job record `census138b_jobs.jsonl` (commit a906232; free, local, about 1 min for part U and about 40 min of box time for part V). Tests: `tests/test_doc138b.py` (7).

## Question
Doc 138 left two doors open for selecting the slice T0 = γ(T1):
1. A duality that exchanges the T0 cycle (Re Ω) and the T1 cycle (J1 ∧ dx7). Its fixed set could be the slice.
2. A vacuum census with data. Doc 138's 240 searches all ran away to large volume.

## Verdict
- **Part U (dualities): DUALITY_SELECTS_SLICE not found within the linear automorphisms of the exact Hitchin volume on the 7-dimensional untwisted period space of T⁷/S3.** Every automorphism found keeps the T0 line fixed (up to sign and scale).
- **Part V (census): CENSUS_SELECTS not found within the FB–FE census.** The census is powered: 34 vacua, above the pre-registered 20.
- Combined outcome: **NOT_FOUND_WITHIN_TESTED_FRAMEWORKS**. Not significant, and not closed. The untested items are listed below.

## Part U results (each checked two ways)
The basis is Re Ω (T0), J1dx7 (T1), J2dx7, J3dx7, and the three mixed forms K12, K23, K13 (unit-modulus coefficients). The exact Hitchin volume was rebuilt in exact Q(√3) arithmetic and matches doc 131's numeric `hitchin()` to 9e-16. det B equals exactly 1 at the standard point.

| Check | Result | Way 1 | Way 2 |
|---|---|---|---|
| U1 continuous | The Lie algebra of projective automorphisms has **dimension 10**. It is exactly the centraliser gl(3) ⊕ gl(1) of S3 (torus mixings plus x7 scaling). **Every element leaves the T0 line alone**: the T0↔T1 entries are below 1e-15. The geometric torus and x7 scalings lie in it (residual 2e-14). | 5-point finite-difference gradient of log Vol, dim 10 | analytic derivative (1/9) tr(B⁻¹ dB), dim 10, same subspace |
| U1 discrete | Of the 645,120 signed permutations, **96 preserve Vol7 up to a constant**. All 96 fix Re Ω up to sign. **T0 → T1: 0.** They include 16 tori-2/3 swaps. | vectorised screen at 3 points (1e-9), re-checked at 20 points: 96/96 | exact Q(√3) check det B(Mp)·det B(q) = det B(Mq)·det B(p) at 3 rational points: 96/96 |
| U1 doc-135 normaliser | 48 maps, of which 24 are tori-2/3 swaps (control passes). They give 8 distinct period maps, all signed permutations, and all 8 are among the 96 survivors. Maps moving T0: 0. | numeric volume spread < 1e-9 | exact Q(√3) check |
| Supplementary (not pre-registered) | The degree of t ↦ det B(p + t v) along a direction v is unchanged by every linear map that preserves Vol7 up to a constant. That includes scaled maps and maps outside the identity component. **Degree along T0 = 12, along T1 = 3** (J2, J3: 3; K: 6). So within linear maps of the untwisted periods, a map sending the T0 line to the T1 line would contradict this invariant. | FFT of det B on a circle in t | exact forward differences in Q(√3) |
| U2 | Never reached: 0 candidates exchanging T0 and T1. | — | — |

## Part V results (each checked two ways)
**Design against the doc 138 runaway:**
- The residual is scale-invariant, r = ∇V·(Im T, Im T, 1, 1)/|V|. It does not reward V → 0 at large volume.
- Each start runs the cheap F-term route (D_i W = 0) first, then a critical-point polish, then the direct route.
- The box is compact and bounded: Re T ∈ [−3, 3], Im T ∈ [0.3, 20] (enlarged to 20 per the criteria), Im Φ ∈ [−5, 5].
- Every end point is classified.

**Ensemble:**
- Frameworks: FB, FC, FD_xi_gluino, FD_loop_gluino, FD_xi_race, FE_uplift_gluino, FE_uplift_race.
- 40 parameter sets each (280), with 5 starts per set (1,400 starts).
- Start types: on the slice T0 = T1, on the slice T0 = S(T1), two random, and one near the doc 138 AdS point.

| Item | Result |
|---|---|
| Control | The doc 138 AdS point is re-found from a nearby start (deviation 3.3e-10). Passes. |
| End points | 36 vacuum end points (34 distinct vacua), 873 ran to Im T = 20, 132 hit another boundary, 359 interior stalls. The runaway is reduced but still dominant, so it is disclosed. |
| Vacua | **34**: rel. gradient < 1e-6 with numpy (way 1), all 34 re-verified with mpmath (way 2, max 7.2e-8). Per framework: FD_xi_race 19, FD_xi_gluino 11, FB 3, FE_uplift_gluino 1, and zero found in FC, FD_loop and FE_uplift_race. 27 AdS, 7 dS. Found from all start types (slice-I 10, slice-S 10, random 9, near-AdS 5). |
| Slice distance (two ways) | Fundamental-domain distance: min 0.076, median 0.34. j-invariant distance: min 0.19, median 0.51. **Vacua within 0.05 of the slice: 0 by both measures.** The permutation null fraction is 0.004. Selection needs ≥ 5 near-slice vacua at ≥ 5× null; not met. |
| Identification | x = −1 in the Higgs class among near-slice vacua: 0 (14 of 34 vacua are in the Higgs class, but none is near the slice). |
| Fourth point | 32 of 34 vacua sit at the automatic mirror point Φ = 0 (x = +1). The top non-automatic x value is shared by 1 of 34 (2.9%), against the 80% needed. Fourth point not found within this census; it stays **parked, not closed**. |

## Disclosures (plain)
- **The registered 40-point continuous system was underdetermined.** 40 scalar equations for 50 unknowns always leave at least 10 free directions, so the registered run's "dim 10" is uninformative on its own. A 160-point run (same two ways) is the informative one. It also gives dim 10, with a clean singular-value gap (0.04 down to 4e-15). This gap in the criteria was found while running and is disclosed here, not hidden.
- **Bug, found and fixed before the recorded run.** The exact re-check of the doc-135 normaliser maps reseeded its random generator for every point. That made it test 3 copies of the same point, which would let any map pass. A unit test caught it, because the T0↔T1 swap "passed". After the fix, the exact check rejects that swap and still confirms all 96 survivors and all 8 normaliser maps. The same bug in the test file was fixed too.
- A variable-name crash in a first scratch call of U1 was fixed before the recorded run.
- **The census was interrupted** at 208 of 280 jobs. Each job is seeded and appended to `census138b_jobs.jsonl`, and the rerun resumed only the 72 missing jobs. A 7-job smoke test (same seeds, so identical results) is part of the record.
- **Scratch, not recorded:** a parameter-continuation (homotopy) start from the doc 138 AdS point lost track at about 40% of the path in 4 out of 4 trials. It was dropped in favour of the design above.
- An earlier, unfinished 138b attempt left uncommitted code in another working copy. It was read but not used for these results. Its continuous check had the same 40-point issue, and it lacked the exact re-check.
- The degree invariant is a supplementary check beyond the criteria, labelled as such.

## Translation and assumptions
**(1) Mapping of Shawn's idea:**
- "A duality exchanges the two tori" is translated as a linear map of the 7 untwisted periods that preserves the exact Hitchin volume up to a constant (so it is a Kähler isometry of K = −3 log Vol7) and sends Re Ω to J1 ∧ dx7.
- "Dynamics selects the slice" is translated as vacua clustering within 0.05 of T0 = γ(T1) at five times the permutation null.

**(2) Assumptions this adds that Shawn's idea does not require:**
- [D] doc 131's T⁷/S3 untwisted period space and exact Hitchin volume.
- [A] Dualities act linearly on the untwisted periods. This is true for geometric and axion-shift dualities, but it is not assumed to exhaust U-duality.
- [A] The doc 138 superpotential and Kähler terms (illustrative for FC–FE).
- [A] L = w = 1.
- [A] The census box: axions |Re T| ≤ 3 and |Im Φ| ≤ 5, as in doc 138; Im T ≤ 20.
- [A] Accepted vacua need rel. gradient < 1e-6 (np) and < 1e-4 (mp), as in doc 138.

**(3) What depends on what:**
- Part U depends only on the untwisted Vol7, and it covers every linear map through the degree invariant.
- Part V depends on the frameworks, the box and the search method. 62% of starts still ran to Im T = 20, so vacua outside this method's reach are not counted.

## Still untested (doors open)
1. Twisted-sector (blow-up) moduli and their dualities.
2. Non-linear and non-perturbative dualities, such as E7(ℤ)-type U-dualities beyond Kähler isometries of the untwisted sector, and the non-linear SL(2,ℤ) action T → γ(T).
3. IIA and heterotic dual frames.
4. Non-geometric fluxes.
5. Landscape measures.
6. A larger or differently designed census, for example in FC, FD_loop and FE_uplift_race, where zero vacua were found in this census.

Negatives here mean **"not found within the stated framework"**, never "impossible".
