# Doc 163 — An advance test of the excess-count rule, an explicit-group symmetry detector, and the real dimension of the 3 modes

**Originator: Shawn Dykes.** Pre-registered criteria: `experiments/doc163/criteria163.json` (commit 6b98502, pushed before any doc-163 code, scratch included). Follows doc 162 (verdict unchanged, 4619303) and doc 162 addendum 1 (POST_HOC, ff723c3 / ab32a92).
- Code: `experiments/doc163/partA163.py`, `symBC163.py`, `assemble163.py` (applies the criteria). Drivers: `runA163.sh`, `runBC163.sh`, `chain163.sh`.
- Results: `resultsA163.json`, `resultsBC163.json`, `results163.json`. Tests: `tests/test_doc163.py`.
- Compute: free, local, 4 BLAS threads, niced. No paid compute. (14,4) was registered in advance as NOT_FEASIBLE (memory) and was not attempted.

## Question
Doc 162 addendum 1 found, after the fact, that the excess is 3 at both formula roots of every sector whose Hom dimensions are the full fibre [1,6,15,20,15,6], and 0 or 1 elsewhere, on the 28 sectors with p+q ≤ 12. That pattern was POST_HOC. This doc tests three pre-registered questions on new data:

- **(A)** Does the same excess-count rule hold on 10 new sectors with p+q ≥ 14, none of which were in those 28?
- **(B)** Do the 3 genuine modes at the resonances in (4,8) and (6,6) form a symmetry multiplet under an explicit candidate group, using a detector that first has to pass planted controls (the addendum 1 commutant test failed its own control)?
- **(C)** Can a real source use all 3 modes, or is the real dimension smaller than the complex one?

## Verdict
- **Part A: PASS.** All 10 new sectors were built and tested, both ways, with controls passing. Every tested root matches the predicted excess (3 on the three full-fibre sectors, 1 on the other seven). The Hom-dimension classes also match the registered rule R1. No grey rank call.
- **Part B: NO_SYMMETRY** on both (4,8) at 13 and (6,6) at 12. The three planted controls passed first, so the detector was applied. Within the registered candidate set, no element other than the identity preserved the pencil. This means a 3-fold symmetry was **not found within the tested framework**. Other hidden symmetries are not excluded (that limit was stated in advance).
- **Part C: ALL_3_REAL** on both (4,8) and (6,6). Both ways give real dimension 3, with the structure checks passing. So each of the 3 complex modes is a complexified real mode, and a real source can use all 3.

Doc 162's verdict and doc 162 addendum 1's POST_HOC status are unchanged.

**In plain words.**
- The count-of-three rule, written down before these new sectors were built, held on all of them. Where the shape has the full set of fibre directions, the excess is 3; where it does not, the excess is 1. That includes the two new integer roots that were predicted in advance: 24 in (0,18) and 17 in (2,12), both with excess 1.
- The new symmetry test is able to recognise a planted multiplet and to reject a planted pencil with no symmetry. On the real resonances it did not find a symmetry among the geometric candidates we registered (the normaliser element and the connected centraliser of the circle in SO(6)).
- The 3 modes are real. A real source is not forced to drop some of them for reality conditions.

## Part A: the 10 new sectors
The registered predictions were: e = 3 at both roots in (12,2), (14,2) and (10,4) (full-fibre class by R1); e = 1 at both roots in the other seven.

| (p,q) | dim | Casimir | Hom dims | pred. e | e, both ways | integer roots | status |
|---|---|---|---|---|---|---|---|
| (14,0) | 680 | 252 | [1,4,9,12,9,4] | 1 | 1, 1 | none | PASS |
| (16,0) | 969 | 320 | [1,4,9,12,9,4] | 1 | 1, 1 | none | PASS |
| (18,0) | 1330 | 396 | [1,4,9,12,9,4] | 1 | 1, 1 | none | PASS |
| (0,14) | 1240 | 476 | [1,2,5,8,5,2] | 1 | 1, 1 | none | PASS |
| (0,16) | 1785 | 608 | [1,2,5,8,5,2] | 1 | 1, 1 | none | PASS |
| **(0,18)** | 2470 | 756 | [1,2,5,8,5,2] | 1 | 1, 1 | **24**, −31 | PASS |
| (12,2) | 1976 | 260 | [1,6,15,20,15,6] | 3 | 3, 3 | none | PASS |
| (14,2) | 2835 | 328 | [1,6,15,20,15,6] | 3 | 3, 3 | none | PASS |
| (10,4) | 3080 | 276 | [1,6,15,20,15,6] | 3 | 3, 3 | none | PASS |
| **(2,12)** | 3016 | 420 | [1,6,13,16,13,6] | 1 | 1, 1 | **17**, −24 | PASS |

(14,4) (dim 6250, integer root 17, full-fibre class) remains NOT_FEASIBLE, as registered: it was not attempted.

## Two ways, and controls (A)
- **Way 1:** numpy SVD, exact-Taylor Θ′, doc 146 gap rule.
- **Way 2:** mpmath SVD (dps 30) of the pencil built with the mpmath finite-difference Θ′ of doc 162.
- **Controls pass:**
  - (4,8) at 13 gives e = 3; (0,2) at 1 gives e = 1; (2,0) at both roots gives e = 0. Both ways, no grey call.
  - In every new build: Casimir matches the formula to well inside 1e-8 (in fact, the recorded values agree at the printed digits), d∘d ≤ 1.0e-12, Hom basis orthonormality ≤ 5.1e-15, bracket check ≤ 9.1e-14, and the builder singular-value gap (smallest kept / largest dropped) is far above 1e5 (kept ≥ 1.41, dropped ≤ 6.3e-7).
  - The formula roots are found to 1e-6 in every new sector (in fact the finite spectrum matches them, with no extras).
  - Teeth: dim ker M(r + 0.37) equals the gauge rank at every root of every new sector.

## Part B: the explicit-group symmetry detector
The detector is given explicit candidate matrices, built from the geometry, not inferred from the pencil. An element passes if it intertwines both pencil matrices to 1e-8. On the genuine 3-dimensional space, the commutant of the passing group is then tested (dimension 1 with a non-scalar action would be MULTIPLET_3).

**Planted controls, run first, all required outcomes met:**
- B-ctrl-1 (symmetric triple, SO(3) candidates): MULTIPLET_3.
- B-ctrl-2 (generic pencil, same SO(3)-type candidates; the control that failed in doc 162a1): NO_SYMMETRY.
- B-ctrl-3 (same symmetric triple, only the cyclic Z₃ of the copies as candidates): SPLIT.

The same code was also run on the small control sectors (0,2) and (4,2) first. Both gave NO_SYMMETRY (only the identity passed).

**Main sectors.** After those controls, the detector was applied to (4,8) at 13 and (6,6) at 12. In both, 27 candidates were tested (the normaliser representative n, 12 random connected-centraliser elements, and n times each, plus the identity). Only the identity passed. The residual of n is about 1.33 and 0.08 on the two pencil matrices in (4,8), and 1.33 and 0.08 in (6,6), far above the 1e-8 threshold. Registered outcome: **NO_SYMMETRY** in both sectors.

The candidate set is the symmetries commuting with the Sp(2) action that come from the homogeneous structure. Other hidden symmetries are not excluded.

## Part C: real versus complex dimension
A real structure J on the representation is built from the factor structures, checked to commute with the action, to square to +1 on W (and to −1 on the C⁴ factor alone), and to preserve the invariant line. Two independent counts of the real dimension of the genuine space then agree.

| sector | genuine (complex) | real dim, way 1 / way 2 | outcome |
|---|---|---|---|
| (0,2) at 1 (control) | 1 | 1 / 1 | real dimension 1, as required |
| (4,2) (control) | 3 | 3 / 3 | ALL_3_REAL |
| (4,8) at 13 | 3 | 3 / 3 | ALL_3_REAL |
| (6,6) at 12 | 3 | 3 / 3 | ALL_3_REAL |

Structure checks: the pencil-compatibility residual is ≤ 2.4e-15, the leak of σ(Q) out of Q is ≤ 3.2e-15, J leaks out of W by ≤ 1.0e-14, C⁴ squares to −1 (residual 1.2e-15) and W squares to +1 (residual 7.1e-15).

## Disclosures
1. An early `resultsBC163.json` (01:08 America/Chicago, 6 December 2026) held only the planted controls and the small control sectors (0,2) and (4,2). That was not a run of the main sectors. Parts B and C on (4,8) and (6,6) were run after part A finished, at 08:20 and 08:33 the same morning, and those are the results used here.
2. On the old saved (2,0) pencil, `finite_eigs` returned no roots (the registered control for that sector is the excess, which is 0 at both formula roots, both ways). Every new sector's finite spectrum matches the formula roots.
3. The criteria were not changed after seeing the results. Assembly uses `assemble163.py` against commit 6b98502.
4. The excess-count rule is still a tested pattern, not a proof of why the number is 3. (14,4), the smallest full-fibre sector beyond p+q = 12 with an integer root, was not built.

## Assumptions and limits
[D] docs 137b–137f, 146, 162, 162a1 machinery; [A] the top piece of Sym^p C⁴ ⊗ Sym^q V5 is the relevant irrep; [AN] numerical rank decisions with the gap rule. A negative here means only "not found within the tested framework".
