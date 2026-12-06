# Doc 162 — The p+q = 12 sectors of C(CP³): condition H and the order-13 resonance predicted by doc 146

**Originator: Shawn Dykes.** Pre-registered criteria: `experiments/doc162/criteria162.json` (commit 0b52ab6, pushed before any doc-162 code).
- Code: `experiments/doc162/sectors162.py` (builder and tests), `assemble162.py` (applies the criteria).
- Results: `experiments/doc162/results162.json`. Tests: `tests/test_doc162.py`.
- Compute: free, local, 4 BLAS threads, niced. The doc 145 level-5 run on the same box (PID 854791) was not touched.

## Question
Doc 146 proved the all-orders claim conditional on H (no compatibility conditions beyond d∘d = 0 and the G₂ identity). It also found that every finite root of a sector's pencil obeys (λ+3)(λ+4) = Casimir. Applied to the new sectors, that formula predicts a positive-integer root 13 in sector (4,8) (Casimir 272) and 12 in (6,6) (Casimir 240), and none in the other five p+q = 12 sectors. So the hypothesis was: H holds in all seven sectors, and (4,8) carries an order-13 resonance.

## Verdict
**No pre-registered outcome label applies. The prediction is not confirmed under its registered wording, but the resonance itself is found.**

- The registered CONFIRMED needs the excess e(13) = 1 in (4,8). We measured **e(13) = 3** in both ways.
- MISSED needs e(13) = 0. That is not the case either.
- UNDETERMINED needs the two ways to disagree, a grey rank call, a failed control or an unbuilt (4,8). None of these happened.
- So the list has no label for "present, with excess 3". We do not relabel it CONFIRMED after the fact. Every other piece of the CONFIRMED wording holds (see below).

**In plain words.**
- **The resonance at 13 is there.** In (4,8) the root 13 is found to 1e-14 and there is a rank drop at 13. The kernel jumps from 7 to 10 at 13, and not at 12, 12.37 or 13.37. Both ways agree, with no grey rank decision.
- **It is not pure gauge.** The gauge test gives genuine = 3 (the kernel has rank 10, and the gauge span has rank 7 inside it).
- **The multiplicity is 3 here, not 1.** The registered outcome expected 1. We did not look for the reason, and it is not explained within this doc.
- **(4,8) is of reached type.** It has a swap-even U(2)-invariant, so swap-even sources can reach it. Its Jordan size m(13) = 1.
- **The (6,6) prediction also holds.** The root 12 is found, with e(12) = 3 and genuine 3. (6,6) has no swap-even invariant (swap (1,0)), so it is not reached by swap-even sources.
- **Nothing extra.** There is no other positive integer root ≤ 60 in any sector, and no formula deviation. All 14 finite roots match (λ+3)(λ+4) = Casimir to 1e-6 (in fact ~1e-14).
- **H holds in all seven sectors.** The identity rows span the left null space at k + 0.37 for k = 1..16, the rank does not drop at integers 1..16, and the G₂ row residual is ≤ 3e-15. The one exception is the excess at 13 in (4,8) and at 12 in (6,6), which is the root behaviour above. H_HOLDS in every sector, with no grey call.

## Sectors
| (p,q) | dim | Casimir | swap-even U(2)-inv. | integer root | e(12), e(13) (both ways) |
|---|---|---|---|---|---|
| (0,12) | 819 | 360 | yes | none | 0, 0 |
| (2,10) | 1925 | 312 | no | none | 0, 0 |
| **(4,8)** | 2415 | 272 | yes | **13** | 0, **3** |
| **(6,6)** | 2401 | 240 | no | **12** | **3**, 0 |
| (8,4) | 1995 | 216 | yes | none | 0, 0 |
| (10,2) | 1309 | 200 | no | none | 0, 0 |
| (12,0) | 455 | 192 | yes | none | 0, 0 |

(Every sector has exactly one U(2)-invariant. "Yes" means it is swap-even.)

## Two ways, and controls
- **Way 1:** float64, with the highest-weight Hom_H basis and the exact-Taylor Θ′. The root scan, the rank gap rule and the H check follow doc 146.
- **Way 2:** Θ′ recomputed independently by mpmath finite differences (dps 50, agreeing with the exact one to 2e-15), with the kernels recomputed by mpmath SVD (dps 30). The gauge test uses doc 137b's construction.
- **Controls pass:**
  - (0,2) gives e(1) = 1 and (0,4) gives e(4) = 1.
  - (0,10) and (2,8) have no integer root.
  - Casimir matches the formula to ≤ 1e-8 in every sector.
  - d∘d ≤ 6e-13 and the basis orthonormality is ≤ 4e-15. (The registered bound for both was 1e-10; the larger d∘d is well inside it.)
  - The Θ′ projection residual is ≤ 1e-14.
  - Teeth: e(12.37) = e(13.37) = 0 in every sector.

## Disclosures
1. **Builder overflow, fixed in the open.** My first lean builder (written after the criteria) took new columns with an absolute threshold. For (4,8), (0,12), (10,2), (6,6) and (8,4) it picked up numerical noise and raised "dimension overflow", for example 2080 > 1309.
   - Those first attempts are the "not built" lines in the progress file (22:28–22:37 CST), and (2,10) was cut off by me.
   - The fix replaced the threshold with one relative to each round's largest singular value, computed from the Gram matrix with a cut of 1e-4. It also re-projects twice.
   - It was tested on (2,2), (0,12) and (10,2) before the rerun. In every sector, the smallest kept singular value (1.4–4.9) is far above the largest dropped one (≤ 5.5e-7). The dimension then equals the Weyl dimension exactly.
   - (12,0) was built before the fix and passed.
   - Nothing from the failed attempts is used.
2. The interim "assembled" line at 23:14 in the progress file was a dry run on the sectors built so far. The final assembly is `results162.json`.
3. The excess of 3 comes from the two-way rank decisions and was not examined further. The criteria were not changed after seeing it.

## Assumptions and limits
[D] docs 137b–137f and 146; [A] the top piece of Sym^p C⁴ ⊗ Sym^q V5 is the relevant irrep; [AN] numerical rank decisions with the gap rule. H is verified numerically in these seven sectors, not proven. This does not settle sectors beyond p+q = 12. The outcome wording stays within "not found within the tested framework" where negative.
