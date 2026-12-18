# REPORT_STARK_CONE — SAM-3 G₂ cone / convergence computations run on STARK

*Run date: Saturday Dec 12 2026, about 5:45 AM – 7:15 AM (America/Chicago). Run by Grok Bot for Pulpit (owner). Everything is local: nothing was uploaded to GitHub, Hugging Face, any API or any email. Originals under STARK's Desktop/OneDrive were never touched. The box's running Phase 2 processes and jarvis were not touched.*
*Labels as in the SAM-3 notes: [P] proven, [C] computational, [O] open. A negative result means only "not found within the framework tested". No complete G₂ metric, no conically singular G₂ manifold and no convergence proof is claimed anywhere below.*

## 0. Summary
STARK re-ran and extended the unfinished numerical parts of the S³×S³-cone programme (sam3-convergence Phase 2, and the "partial, still running" seed pencil check in sam3-s3s3-cone).
1. A new general-sector lean builder was validated against the released full build on 13 sectors (singular values agree to ≤ 5.3e-15).
2. The 12 seed-pencil sectors the box run skipped for size (dim 405–729) were all computed: **all 12 as predicted, no genuine excess at any rate jλ₁, j = 1..6.** The seed pencil check is now complete for all 68 sectors (56 from the box + 12 here).
3. The check was extended to levels j = 7 and 8: **66 new sectors (45 with forms, 21 without), 360 sector-rates, all as predicted, zero genuine excess.**
4. The solution-operator norm study ‖T_j‖ was extended from j ≤ 40 to **j ≤ 60** (sectors a ≤ 120). ‖T_j‖_max·dist_j/j stays in [1.474, 2.849] and for j = 41..60 sits in [1.474, 1.519], i.e. ≈ 1.5.
5. Small-divisor scans were pushed from j ≤ 5000 to **j ≤ 10⁷** (K-invariant seed, flag) and j ≤ 20000 (S³-orbit seed).
6. A new indicial-root scan of the Route-B weight window (λ₁, 2λ₁) = (1.424429, 2.848858) found **no genuine root for the K-invariant family; the only genuine roots in the window among scanned sectors are 2.520797 in (4,0,0) and 2.764982 in (3,2,1)** (odd labels, not reached from the even seed).
Convergence of the formal series remains **[O]**. The numerics again show no uniform bound on ‖T_j‖ (Route A does not close), consistent with the Phase 2 recommendation of Route B.

## 1. Hardware, software, environment
- STARK: Windows 10 Pro; Intel Core i7-7700HQ @ 2.80 GHz (4 cores / 8 threads); 15.9 GB RAM; GPU NVIDIA Quadro M1200 (4 GB, driver 582.16) plus Intel HD 630; C: free 32.6 GB at start. **The GPU was not used**: the work is complex dense/sparse linear algebra in NumPy/SciPy (CPU, 1–2 BLAS threads per job, 3–4 jobs in parallel).
- STARK had no usable Python. I installed an isolated Python 3.12.8 (NuGet package, nothing system-wide) under <STARK-work-folder>\py\pkg and a venv under ...\venv: numpy 2.5.5, scipy 1.18.1, sympy 1.14.0, mpmath 1.3.0, pytest. The box release used Python 3.13.5 with the same package versions.
- No newer SAM-3 cone/convergence folder exists on STARK (only two older local clones of an earlier SAM-3 repository, dated May–Aug 2026, plus SAM3_Paper_12_Numerical_Aspects_Convergence_Error_Bars.tex, 2026-05-14; none modified). **No folder or file named 12I12 exists** on STARK or in sam3-math (a grep for "12I12" over all of sam3-math/sam3 returned nothing); the nearest items are the K-family (a,a,0) sectors up to a = 12, so I did not run a separate "12I12" job.
- Inputs: copied (never moved) from the box: sam3-convergence/ and sam3-s3s3-cone/ from sam3-math.zip (released engine/vendor code, unchanged) plus the new scripts listed in §3.

## 2. Inventory: what was unfinished, and what was done
| item (source) | state before | action on STARK | state now |
|---|---|---|---|
| Seed pencil check jλ₁, j=1..6 (S3S3_00 "partial, still running") | 56 sectors done, 12 skipped (dim > 400) | computed all 12 with the lean builder | **68/68 as predicted** |
| Seed pencil, levels j = 7, 8 (reach: labels even, ≤ 2j, sum ≤ 4j) | not run | 66 new sectors | **all as predicted** |
| Phase 2 ‖T_j‖ growth (PHASE2_REPORT §3) | j ≤ 40 | tj_norms.py 60 and tj_analysis.py | j ≤ 60 done |
| Phase 1 small divisors F3 | K j ≤ 5000, flag j ≤ 2000, orbit j ≤ 300 | divisors_ext.py | j ≤ 1e7 / 1e7 / 2e4 |
| Route B step (i): indicial roots in (λ₁, 2λ₁) (PHASE2_REPORT §5) | not run | window_roots.py 18 | done, §6 |
| Cheap Route-A test (nonlinear K-reduced solver, share of S_j along y*) | needs a solver that does not exist | not done | open, §9 |
| Convergence of the formal series; mixed-rate seeds; first-order (π₇, dΘ′) check | [O] | — | still [O] |
| pytest in sam3-s3s3-cone/tests | — | run on STARK | 9 passed in 0.12 s (reads the stored JSON; it does not re-run the pencil) |

## 3. Scripts (new ones in stark/)
- stark/lean3.py — NEW. General-sector lean builder build_lean3((a,b,c)); generalises engine/lean.py (which handled (a,a,0) only). Hom_H(W, Λᵏm) sees only diagonal-SU(2) doubled spins ≤ 6, and ρ(m) moves the diagonal spin by ≤ 2, so the released operators (FL.homH_kron, FL.dmat) are rebuilt on the h-invariant subspace of diagonal doubled spin ≤ 8 (orthonormal highest-weight vectors, multiplicities allowed, then lowered). Reports inv_err (h-invariance of the subspace) and orth_err.
- stark/common3.py — rate_check and predicted copied verbatim from s3s3_pencil_check.py. Criteria: excess = jump = n₂−2n₁ exactly at γ-roots (λ+3)(λ+4)=c, else 0; H_ii holds; no grey-zone singular values.
- stark/validate_lean3.py (validation), stark/seed_big.py (12 skipped sectors, j=1..6), stark/seed_ext.py (levels 7, 8; rates jλ₁, j=1..8; resumable), stark/divisors_ext.py (small divisors; float64 vectorised, worst cases re-checked in 50-digit mpmath), stark/window_roots.py (indicial roots in the window), stark/summarize.py.
- Released code run unmodified (copy): sam3-convergence/engine/tj_norms.py 60, tj_analysis.py; pytest in sam3-s3s3-cone.
- Reproduce on STARK: cd src\stark; python validate_lean3.py; python seed_big.py; python seed_ext.py; python divisors_ext.py; python window_roots.py 18; then cd ..\sam3-convergence\engine; python tj_norms.py 60; python tj_analysis.py. Env: OMP/OPENBLAS/MKL threads 1–2.
- Wall clock on STARK (3–4 jobs in parallel): validate 7.0 min; seed_big 17 min summed; seed_ext 42 min summed; divisors ~3 min; window ~46 min; tj_norms 60: 4310 s (71.8 min), dominated by building sectors a = 0..120.

## 4. Validation of the general lean builder [C]
Against the released full build (S.irrep, FL.homH_kron) on 13 sectors: (0,0,0), (2,0,0), (2,2,0), (2,2,2), (4,2,0), (4,2,2), (4,4,2), (6,2,2), (6,4,2), (4,4,4), (6,4,4), (8,4,2), (6,6,2).
- Hom multiplicity vectors identical in all 13.
- Max relative singular-value difference of M(λ) over λ ∈ {0.7, λ₁, 2λ₁, 3.3, 5λ₁, 6λ₁}: **≤ 5.33e-15** (largest at (4,4,4)).
- rate_check output (kernel, jump, excess, H_ii, grey) at rates jλ₁, j=1..6 identical, full vs lean, in all 13. **pass: true** (results/validate_lean3.json).
- Speedups: (8,4,2) 55.3 s → 5.5 s; (6,4,4) 117 s → 24 s; (6,6,2) 72 s → 9.5 s.
- h-invariance error of the subspace: ≤ 5.8e-14 (validation sectors), ≤ 2.5e-11 (seed_big), ≤ 1.4e-09 (seed_ext).

## 5. S³×S³ seed pencil check [C]
Criterion as in the release: at every rate λ = jλ₁, λ₁ = (−7+√97)/2 = 1.424429, kernel jump and genuine excess equal the Lemma R prediction g = n₂ − 2n₁ at γ-roots and 0 elsewhere; H_ii holds; no grey-zone singular values; numerical Hom dims equal exact Hom dims.
### 5a. The 12 sectors skipped by the box run (dim > 400), j = 1..6
| sector | dim | lean dim | Hom dims n0..n5 | generic kernel | rank Y | h-inv err | secs |
|---|---|---|---|---|---|---|---|
| (10,10,4) | 605 | 115 | [1, 6, 15, 20, 15, 6] | 7 | 28 | 7.6e-12 | 74.4 |
| (10,6,6) | 539 | 119 | [1, 6, 14, 18, 14, 6] | 7 | 27 | 6.6e-12 | 76.9 |
| (10,8,4) | 495 | 110 | [1, 6, 14, 18, 14, 6] | 7 | 27 | 2.0e-12 | 65.7 |
| (10,8,6) | 693 | 140 | [1, 6, 15, 20, 15, 6] | 7 | 28 | 1.4e-11 | 132.8 |
| (12,10,2) | 429 | 70 | [1, 4, 10, 14, 10, 4] | 5 | 19 | 2.0e-11 | 17.3 |
| (12,6,4) | 455 | 70 | [0, 2, 5, 6, 5, 2] | 2 | 9 | 1.9e-12 | 18.0 |
| (12,6,6) | 637 | 95 | [1, 4, 10, 14, 10, 4] | 5 | 19 | 7.4e-12 | 45.8 |
| (12,8,4) | 585 | 95 | [1, 4, 10, 14, 10, 4] | 5 | 19 | 1.2e-11 | 44.4 |
| (8,6,6) | 441 | 140 | [1, 6, 15, 20, 15, 6] | 7 | 28 | 2.8e-12 | 120.0 |
| (8,8,4) | 405 | 115 | [1, 6, 15, 20, 15, 6] | 7 | 28 | 5.6e-12 | 68.4 |
| (8,8,6) | 567 | 147 | [1, 6, 15, 20, 15, 6] | 7 | 28 | 1.1e-11 | 140.5 |
| (8,8,8) | 729 | 165 | [1, 6, 15, 20, 15, 6] | 7 | 28 | 2.5e-11 | 212.2 |

**12/12 as predicted; no nonzero (excess, jump) at any of the 72 sector-rates; N₂ residual ≤ 3.6e-13; Hom dims match exact.** Together with the box's 56 sectors: **68/68 as predicted**, skipped_for_size empty up to dim 729. (In the box run the only nonzero entry was (2,2,0) at λ₁ = 1.424429 with (excess, jump) = (1, 1), the genuine mode.)
### 5b. New levels j = 7, 8 (rates jλ₁, j = 1..8)
Sectors in reach(8) minus reach(6): **66**; **45** have equivariant forms (run); **21** have none (exact Hom dims n₀..n₅ all 0; recorded in results/seed_ext_j7_8/). For the 45 run sectors: 360 sector-rates; **all_as_predicted = True; Hom dims match exact: True; H_ii true and no grey zone everywhere: True; nonzero (excess, jump) entries: 0**; max N₂ residual 3.9e-13; max h-inv err 1.4e-09; largest sector dimension 1573; summed CPU 2512 s.
Reading: a numerical confirmation, not a new proof, of non-resonance of the irrational seed at levels 7 and 8 in all reached sectors (Lemma R plus irrationality, S3S3-03 §3 [P]).

## 6. Indicial roots in the Route-B weight window (λ₁, 2λ₁) = (1.424429, 2.848858) [C]
Method: for every sector (a ≥ b ≥ c, a+b+c even, a+b+c ≤ 18) with equivariant forms (98 sectors; 33 with all labels even), scan λ ∈ [λ₁−0.02, 2λ₁+0.02] on a 600-point grid for minima of the singular value at the generic-kernel index of M(λ), refine with a bounded minimiser (xatol 1e-13), accept if the relative singular value is < 1e-7, then classify with rate_check (kernel jump, genuine excess).
Coverage: a γ-root ((λ+3)(λ+4) = c) lies below 2.849 only if c < 40.1, and a T-singular rate (c = 4(λ+1)(λ+3)) lies below 2.849 only if c < 90. Any sector with Casimir c < 90 has all labels ≤ 6, hence a+b+c ≤ 18, so every sector with even a+b+c that can have a root or T-singular rate in the window is covered. Sectors with odd a+b+c were not scanned (not reached from the even seed).
**Result:** roots in the open window: **λ = 2.520797 in (4,0,0)** (c = 36, kernel jump 1, genuine excess 1; γ-root (−7+√145)/2, the SU(2)×SU(2)×U(1)-type orbit of Foscolo–Haskins–Nordström, matching Phase 1 F5 and the "doc 165 candidate list" in S3S3_00) and **λ = 2.764982 in (3,2,1)** (c = 39, jump 1, excess 1; odd labels). The seed rate λ₁ itself sits at the lower edge ((2,2,0): relative singular value ≈ 0 at the edge, as expected).
**K-invariant family (a,a,0): no root in the window.** In fact the γ-roots are r(a) = (−7+√(1+12a(a+2)))/2: r(2) = λ₁ = 1.424429, r(4) = 5 exactly (integer; (4,4,0), c = 72), r(6) = 8.5104…, so the K-invariant problem has **no genuine root in (λ₁, 5)**, which contains the window. [C for the scan; [P] for the formula r(a) from Lemma R.]
Smallest relative singular value on the grid, sectors with c ≤ 100 (small means near a root):
| sector (a,b,c) | Casimir c=1.5Σa(a+2) | min rel. singular value on grid | root in window |
|---|---|---|---|
| (0, 0, 0) | 0 | 0.5146 | - |
| (1, 1, 0) | 9 | 0.2877 | - |
| (2, 0, 0) | 12 | 0.6653 | - |
| (2, 1, 1) | 21 | 0.2016 | - |
| (2, 2, 0) | 24 | 0.0000 | - |
| (3, 1, 0) | 27 | 0.2536 | - |
| (2, 2, 2) | 36 | 0.2744 | - |
| (4, 0, 0) | 36 | 0.0001 | 2.520797 (jump 1, genuine excess 1) |
| (3, 2, 1) | 39 | 0.0001 | 2.764982 (jump 1, genuine excess 1) |
| (3, 3, 0) | 45 | 0.0244 | - |
| (4, 1, 1) | 45 | 0.0257 | - |
| (4, 2, 0) | 48 | 0.3237 | - |
| (3, 3, 2) | 57 | 0.0767 | - |
| (5, 1, 0) | 57 | 0.0859 | - |
| (4, 2, 2) | 60 | 0.0880 | - |
| (4, 3, 1) | 63 | 0.0987 | - |
| (5, 2, 1) | 69 | 0.1250 | - |
| (4, 4, 0) | 72 | 0.1277 | - |
| (5, 3, 0) | 75 | 0.3747 | - |
| (4, 3, 3) | 81 | 0.1528 | - |
| (6, 1, 1) | 81 | 0.1719 | - |
| (4, 4, 2) | 84 | 0.1604 | - |
| (6, 2, 0) | 84 | 0.1807 | - |
| (5, 3, 2) | 87 | 0.1678 | - |
| (5, 4, 1) | 93 | 0.1816 | - |
| (6, 2, 2) | 96 | 0.1988 | - |
| (6, 3, 1) | 99 | 0.2054 | - |

Consequence for Route B step (i): any weight μ in (λ₁, 2λ₁) avoiding 2.520797 (and 2.764982 for odd-label sectors) is a non-indicial weight in the scanned sectors; for the K-invariant reduced problem the whole interval (λ₁, 5) is non-indicial. Caveat: this checks the indicial pencil only; it does not prove weighted Fredholmness or a contraction estimate.

## 7. Solution-operator norms ‖T_j‖, j ≤ 60 [C]
Definitions as in PHASE2_REPORT §3: T_j = M(jλ₁)⁺ [0; −D₄(jλ₁)] on admissible sources Z = ker(T_G2 D₄), operator 2-norm, sectors a = 0, 2, …, 2j; lean (a,a,0) builder; 8 random Gaussian admissible sources per sector; y* = left singular vector of the smallest non-zero singular value of M. Re-run with tj_norms.py 60: sectors a = 0..120 built (61 sectors). The box's j ≤ 40 values are reproduced exactly (j=6: 332.347; j=23: 494.620; j=40: 496.457).
Headline numbers (results/tj_analysis_stark_j60.json):
- **‖T_j‖_max · dist_j / j ∈ [1.474, 2.849] for j = 2..60**; j = 2..40: [1.506, 2.849]; **j = 41..60: [1.474, 1.519]**. Empirically ‖T_j‖_max ≈ 1.5 · j / dist_j, with dist_j = |jλ₁ − nearest root|.
- Log-log fits over j = 2..60: max‖T_j‖ ~ j^0.85; max‖T_j‖·dist_j ~ j^0.84 (for j ≤ 40 the exponents were 0.86 and 0.81). Raw max ‖T_j‖ is dominated by the small divisor and is not monotone: largest value **969.65 at j = 45** (a = 38, dist 0.0697); other peaks 523.8 (j=57), 496.5 (j=40), 494.6 (j=23).
- Far sectors (dist > 5) still grow: [1.91, 17.00] over j = 2..60 (1.9 → 12.3 for j ≤ 40).
- Share of random admissible sources along y* at the nearest sector: per-j medians in [0.210, 0.644], mean 0.491: **no suppression along the near-resonant direction** (unchanged from Phase 2).
- Median random gain / max‖T_j‖ at the nearest sector: [0.16, 0.53].
- Range residual for admissible sources (sectors a ≥ 2): ≤ 7.8e-11. Sector a = 0 excluded as before (residual ≈ 0.65–0.7; 1.1 at j = 50, in a = 0 only; a = 0 is never the argmax).
- **Accuracy limit:** the h-invariance error of the lean subspace grows with a: 9.0e-8 (a=40), 5.2e-6 (a=60), 4.6e-5 (a=80), 3.7e-4 (a=100), 1.9e-3 (a=120), max 3.8e-3. At the sectors nearest to resonance (which set the maxima) it is ≤ 1.18e-06, so the maxima are reliable to about 1e-6 relative; far-sector values for j > 40 are good to about 3 digits at best.
Rows j = 41..60:
| j | rate j·λ1 | argmax a | nearest a | dist_j | max ‖T_j‖ | ‖T_j‖·dist/j | median gain at nearest | share along y* |
|---|---|---|---|---|---|---|---|---|
| 41 | 58.4016 | 34 | 34 | 1.3025 | 47.03 | 1.494 | 14.82 | 0.547 |
| 42 | 59.8260 | 36 | 36 | 0.7384 | 86.26 | 1.517 | 34.48 | 0.454 |
| 43 | 61.2504 | 36 | 36 | 0.6860 | 93.89 | 1.498 | 16.61 | 0.478 |
| 44 | 62.6749 | 38 | 38 | 1.3548 | 49.35 | 1.519 | 12.21 | 0.485 |
| 45 | 64.0993 | 38 | 38 | 0.0697 | 969.65 | 1.501 | 188.48 | 0.442 |
| 46 | 65.5237 | 38 | 38 | 1.4941 | 45.70 | 1.484 | 11.14 | 0.506 |
| 47 | 66.9482 | 40 | 40 | 0.5466 | 129.39 | 1.505 | 40.26 | 0.543 |
| 48 | 68.3726 | 40 | 40 | 0.8779 | 81.37 | 1.488 | 20.19 | 0.474 |
| 49 | 69.7970 | 42 | 42 | 1.1627 | 63.54 | 1.508 | 14.82 | 0.503 |
| 50 | 71.2214 | 42 | 42 | 0.2617 | 284.99 | 1.492 | 78.67 | 0.482 |
| 51 | 72.6459 | 42 | 42 | 1.6862 | 44.66 | 1.477 | 13.38 | 0.447 |
| 52 | 74.0703 | 44 | 44 | 0.3543 | 219.41 | 1.495 | 41.51 | 0.466 |
| 53 | 75.4947 | 44 | 44 | 1.0701 | 73.32 | 1.480 | 25.37 | 0.512 |
| 54 | 76.9192 | 46 | 46 | 0.9703 | 83.38 | 1.498 | 22.20 | 0.394 |
| 55 | 78.3436 | 46 | 46 | 0.4541 | 179.73 | 1.484 | 94.95 | 0.562 |
| 56 | 79.7680 | 48 | 48 | 1.5863 | 53.00 | 1.501 | 9.93 | 0.379 |
| 57 | 81.1924 | 48 | 48 | 0.1618 | 523.80 | 1.487 | 126.46 | 0.535 |
| 58 | 82.6169 | 48 | 48 | 1.2626 | 67.71 | 1.474 | 30.06 | 0.583 |
| 59 | 84.0413 | 50 | 50 | 0.7777 | 113.06 | 1.490 | 30.18 | 0.449 |
| 60 | 85.4657 | 50 | 50 | 0.6467 | 137.07 | 1.477 | 52.85 | 0.595 |

Rows j = 2..40:
| j | rate j·λ1 | argmax a | nearest a | dist_j | max ‖T_j‖ | ‖T_j‖·dist/j | median gain at nearest | share along y* |
|---|---|---|---|---|---|---|---|---|
| 2 | 2.8489 | 2 | 2 | 1.4244 | 4.00 | 2.849 | 0.89 | 0.395 |
| 3 | 4.2733 | 4 | 4 | 0.7267 | 11.20 | 2.713 | 3.08 | 0.551 |
| 4 | 5.6977 | 4 | 4 | 0.6977 | 12.68 | 2.212 | 3.03 | 0.419 |
| 5 | 7.1221 | 6 | 6 | 1.3883 | 8.18 | 2.270 | 2.69 | 0.530 |
| 6 | 8.5466 | 6 | 6 | 0.0362 | 332.35 | 2.003 | 79.48 | 0.416 |
| 7 | 9.9710 | 6 | 6 | 1.4606 | 8.74 | 1.825 | 3.27 | 0.534 |
| 8 | 11.3954 | 8 | 8 | 0.6046 | 25.13 | 1.899 | 3.93 | 0.373 |
| 9 | 12.8199 | 8 | 8 | 0.8199 | 19.41 | 1.768 | 3.48 | 0.210 |
| 10 | 14.2443 | 10 | 10 | 1.2360 | 14.87 | 1.838 | 3.85 | 0.563 |
| 11 | 15.6687 | 10 | 10 | 0.1885 | 101.18 | 1.733 | 25.85 | 0.371 |
| 12 | 17.0931 | 10 | 10 | 1.6129 | 12.28 | 1.651 | 2.91 | 0.427 |
| 13 | 18.5176 | 12 | 12 | 0.4379 | 50.77 | 1.710 | 10.80 | 0.432 |
| 14 | 19.9420 | 12 | 12 | 0.9865 | 23.27 | 1.640 | 7.39 | 0.484 |
| 15 | 21.3664 | 14 | 14 | 1.0614 | 23.94 | 1.694 | 5.97 | 0.487 |
| 16 | 22.7909 | 14 | 14 | 0.3631 | 71.90 | 1.632 | 17.88 | 0.450 |
| 17 | 24.2153 | 16 | 16 | 1.6828 | 16.98 | 1.681 | 5.11 | 0.487 |
| 18 | 25.6397 | 16 | 16 | 0.2584 | 113.25 | 1.626 | 28.11 | 0.431 |
| 19 | 27.0641 | 16 | 16 | 1.1660 | 25.72 | 1.578 | 7.56 | 0.569 |
| 20 | 28.4886 | 18 | 18 | 0.8786 | 36.91 | 1.622 | 11.56 | 0.585 |
| 21 | 29.9130 | 18 | 18 | 0.5459 | 60.71 | 1.578 | 17.78 | 0.560 |
| 22 | 31.3374 | 20 | 20 | 1.4978 | 23.77 | 1.618 | 8.65 | 0.569 |
| 23 | 32.7619 | 20 | 20 | 0.0734 | 494.62 | 1.578 | 127.39 | 0.474 |
| 24 | 34.1863 | 20 | 20 | 1.3510 | 27.40 | 1.542 | 8.21 | 0.509 |
| 25 | 35.6107 | 22 | 22 | 0.6919 | 57.03 | 1.578 | 17.84 | 0.612 |
| 26 | 37.0352 | 22 | 22 | 0.7325 | 54.84 | 1.545 | 15.98 | 0.550 |
| 27 | 38.4596 | 24 | 24 | 1.3099 | 32.54 | 1.579 | 7.99 | 0.540 |
| 28 | 39.8840 | 24 | 24 | 0.1145 | 378.36 | 1.547 | 88.50 | 0.539 |
| 29 | 41.3084 | 24 | 24 | 1.5389 | 28.62 | 1.519 | 5.68 | 0.494 |
| 30 | 42.7329 | 26 | 26 | 0.5031 | 92.39 | 1.549 | 29.37 | 0.615 |
| 31 | 44.1573 | 26 | 26 | 0.9213 | 51.23 | 1.523 | 13.93 | 0.406 |
| 32 | 45.5817 | 28 | 28 | 1.1204 | 44.31 | 1.551 | 10.08 | 0.403 |
| 33 | 47.0062 | 28 | 28 | 0.3041 | 165.60 | 1.526 | 55.25 | 0.543 |
| 34 | 48.4306 | 30 | 28 | 1.7285 | 30.40 | 1.545 | 6.89 | 0.527 |
| 35 | 49.8550 | 30 | 30 | 0.3129 | 170.99 | 1.529 | 44.22 | 0.581 |
| 36 | 51.2794 | 30 | 30 | 1.1115 | 48.79 | 1.506 | 13.28 | 0.447 |
| 37 | 52.7039 | 32 | 32 | 0.9297 | 60.95 | 1.532 | 14.22 | 0.427 |
| 38 | 54.1283 | 32 | 32 | 0.4947 | 115.99 | 1.510 | 51.63 | 0.644 |
| 39 | 55.5527 | 34 | 34 | 1.5464 | 38.69 | 1.534 | 10.42 | 0.392 |
| 40 | 56.9772 | 34 | 34 | 0.1219 | 496.46 | 1.513 | 221.19 | 0.582 |

Interpretation [C, not a proof]: ‖T_j‖ ≈ 1.5 j / dist_j. With the divisor data of §8 (j·dist ≥ 0.0666 up to 10⁷ for the K-invariant seed), extrapolating the empirical law gives a worst-case ‖T_j‖ ≲ 1.5 j²/0.0666 ≈ 22.5 j²: polynomial, but a step-by-step majorant recursion η_j ≲ ‖T_j‖ Σ η_i η_{j−i} with ‖T_j‖ ~ j² only gives Gevrey-type (factorial) bounds. So Route A (majorant) does not close from these numbers, matching the Phase 2 recommendation of Route B. The data do **not** show divergence (random sources are not the actual nonlinear sources).

## 8. Small divisors dist(jλ₁, nearest root), extended [C]
Roots r = (−7+√(1+4c))/2 over all sectors the level-j source can reach (a superset of the genuine roots, so worst case). Float64 vectorised; nearest root by inversion plus neighbours; the 6 worst points of each family were recomputed in 50-digit mpmath (agreement ≈ 3e-3 relative at the 1e-7 level, which is double-precision cancellation; ≈ 1e-8 relative at the 1e-4 level).
| family | range of j | min dist (at j) | min j·dist (at j) | min j²·dist (at j) | log-log slope of running-min dist |
|---|---|---|---|---|---|
| K-invariant (a,a,0), c = 3a(a+2), a even ≤ 2j | 2 … 10⁷ | 1.0594e-07 (j = 629040) | **0.0666 (j = 629040)** | 1.3018 (j = 6) | -1.028 |
| flag cone (m,m), c = 4m(m+2) | 2 … 10⁷ | 4.8429e-08 (j = 1786683) | **0.0865 (j = 1786683)** | 0.3829 (j = 2) | -0.917 |
| S³×S³ orbit seed, c = 12n, n a sum of three triangular numbers p(p+1)/2 with p,q,r ≤ j, p+q+r ≤ 2j (nearest integer n; representability checked for the 15 worst j) | 2 … 20000 | 5.6716e-09 (j = 10814) | 6.133e-05 (j = 10814) | **0.1008 (j = 3)** | — |
Running minimum of dist over j ≤ J, K-invariant: J=10: 0.03616; 10²: 5.67e-3; 10³: 1.333e-3; 10⁴: 9.02e-5; 10⁵: 7.97e-5; 10⁶: 1.06e-7; 10⁷: 1.06e-7. Flag: J=10: 0.0957; 10²: 1.99e-3; 10³: 5.55e-4; 10⁴: 1.49e-4; 10⁵: 1.63e-5; 10⁶: 1.15e-6; 10⁷: 4.84e-8.
Worst K-invariant points by j·dist: (j=629040, 0.0666), (6, 0.2170), (227797, 0.3075), (4009, 0.3615, the Phase 1 point), (79, 0.448), (383, 0.510). Worst flag points: (1786683, 0.0865), (25, 0.1261), (81, 0.1614), (2, 0.1915), (10388, 0.2182).
Reading: the running minimum of dist scales like J^−1.03 (K) and J^−0.92 (flag), i.e. min over j ≤ J of dist ≈ 1/J, as an equidistribution heuristic predicts (about 2J trials into an interval of length O(1)). The Phase 1 value j·dist ≥ 0.217 (K, j ≤ 5000) is therefore **not a uniform constant**: it is beaten at j = 629040 (0.0666), though the minimum of j·dist stays of order 0.07–0.09 over 10⁷ values with no sign of faster decay in this range. For the orbit seed min j²·dist = 0.1008 (j = 3) for all j ≤ 20000 (Phase 1: 0.10 for j ≤ 300), so j²·dist ≥ 0.1 holds on the whole range. A proven lower bound dist ≥ c·j^−p is [O] (Schmidt subspace theorem for linear forms in 1, √97, √(1+12a(a+2)); not attempted).

## 9. Not done, blockers, failure modes
1. **Nonlinear K-reduced S³×S³ solver** (the cheap Route-A test: actual share of S_j along y* at j = 6, 11, 23) was not implemented. It needs a K-reduced Hitchin-map level solver that is not in the released code. It is the decisive remaining test for Route A and is [O].
2. Convergence of the formal series [O]; mixed-rate seeds [O]; first-order (π₇, dΘ′) check in the doc-166 style [O]; Route B (weighted Fredholm and contraction) [O]. §6 supplies only the indicial-root part of step (i).
3. Lean-builder accuracy degrades with a (§7); sectors a > 100 are trustworthy to about 3 digits away from resonance.
4. The window scan covers a+b+c even, ≤ 18 only (exhaustive for c < 90 as argued); odd-sum sectors not scanned; the grid has 600 points, so a very narrow dip could in principle be missed (grid threshold relative singular value < 0.05, refined threshold < 1e-7).
5. Divisor numerics are float64 (mpmath re-check only for the worst 6 per family); the orbit family uses the nearest integer n only (a superset of the reachable Casimirs; exact reachability checked for 15 worst j).
6. The box's S3S3_00 status line says 2 sectors were skipped, (8,6,6) and (8,8,4); its JSON actually lists 12 skipped. All 12 are now done.
7. No file or folder called 12I12 was found anywhere; if it lives somewhere else (e.g. Anchor's repo), point me to it.
8. Not run on STARK, per the user's pivot: HSTO/Samson compression and LM ablations. The GPU (Quadro M1200, 4 GB) was unused because the workload is complex dense linear algebra of size ≤ about 1600.

## 10. File locations
- STARK: <STARK-work-folder>\ with results\ (validate_lean3.json, seed_big\*, seed_ext_j7_8\*, window_roots.json, divisors_extended.json, tj_norms_stark_j60.json, tj_analysis_stark_j60.json, tj_*_box_j40.json (copies of the box outputs), summary_stark.json), logs\, src\stark\ (new scripts), src\sam3-convergence\ and src\sam3-s3s3-cone\ (copies), export.zip, REPORT_STARK_CONE.md.
- Box: <work>/sam3-study/REPORT_STARK_CONE.md (this file); the full result export unpacked at <work>/sam3-study/stark-cone/out/ (results/, logs/, stark/) and zipped at <work>/sam3-study/stark-cone/export.zip.
- Suggested repo placement for Anchor: sam3-convergence/stark_phase3/ holding stark/*.py, results/*.json, logs/*.log, with this report as PHASE3_REPORT.md. The scripts import the vendored engine through ../sam3-convergence/engine relative paths; adjust sys.path in lean3.py if moved.
