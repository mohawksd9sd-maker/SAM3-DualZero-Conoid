
import json, glob, os
O='<work>/sam3-study/stark-cone/out/results'
a=json.load(open(O+'/tj_analysis_stark_j60.json')); rows=a['rows']; S=json.load(open(O+'/summary_stark.json'))
g=lambda j,k:(rows[str(j)] if str(j) in rows else rows[j])[k]
D=json.load(open(O+'/divisors_extended.json')); W=json.load(open(O+'/window_roots.json'))
def tj_table(js):
    t="| j | rate j·λ1 | argmax a | nearest a | dist_j | max ‖T_j‖ | ‖T_j‖·dist/j | median gain at nearest | share along y* |\n|---|---|---|---|---|---|---|---|---|\n"
    for j in js:
        t+="| %d | %.4f | %d | %d | %.4f | %.2f | %.3f | %.2f | %.3f |\n"%(j,j*(-7+97**.5)/2,g(j,'argmax_a'),g(j,'nearest_a'),g(j,'dist'),g(j,'max_normT'),g(j,'normT_x_dist_over_j'),g(j,'gain_median_nearest'),g(j,'share_median_nearest'))
    return t
big="| sector | dim | lean dim | Hom dims n0..n5 | generic kernel | rank Y | h-inv err | secs |\n|---|---|---|---|---|---|---|---|\n"
for r in S['seed_big']['rows']: big+="| (%s) | %d | %d | %s | %d | %d | %.1e | %.1f |\n"%(r[0].replace('_',','),r[1],r[2],r[3],r[4],r[5],r[6],r[7])
win="| sector (a,b,c) | Casimir c=1.5Σa(a+2) | min rel. singular value on grid | root in window |\n|---|---|---|---|\n"
for k,s in sorted(W['sectors'].items(), key=lambda kv:(kv[1]['cas'],kv[0])):
    if s['cas']<=100: win+="| %s | %.0f | %.4f | %s |\n"%(k,s['cas'],s['min_rel_sv_on_grid'],', '.join('%.6f (jump %d, genuine excess %d)'%(r['lam'],r['kernel_jump'],r['genuine_excess']) for r in s['roots_in_window']) or '-')
K=D['K_invariant_s3s3']; F=D['flag_mm']; Orb=D['s3s3_orbit_seed']
T=S['tj']; SE=S['seed_ext']; SB=S['seed_big']
md=f"""# REPORT_STARK_CONE — SAM-3 G₂ cone / convergence computations run on STARK

*Run date: Saturday Dec 12 2026, about 5:45 AM – 7:15 AM (America/Chicago). Run by Grok Bot for Pulpit (owner). Everything is local: nothing was uploaded to GitHub, Hugging Face, any API or any email. Originals under STARK's Desktop/OneDrive were never touched. The box's running Phase 2 processes and jarvis were not touched.*
*Labels as in the SAM-3 notes: [P] proven, [C] computational, [O] open. A negative result means only "not found within the framework tested". No complete G₂ metric, no conically singular G₂ manifold and no convergence proof is claimed anywhere below.*

## 0. Summary
STARK re-ran and extended the unfinished numerical parts of the S³×S³-cone programme (sam3-convergence Phase 2, and the "partial, still running" seed pencil check in sam3-s3s3-cone).
1. A new general-sector lean builder was validated against the released full build on 13 sectors (singular values agree to ≤ 5.3e-15).
2. The 12 seed-pencil sectors the box run skipped for size (dim 405–729) were all computed: **all 12 as predicted, no genuine excess at any rate jλ₁, j = 1..6.** The seed pencil check is now complete for all 68 sectors (56 from the box + 12 here).
3. The check was extended to levels j = 7 and 8: **66 new sectors (45 with forms, 21 without), 360 sector-rates, all as predicted, zero genuine excess.**
4. The solution-operator norm study ‖T_j‖ was extended from j ≤ 40 to **j ≤ 60** (sectors a ≤ 120). ‖T_j‖_max·dist_j/j stays in [1.474, 2.849] and for j = 41..60 sits in [{T['ratio_range_j41_60'][0]:.3f}, {T['ratio_range_j41_60'][1]:.3f}], i.e. ≈ 1.5.
5. Small-divisor scans were pushed from j ≤ 5000 to **j ≤ 10⁷** (K-invariant seed, flag) and j ≤ 20000 (S³-orbit seed).
6. A new indicial-root scan of the Route-B weight window (λ₁, 2λ₁) = (1.424429, 2.848858) found **no genuine root for the K-invariant family; the only genuine roots in the window among scanned sectors are 2.520797 in (4,0,0) and 2.764982 in (3,2,1)** (odd labels, not reached from the even seed).
Convergence of the formal series remains **[O]**. The numerics again show no uniform bound on ‖T_j‖ (Route A does not close), consistent with the Phase 2 recommendation of Route B.

## 1. Hardware, software, environment
- STARK: Windows 10 Pro; Intel Core i7-7700HQ @ 2.80 GHz (4 cores / 8 threads); 15.9 GB RAM; GPU NVIDIA Quadro M1200 (4 GB, driver 582.16) plus Intel HD 630; C: free 32.6 GB at start. **The GPU was not used**: the work is complex dense/sparse linear algebra in NumPy/SciPy (CPU, 1–2 BLAS threads per job, 3–4 jobs in parallel).
- STARK had no usable Python. I installed an isolated Python 3.12.8 (NuGet package, nothing system-wide) under <STARK-work-folder>\\py\\pkg and a venv under ...\\venv: numpy 2.5.5, scipy 1.18.1, sympy 1.14.0, mpmath 1.3.0, pytest. The box release used Python 3.13.5 with the same package versions.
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
- Reproduce on STARK: cd src\\stark; python validate_lean3.py; python seed_big.py; python seed_ext.py; python divisors_ext.py; python window_roots.py 18; then cd ..\\sam3-convergence\\engine; python tj_norms.py 60; python tj_analysis.py. Env: OMP/OPENBLAS/MKL threads 1–2.
- Wall clock on STARK (3–4 jobs in parallel): validate 7.0 min; seed_big 17 min summed; seed_ext 42 min summed; divisors ~3 min; window ~46 min; tj_norms 60: 4310 s (71.8 min), dominated by building sectors a = 0..120.

## 4. Validation of the general lean builder [C]
Against the released full build (S.irrep, FL.homH_kron) on 13 sectors: (0,0,0), (2,0,0), (2,2,0), (2,2,2), (4,2,0), (4,2,2), (4,4,2), (6,2,2), (6,4,2), (4,4,4), (6,4,4), (8,4,2), (6,6,2).
- Hom multiplicity vectors identical in all 13.
- Max relative singular-value difference of M(λ) over λ ∈ {{0.7, λ₁, 2λ₁, 3.3, 5λ₁, 6λ₁}}: **≤ 5.33e-15** (largest at (4,4,4)).
- rate_check output (kernel, jump, excess, H_ii, grey) at rates jλ₁, j=1..6 identical, full vs lean, in all 13. **pass: true** (results/validate_lean3.json).
- Speedups: (8,4,2) 55.3 s → 5.5 s; (6,4,4) 117 s → 24 s; (6,6,2) 72 s → 9.5 s.
- h-invariance error of the subspace: ≤ 5.8e-14 (validation sectors), ≤ {SB['max_inv']:.1e} (seed_big), ≤ {SE['max_inv']:.1e} (seed_ext).

## 5. S³×S³ seed pencil check [C]
Criterion as in the release: at every rate λ = jλ₁, λ₁ = (−7+√97)/2 = 1.424429, kernel jump and genuine excess equal the Lemma R prediction g = n₂ − 2n₁ at γ-roots and 0 elsewhere; H_ii holds; no grey-zone singular values; numerical Hom dims equal exact Hom dims.
### 5a. The 12 sectors skipped by the box run (dim > 400), j = 1..6
{big}
**12/12 as predicted; no nonzero (excess, jump) at any of the 72 sector-rates; N₂ residual ≤ {SB['max_N2']:.1e}; Hom dims match exact.** Together with the box's 56 sectors: **68/68 as predicted**, skipped_for_size empty up to dim 729. (In the box run the only nonzero entry was (2,2,0) at λ₁ = 1.424429 with (excess, jump) = (1, 1), the genuine mode.)
### 5b. New levels j = 7, 8 (rates jλ₁, j = 1..8)
Sectors in reach(8) minus reach(6): **{SE['n']}**; **{SE['with_forms']}** have equivariant forms (run); **{SE['no_forms']}** have none (exact Hom dims n₀..n₅ all 0; recorded in results/seed_ext_j7_8/). For the {SE['with_forms']} run sectors: {SE['rates_checked']} sector-rates; **all_as_predicted = {SE['all_ok']}; Hom dims match exact: {SE['match_all']}; H_ii true and no grey zone everywhere: {SE['all_Hii']}; nonzero (excess, jump) entries: {len(SE['nonzero'])}**; max N₂ residual {SE['max_N2']:.1e}; max h-inv err {SE['max_inv']:.1e}; largest sector dimension {SE['max_dim']}; summed CPU {SE['secs']:.0f} s.
Reading: a numerical confirmation, not a new proof, of non-resonance of the irrational seed at levels 7 and 8 in all reached sectors (Lemma R plus irrationality, S3S3-03 §3 [P]).

## 6. Indicial roots in the Route-B weight window (λ₁, 2λ₁) = (1.424429, 2.848858) [C]
Method: for every sector (a ≥ b ≥ c, a+b+c even, a+b+c ≤ 18) with equivariant forms (98 sectors; 33 with all labels even), scan λ ∈ [λ₁−0.02, 2λ₁+0.02] on a 600-point grid for minima of the singular value at the generic-kernel index of M(λ), refine with a bounded minimiser (xatol 1e-13), accept if the relative singular value is < 1e-7, then classify with rate_check (kernel jump, genuine excess).
Coverage: any sector with Casimir c < 90 has all labels ≤ 6, hence sum ≤ 18, so every sector with even a+b+c whose γ-root ((λ+3)(λ+4) = c; needs c ≥ 40.1 to exceed 2.849 as a lower bound, i.e. c < 40.1 gives a γ-root inside or below the window) or T-singular rate (c = 4(λ+1)(λ+3); inside the window needs c < 90) can lie in the window is covered. Sectors with odd a+b+c were not scanned (not reached from the even seed).
**Result:** roots in the open window: **λ = 2.520797 in (4,0,0)** (c = 36, kernel jump 1, genuine excess 1; γ-root (−7+√145)/2, the SU(2)×SU(2)×U(1)-type orbit of Foscolo–Haskins–Nordström, matching Phase 1 F5 and the "doc 165 candidate list" in S3S3_00) and **λ = 2.764982 in (3,2,1)** (c = 39, jump 1, excess 1; odd labels). The seed rate λ₁ itself sits at the lower edge ((2,2,0): relative singular value ≈ 0 at the edge, as expected).
**K-invariant family (a,a,0): no root in the window.** In fact the γ-roots are r(a) = (−7+√(1+12a(a+2)))/2: r(2) = λ₁ = 1.424429, r(4) = 5 exactly (integer; (4,4,0), c = 72), r(6) = 8.5104…, so the K-invariant problem has **no genuine root in (λ₁, 5)**, which contains the window. [C for the scan; [P] for the formula r(a) from Lemma R.]
Smallest relative singular value on the grid, sectors with c ≤ 100 (small means near a root):
{win}
Consequence for Route B step (i): any weight μ in (λ₁, 2λ₁) avoiding 2.520797 (and 2.764982 for odd-label sectors) is a non-indicial weight in the scanned sectors; for the K-invariant reduced problem the whole interval (λ₁, 5) is non-indicial. Caveat: this checks the indicial pencil only; it does not prove weighted Fredholmness or a contraction estimate.

## 7. Solution-operator norms ‖T_j‖, j ≤ 60 [C]
Definitions as in PHASE2_REPORT §3: T_j = M(jλ₁)⁺ [0; −D₄(jλ₁)] on admissible sources Z = ker(T_G2 D₄), operator 2-norm, sectors a = 0, 2, …, 2j; lean (a,a,0) builder; 8 random Gaussian admissible sources per sector; y* = left singular vector of the smallest non-zero singular value of M. Re-run with tj_norms.py 60: sectors a = 0..120 built (61 sectors). The box's j ≤ 40 values are reproduced exactly (j=6: 332.347; j=23: 494.620; j=40: 496.457).
Headline numbers (results/tj_analysis_stark_j60.json):
- **‖T_j‖_max · dist_j / j ∈ [{T['normT_x_dist_over_j_range'][0]:.3f}, {T['normT_x_dist_over_j_range'][1]:.3f}] for j = 2..60**; j = 2..40: [{T['ratio_range_j2_40'][0]:.3f}, {T['ratio_range_j2_40'][1]:.3f}]; **j = 41..60: [{T['ratio_range_j41_60'][0]:.3f}, {T['ratio_range_j41_60'][1]:.3f}]**. Empirically ‖T_j‖_max ≈ 1.5 · j / dist_j, with dist_j = |jλ₁ − nearest root|.
- Log-log fits over j = 2..60: max‖T_j‖ ~ j^{T['fit_log(max_normT)_vs_log_j']['slope']:.2f}; max‖T_j‖·dist_j ~ j^{T['fit_log(max_normT*dist)_vs_log_j']['slope']:.2f} (for j ≤ 40 the exponents were 0.86 and 0.81). Raw max ‖T_j‖ is dominated by the small divisor and is not monotone: largest value **969.65 at j = 45** (a = 38, dist 0.0697); other peaks 523.8 (j=57), 496.5 (j=40), 494.6 (j=23).
- Far sectors (dist > 5) still grow: [{T['far_sector_normT_range'][0]:.2f}, {T['far_sector_normT_range'][1]:.2f}] over j = 2..60 (1.9 → 12.3 for j ≤ 40).
- Share of random admissible sources along y* at the nearest sector: per-j medians in [{T['share_range_all'][0]:.3f}, {T['share_range_all'][1]:.3f}], mean {T['share_mean_all']:.3f}: **no suppression along the near-resonant direction** (unchanged from Phase 2).
- Median random gain / max‖T_j‖ at the nearest sector: [{T['gain_over_normT_nearest'][0]:.2f}, {T['gain_over_normT_nearest'][1]:.2f}].
- Range residual for admissible sources (sectors a ≥ 2): ≤ {T['max_range_residual_a_ge_2']:.1e}. Sector a = 0 excluded as before (residual ≈ 0.65–0.7; 1.1 at j = 50, in a = 0 only; a = 0 is never the argmax).
- **Accuracy limit:** the h-invariance error of the lean subspace grows with a: 9.0e-8 (a=40), 5.2e-6 (a=60), 4.6e-5 (a=80), 3.7e-4 (a=100), 1.9e-3 (a=120), max 3.8e-3. At the sectors nearest to resonance (which set the maxima) it is ≤ {T['max_inv_err_nearest_sectors']:.2e}, so the maxima are reliable to about 1e-6 relative; far-sector values for j > 40 are good to about 3 digits at best.
Rows j = 41..60:
{tj_table(range(41,61))}
Rows j = 2..40:
{tj_table(range(2,41))}
Interpretation [C, not a proof]: ‖T_j‖ ≈ 1.5 j / dist_j. With the divisor data of §8 (j·dist ≥ 0.0666 up to 10⁷ for the K-invariant seed), extrapolating the empirical law gives a worst-case ‖T_j‖ ≲ 1.5 j²/0.0666 ≈ 22.5 j²: polynomial, but a step-by-step majorant recursion η_j ≲ ‖T_j‖ Σ η_i η_{{j−i}} with ‖T_j‖ ~ j² only gives Gevrey-type (factorial) bounds. So Route A (majorant) does not close from these numbers, matching the Phase 2 recommendation of Route B. The data do **not** show divergence (random sources are not the actual nonlinear sources).

## 8. Small divisors dist(jλ₁, nearest root), extended [C]
Roots r = (−7+√(1+4c))/2 over all sectors the level-j source can reach (a superset of the genuine roots, so worst case). Float64 vectorised; nearest root by inversion plus neighbours; the 6 worst points of each family were recomputed in 50-digit mpmath (agreement ≈ 3e-3 relative at the 1e-7 level, which is double-precision cancellation; ≈ 1e-8 relative at the 1e-4 level).
| family | range of j | min dist (at j) | min j·dist (at j) | min j²·dist (at j) | log-log slope of running-min dist |
|---|---|---|---|---|---|
| K-invariant (a,a,0), c = 3a(a+2), a even ≤ 2j | 2 … 10⁷ | {K['min_dist'][0]:.4e} (j = {K['min_dist'][1]}) | **{K['min_j_times_dist'][0]:.4f} (j = {K['min_j_times_dist'][1]})** | {K['min_j2_times_dist'][0]:.4f} (j = {K['min_j2_times_dist'][1]}) | {D['K_running_min_dist_at_J_loglog_slope']:.3f} |
| flag cone (m,m), c = 4m(m+2) | 2 … 10⁷ | {F['min_dist'][0]:.4e} (j = {F['min_dist'][1]}) | **{F['min_j_times_dist'][0]:.4f} (j = {F['min_j_times_dist'][1]})** | {F['min_j2_times_dist'][0]:.4f} (j = {F['min_j2_times_dist'][1]}) | {D['flag_running_min_dist_at_J_loglog_slope']:.3f} |
| S³×S³ orbit seed, c = 12n, n a sum of three triangular numbers p(p+1)/2 with p,q,r ≤ j, p+q+r ≤ 2j (nearest integer n; representability checked for the 15 worst j) | 2 … 20000 | {Orb['min_dist'][0]:.4e} (j = {Orb['min_dist'][1]}) | {Orb['min_j_times_dist'][0]:.3e} (j = {Orb['min_j_times_dist'][1]}) | **{Orb['min_j2_times_dist'][0]:.4f} (j = {Orb['min_j2_times_dist'][1]})** | — |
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
- STARK: <STARK-work-folder>\\ with results\\ (validate_lean3.json, seed_big\\*, seed_ext_j7_8\\*, window_roots.json, divisors_extended.json, tj_norms_stark_j60.json, tj_analysis_stark_j60.json, tj_*_box_j40.json (copies of the box outputs), summary_stark.json), logs\\, src\\stark\\ (new scripts), src\\sam3-convergence\\ and src\\sam3-s3s3-cone\\ (copies), export.zip, REPORT_STARK_CONE.md.
- Box: <work>/sam3-study/REPORT_STARK_CONE.md (this file); the full result export unpacked at <work>/sam3-study/stark-cone/out/ (results/, logs/, stark/) and zipped at <work>/sam3-study/stark-cone/export.zip.
- Suggested repo placement for Anchor: sam3-convergence/stark_phase3/ holding stark/*.py, results/*.json, logs/*.log, with this report as PHASE3_REPORT.md. The scripts import the vendored engine through ../sam3-convergence/engine relative paths; adjust sys.path in lean3.py if moved.
"""
open('<work>/sam3-study/REPORT_STARK_CONE.md','w').write(md); print(len(md))
