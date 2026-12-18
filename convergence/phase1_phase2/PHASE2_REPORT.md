# SAM-3 G2 cones: convergence, Phase 2 (K-reduction and solution-operator growth on C(S3xS3))

*Shawn Dykes (originator, SAM-3). Internal planning note. Nothing published. Labels: [P] proven, [C] computational, [O] open. A negative result means only "not found within the framework tested".*

Code: `engine/` (a copy of the released `checks/` and `vendor/`; the release repo was only read), `engine/lean.py`, `engine/validate_lean.py`, `engine/tj_norms.py`, `engine/tj_analysis.py`, `engine/k_check.py`. Results: `numerics/validate_lean.json`, `numerics/k_check.json`, `numerics/tj_norms.json` (+ `.log`), `numerics/tj_analysis.json`. Total compute about 5 minutes on the box.

## 1. The K-reduction, K = diag SU(2)_12 x SU(2)_3
**(a) A K-invariant seed exists [P].** W = (2,2,0) = V2 (x) V2 (x) V0. W^K = (V2 (x) V2)^{diag SU(2)} (x) V0^{SU(2)}, which is 1-dimensional (V2 is self-dual). A section in sector W has the form g -> A rho(g^{-1}) v with A in Hom_H(W, Lambda) and v in W free. The genuine lam1-mode is a fixed A (multiplicity 1, release doc 05 §2). Taking v in W^K gives a section invariant under left translation by K, because s(k^{-1}g) = A rho(g^{-1}) rho(k) v = s(g). It is a genuine lam1-mode of the release's theorem, since that theorem allows any vector in the lam1-eigenspace.
**(b) All orders stay K-invariant and in sectors (a,a,0) [P, standard argument].** SU(2)^3 acts on the link by automorphisms of the nearly Kahler structure, so it acts on the cone preserving phi_C, r, the Hitchin map and d. If eta_1..eta_{j-1} are K-invariant, then S_j is K-invariant. The level-j equation is K-equivariant. The minimum-norm (Moore-Penrose) solution is unique and K acts unitarily, so it is K-invariant; averaging any solution over K gives the same conclusion. A K-invariant section only has components in sectors with W^K != 0, which are exactly c = 0, a = b. Together with the reach rule (labels even, <= 2j; doc 05 §5), level j lives in (a,a,0) with a even and a <= 2j.
**Check [C].** dim W^K for all (a,b,c) with labels <= 6 equals the prediction (1 iff c = 0 and a = b): `numerics/k_check.json`, `all_match_prediction: true`.
**Consequence.** On the link, K has cohomogeneity one (orbits are labelled by the conjugacy class of a^{-1}b), so the K-invariant cone problem has two variables (r and one angle). Every (a,a,0) sector with a >= 2 has the same Hom multiplicities n_0..n_5 = 1,2,5,8,5,2 (a = 0: 1,0,1,4,1,0); see `numerics/tj_norms.json` "sectors".

## 2. Lean builder (validation)
For W = (a,a,0) only the diagonal spins <= 6 (doubled) meet Lambda^k(m), and rho(m) moves the diagonal spin by at most 2. So the released operators (homH_kron, dmat) can be built on the subspace of diagonal spins <= 8 (dim <= 25) instead of the full dim (a+1)^2.
- Against the full released build for a = 0..12: identical multiplicities; singular values of M(lam) agree to <= 1.2e-15 relative at six rates (`numerics/validate_lean.json`, `pass: true`).
- Built a = 0..80 (j <= 40 reaches a <= 80). The h-invariance error of the subspace grows with a: <= 2.8e-8 in every sector that is nearest to resonance for some j <= 40, and up to 6.9e-5 (a = 78) in far sectors (`numerics/tj_norms.json`, `numerics/tj_analysis.json`). The G2 identity-row fit residual is <= 6e-13 in all sectors.

## 3. Solution-operator norms [C]
Definition (sector W, rate lam = j*lam1): T_j = M(lam)^+ [0; -D4(lam)] restricted to admissible sources Z = ker(T_G2 D4(lam)). The sources satisfy the G2 identity rows by Lemma B, and M^+ is the minimum-norm solution, which is the gauge choice of the releases. **Norm:** operator 2-norm in orthonormal Hom_H bases, which is the L2(link) operator norm on the sector (Schur orthogonality).
- Admissible sources are in the range of M to <= 4.0e-11 in every sector with a >= 2 (`tj_analysis.json`, `max_range_residual_a_ge_2`). **Sector a = 0 (trivial)** is excluded from the maxima: the G2 rows do not cut out the range there (residual about 0.66). It is never the sector with the largest norm. This matches the trivial-sector special case of the flag release (its source is closed); a proof for S3xS3 is [O].
- **Growth.** For every j = 2..40 the largest ||T_j|| occurs in the sector nearest to resonance, and
  **||T_j||_max x dist_j / j lies in [1.51, 2.85]** (`tj_analysis.json`, `normT_x_dist_over_j_range`), where dist_j = |j lam1 - nearest root|.
  - Log-log fits over j = 2..40: ||T_j||_max ~ j^0.86 and ||T_j||_max x dist_j ~ j^0.81 (`fit_...` entries).
  - Sectors far from resonance (dist > 5) still grow, from 1.9 to 12.3 over the range (`far_sector_normT_range`).
- Selected j (from `tj_analysis.json` "rows"; gain = |T_j s|/|s| and share = |y*^H f|/|f| for random admissible sources, median of 8; y* = left singular vector of the smallest non-zero singular value of M):

| j | nearest a | dist | max ||T_j|| | gain at nearest | share along y* |
|---|---|---|---|---|---|
| 6 | 6 | 0.0362 | 332.3 | 54.1 | 0.415 |
| 11 | 10 | 0.1885 | 101.2 | 22.2 | 0.392 |
| 17 | 16 | 1.6828 | 17.0 | 3.60 | 0.540 |
| 21 | 18 | 0.5459 | 60.7 | 16.8 | 0.578 |
| 23 | 20 | 0.0734 | 494.6 | 136.8 | 0.481 |
| 28 | 24 | 0.1145 | 378.4 | 140.0 | 0.476 |
| 36 | 30 | 1.1115 | 48.8 | 18.7 | 0.629 |
| 40 | 34 | 0.1219 | 496.5 | 178.5 | 0.523 |

  Across j = 2..40 the share stays between about 0.32 and 0.63 (`tj_norms.json`): random admissible sources are **not** suppressed along the near-resonant direction.
- **Reading.**
  - ||T_j|| ~ (1.5 to 2.9) x j / dist_j. The factor j is one link derivative: D4 contributes about lam ~ j, and near the genuine root M^{-1} gives 1/dist instead of 1/j.
  - The factor 1/dist_j is the small divisor (Phase 1: j x dist >= 0.217 for this family up to j = 5000).
  - So a step-by-step majorant bound in sector L2 norms loses about j^2 per order in the worst case (about j per order away from the bad j). A recursion eta_j ~ j sum eta_i eta_{j-i} only gives Gevrey-type (j!) bounds.

## 4. Recommendation: Route B
- Within the framework tested (sector L2 norms, minimum-norm gauge, random admissible sources), **no uniform or slowly growing bound on T_j was found**. The standard majorant / Fuchsian route (Route A) therefore does not close as it stands [C].
- Route A would need a cancellation that the actual nonlinear sources have and random ones do not (small share along y*, or extra decay in the near-resonant sector). That is [O]; it can only be tested with a nonlinear S3xS3 solver.
- The data do **not** show that the series diverges: actual sources may be much smaller in the near-resonant sectors. Convergence remains [O].
- **Route B** (an actual torsion-free G2 structure near the tip with leading term t eta_1, using the Karigiannis-Lotay weighted theory and a fixed point, where the elliptic inverse on weighted spaces does not lose derivatives) avoids both the derivative loss and the small divisors. It is the recommended main line.
  - The K-reduction makes it a two-variable problem, which helps Route B too (equivariant weighted spaces).
  - Expected statement: existence, for small t, of a K-invariant torsion-free G2 structure on a neighbourhood of the tip, asymptotic to phi_C + t eta_1 + O(r^mu) with lam1 < mu < 2 lam1. Its expansion would agree with the formal series up to the next free rate, unless the free modes are switched off by symmetry. [O]
- Cheap side check worth keeping (Route A test): port the nonlinear level solver to the K-reduced problem and measure the actual share of S_j along y* at j = 6, 11, 23. If it is small and decreasing, reconsider Route A.

## 5. Next concrete step
Set up Route B on the K-reduced problem:
- (i) the gauge-fixed linear operator on the truncated cone with a boundary condition, and its weighted Fredholm/invertibility at rate mu in (lam1, 2 lam1), avoiding the roots listed in the S3xS3 release;
- (ii) the contraction estimate for the nonlinearity.

Paper-and-pencil plus small numerical checks of the indicial roots in the window. Estimated 1-3 weeks for a careful write-up; outcome [O].
