# SAM-3 G2 cones: convergence of the formal tip expansions, Phase 1 (evidence and planning)

*Shawn Dykes (originator, SAM-3). Internal planning note. Nothing published. Labels: [P] proven, [C] computational, [O] open.*

## 1. Literature (each item opened on the web on 2026-12-11)
1. Karigiannis, Lotay, *Deformation theory of G2 conifolds*, Comm. Anal. Geom. 28 (2020) 1057-1210. https://arxiv.org/abs/1212.6457, doi:10.4310/CAG.2020.v28.n5.a1. Weighted Fredholm theory for CS G2 manifolds; obstructions described through the link spectrum. Global compact setting, no local existence theorem with a prescribed leading term at a single tip.
2. Foscolo, Haskins, Nordstrom, *Infinitely many new families of complete cohomogeneity one G2-manifolds*, J. Eur. Math. Soc., doi:10.4171/jems/1051, https://arxiv.org/abs/1805.02612. Theorem A: a 1-parameter family of SU(2)xSU(2)xU(1)-invariant torsion-free G2 structures on (0,eps)xS3xS3 with a conical singularity asymptotic to the cone over nearly Kahler S3xS3. Their Theorem 5.1 gives convergent generalised power series solutions for a class of first-order singular initial value problems (ODE, cohomogeneity one). This is an actual CS solution on our cone, but for an invariant (ODE) mode, not our (2,2,0) mode.
3. Foscolo, Haskins, Nordstrom, *Complete non-compact G2-manifolds from asymptotically conical Calabi-Yau 3-folds*, Duke Math. J. 170 (2021) 3323-3416, https://arxiv.org/abs/1709.04904 (context only).
4. Baouendi, Goulaouic, *Cauchy problems with characteristic initial hypersurface*, Comm. Pure Appl. Math. 26 (1973), doi:10.1002/cpa.3160260403; summary note *Problemes de Cauchy relatifs a une surface initiale caracteristique*, Asterisque 2-3 (1973) 160-170, https://numdam.org/item/AST_1973__2-3__160_0.pdf. Fuchsian Cauchy-Kovalevskaya: unique analytic solution when the characteristic exponents avoid the relevant integers. Requires x-derivatives to carry a factor of t (Fuchsian weight).
5. Yamane, *Singularities in Fuchsian Cauchy problems with holomorphic data*, Publ. RIMS 34 (1998) 179-190, https://ems.press/content/serial-article-files/40684 (what happens at resonance).
6. Gerard, Tahara, *Singular Nonlinear Partial Differential Equations*, Vieweg 1996, https://link.springer.com/book/10.1007/978-3-322-80284-2. Nonlinear Fuchsian and totally characteristic equations; convergence of formal solutions.
7. *Generalized Poincare condition and convergence of formal solutions of some nonlinear totally characteristic equations*, Tokyo J. Math. (2016), doi:10.3836/tjm/1475723091; *Maillet type theorem for nonlinear totally characteristic PDEs*, Math. Ann. (2019), doi:10.1007/s00208-019-01864-x; *Formal solutions of nonlinear first order totally characteristic type PDE with irregular singularity*, Ann. Inst. Fourier (2001), https://aif.centre-mersenne.org/articles/10.5802/aif.1867/. Key point: convergence needs a quantitative lower bound on the indicial symbol, |L(k,l)| >= c0 phi(k,l) (Poincare-type condition); without it formal solutions can be Gevrey (divergent).
8. Kichenassamy, *Fuchsian Reduction*, Birkhauser PNLDE 71 (2007), doi:10.1007/978-0-8176-4637-0. Convergent series for Fuchsian IVPs; Ch. on differential geometry includes convergence of the ambient metric.
9. Fefferman, Graham, *The Ambient Metric*, https://arxiv.org/abs/0710.0919; Kichenassamy, *On a conjecture of Fefferman and Graham*, Adv. Math. (2004), doi:10.1016/S0001-8708(03)00145-2. Precedent: a formal expansion of a special (Ricci-flat) metric converges in the real-analytic category via Fuchsian theory.
10. Bryant, *Metrics with exceptional holonomy*, Ann. of Math. 126 (1987), https://annals.math.princeton.edu/1987/126-3/p06, doi:10.2307/1971360. Real-analytic local existence (Cartan-Kahler) at smooth points; does not cover a cone vertex.
11. Lotay-Oliveira: no result on CS torsion-free G2 structures found (their 2020 paper https://arxiv.org/abs/2007.11304 is on deformed G2-instantons). Not used.

## 2. Structural facts that decide the route
- (F1) [P, from the releases] At order j the equation is M(j lam1) eta_j = [0; -D4(j lam1) S_j], and S_j is a pointwise algebraic (analytic) function of eta_1..eta_{j-1} (Hitchin map), with no derivatives. So M^{-1} D4 is order zero: no derivative loss. This is better than the totally characteristic setting.
- (F2) [P-sketch, needs write-up] Hence the series converges in an analytic/Sobolev-algebra norm on the link if T_j = M(j lam1)^{-1} D4 (on reached sectors, modulo identity rows/gauge) is bounded uniformly in j (standard majorant argument), and still plausibly if ||T_j|| grows at most polynomially and the bad j are sparse (Siegel-type argument).
- (F3) [C] Small divisors exist. The distance from j lam1 to the nearest gamma-root (-7+sqrt(1+4c))/2 of a reachable sector tends to 0 along a subsequence (irrational rotation), so no uniform bound. Files: numerics/growth_and_divisors.json, numerics/divisors_K_invariant.json.
  - S3xS3, S3-orbit seed, all sectors with even labels (superset of the genuine ones), j <= 300: min distance 1.07e-4 (j = 86); min of j^2*dist = 0.10. Polynomial, not exponential.
  - S3xS3, K-invariant single-sector seed (sectors (a,a,0), see F4), j <= 5000: min distance 9.0e-5 (j = 4009); min of j*dist = 0.217 (j = 6).
  - Flag, sectors (m,m), j <= 2000: min distance 5.5e-4 (j = 953); min of j*dist = 0.126.
  - A provable bound of the form dist >= c j^{-2-eps} should follow from Schmidt's subspace theorem (linear forms in 1, sqrt97, sqrt3) [O, to check]. Whether the blow-up is felt depends on the size of the source along the genuine left-null direction [O, measurable].
- (F4) [O, to verify, strong simplification] The single (2,2,0) seed can be taken invariant under K = diag SU(2)_{12} x SU(2)_3, which acts on S3xS3 with cohomogeneity one. Then all orders stay K-invariant, the reached sectors are (a,a,0), and the cone problem reduces to a PDE in two variables (r, angle). Same shape as the flag (m,m) family.
- (F5) [C, inference not in FHN] The FHN CS family is invariant under SU(2)xSU(2)xU(1), so its leading deformation should lie in the (4,0,0)-type orbit at rate (-7+sqrt145)/2 ~ 2.5208, not our lam1 mode. Worth checking against FHN Prop. 5.3: if it matches, it is an independent consistency check of our indicial table.

## 3. Routes and hypothesis checklist
**Route A (recommended): direct majorant / Siegel-type convergence of the self-similar series in t = r^lam1.**
| hypothesis | status |
|---|---|
| every order solvable, no logs (S3xS3, flag) | supplied [P] by the releases |
| non-resonance of j lam1 for all j >= 2 | supplied [P] (S3xS3 doc 05 §3; flag notes) |
| S_j algebraic in lower terms, analytic Hitchin map near phi_C | standard [P]; needs a citation and a Banach-algebra statement |
| uniform elliptic estimate for T_j across Casimir (fixed j) | needed [O]; expected from ellipticity of the gauge-fixed operator |
| quantitative divisor bound dist(j lam1, genuine roots) >= c j^{-p} | needed [O]; numerics F3 support p <= 2 |
| sparseness of bad j (Siegel counting lemma analogue) | needed [O] |
| choice of free kernel components (min-norm) bounded | needed [O], easy |
| real-analytic link data | supplied (homogeneous) |
**Route B: existence of an actual torsion-free G2 structure near the tip with leading term t eta_1** via Karigiannis-Lotay weighted theory plus a fixed point on a truncated cone with a boundary condition. Avoids small divisors (no order-by-order solving), but the solution contains free modes at other positive rates (2.52, 2.76, ... on S3xS3), so it agrees with the formal series only to the next free rate. Geometrically the more meaningful statement; the boundary-condition/gauge setup is the main work. Status [O].
**Route C: Fuchsian (Baouendi-Goulaouic / Kichenassamy) off the shelf** does not apply directly: link derivatives enter without a factor of r (cone is elliptic, totally characteristic type), and the Poincare-type condition of item 7 fails because of F3. Useful only for the K-reduced problem and the FHN ODE case.

## 4. Coefficient growth [C]
- C(CP3), rate-1 seed (t = r), stored eta_1..eta_5 from the published level-5 run, exact L2(SU(3)) norms, file numerics/cp3_norms.json and numerics/growth_and_divisors.json: ||eta_k|| = 0.2673, 0.2737, 0.0542, 0.0450, 0.0534 (k = 1..5; k = 4, 5 include a log r part). Root test (||eta_k||/||eta_1||)^{1/(k-1)} = 1.02, 0.45, 0.55, 0.67. No sign of factorial growth through order 5; radius estimate in t not meaningful from 5 terms (consistent with >= 1 in these units).
- Flag cone, normalisation max|eta_1| = 1: only the level-k source norms are stored (published results145_stageB.json, results145_level5.json), summed in quadrature: 16.29, 321.8, 2730, 17639 (k = 2..5). k-th roots 4.04, 6.85, 7.23, 7.07; ratios 19.8, 8.5, 6.5. Suggests geometric growth ~7^k, i.e. a radius of order 1/7 ~ 0.14 in t (for the sources; 4 data points; weak). Consistent with the contour radii 0.065-0.25 that worked in the published level checks.
- S3xS3: not computed. The released code is linear only (pencils, identities); there is no nonlinear level solver. A port of the flag/CP3 sampled solver is needed (estimate below).

## 5. Difficulty and time (honest estimate)
- S3xS3 nonlinear solver to order 6-8 (port, with the K-reduction): 1-2 days build and validation. Measuring ||T_j|| on (a,a,0) sectors for j up to ~50 with the existing pencil code: a few hours.
- Route A proof: a genuine research problem. Non-resonant bounded case is a few days to write; the small-divisor (Siegel-type) part is the hard core, weeks, uncertain outcome.
- Route B: weeks; standard tools but a careful local boundary problem.
- Probability of a complete, referee-proof convergence proof soon: low to moderate. A rigorous partial result (convergence for the K-reduced problem, or existence of an actual local solution with the prescribed leading term) is realistic.

## 6. Concrete next step
Measure ||T_j|| (the solution operator on reached sectors, including its genuine-direction blow-up) for the K-invariant S3xS3 family (a,a,0), j up to ~40, with the existing exact pencil engine, and verify F4. This decides between Route A (bounded or mild growth) and Route B.
