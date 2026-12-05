# Doc 137e — Fourth-order survival of the rate-1 tip mode (level 4: the rate-4 resonance)

**Originator: Shawn Dykes.** Pre-registered criteria: `experiments/doc137e/criteria137e.json` (commit 308f18e, pushed before any doc-137e code, scratch included).
Code: `experiments/doc137e/core137e.py`, `chain137e.py`, `way2137e.py`, `stage137e.py` → `results137e_level4.json`, `log137e_level4.txt`. Free, local. Tests: `tests/test_doc137e.py` (3). Intermediate stage outputs lived in a work directory outside the repo; the assembled results are in the repo.
This doc covers **level 4 only**. Level 5 was not run; see "Level 5" below.

## Question
- Docs 137c and 137d showed that the rate-1 squashing mode η₁ of the Atiyah–Witten cone C(CP³) survives at second and third order.
- Level 4 asks: is there a rate-4 correction η₄ with dη₄ = 0 and d(Θ′η₄ + S₄) = 0? Here S₄ is the t⁴ coefficient of Θ(φ_C + tη₁ + t²η₂ + t³η₃), minus its linear part.
- If no homogeneous η₄ exists, does the log form r⁴(A + log r·B) work?
- **Rate 4 is resonant, and this was identified in advance.** Doc 137b found a genuine rate-4 mode (μ = 56) that is U(2)-invariant and swap-even, in its (4,0) sector. The criteria named it before any code ran.

## Verdict: SURVIVES_WITH_LOG_4 (with one disclosed validation deviation; by the literal pre-registered rule: UNDETERMINED). Not significant on its own.
- **Why two labels, plainly.**
  - The criteria required the new method to reproduce the recorded doc 137c level-2 source norms to 1e-10. It matches doc 137d (level 3) to 6e-14. Against the recorded doc 137c numbers the agreement is only 1.7e-10 to 5.0e-9.
  - Cause, checked two ways: doc 137c used a finite-difference Hessian, with an error of about 2e-9 (doc 137d, check D1). Rerunning the doc 137c code itself with the exact Θ″ reproduces the doc 137e numbers to 2.3e-14 (`val137c_exact.json`).
  - So the gap is in the reference, not in the method. Still, the literal rule fails, and that is recorded (`outcome` = UNDETERMINED, `outcome_with_disclosed_deviation` = SURVIVES_WITH_LOG_4). Every other pre-registered check passes.
- **8 of the 9 sectors the quartic source reaches** have a homogeneous rate-4 solution. Both residuals are ≤ 5e-13 there. In doc-137b labels these sectors are (0,0), (2,0), (2,2), (4,2), (4,4), (6,0), (6,2) and (8,0).
- **The resonant (4,0) sector has no homogeneous solution.** The source there has norm 0.10. Its projection onto the cokernel is 0.57 of the source, by least squares and by the left null space alike. So the pure power r⁴ term is obstructed in that sector.
- **The log form solves it.** r⁴(A + log r·B) has residual 1.1e-14 both ways. B is a multiple of the genuine rate-4 (4,0) mode, and its coefficient is fixed by the source.
- **Plain words:** within this local formal-expansion framework, switching on only the rate-1 mode still meets no obstruction at fourth order. But the expansion is no longer a pure power series in r. At order t⁴ it needs an r⁴ log r term, sitting exactly in the sector where a genuine rate-4 mode was predicted. The criteria file pre-registered this as **not an obstruction** (outcome SURVIVES_WITH_LOG_N). This is the standard way a resonance shows up in conical expansions. Doc 143, with separate series code, independently reports a δ⁴ log δ term at fourth order, which is consistent with this result. It is an independent pointer, not one of the two pre-registered ways.
- **What the log term changes.** Before, the free rate-4 coefficient was simply free. Now part of the rate-4 piece (B) is forced by the source, and the rate-4 coefficient A stays free, as before. From level 5 on, the sources contain log r factors, so a level-5 test needs a polyhomogeneous ansatz (powers times powers of log r). That ansatz is not pre-registered yet.

## Checks (each two ways)
| Check | Result | Way 1 | Way 2 |
|---|---|---|---|
| E0 Hom_H basis | The new highest-weight Hom_H basis spans the same spaces as the doc 137b homH on (0,0), (0,2), (4,0), (0,4), (2,2), (4,2) (make indices), for k = 0..5. Projector differences ≤ 7e-15. | highest-weight construction | doc 137b Kronecker eigenproblem |
| E0 validation | The method reproduces doc 137c (level 2) and doc 137d (level 3) source norms in every sector (level 3 vs doc 137d: max relative difference 6e-14; level 2 vs the recorded doc 137c numbers: 5.0e-9, above the 1e-10 rule, and vs the doc 137c code rerun with exact Θ″: 2.3e-14; see the verdict), the kernel/cokernel dimensions, and both verdicts. Fit residuals ≤ 2.3e-14. | sampled sections, exact power series | doc 137c/137d tensor construction (Θ″, Θ‴, intertwiners) |
| R0 resonances | Among all 15 reached irreps (9 have nonzero source), the only genuine rate-4 mode is in doc-137b (4,0), as pre-identified. No new resonance in the previously unscanned irreps (Casimir ≥ 84). | doc 137b analyse (w1) | doc 137b analyse (w2) |
| Level-4 solve | 8 sectors homogeneous (≤ 5e-13). (4,0): homogeneous 0.57/0.57, log 1.1e-14/1.1e-14. | float64 least squares / left null space | mpmath (dps 30) SVD on the way-2 source: (4,0) homogeneous 0.573, log 5.9e-14; other sectors ≤ 8.3e-13 |
| Source two ways | Pointwise t⁴ coefficient, power series vs mpmath finite differences: 1.8e-15. Projected source coefficients from independent sample sets: max relative difference 8.0e-13. Way-2 fit residual 2.3e-14; the 6 reached-but-empty sectors stay empty (≤ 6e-15). | exact power series (float64), sample set A | mpmath dps 70 central differences in t of Hitchin's map (own implementation), sample set B |
| Controls: gauge modes | Pure-gauge first-order modes at rates 0.6235 and 1.6235, carried through levels 2, 3, 4: every sector homogeneous-solvable (worst 3.5e-13). | | |
| Control: gauge shift | η₃ shifted by a random rate-3 kernel element: (4,0) homogeneous residual changes 0.57 → 0.40, but log residual 4.7e-14 and every other sector ≤ 2.5e-14, so the verdict is unchanged | main run | shifted run |
| Control: random sources | Random sources fail in every sector (minimum residual 0.34). | | |

## Disclosures and audit against the pre-registered criteria (commit 308f18e)
- **Verdict and the pass rule.** All checks pass except the literal E0 validation, which fails against doc 137c's recorded numbers for the reason given in the verdict. With that deviation disclosed, the level-4 system is homogeneous-solvable in all sectors but one, and log-solvable in all. That gives SURVIVES_WITH_LOG_4. By the literal rule the outcome is UNDETERMINED. Both are stored in the results file.
- **Interruptions and restructuring.** The first level-4 run was one long process. It was interrupted several times and killed with nothing saved. The code was then split into short stages that save to disk. No result was taken from the killed run.
- **Hom_H shortcut replaced.** The criteria allowed "an H-isotypic shortcut for Hom_H … validated against doc 137b homH on irreps up to (4,2)". The first shortcut (restricting the Kronecker eigenproblem to h-Casimir eigenspaces) was correct but too slow for the 625-dimensional irreps. It was replaced by a highest-weight construction over U(1)×Sp(1). The replacement was validated as required (E0 row).
- **Bug fixes, plainly.**
  1. My power-series code first used `g2alg.full`, which silently drops imaginary parts. It was replaced by a complex-safe version before any recorded run.
  2. The first fit omitted the trivial irrep (0,0). The fit residual (0.13) exposed this, and it was fixed before any recorded run.
  3. The first way-2 left-null routine indexed null columns that an economy mpmath SVD does not return, and it crashed. It was replaced by the norm of the source after projection onto the range, which is the same quantity. The finite-difference samples were reused.
  
  None of these changed a recorded number.
- **Way 2 is more independent than in doc 137d, but not fully independent.**
  - It recomputes the source with different code (no power-series algebra), different arithmetic (mpmath), a different discretization (finite differences in t), and an independent sample set. It also recomputes the cokernel test in mpmath.
  - It still uses η₁–η₃ from way 1 as inputs, and the same rate-4 operator matrices.
  - Least squares and the left null space within way 1 are not independent of each other.
- **Kernel choice.** Free kernel components at each level are set to the minimum-norm solution, as in docs 137c/137d. The gauge-shift control tests this choice for η₃.
- **Label convention.** The code indexes irreps by (p, q) in Sym^p C⁴ ⊗ Sym^q V₅. The doc-137b labels used in this text map as follows: (0,4)→(4,0), (4,0)→(2,2), (0,2)→(2,0), (4,2)→(4,2), (0,6)→(6,0), (8,0)→(4,4), (4,4)→(6,2), (0,8)→(8,0), (0,0)→(0,0).

## Level 5
- **Not run in this doc.** Because of the level-4 log term, the level-5 source contains r⁵ log r pieces. The pre-registered level-5 method only handles a log at the level's own resonance, not log-carrying sources.
- A faithful level-5 test needs an amended pre-registration with a polyhomogeneous ansatz. It is free compute, but it is a new pre-registration. Door left open.

## Translation and assumptions
- [D] Doc 137b–137d machinery: the cone operators (KL Lemma 4.38 conventions), the rate-1 mode η₁, its normalization, and the gauge-control modes.
- [D] Torsion-free G2 is encoded as dφ = 0 = dΘ(φ). Θ is Hitchin's map, extended holomorphically to complex sections, as in docs 137c/137d.
- [A] Local formal expansion at the tip. Only the rate-1 mode is switched on. Free resonant kernel coefficients at rates 3 and 4 are set by minimum norm.
- [A] U(2)-invariant sections only (the symmetry of η₁).
- [AN] Sections are sampled at 60 random group elements and projected by least squares. Completeness is checked by the fit residual (≤ 2.3e-14).
- [I] "Survives with log" means the formal expansion continues with an r⁴ log r term. It says nothing about convergence or about a global ALC solution.
- [U] Level 5 and beyond, other tip modes switched on together, and the global solve are untested here.

## Open doors
1. Door one (E1): level 5 with a polyhomogeneous (log-carrying) ansatz (needs a new pre-registration; free). Then higher orders, several tip modes together, and the global ALC solve (paid, $20–150 per attempt, not run).
2. The other doors as listed on the status page after doc 138b.
3. The doc 125 fourth point stays **parked, not closed**.

*Still: not constructed, not disproven.*
