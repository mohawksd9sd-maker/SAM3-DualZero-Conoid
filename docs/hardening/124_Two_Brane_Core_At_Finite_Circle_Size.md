# Doc 124: The two-brane core at finite circle size

**Originator:** Shawn Dykes (standing instruction t1409u). This is the free next step recommended in docs 122–123.

- **Files** (in `experiments/doc124/`):
  - `criteria124.json`: the pre-registered criteria, committed at d8b4cb4 before any code, together with a budget stop rule;
  - `core124.py`: the computation, which writes `results124.json` and `log124.txt` (runtime under 2 s).
- **Tests:** `tests/test_doc124.py` (4 tests).
- **Labels:** [P] proven · [D] computed · [A] assumption · [U] unknown.

## Verdict

**INCONCLUSIVE, as pre-registered. Not significant.**

1. **The far-field kink is reproduced, and necessarily so [D/P].**
   - On L₀ the general SO(3)-invariant solution of the order-ε brane equation is ψ = −(√3/3) I q |t| + A + B/|t|.
   - With I = 3√3/8 (doc 122 value 0.6495190530) and q = 1/2, the kink coefficient is **exactly 3/16** (in units of ε).
   - This coefficient is fixed by the far-field source alone. Any core with this symmetry can change only A, which is trivial, and the decaying B/|t| term. SO(3) symmetry rules out translations.
   - **So matching to 3ε/16 is automatic. It is a consistency check, not evidence that the core exists.** The core's real output is the number B.
2. **The core is not an ODE problem [D].**
   - The symmetry is SO(3)_diag × U(1)_circle. It is the most the configuration allows, and it matches the U(1) × Sp(1) centralizer of the circle inside Sp(2) for the C(CP³) cone.
   - Generic SO(3) orbits are 3-dimensional; on each brane they are 2-dimensional. Adding the free circle gives 4-dimensional generic orbits in 7 dimensions, so the problem has **cohomogeneity 3**.
   - Reduced to IIA, the base C³/SO(3) is 3-dimensional, with invariants |x|², |y|², x·y.
   - **No ODE or series reduction exists** without an extra ansatz.
3. **Existence: not decided [U].**
   - What would have to be built: a CS-ALC G₂ metric with a C(CP³) cone point, whose circle collapses on two intersecting 3-planes, asymptotic to the ALC two-brane end.
   - That is a nonlinear, cohomogeneity-3 problem with singular boundary conditions. The only known CS-ALC G₂ example (FHN26 Example 10.5) has a C(S³×S³) point instead.
   - Building one numerically would mean an iterative Newton solve on a 3D grid. That is the long hunt the budget rule excludes, so it was not attempted.
   - The core size is about qε = ε/2, where the one-brane correction εh₁ = εq/ρ reaches 1.

**Effect on doc 122:** none. That result stays SURVIVES-CONDITIONAL; it is neither upgraded nor downgraded.

## What would decide it (next free steps, in order of cost)

1. **A linearized check (cheap, free):** solve the core's linearized equations about C(CP³) in the SO(3)-invariant sector. This would show whether a decaying deformation at the cone (KL rate ≈ the C(CP³) indicial root) can connect to the ALC end, which is a necessary condition for existence.
2. **The full nonlinear 3D solve:** moderate memory (well under 16 GB at 64³), but iterative and with uncertain convergence. It needs an explicit approval of the usage budget.
3. **Literature watch:** FHN announced follow-up work on brane singularities (FHN17 defers "Dirac-type singularities along special Lagrangian L"). If that appears, it may settle existence directly.
