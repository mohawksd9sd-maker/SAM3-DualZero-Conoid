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

---

## Addendum: probe-level solve of the core (after the usage limit was lifted)

**Files:**
- Criteria `experiments/doc124/criteria124_probe.json`, committed at d93e72b before any probe code.
- Script `probe124.py`, which writes `results124_probe.json` and `log124_probe.txt`.
- 3 more tests in `tests/test_doc124.py`, making 7.
- The pre-registered E1 test (the fully backreacted core) is **not** changed by this addendum.

**Outcome: PROBE_EXISTS.** All four pre-registered checks pass. Plainly:
- A regular core exists at probe level. It reproduces doc 122's kink exactly and smooths it out.
- The fully backreacted core is still open, so doc 122 is upgraded only partly: probe-level YES, full core open.

### Set-up [A]
- **The approximation.** One brane (L₀ = R³) is the source, carrying its *exact* one-brane structure, i.e. the circle reduction of R³ × Taub-NUT:
  - ω₀ = Σ dy∧dx;
  - Ω_V = ∧ₐ (V^{-1/4} dyₐ + i V^{1/4} dxₐ);
  - V = 1 + κ/ρ, with κ = εq = ε/2.
- The partner L₁ is a *probe*: it must be Lagrangian and special Lagrangian for this structure. This is exact to all orders in the source's field, but first order in the probe's own charge.
- **The ansatz.** The SO(3)-invariant (Harvey–Lawson) form L = {γ(s) u : u ∈ S²}, with γ = a + ib in C and ρ = |b|.

### Results
| check | result |
|---|---|
| P0 | ω₀ restricted to L vanishes identically, so every such L is Lagrangian [P, symbolic]. |
| P1 | Ω_V restricted to L equals A B² (ds ∧ area), with A = V^{-1/4}b′ + iV^{1/4}a′ and B = V^{-1/4}b + iV^{1/4}a. The special Lagrangian condition Re(AB²) = 0 becomes **V^{-1} b² db = d(a²b)**, an exact first integral: **a²b = G(b) + C**, where G(b) = ∫₀ᵇ β³/(β+κ) dβ = b³/3 − κb²/2 + κ²b − κ³ ln(1 + b/κ). Direct ODE integration agrees to 3·10⁻¹¹ [P/D]. |
| P2 | With C = 0 the probe exists for every b > 0, passes through the crossing, and approaches the 60° ray. Far field: the ray is shifted by a constant normal offset that tends to **3κ/8 = 3ε/16 exactly** (0.1875000 at b = 10⁸ with ε = 1), directed away from L₀. At first order in κ the offset is exactly 3κ/8 for *every* b, which is doc 122's kink ψ = −c\|t\| [P, symbolic]. |
| P3 | Near the crossing (ρ ≪ κ) the kink is smoothed out: a ≈ b^{3/2}/(2√κ) (ratio 1.00000). The probe leaves the crossing **perpendicular to L₀** (θ → 90°) and turns to 60° over a distance of about κ (69.5° at b = κ). As a graph x(y) = a(\|y\|) ŷ ∼ \|y\|^{1/2} y it is C^{1,1/2}: C¹ but not C² [D]. |

### What this does and does not establish
1. **The 3ε/16 is now an all-orders statement in the source field.** It is no longer only an O(ε) linear result, and the source's nonlinearity does not change it.
2. **The kink is a far-field idealization.** The probe solution is regular through the crossing, and its core size is κ = ε/2.
3. **The integration constant C** is the B/\|t\| term of the main section.
   - C = 0 is the only value whose probe passes through the crossing.
   - C < 0 gives a brane joining L₁ to L₂ that avoids the crossing (a recombination; turning point b* = 0.91κ for C = −0.1κ³).
   - C > 0 gives a brane asymptotic to L₀ itself.
4. **Limits [A/I].**
   - Both branes carry the same charge, so the probe's own backreaction is the same order as its O(κ²) shape. Only the O(κ) and far-field results, and the qualitative regularity, are reliable.
   - The real pair is symmetric under the reflection swapping L₀ and L₁; the probe breaks this.
   - The perpendicular tangent at the crossing is a probe artefact. In M-theory the backreacted tip is expected to be the C(CP³) cone, which has no tangent plane.
   - Near ρ ≪ κ the IIA description is itself strongly curved. In M-theory that region is the smooth Taub-NUT core.
5. **Why no full backreacted solve was attempted.** The obstacle is mathematical, not budget:
   - The full problem is the circle-invariant torsion-free G₂ system in cohomogeneity 3, with a C(CP³) cone point and the circle collapsing on two crossing planes.
   - No gauge-fixed elliptic formulation with these singular boundary conditions is available here.
   - A Newton iteration without one would not mean anything.
   - The next level is a symmetric "mutual" model, in which each brane is SL in a structure sourced by the other *bent* brane. That needs the exact structure of a non-flat brane, which is not known in closed form.
