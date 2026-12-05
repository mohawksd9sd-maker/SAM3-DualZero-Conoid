# Doc 142 — The cohomogeneity-one "symmetric cousin": is the rate-1 squashing mode inside an ODE sector?

**Originator: Shawn Dykes.** Pre-registered criteria: `experiments/doc142/criteria142.json` (commit 444ab3f, pushed before any code, scratch included).
Code: `experiments/doc142/sector142.py` → `results142_sector.json`, `log142_sector.txt`; `experiments/doc142/ode142.py` → `results142_ode.json`, `log142_ode.txt` (commit 01f31b1; free, a few seconds each). Tests: `tests/test_doc142.py` (2).

## Question
- Docs 137b–137d: on the Atiyah–Witten cone C(CP³) the rate-1 squashing mode η₁ (Sp(2) irrep (2,0), the 14; U(2)-invariant, swap-even) survives formal expansion through third order. In Shawn's picture it is the boundary condition at the two-brane crossing E1.
- The hope: restrict to a symmetric (cohomogeneity-one) class of G₂ structures where the G₂ equations become ODEs (Bryant–Salamon, Cvetič–Gibbons–Lü–Pope, Foscolo–Haskins–Nordström), and integrate the ODE that leaves the cone along η₁.
- **Q1.** Is η₁ inside the Sp(2)-invariant sector? **Q2.** If not, what is the largest symmetric ansatz that contains it, and does any cohomogeneity-one ansatz contain it? **Q3.** Only if one does: integrate and classify.

## Verdict: NOT_IN_INVARIANT_SECTOR. No cohomogeneity-one (ODE) ansatz contains the mode; the largest symmetric ansatz is U(2), cohomogeneity three. Not significant on its own; it is a structural fact that tells us which computation is the real one.
- **The mode is not Sp(2)-invariant.** It sits in a 14-dimensional irrep with Casimir 20 (the invariant sector needs Casimir 0). Its symmetry algebra inside sp(2) is exactly 4-dimensional and equals the U(2) centraliser of the Atiyah–Witten circle.
- **No cohomogeneity-one ansatz containing both the cone and the mode was found within this framework.** With the cone point fixed, a cohomogeneity-one symmetry would have to act transitively on CP³ while preserving the cone. The only such group is Sp(2) itself (SO(4) has 5-dimensional orbits, U(2) 4-dimensional; SU(3) and Sp(2)×U(1) are not symmetries of the cone at all). Sp(2) does not fix the mode.
- **The largest symmetric ansatz that contains the mode is U(2)-invariance**, with generic orbits of dimension 4 in CP³: **cohomogeneity two on CP³, three on the cone** (a PDE in three variables). This agrees with doc 137b's "cohomogeneity-3 solve" for the global problem.
- **So Q3 was not run on η₁**, as pre-registered. There is no ODE family leaving the cone along this mode. The Sp(2) ODE was still built, validated and mapped (below), because it is the control and the comparison: everything it contains is already known (the cone, Bryant–Salamon at every scale, and incomplete solutions), and none of it is the squashing mode.
- **Plain words:** the cheap "symmetric cousin" shortcut does not exist for this mode. The mode breaks the big symmetry down to the circle's U(2), and that leaves a genuinely three-variable problem. The free, cheap preview of the full shape has to be a cohomogeneity-three computation (or a lower-resolution version of it), not an ODE.

## Checks (each two ways)
| Check | Result | Way 1 | Way 2 |
|---|---|---|---|
| S1 sector | stab(η₁) ⊂ sp(2) has dimension **4**, not 10 (singular-value gap 1e15). Irrep (2,0), dimension 14, Casimir 20. U(2) invariance of v0 to 8e-15. | null space of {ρ(X)v0} in the doc 137b/137c 14-dim model | Sp(2)-sector rate spectrum: (a) linearised Sp(2) ODE at the cone: rates −4 and −1 (exact, and numerically −4.0000000003, −1.0000000004); (b) doc 137b `analyse` on the trivial irrep: μ = 0 and 12, i.e. rates −3/−4 and 0; **μ = 20 (rate 1) absent**, 0 modes at rate 1 |
| S1 controls | positive: the trivial irrep (φ_C's scaling direction) has stabiliser dim 10; must-fail: a random vector of the 14 has stabiliser dim 0 | — | — |
| S2 largest ansatz | stab(η₁) = the U(2) centraliser of the AW circle (equal spans) | sp(2) computation | independent 5×5 model (Λ²₀C⁴ = R⁵): the U(2)-invariant traceless endomorphism has eigenvalues ∝ (1, 1, −2/3, −2/3, −2/3), multiplicities (2, 3) ⇒ stabiliser so(2)+so(3), dimension 1+3 = 4 (computed directly: 4) |
| S2 cohomogeneity | generic U(2) orbit in CP³ has dimension 4 (50 random points) ⇒ cohomogeneity 2 on CP³, 3 on the cone | numerical orbit rank | analytic: S(O(2)×O(3)) on S⁴ has orbits S¹×S² (cohomogeneity 1), and the point stabiliser SO(2) rotates the twistor fibre S² (cohomogeneity 1): total 2 |
| S2 cohomogeneity one | transitive on CP³: sp(2) yes (orbit dim 6); so(4) = sp(1)+sp(1) no (5); u(2) no (4); isotropy u(1)+sp(1) no (4). Centraliser of sp(2) in sp(2) is 0 (no extra U(1)) | numerical orbit ranks | [D] connected subgroups of SO(5) of dimension ≥ 6 are SO(4) or SO(5) up to conjugacy; SU(3) is not a subgroup |
| C0 Sp(2) ODE derivation | from the repo's nearly-Kähler forms: dω_F = −ReΩ, dω_B = −2ReΩ, dImΩ = 4 ω_F∧ω_B + 2 ω_B², dReΩ = 0, ReΩ purely fibre∧base∧base (all to ≤ 9e-16) ⇒ **A′ = 2 − A²/B², B′ = A/B** (A fibre scale, B base scale, cone A = B = t); closure and coclosure consistent to 2e-16 | repo forms | literature: CGLP/BS a′ = 1 − a²/b², b′ = a/b with A = 2a, B = √2 b: identical. The ψ ansatz equals the repo Hitchin map Θ(φ) to 7e-16 |
| C1 Bryant–Salamon exact | max relative error vs closed form (B = r, A = r√(1 − r⁻⁴), dt = dr/√(1 − r⁻⁴)) on t ∈ [0.05, 20]: **1.7e-13** (DOP853, rtol 1e-12) and **1.2e-12** (Radau, rtol 1e-11) | two integrators | first integral B⁴(1 − A²/B²) = 1 held to 2e-8 / 4e-7 (amplified by B⁴ ≈ 1.6e5 at t = 20) |
| C2 torsion-free directly | dφ = 0 and dΘ(φ) = 0 along the numerical BS solution, residual ≤ 2.9e-10 (both integrators, t = 0.3, 1, 2.5, 6); cone control 1e-12 | repo Hitchin map + link d + 4th-order t-differences | — |
| C3 must-fail | the wrong ODE A′ = 2 − A²/(2B²) gives torsion residual 0.14–0.42 (> 1e-3 as required) | — | — |

## Map of the Sp(2)-invariant sector (control and comparison only)
- First integral: 1 − A²/B² = C·B⁻⁴. Integrating inward from B = 6:
  - **C > 0:** the fibre S² collapses at B = C^{1/4} (numerically 1.1892071150 vs predicted 1.1892071150 for C = 2; 0.70710678102 vs 0.70710678119 for C = 1/4). This is the complete **Bryant–Salamon** metric on Λ²₋S⁴ at scale C^{1/4}.
  - **C = 0:** the Atiyah–Witten cone.
  - **C < 0:** singular: A/B → ∞ as B → 0 at finite t.
- **No ALC solution** lies in this sector: A/B → 1 at infinity in every branch, so it is always asymptotically conical. The ALC families named in the brief (B₇, D₇, and the FHN families) live on R⁴×S³ with link S³×S³ (or on other cohomogeneity-one manifolds), not on cones over CP³, so they are not comparable with this mode directly.
- All of this is known (Bryant–Salamon 1989; Gibbons–Page–Pope; CGLP). The new statement here is only that the squashing mode is **not** in this sector.

## Disclosures
- **No bug affected a result.** Two coding slips were fixed before the recorded run and are disclosed: (1) my first 5×5 cross-check mixed up symmetric tensors and endomorphisms, which gave an invariant space of dimension 2 and complex eigenvalues (imaginary part 0.09). I rewrote it to use Q-self-adjoint endomorphisms commuting with U(2); it then gave dimension 1, real eigenvalues and the same stabiliser dimension 4. (2) The closed-form t(r) quadrature divided by zero at the bolt; I rewrote the integrand without the cancellation. Neither changed the S1 verdict, which came from way 1 in the first run.
- The Radau first-integral check (4e-7) is looser than the closed-form comparison (1.2e-12) only because B⁴ amplifies errors at large t; both pass.
- Bolt smoothness was registered as a criterion only for Q3, which was not run; the C > 0 branches are identified with Bryant–Salamon via the closed form, whose smoothness is classical.

## Translation and assumptions
**(1) Mapping.** "The mode lies in an invariant sector" ↔ the mode's vector v0 is fixed by the whole symmetry group; "cohomogeneity one" ↔ the group acts on CP³ transitively, so that G₂ structures depend on one variable t and the equations are ODEs. Checked two ways (above).

**(2) Assumptions this framework adds that Shawn's idea does not require:**
- [D] Doc 137b machinery (nearly-Kähler CP³ = Sp(2)/U(1)Sp(1), the mode list, v0).
- [D] Torsion-free G₂ ⇔ dφ = 0 = dΘ(φ).
- [A-sym] A symmetry of the deformed family is assumed to be a symmetry of the cone (fixing the vertex) in the limit t → 0. A symmetry that does not preserve the cone, or moves the vertex, is outside this framework.
- [A] The Sp(2) ODE uses the standard SU(3)-structure ansatz with no relative phase rotation (as in Bryant–Salamon / CGLP). This affects only the control map, not the verdict.
- [D] Classification of subgroups of SO(5) of dimension ≥ 6.

**(3) What depends on what.** "Not in the Sp(2) sector" needs only the doc 137b irrep (two independent ways). "No cohomogeneity-one ansatz" also needs [A-sym] and the subgroup classification. "Largest ansatz U(2), cohomogeneity three" needs [A-sym] and the numerical orbit ranks (checked analytically).

## What this means for door one
- The global E1 solve cannot be reduced to ODEs while keeping the squashing mode. The honest smallest problem is U(2)-invariant, cohomogeneity three. Doc 137's estimate for that solve stands ($20–150 per attempt on rented compute; ask before any paid run).
- A free next step is a **low-resolution U(2)-invariant (three-variable) trial solve on the box**, seeded with the cone plus the rate-1 mode, with Bryant–Salamon (which is U(2)-invariant too) as the exact control.

## Three-zero readout (our own test)
- The U(2) that fixes the mode is the circle's centraliser, as before. No special cross-ratio appears. **No fourth point is found within this framework.**

## Open doors
1. The U(2)-invariant cohomogeneity-three reduction (free low-resolution trial first; paid full solve only with approval).
2. Higher orders of the formal expansion (doc 137e, in progress elsewhere).
3. Doors two to four (docs 138b, 139, 140). The doc 125 fourth point stays **parked, not closed**.

Negatives here mean **not found within this framework** (symmetries of the cone fixing the vertex; Sp(2)-invariant ODE ansatz), never "ruled out".
