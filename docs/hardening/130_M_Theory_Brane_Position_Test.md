# Doc 130 — The +1 knob directly in M-theory (G2/ALC): no orientifold, no smeared sources

**Originator: Shawn Dykes.** Pre-registered criteria: `experiments/doc130/criteria130.json` (commit a2d8bab, pushed before any code).
Script: `experiments/doc130/mtheory130.py` → `results130.json`, `log130.txt` (free, ~40 s). Tests: `tests/test_doc130.py` (5).

## Questions
1. In the M-theory G2/ALC description of docs 119–126, does the +1 knob (the brane position a) get fixed, and where?
2. Is the a = 0 mirror-symmetric point of doc 129 also preferred here, which would make it framework-independent?
3. Does the periodic form of the position's Kähler potential allow other symmetric positions?

## Verdict: A0_CRITICAL_ONLY (as predicted). a = 0 is selected where M-theory has a vacuum, but the doc 129 mechanism does not lift.
- **Local G2/ALC, no flux:** not fixed within this framework. W = 0, V = 0, and the knob is non-normalizable (doc 126).
- **G-flux through the triangle 3-sphere:** **a = 0 is fixed.** The vacuum is supersymmetric Minkowski with W = 0; the other moduli stay flat. This is a second, independent mechanism landing on the same point as doc 129.
- **Compact toy with flux on all periods and a real Freund–Rubin constant (no Romans mass):** no supersymmetric AdS vacuum found within this framework. The doc 129 AdS mechanism (W ≠ 0 forcing a = 0) needs the Romans mass, which has no 11D origin, so it does not carry over. A control run with a complex constant does give AdS, again at a = 0, which confirms the solver.
- **Symmetry:** a = 0 is the fixed point of the mirror, so it is a critical point of *any* mirror-invariant potential. That is a general fact (symmetric criticality), not a result of the borrowed tools. Whether it is the *selected* vacuum depends on the setting. It was in doc 129 (DGKT AdS) and here (triangle flux); no vacuum at all was found in the compact full-flux toy.
- **Periodic Kähler potential:** there is exactly one other mirror-symmetric position, the half-period point y = L/2 (the brane halfway around its transverse circle). There the triangle is non-degenerate, with area 3√3(L/2)². But it is symmetric (and so automatically critical) **only if the fluxes are tuned: N_Δ + k N₀ = 0.** Otherwise the mirror plus the periodic shift changes W, so it is not a symmetry.

Answer to question 2: **partly framework-independent.** a = 0 is always a symmetric critical point, and it is the selected vacuum in both frameworks where a vacuum exists (DGKT AdS; M-theory with triangle flux). The two mechanisms are different. In the most general compact M-theory flux toy tried, no vacuum was found at all. Not significant as new physics.

## Results (each checked two ways)
| Test | Result | Way 1 | Way 2 |
|---|---|---|---|
| M1 translation | K = −3 log Vol₇ on the symmetric slice has weight 7 (same as IIA). The triangle period Im(Φ²/T₁) is proportional to the triangle area 3√3a². | homogeneity: weight 7.000000 at two scalings | numeric triangle area vs holomorphic period: constant ratio across a |
| M2 local, no flux | Not fixed. | W = 0 so V ≡ 0 | non-normalizable (doc 126's L² ∝ R³; inherited, not recomputed here) |
| M3 triangle flux | a = 0, SUSY Minkowski, W = 0. | F-terms: ∂_ΦW = 2N_ΔΦ/T₁ = 0 gives Φ = 0 | numeric: 8/8 random starts converge to \|Φ\| < 1e-7; V > 0 everywhere else on one period |
| M4 compact, full flux, real constant | No SUSY AdS. | algebra: Im W = Im c + (7/2) Im W, so Im W = −Im c/2.5 = 0 and every period would vanish | numeric: 0 solutions with and without N_Δ; control with complex c finds s = (4,1,1,1), matching the analytic value exactly, at a = 0 |
| M5 periodic K and symmetric points | Symmetric points y = 0 (always) and y = L/2 (only if N_Δ + kN₀ = 0). All three Z3 fixed points lie on the y = 0 line, so the y = L/2 triangle is non-degenerate. | invariance: K exactly invariant under both mirrors; W invariant under the half-period mirror only when N_Δ = −kN₀ (change 1e-15 vs 0.35–1.6 otherwise) | numeric derivative of V along the mirror-odd direction: < 1e-10 at y = 0 always; < 1e-10 at y = L/2 only for tuned flux (otherwise 3.5e-3 to 2.4e-2) |

## Three-zero test (our own test, not decided by any borrowed framework)
Map the brane's transverse circle to the unit circle by x = e^{2πiy/L}. The mirror y → −y becomes x ↔ 1/x, exactly the doc 123 swap of +0 and −0 (checked).
- Its two fixed points are x = +1 (y = 0: the a = 0 vacuum) and x = −1 (the half-period point).
- So both symmetric positions are the two fixed points of Shawn's mirror. x = −1 is doc 125's harmonic value, which doc 125 showed is automatic for any mirror-symmetric setup. These identifications carry **no new number**; they follow from the symmetry.
- The physics content is which of the two points a vacuum picks: x = +1 in every vacuum found so far. x = −1 is possible only with tuned flux.
- The choice of map x = e^{2πiy/L} is ours.

## Translation and assumptions
**(1) How Shawn's setup maps into the M-theory description, checked two ways.**
- **Mapping:**
  - Three branes → three D6 lifted to the FHN ALC circle fibration (docs 119–124).
  - The +1 knob → the brane offset a, i.e. the triangle associative 3-sphere with Vol = 2πε·3√3a² (doc 126). Its holomorphic period is Φ²/T₁.
  - The mirror (+0 ↔ −0) → a → −a, the doc 123 reflection, acting as a geometric symmetry rather than a gauged orientifold.
  - The circle size → ε.
- **Check 1:** Kähler weight homogeneity (7 = 4 + 3).
- **Check 2:** triangle period ∝ area (M1).

**(2) Assumptions used here that Shawn's idea does not itself require:**
- [A] N=1 supergravity as the 4D effective theory, with K = −3 log Vol₇ and the Gukov superpotential (as in doc 126).
- [A] The symmetric-slice form Vol₇ ∝ X^{4/3}(v₁v₂v₃)^{1/3} with X = s₀ − k u²/v₁: the M-theory lift of the doc 128/129 form, with k = ¼ and L = 1 as illustrative normalisations.
- [A] The periodic completion is the Heisenberg-type shift (u → u + v₁L, s₀ → s₀ + 2kuL + kv₁L²). It is exact for this K form; its microscopic derivation in a compact G2 was not done.
- [A] Flux values are illustrative. The tuning condition N_Δ = −kN₀ depends on the normalisation of k.
- [A] Compactness is modelled by a toy period space, not an explicit compact G2 metric (no explicit Joyce/TCS construction).
- [U] Membrane instantons, M2/M5 corrections, and states becoming light where the triangle 3-sphere collapses (a = 0 is a singular G2 point where the effective theory may need extra light fields) are not included.
- **Removed relative to doc 129:** no orientifold, no Romans mass, no smearing.

**(3) Which conclusions depend on what:**
- "Triangle flux fixes a = 0": needs N=1 supergravity and the Gukov W; robust to the K details (W = 0 there).
- "No SUSY AdS": needs a real Freund–Rubin constant and a W linear in the periods (no Romans-mass cubic term).
- "a = 0 is critical": needs only a mirror-invariant potential.
- "Half-period needs N_Δ = −kN₀": needs the Heisenberg periodic form.

## Open doors (kept open on purpose)
1. An explicit compact G2 (Joyce or twisted connected sum) containing the hexagonal triple, with real periods instead of a toy.
2. Membrane instantons on the triangle 3-sphere and other associatives, and light states at a = 0 (the singular point).
3. The tuned half-period point x = −1: flux choices with N_Δ = −kN₀ and whether a full vacuum sits there.
4. Non-supersymmetric M-theory settings; a complex Freund–Rubin-type constant (control case) and its physical origin.
5. Earlier doors (docs 121–129) stay open; doc 125's fourth point stays parked.

Negatives here mean **not found within the M-theory G2/ALC toy framework by the stated methods**, not "impossible".
