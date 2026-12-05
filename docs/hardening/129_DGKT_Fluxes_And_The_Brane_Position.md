# Doc 129 — DGKT type IIA fluxes on the Z3 orientifold, with our brane's position modulus

**Originator: Shawn Dykes.** Pre-registered criteria: `experiments/doc129/criteria129.json` (commit 941e41e, pushed before any code).
Script: `experiments/doc129/flux129.py` → `results129.json`, `log129.txt` (runs in ~10 s, free). Tests: `tests/test_doc129.py` (6).

## Question
Doc 128 found a runaway, because nothing in the superpotential depended on the dilaton or the torus sizes. Here we add the
type IIA fluxes of DeWolfe–Giryavets–Kachru–Taylor (DGKT, hep-th/0505160, verified). Their model is the same hexagonal Z3
orientifold, with an extra freely acting Z3. We then (i) recheck the tadpole with flux and count how many mobile branes it
allows, (ii) include our brane's position modulus, and (iii) re-test for a stable vacuum and for a special cross-ratio
(½, −1, 2, e^{iπ/3}) or a link to the three-zero map.

## Verdict: ENDPOINT_ONLY (as predicted in the criteria)
- **There is a stable vacuum** (supersymmetric AdS, every closed-string modulus fixed). It reproduces DGKT's published mass spectrum exactly.
- **It pins our brane's position, but only at the symmetric endpoint.** The brane sits on top of the O6 plane, so the triangle size is a = 0: the three branes meet at one point.
- **No special interior cross-ratio** (½, 2, e^{iπ/3}) was found within the BGK/DGKT framework.
- **The doc 127/128 hidden brane is excluded** by the flux tadpole.
- Not significant as new physics. It *is* a definite statement: inside this borrowed framework the +1 knob is fixed at 0, not at an interior value.

## Results (each checked two ways)
| Test | Result | Way 1 | Way 2 |
|---|---|---|---|
| C0 translation | Our triple is the Z3 (T, 120°) orbit of one D6 in the O6 class. All three are special Lagrangian, with pairwise angles (60,60,60)/(120,120,120)°, the same 60° structure as docs 119/125. | angle bookkeeping | calibration phase Im(Ω)\|=0 for each stack; σ maps 30°↔150°, fixes 90° = doc 123 mirror |
| C1 Freed–Witten | ∫_Π H = 0 for our brane, so the brane is allowed with H-flux. | explicit pull-back of β₀ ∝ Re(dz₁dz₂dz₃): 0 to 1e-15 | parity: H is σ-odd, the brane cycle σ-even with orientation kept |
| C2 tadpole and brane count | N_mobile = 2 + f₀h₃. A vacuum needs m₀p < 0, so N_mobile ∈ {0, 1}. **At most one mobile brane: ours. The hidden brane B is excluded.** | SUSY F-term D_N W = 0 gives pX = −(2/15)m₀κ_{abc}v³, so p m₀ < 0 | 10D smeared potential with signed net source: AdS minimum found only for f₀h₃ = −2, −1; for f₀h₃ ≥ 0 none (positive-definite or unfixed) |
| C3 classical open W | The flux superpotential does not depend on the brane position. | ∫_{Σ₄} J_c² on the sweep chain = 0 (diagonal Kähler forms only; mixed forms killed by the second Z3) | m_j^a = ∫_Π ω_a∧ζ_j = 0 [R: Marchesano–Regalado–Zoccarato 1410.0209, verified] |
| C4 triangle disk | Three corners at intersections, so it is a Yukawa coupling (needs matter), not a potential for a. Area = 3√3 a² (matches doc 126). | corner count | area check to 1e-12 |
| C5 SUGRA vacuum | SUSY AdS at v = √5, n = 4√5 (all analytic values matched to 1e-10). **Brane position u = 0** (on the O6). Spectrum m²L² = {−2, 0, 10³, 18³, 70, 88}. Position mode −2 (BF-stable, bound −9/4), Wilson line 0 (flat at this order). | analytic: W ≠ 0, ∂_ΦW = 0, so D_ΦW = K_ΦW = 0 forces u = 0; fermion mass mL = 1 gives scalars {0, −2} | numeric least-squares from 8 offset starts all converge to \|u\| < 1e-13; Hessian masses; with the wrong flux sign, no SUSY solution |
| C6 non-SUSY branch | Flipped-sign flux branch: critical point again at u = 0, non-SUSY, BF-stable; spectrum {−2, 0, 10, 18³, 40³, 70}. By elimination against DGKT's axion block, the position mode here is +10 (a true minimum in u); the −2 is DGKT's known axion tachyon. | numeric gradient root | Hessian; reduced potential rises away from u = 0 (C7) |
| C7 rest of the position range | No other critical point found: the reduced potential V*(u) is monotone (SUSY branch tracked to u = 4, non-SUSY to u = 1.7). | continuation in u | monotonicity check |

**Independent check against DGKT's own formula.** DGKT eq. (54) gives the axion mass matrix. Its eigenvalue ratios are 1:1:1:8.8 on the SUSY branch and −0.05:1:1:1 on the flipped branch. Our axion masses are 10, 10, 10, 88 and −2, 40, 40, 40: the same ratios. So the 4D supergravity reproduces DGKT. In the SUSY spectrum the saxions are 18³ and 70, the axions 10³ and 88, the brane position −2 and the Wilson line 0.

## Cross-ratio and the three-zero test (our own test)
**The borrowed tools do not decide this.** BGK/DGKT only supply the vacuum. Comparing it with Shawn's Möbius map
(+0, −0, 0∼∞ sent to 0, 1, ∞; the mirror is x ↔ 1/x; doc 123) is our own test:
- At the vacuum the triangle collapses (a = 0), so the doc 125/127 cross-ratios built from a are degenerate (0/1/∞). With the hidden brane excluded, the doc 127 ratio a/D has no D at all.
- a = 0 is the fixed point of the doc 123 mirror acting on the position (a → −a). In three-zero language, the vacuum picks the mirror-symmetric configuration. That is an endpoint, not a new number.
- ½, 2, e^{iπ/3}: not hit. −1: doc 125 showed it is automatic (the mirror's second fixed point), so a match carries no information.

## Translation and assumptions
**(1) How Shawn's setup maps in, checked two ways.**
- **Mapping:**
  - Three cones / three branes → the Z3 orbit {D6, T·D6, T²·D6} in the O6 class.
  - The +0 ↔ −0 swap → the orientifold reflection σ (fixes the middle brane, swaps the other two).
  - The junction / triple point → the Z3 fixed point where the triangle collapses.
  - The +1 knob → the triangle size a ∝ brane offset from the O6 (u ∝ v₁·a).
- **Check 1:** angle bookkeeping (C0).
- **Check 2:** calibration plus σ action (C0). Doc 128 B1 did the same with integer homology for the BGK lattice.
- **Not preserved exactly:** DGKT's lattice orientation puts the O6 along long lattice vectors in all three tori. Doc 128 had long, short, short. The pairwise intersection number is 3 per torus (27 on the covering T⁶ before the quotient) instead of doc 125's (3, 3, −3). The local triple geometry is identical; compact numbers are framework-dependent.

**(2) Assumptions the borrowed framework adds that Shawn's idea does not require:**
- [R/A] Orientifold projection (O6 planes, σ). Shawn's picture has a mirror but does not demand an O-plane.
- [R/A] Compact T⁶/Z3² with the extra freely acting Z3 (DGKT). This kills the mixed Kähler forms used in C3.
- [A] N=1 supersymmetry in 4D, and N=1 supergravity as the effective theory.
- [A] Specific flux quanta: f₀h₃ ∈ {−1, −2} (tadpole) and e_a = ∓3 (illustrative; results are scale-free in e).
- [A] Smeared O6/D6 sources (no localized backreaction). DGKT's own caveat; Marchesano et al. show backreaction can lift open moduli.
- [A] Type IIA at weak coupling and large volume rather than the M-theory G2/ALC lift used in docs 119–126.
- [A] Quadratic (local) open-string Kähler potential K ⊃ −4 log(n − k u²/v₁), k = ¼. Only its evenness in u and K_u ≠ 0 for u ≠ 0 matter for C5. The periodic / multi-branched completion (Carta–Marchesano–Staessens–Zoccarato, 1606.00508, verified) was not computed.
- [A] Classical superpotential only: no worldsheet-instanton or α′ corrections.
- [U] Twisted-sector (blow-up) moduli, and matter vevs at the intersections, not included.

**(3) Which conclusions depend on what:**
- "At most one mobile brane" depends on the O6, the DGKT flux tadpole and the N=1 sign condition.
- "Position pinned at a = 0" depends on N=1 SUSY AdS with W ≠ 0, a classical W independent of the position, and K even in u. It would change with position-dependent instantons, backreaction (MRZ lifting), matter vevs, or a different K completion.
- "No special interior cross-ratio" holds within the BGK/DGKT framework only.
- The DGKT spectrum match and Freed–Witten cancellation are robust inside the framework.

## Open doors (kept open on purpose)
1. **Frameworks without these assumptions:** the M-theory G2/ALC description directly (no orientifold, no smearing), localized-source DGKT, and non-supersymmetric settings.
2. The periodic / multi-branched open-string Kähler potential: other ΩR-symmetric brane positions (e.g. half-period) on other flux branches.
3. Worldsheet-instanton and backreaction lifting of the position (Marchesano–Regalado–Zoccarato), and matter vevs via the triangle Yukawa.
4. Orbifolds with mixed Kähler forms (no second Z3), where m_j^a ≠ 0 and fluxes couple to the position directly.
5. Earlier doors (docs 121–128) remain open; doc 125's fourth point stays parked.

Negatives here mean **not found within the BGK/DGKT framework by the stated methods**, not "impossible".
