# Doc 137 — E1 proper: the two-brane crossing with a finite circle at infinity

**Originator: Shawn Dykes.** Pre-registered criteria: `experiments/doc137/criteria137.json` (commit 28dda5f, pushed before any code).
Script: `experiments/doc137/alc137.py` → `results137.json`, `log137.txt` (commit b90ed83; free, under 1 s). Tests: `tests/test_doc137.py` (5).

## Question
- Doc 136 showed the crossing is exactly known when the circle is infinitely large (the Atiyah–Witten cone on CP³). E1 proper is the version where the M-theory circle stays **finite** at infinity.
- Free routes asked for: (a) a reduction to ODEs if the symmetry allows; (b) matching to the Foscolo–Haskins–Nordström (FHN) ALC theory; (c) perturbing the Atiyah–Witten cone in 1/R.

## Verdict: E1_STRUCTURE_MAPPED_NOT_DECIDED (as predicted). Not significant.
- **(a) No ODE reduction exists.** The finite circle must stay a symmetry, so the most symmetry any solution can have is U(1)×Sp(1). Its orbits are 4-dimensional, so the problem is a PDE in **3 variables** (cohomogeneity 3), not ODEs.
- **(b) E1 as stated is outside FHN's ALC class.** FHN's ALC ends are principal circle bundles outside a compact set (the circle never shrinks far out). In E1 the circle shrinks on two whole R³'s that run off to infinity. So FHN's existence, moduli and desingularisation theorems do not apply directly. They would need extending to branes that reach infinity.
- **(c) The 1/R expansion is set up.** Near the crossing, the finite circle enters as a single correction of relative size (r/κ)², i.e. **rate 2** in the M-theory radius (rate 1 in the IIA distance).
  - Matching then needs one concrete thing: a U(1)×Sp(1)-invariant, non-Sp(2)-invariant rate-2 infinitesimal G2 deformation of the cone C(CP³).
  - Whether that exists is **not decided here**. It is a free representation-theory computation on CP³ = Sp(2)/U(1)Sp(1) (spectrum of the G2 deformation operator on the nearly-Kähler CP³). It is the next step, and it needs no paid compute.
- **Paid compute is not needed yet.** Only the final full nonlinear solve might benefit from it (estimate below), and its real blocker is the formulation, not compute. Nothing paid was started.

## Results (each checked two ways)
| Test | Result | Way 1 | Way 2 |
|---|---|---|---|
| R1 no ODE | the centraliser has dimension 4; generic orbits on CP³ have dimension 4 (minimum rank 4 over 200 random points; the Sp(2) control gives 6, transitive), so the cohomogeneity on the cone is 1 + 2 = **3** | numeric orbit rank | invariant functions \|n\|², \|nᵀm\|², \|nᵀε m̄\|²: invariant to 6e-15, obey I₂ + I₃ = I₁(1 − I₁) to 3e-16, Jacobian rank exactly 2 on CP³ |
| R2 FHN fit | the circle length 2πV^{-1/2} → 0 near a brane **at any distance** along it; on every sphere of radius R = 10…10⁴ the minimum circle length is 6e-4 (→ 0 as the probe nears the brane), versus 2π generically | far model R³ × Taub-NUT (exact) | superposed IIA model V = 1 + κ/ρ₀ + κ/ρ₁ |
| R3 finite-circle mode | relative deviation r²/(4κ²): log-slope 2.0000000, coefficient 0.2500 | exact Taub-NUT vs flat R⁴ (r² = 4κρ) | doc 124 probe integral G(b) vs its cone limit b⁴/(4κ): log-slope 0.99985 in b (b ∝ ρ ∝ r²), coefficient 0.8000 = 4/5 |
| R4 matching condition | identified (above); **not decided** | — | — |
| R5 cost | see below | — | — |

**Disclosures.**
- The first R1 invariants assumed Sp(1) acts the same way on (z₁, z₂) and (z₃, z₄). In fact the symplectic form makes it act by the conjugate on (z₃, z₄), so the invariants are nᵀm and \|nᵀε m̄\|. This was fixed before commit; the orbit-rank way (unchanged) already gave 4.
- In R2 way 2 the second brane is placed orthogonally. It is used only for the distance function; the 60° angles do not affect "circle → 0 near a brane".
- Process slip: for the [2/4] push, the pre-push fetch ran at the same time as the push instead of before it. origin/main was 28dda5f (our own [1/4]), so nothing was overwritten.

## What a full answer needs, and what it would cost
1. **Free, next:** the indicial-root test (R4), using Sp(2) harmonic analysis on CP³. This decides whether matched asymptotics can even start.
2. **Free:** a formulation of the problem.
   - A gauge-fixed elliptic system (Ricci-flat plus DeTurck, or Hitchin's closed-3-form flow) for 28 metric functions of 3 variables.
   - Boundary conditions at the cone point, along the two fixed R³'s (Taub-NUT-like collapse) and at the end (circle → ε, with the branes running to infinity).
   - This is the real obstacle. It is mathematics, not compute.
3. **The only part where paid compute might help:** the final nonlinear solve.
   - On a 64³ grid this is about 7.3 million unknowns, solved by Newton–Krylov with continuation.
   - This box (8 cores, about 4 GB free) can run 32³ trials. 64³ is marginal here.
   - Cloud estimate: about **$20–150 per full attempt** (10–50 h on a 32–64-core node at about $2–3/h), and **$100–500** for several attempts.
   - **Not started; ask first.** Not worth starting before steps 1–2.

## Literature (verified)
- FHN 1709.04904, Thm 1.1(ii): outside a compact set, an ALC end is the total space of a principal U(1)-bundle over an exterior region of a cone. Dirac-type D6 singularities are deferred there.
- FHN 2604.14704:
  - Theorem B: ALC ends are asymptotically locally circle-invariant.
  - Theorem C: a cyclic ALC G2 asymptotic to a *flat* principal circle bundle over a CY cone is finitely covered by S¹ × an AC CY3.
  - Part III: desingularisation of isolated conical singularities of ALC G2 spaces.
  - Example 10.5: their CS-ALC example with a C(S³×S³) point.
  - Consequence for us: a compact-brane variant of E1 with flat asymptotics would be a product. A nontrivial variant needs a non-flat circle bundle at infinity, i.e. net D6 charge.
- Atiyah–Witten hep-th/0107177 (doc 136).

## Three-zero readout (our own test)
- The finite circle adds one scale, ε (or κ). The two-brane mirror (the Z2 swapping the R³'s) survives, since the U(1)×Sp(1) analysis is symmetric.
- No step fixes a special cross-ratio. **No fourth point is found within this framework.**

## Translation and assumptions
**(1) Mapping, checked two ways.**
- The E1 circle ↔ Atiyah–Witten's U(1) ↔ the FHN circle: same centraliser (R1), and the same Taub-NUT-type collapse at the branes (R2).
- The finite-circle mode ↔ rate 2, from both Taub-NUT and the doc 124 probe (R3).

**(2) Assumptions this framework adds that Shawn's idea does not require:**
- [A] Near the crossing the geometry is the Atiyah–Witten cone.
- [A] At leading order the finite circle is the only sourced deformation.
- [D] The FHN statements are as quoted (text checked).

**(3) What depends on what:**
- "No ODE reduction" depends only on symmetry.
- "Outside FHN ALC" depends on FHN's definition.
- "Rate 2" depends on the Taub-NUT and probe models.
- R4 is open.

## Open doors
1. **E1 proper, next free step:** the R4 indicial-root test on nearly-Kähler CP³ in the U(1)×Sp(1)-invariant sector.
2. Extend FHN-type ALC analysis to circle actions whose fixed loci reach infinity, or pick a compact-brane variant with net D6 charge.
3. The full cohomogeneity-3 solve: costed above; ask before any paid run.
4. The three-brane analogue (cone on SU(3)/U(1)²).
5. Queued: doc 138 (a dynamically fixed fourth point surviving supergravity), doc 139 (a smooth resolved G2), doc 140 (a metric or twistor norm on the three zeros).
6. The doc 125 fourth point stays parked, not closed.

Negatives here mean **not found within the symmetry-reduction, FHN ALC and conical-perturbation frameworks**, not "impossible".
