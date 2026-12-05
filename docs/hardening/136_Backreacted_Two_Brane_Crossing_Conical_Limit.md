# Doc 136 — Doc 124 E1: the fully backreacted two-brane crossing

**Originator: Shawn Dykes.** Pre-registered criteria: `experiments/doc136/criteria136.json` (commit b40f19e, pushed before any code).
Script: `experiments/doc136/crossing136.py` → `results136.json`, `log136.txt` (commit beaf395; free, under 1 s). Tests: `tests/test_doc136.py` (4).

## Question
- Doc 124 left E1 open: the fully backreacted core where two D6-branes (the loci where the M-theory circle collapses) cross.
- Is an exact backreacted crossing known in any limit? Does it agree with the doc 124 probe? What exactly stays open?

## Verdict: CONICAL_LIMIT_EXACT_ALC_OPEN (as predicted). Not significant as new physics (a known exact solution, newly matched to our probe).
- **In the conical regime, the fully backreacted crossing is exactly known.**
  - Atiyah–Witten (hep-th/0107177, verified, sec. 3): the Sp(2)-invariant G2 cone on CP³, divided by their U(1) (eq. 2.26), is R⁶ with D6-branes on **two R³'s meeting at the origin at supersymmetric angles**.
  - Its smooth version, the Bryant–Salamon G2 manifold on the anti-self-dual 2-forms of S⁴, has fixed set **S²×R**: the recombined, smoothed brane.
- **Our earlier work matches this exactly.** It has the same symmetry (U(1)×Sp(1), i.e. doc 124's SO(3)_diag × U(1)) and the same 60° supersymmetric angles. The two doc 124 probe branches correspond to the cone and to the smoothing.
- **What stays open is the finite-circle version.** E1 proper is the interpolating metric with a finite circle at infinity: an ALC metric with a C(CP³) cone point, cohomogeneity 3. It is still not built.

## Results (each checked two ways)
| Test | Result | Way 1 | Way 2 |
|---|---|---|---|
| X1 fixed set | two fixed CP¹'s (normal weights ∓2), mapped to two S²'s in S⁵; their cones R³⊕0 and 0⊕R³ meet only at the origin and span R⁶ | generator eigenspaces (−1, −1, +1, +1) | Atiyah–Witten map CP³/U(1) → S⁵ sampled: U(1)-invariant to 6e-16, image on S⁵ to 2e-16 |
| X2 symmetry | the centraliser of the U(1) in Sp(2) has dimension 4 (U(1)×Sp(1)) and is block-diagonal, so the same SO(3) acts on both R³'s | numeric commutant in sp(2) (dimension 10) | block structure (off-block 8e-15) |
| X3 angles | the planes R³ and e^{iπ/3}R³: angles (60°, 60°, 60°), sum 180°, which is supersymmetric | flat Harvey–Lawson Im(γ³) = 3C: rays at 0°, 60°, 120° | doc 124 probe integral at κ → 0: far angle 60.0000000000° |
| X4 probe ↔ exact | C = 0 passes through the crossing (a → 0) ↔ the cone; C < 0 turns at b* = 0.910κ, avoids the crossing (minimum distance 0.455), and has ends at 60.001° and 119.999°, so its topology is S²×R ↔ the Bryant–Salamon fixed set S²×R | probe first integral | Atiyah–Witten statement (verified) |

**Disclosures.** Two coding slips were fixed before commit; neither changed any criterion:
1. The flat-ray check first took only the cube roots of +1. Im γ³ = 0 needs γ³ real, i.e. both ±1.
2. A small-b numerical cancellation in G(b) was replaced by its convergent series.

## What this adds
- The doc 124 probe was a guess at the core. **It now agrees with a known exact fully backreacted geometry in the conical limit:**
  - C = 0, the branes cross: the cone point C(CP³), the singular crossing itself.
  - C < 0, the branes recombine into S²×R: the Bryant–Salamon smoothing (the Harvey–Lawson deformation).
- **Atiyah–Witten's next case is our three-brane case.** The cone on SU(3)/U(1)² gives **three** R³'s at supersymmetric angles, with a superpotential Φ₁Φ₂Φ₃ from the triangle (verified in the same section). This is the exact conical version of the three-cone configuration, and it matches the docs 129–131 triangle Yukawa.

## Three-zero readout (our own test)
- On the two-brane crossing, the mirror swaps the two R³'s. In Atiyah–Witten's language that is a Z2 that anticommutes with the U(1) generator (their sec. 2.2 element w).
- The crossing (C = 0) and the recombination (C < 0) are the two sides of a one-parameter family, with C = 0 as the symmetric midpoint. Nothing here fixes a special cross-ratio; **no fourth point is found within this framework.**

## Translation and assumptions
**(1) Mapping, checked two ways.**
- The doc 124 circle ↔ Atiyah–Witten's U(1): same centraliser U(1)×Sp(1), and the same fixed-set topology.
- The doc 124 probe branches ↔ the cone and the smoothing (X4).

**(2) Assumptions this framework adds that Shawn's idea does not require:**
- [A] Near the crossing (r ≪ ε) the geometry is conical. That is the regime where Atiyah–Witten is exact.
- [A] The probe-level identification of branches: topology and angles only, not the metric.

**(3) What depends on what:**
- "Exact in the conical regime" depends on Atiyah–Witten.
- The ALC (finite-circle) statement is not established.

## Open doors
1. **E1 proper:** the ALC interpolation (finite circle at infinity, C(CP³) point). Its scales would be ε (circle) and r₀ (smoothing size); the cone has none.
2. **The three-brane analogue:** the cone on SU(3)/U(1)² and its finite-circle version, which is the three-cone case directly.
3. **Queued next, in order:**
   - a dynamically fixed fourth point that survives a supergravity check;
   - a resolved, smooth compact G2 version;
   - the richer three-zero structure.
4. The doc 125 fourth point stays parked, not closed.

Negatives here mean **not found within the conical (Atiyah–Witten) plus probe framework**, not "impossible".
