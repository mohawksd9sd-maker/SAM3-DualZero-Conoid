# Doc 155: Brane–brane interactions in the volume at O(ε²) and O(ε³) (doc 126, open door 2)

**Originator:** Shawn Dykes ("Gonna do all the smaller tests first").

- **Files** (in `experiments/doc155/`):
  - `criteria155.json`: pre-registered questions, methods, controls and pass rules, committed (8e7e705) before any code;
  - `interact155.py`: the computation, writing `results155.json` and `log155.txt` (free, local, about 20 s, 2 BLAS threads).
- **Tests:** `tests/test_doc155.py` (5 tests).
- **Labels:** [P] proven · [D] computed · [R] literature · [A] assumption · [U] unknown.

## Verdict: no interaction found through O(ε²), nor in the bending part of O(ε³). The h₂ part of O(ε³) is PARKED. Not significant.

**Order bookkeeping** (stated in the criteria before any code). vol₇ = ε h vol₆∧θ with h = 1 + εh₁ + ε²h₂, and the doc 122 bending moves each brane plane by ε∇ψ_k.
- O(ε²) is ∫h₁ over the regulated region (doc 126 K2).
- O(ε³) is ∫h₂, plus the O(ε) shift of h₁ caused by the bending.
- The area change of the bent planes is quadratic in ψ, so it enters only at O(ε⁴).

| question | way 1 | way 2 | result |
|---|---|---|---|
| Q0: O(ε²) re-check (new direction, new seed, R = 3 and 4) | Newton shell formula −(2π/3)q Σ\|n_k\|² Vol₃(L_k∩B_R) | Monte Carlo of ∫(h₁(a) − h₁(0)), 2·10⁶ points | z = 1.74 (R = 3) and 0.81 (R = 4); a = 0 gives exactly 0. **FLAT_THROUGH_EPS2**: additive single-brane cutoff term only, as doc 126 found [D] |
| Q1: O(ε³), bending part | per-slice Newton with the source at n_k + ε∇ψ_k(t): linear term −(4π/3)qε∫∇ψ_k·(offset) dt, plus an ε² \|∇ψ\|² piece (O(ε⁴) in the volume) | Monte Carlo of ∫(h₁,bent − h₁,flat) on the same points, using the doc 122 closed-form ψ_k | agreement at z = 0.18, −1.73, 0.27, 2.02. The term depends on the regulator: 11.96 at R = 3 vs 21.53 at R = 4 (\|a\| = 0.4, ε = ½). It is **exactly zero** for a regulator that moves with the branes. **REGULATOR_ONLY** [D] |
| Q2: O(ε³), h₂ part | — | — | **PARKED**: no written, checked second-order equations with planar brane sources exist to use. FHN17 (arXiv:1709.04904) defers the brane-source case to a future paper. Deriving them is new work, not light compute, and was not attempted, so nothing about h₂ is claimed [U] |

**Controls (all pass).**
- **C1:** at a = 0 every interaction term vanishes. The bending also vanishes there, because the net source on each plane cancels (doc 122 Q3).
- **C2:** with the bending switched off, the Monte Carlo difference is exactly 0 on the same points.
- **C3:** re-running doc 126 unchanged, in a temporary copy, reproduces K2 exactly: MC −31.9486, analytic −33.5620. Doc 126's files were not touched.

**Disclosed.**
- The Monte Carlo falls a few percent short of the analytic value in the larger cases (z up to 2.0). This is the same pattern as doc 126's 0.95 ratio: the per-slice formula ignores slices where the source leaves the transverse ball near the boundary of B_R, and tube overlaps.
- The Monte Carlo uses the per-slice model [A]. The exact statement rests on the 6D Newton theorem: a source point inside the ball contributes const − c|y|², so moving it gives only a regulator term.

## What this means for the +1 knob
- The bending is the one place where the planes "feel" each other at O(ε), because ψ_k depends on where the other branes cross L_k. Even so, it reaches the volume only through the regulator. With a regulator that moves with the branes, the term is zero.
- So **no regulator-independent dependence on r = |a|/ε has been found through O(ε²), nor in the bending part of O(ε³)**.
- The only remaining place for a genuine local O(ε³) interaction is h₂. That door is **open and parked**, not closed.
- Doc 125's fourth point stays **parked, not closed**.

## Open doors after doc 155
1. **h₂:** derive the second-order adiabatic equations with planar Dirac sources (or watch for FHN's promised paper), then compute ∫h₂ with a co-moving regulator. Not attempted here.
2. The doc 126 doors on compact embedding and matter vevs (the matter-vev door is taken up in the following doc, for the orbifold model).
3. Everything listed after doc 126 stays open.

Negatives here mean **not found within the local adiabatic model with the doc 122 bending and the per-slice / 6D Newton volume**, not "impossible".
