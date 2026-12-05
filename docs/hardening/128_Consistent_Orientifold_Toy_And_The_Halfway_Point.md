# Doc 128 — Consistent orientifold toy: Kähler potential, tadpole, and whether the halfway point survives

**Originator: Shawn Dykes.** Pre-registered criteria: `experiments/doc128/criteria128.json` (commit 0dba4ed, pushed before any code).
Script: `experiments/doc128/consistent128.py` → `results128.json`, `log128.txt`. Tests: `tests/test_doc128.py` (6).

## Question
Doc 127 found an interior point (a* = 2D, cross-ratio ½, "the halfway point") in **global** SUSY for a T⁶ toy with
W = N c S a² + A e^{−βl S (a−D)}, but not with a toy SUGRA Kähler potential. Here we (1) put the hexagonal triple into a
tadpole-consistent orientifold, (2) derive the Kähler potential including the brane-position (open-string) modulus,
(3) ask whether the strip instanton can contribute to W at all, and a hidden gaugino condensate as backup, and
(4) re-test the halfway point and other special cross-ratios (−1, 2, ½) in that consistent setting.

## Verdict: NOT_FOUND (as predicted in the criteria)
Neither ingredient of the doc 127 mechanism survives in the consistent toy, and no supersymmetric or non-supersymmetric
vacuum was found. **Doc 125's fourth point stays parked, not closed.** Not significant in the "new physics" sense; it is a
clean negative for this specific mechanism.

## Results (each checked two ways)
| Test | Result | Way 1 | Way 2 |
|---|---|---|---|
| B1 embedding | The triple is one D6 plus its Z3 images in T⁶/(Z3×ΩR), hexagonal tori [R: Blumenhagen–Görlich–Körs, hep-th/9912204]. Z3 maps stacks 0→2→1; ΩR fixes stack 0 and swaps 1↔2 (= doc 123's mirror); the O6 planes lie along the three stacks; 1 fixed line per torus. | integer homology (8-component wrapping classes, Z3/ΩR as integer matrices) | angle bookkeeping: stacks at (30+60k, 60k, 60k)° |
| B2 tadpole | Σ N_a(π_a+π_a′) = 4π_O6 is saturated by **exactly two** dynamical D6 (with images): ours (A, at position a) and one more (B, at D). No room for more. | homology vector identity | volume budget: the smallest calibrated factorizable class (scan of all wrappings \|n\|,\|m\| ≤ 3) has volume √3 = Vol(π₀), so 4·√3 / (2·√3) = 2 branes |
| B3 Kähler potential | K = −4 log X − Σᵢ log(Tᵢ+T̄ᵢ), X = S+S̄ − k[(Φ_A+Φ̄_A)² + (Φ_B+Φ̄_B)²]/(T₁+T̄₁), Φ = T₁y + i w. Closed weight 7. | weight 4+3 = 7 matches M-theory K = −3 log Vol₇ with Vol₇ of degree 7/3 [D: standard, our bookkeeping] | open metric K_yy ∝ ReT₁/ReS (DBI scaling) checked by numeric second derivatives: ratio constant (0.5) across 4 (S, T₁) points |
| B4 strip instanton | Does **not** contribute to W (not found by zero-mode counting). | the strip lifts to S¹×S² with b₁ = 1 → extra fermion zero modes [R: Harvey–Moore, hep-th/9907026] | A and B are parallel and coincide in tori 2, 3, so the holomorphic annulus comes in a 2-real-dimensional family (rank computation) — not rigid |
| B5 gaugino condensate (backup) | Not found: no asymptotically free hidden group. | rank budget from B2: at most SO(4)/U(2) | one-loop b = 3T(adj) − ΣT(R) with 3 deformation chirals per brane: b = −12 or 0 (never > 0); A–B sector is N=4 (parallel in all tori), so no position-dependent threshold |
| B6 SUGRA retest | No SUSY vacuum; V runs away to weak coupling; no fixed-S critical point; no special cross-ratio hit. | algebra: S is absent from W, so D_S W = K_S W forces W = 0; then ∂W/∂Φ_B = βA e^{…} ≠ 0 — contradiction | numeric: fsolve of all D_iW from 18 starts finds no root; V(S) strictly decreasing and positive over S = 0.5…16; fixed-S critical-point search in (Φ_A, T₁) finds none |

Even keeping doc 127's W unchanged in form, the consistent Kähler potential makes the potential positive and monotone
in S (the S-direction alone contributes +|W|² beyond the no-scale cancellation, and T₂, T₃ add +2|W|²), so the global-SUSY
halfway point does not lift to SUGRA here.

## Assumptions
- [R] BGK orientifold and its tadpole condition; Harvey–Moore zero-mode criterion; DGKT for the next step.
- [D] Kähler potential form above (standard IIA orientifold structure); weight bookkeeping derived here.
- [A] Normalisation k = 1/4 of the open-string term, toy constants N=1, c = 2π·3√3, A = 40, β = 1 (results are qualitative; the S-runaway argument is independent of them).
- [A] Branes A and B parallel (same class π₀) and coincident in tori 2, 3 — the configuration in which the doc 127 strip exists at all.
- [I] "No asymptotic freedom" uses the massless spectrum at generic positions; enhanced-symmetry points were included via the SO(4)/U(2) rows.
- [U] Higher-genus / multi-cover instantons and α′ corrections were not computed.
- [E] All numbers reproduced by `consistent128.py` in seconds on the box (free).

## Open doors (kept open on purpose)
1. **IIA flux stabilization (DGKT)** on the same Z3 orientifold [R: DeWolfe–Giryavets–Kachru–Taylor, "Type IIA Moduli Stabilization", hep-th/0505160 — verified; their model is T⁶/Z3² with this orientifold]. Fluxes give S and Tᵢ dependence in W (fixing the runaway found in B6) and the Romans-mass flux shifts the D6 tadpole, so it changes the B2 brane count. Best next free step: add the open D6 modulus Φ_A to the DGKT superpotential and re-test cross-ratios.
2. Other orbifolds with N=2 sectors, where one-loop thresholds depend on brane positions.
3. Non-parallel second brane (B in a different minimal-volume class): the strip becomes a rigid disk/triangle — would need a new W term.
4. Previous doors (doc 125 parked fourth point; docs 126/127 knobs) remain open.

Negatives here mean **not found by the stated methods**, not "impossible".
