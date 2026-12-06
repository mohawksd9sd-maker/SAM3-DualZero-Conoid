# Doc 160: Why the doc 158 x = −1 matter-vev points vanish in supergravity, and what brings them back

**Originator:** Shawn Dykes (follow-up to doc 158's lead; this is the doc 125 fourth-point lead).

- **Files** (in `experiments/doc160/`):
  - `criteria160.json`: pre-registered definitions of "x = −1 forced" and "x = −1 only with tuning", variants, controls and predictions, committed and pushed (d71f5d6) before any code;
  - `sugra160.py` (the model), `flux160.py` (the runs), `part_*.json`, `results160.json`, `log160.txt`. Free, local, about 50 minutes of light compute in total.
- **Tests:** `tests/test_doc160.py` (7 tests).
- **Notation:** x = exp(2πi y/L) with y/L = Im Φ / Im T₁ taken mod 1. So x = −1 is y/L = ½ and x = +1 is y/L = 0. M = Q₁Q₂Q₃.
- **Labels:** [P] proven · [D] computed · [A] assumption · [U] unknown.

## Verdict: x = −1 returns only with one tuned flux relation, and is not selected over x = +1. Not significant. The doc 125 fourth point stays parked, not closed.

**Controls: not all met.** C1, C3 and C4 pass. **C2 (planted solution recovery) fails as registered:** 0 of 6 recovered by coordinates. I diagnosed this afterwards: the solver recovers a solution (residual 10⁻¹⁵) but slides along flat axion directions, so coordinates differ. Compared by gauge- and axion-invariant quantities (Im parts, |Qᵢ|, M), 4 of 6 are recovered. The other 2 are on the degenerate W = 0 branch and did not converge. So the registered pass rule P1 is **not met**, and the classification below is **tentative**.

## Why the doc 158 point does not appear in supergravity (Q1)

Doc 158's point was in global supersymmetry with Y(Φ,T₁) = Σₘ e^{i(Φ+mT₁)²/T₁} zero, Φ at the θ₃ zero, and **T₁ held fixed**. Two things go wrong:

| reason | way 1 | way 2 | result |
|---|---|---|---|
| (a) T₁ was not dynamical | at the zero, F_Φ fixes M, and F_{T₁} gives one more holomorphic equation for T₁ | direct complex F-term solve vs root-finding of the reduced equation, 20 flux samples, Im T₁ > 0.3 | **no solution in either**, and the two agree. With T₁ dynamical, the global-SUSY points disappear [D]. Control C1 reproduces doc 158 at fixed T. |
| (b) in supergravity, F_Q = Z·conj(Qᵢ)·W when Y = 0 | exact identity | numerically 5.5·10⁻¹⁴ for random Kähler weights | so **a matter vev at the zero needs W = 0**, and then F_{T₀} = N₀, F_{T₂} = Na₂, F_{T₃} = Na₃ must vanish too [P/D] |

- **Counting the θ-zero route:** N₀ = Na₂ = Na₃ = 0 (3 conditions) plus c fixed by W = 0 gives codimension **5** in flux space (analytic). Numerically, of 26 joint solutions pinned at y/L = ½, 5 had W = 0 and all of those had N₀ = Na₂ = Na₃ = 0, and the Jacobian-rank codimension at one was **5**. The two ways agree.

## What does exist in supergravity (the new finding)

Matter-vev supersymmetric points exist in supergravity, but **not through the θ zero**. With generic real fluxes they exist for **every one of 60 flux samples**, with W ≠ 0, |Y| ≠ 0 and all |Qᵢ| equal (because Y·M = −Z|Qᵢ|²W is the same for each i):
- 287 solutions at y/L = 0 (**x = +1**), 146 at generic positions, and **none at y/L = ½**. Complex c (V5) is the same (336 / 157 / 0).
- Dropping solutions with small Im Tᵢ (below 0.3 or 0.5) leaves the same pattern (post hoc check): V1 has no y/L = ½ point at any cut.

## The minimal stated changes (Q2)

| variant | result | way 1 | way 2 |
|---|---|---|---|
| V1 generic real fluxes | matter points at x = +1 and generic positions; **no x = −1** | — | 60 samples × 30 starts |
| **V2: N_D = −k N₀ (one real relation)** | **y/L = ½ appears: 277 of 539 solutions**, with 220 at y/L = 0 and 42 at generic positions | the shift Φ → Φ + T₁ with T₀ → T₀ + 2kΦ + kT₁ is exact (W, K, and Y all invariant); with the reflection Φ → −Φ it fixes Φ = T₁/2. The **odd combination F_Φ + kF_{T₀}** vanishes there: 6.8·10⁻¹⁶ in V2, against 2.4 in V1 | restricted solves on the fixed loci: 117 solutions at y/L = ½ and 99 at y/L = 0 |
| V3 matter Kähler metric Z with weights in [0,1] | no matter-vev point at all | at Y = 0 it cannot remove W = 0 (identity above) | homotopy from V1 solutions: they survive only to weights of about 0.2–0.3 of the target. Supplementary, **added after the V3 result**: weights scaled by 0.1 give points at x = +1 and generic positions (339 solutions), none at x = −1 |
| V4 D-terms with FI ξ ≠ 0 | no matter-vev point | if W ≠ 0 all \|Qᵢ\| are equal, so D = 0 forces ξ = 0 [P] | homotopy dies at the first step in 6 of 6 |
| V5 complex c | as V1 | — | 60 samples |
| C3 single image (no image sum) | V1 and V2 give **only** y/L = 0; none at ½ | — | 60 samples each |

So **the image sum is what puts points at x = −1**, and only with the shift-symmetric flux relation.

**Tuning count.** For every pinned family (V1, V2 and V5, 6 to 7 points each) the flux-space codimension of "a matter-vev SUSY point at y/L = ½" is **1**. That is one real condition on the 6 fluxes. The relation N_D = −kN₀ is one such hypersurface, the one where the symmetry guarantees it. Others exist (the V1 points have N_D ≠ −kN₀).
- Under the registered definitions this is **X_MINUS1_ONLY_WITH_TUNING**, with **NOT_SELECTED_OVER_x=+1**: at the same fluxes there are also points at x = +1, and in V2 also at generic positions.
- Whether integer flux quantisation can realise N_D = −kN₀ was not examined [U].

## Predictions: what held and what did not
- **P1 held** (both reasons; θ-route codimension 5, with complex c).
- **P2 held** (Z and ξ do not restore it; D-terms kill it).
- **P3 held in part:** V2 does bring y/L = ½ back and x = +1 appears with it, but generic positions also occur (42 of 539).
- **P4 was wrong** in the sense that no T₁ solution exists for Im T₁ > 0.3.

## Disclosed (all after seeing results; none moved a registered threshold except where stated)
- **Position bug:** my first run used Im Q₁ instead of Im Φ for the position. I found it when a solution printed Φ ≈ 0 with position 0.34. Every position and the y/L pin were fixed and everything re-run. The earlier runs are not used.
- **Runaway filter:** the first runs included asymptotic solutions with Im T ~ 10¹². I added a volume bound (Im Tᵢ, Im T₀ < 100) to the domain.
- **Rank tolerance:** a relative 10⁻⁶ cut mis-ranked one ill-conditioned point as codimension 0. The singular values show a clean gap (0.14 → 10⁻¹⁰), so I switched to an absolute 10⁻⁷ cut. All codimensions are then 1 (or 5 for the θ route).
- **Wrong premise in way 1:** I first tested F_Φ alone on the locus Φ = T₁/2. It does not vanish (4.4) because the symmetry also moves T₀. The correct odd combination is F_Φ + kF_{T₀}. Both numbers are recorded.
- **Dynamic-T cutoff:** the first run's "solutions" sat at Im T₁ ≈ 0.05 (the cutoff). I raised it to 0.3.
- **C2 failed as registered** (above). V3's supplementary small-weight run was not pre-registered.
- **Normalisations:** illustrative fluxes, unit-prefactor image sum (CIM-type, not re-read), k = ¼, L = 1.

## Open doors after doc 160
1. Whether flux quantisation allows N_D = −kN₀ and what physically selects x = −1 over x = +1 (nothing found here).
2. The microscopic matter Kähler metric (a derived Z), and whether the Z-weights that remove the solutions are physical.
3. The origin and stability of the generic-position solutions (not analysed).
4. A better planted-solution control that handles flat directions and the W = 0 branch.
5. Everything left open after docs 126–159. The doc 125 fourth point stays **parked, not closed**.

Negatives here mean **not found within this supergravity toy and these variants**, not "impossible".
