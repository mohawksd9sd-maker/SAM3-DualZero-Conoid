# Doc 145 — The three-brane analogue: tip modes of the flag cone C(SU(3)/T²) and their order-by-order survival

**Originator: Shawn Dykes.** Pre-registered criteria: `experiments/doc145/criteria145.json` (commit 4246b91, pushed before any doc-145 code, scratch included).
Code: `experiments/doc145/` — `flag145.py` (nearly-Kähler flag manifold, SU(3) irreps, Hom_T two ways), `stageA145.py` (mode list, symmetries, completeness bound), `stageB145.py` (levels 2–4, way 2, level-2 third route), `assemble145.py` → `results145_stageA.json`, `log145_stageA.txt`, `results145_stageB.json`, `log145_stageB.txt`, `prep145.json`; drivers in `experiments/doc145/drivers/` (commit 1290e22). Free, local, at most 2 BLAS threads (about 20 min of compute). Tests: `tests/test_doc145.py` (5).

## Question
- Doc 136 left open door 2: "the cone on SU(3)/U(1)² and its finite-circle version, which is the three-cone case directly." Docs 137b–137e worked only on the two-brane case, the Atiyah–Witten cone C(CP³).
- Atiyah–Witten (hep-th/0107177, sec. 3.1, case II): on the G2 cone over the nearly-Kähler flag manifold F = SU(3)/T² (the Bryant–Salamon cone; its smoothing is Λ²₋CP²), the circle U(1) = diag(λ⁻², λ, λ) has quotient R⁶ with **three** D6-branes on three R³'s meeting at the origin at supersymmetric angles.
- **(Q1)** Which homogeneous torsion-free G2 deformation modes does C(F) have at rates in (−3, 4]? Which of them keep the symmetry of three equal-charge branes with a circle?
- **(Q2)** Does the lowest such mode survive order by order in the same local formal expansion as docs 137c–137e?

## Verdict: SURVIVES_ORDER_4 (as pre-registered: homogeneous through level 4, every check and control passes). Not significant on its own.
- **The mode that the three-brane symmetry allows** is at rate **λ₁ = (−7+√129)/2 = 2.178908**, in the SU(3) irrep (2,2), with μ = 32. It is the lowest genuine (not pure-gauge) positive-rate mode that is invariant under the circle's centraliser U(2) and even under all permutations of the three branes. Exactly one such direction exists.
- **It survives at orders 2, 3 and 4 with pure powers of r** (rates 4.358, 6.537, 8.716). There are no log terms, and every reached sector is homogeneous-solvable both ways.
  - The worst residuals are 1.8e-13, 1.5e-12 and 1.6e-10.
  - Way 1 and way 2 agree on the source to 4e-14, 3e-12 and 2e-10.
  - Random sources fail in every sector (minimum residual 0.10), so passing is not automatic.
- **The method catches a known obstruction.** The control is the rate-0 nearly-Kähler mode along the circle direction, which Foscolo proved is obstructed (arXiv 1601.04400, Thm 5.10; reproduced in doc 116). The same code finds it **not** solvable at level 2, in the (1,1) sector only, with relative residual 0.6547 (= √(3/7) to 1e-12), the same both ways and by the third route. So the method is not blind to obstructions.
- **Plain words.** The three-brane crossing has one symmetric way to start bending away from the exact cone, and within this local expansion it meets no obstruction through fourth order. That is the same kind of statement docs 137c–137e made for the two-brane crossing. It says nothing about whether the finite-circle (ALC) three-brane geometry exists.

## Stage A: the mode list (Q1)
Scan: all SU(3) irreps (k,l), k ≥ l (conjugates give the same rates), with function-Laplacian eigenvalue ≤ 100 (22 irreps). The list is **complete below rate 4.33** by the Weitzenböck bound μ ≥ Cas − 4√Cas (t = 4.000, min P₀ = 0; formula checked against the direct Laplacian to 7e-12). d² = 0 to 1e-13. The counts and gauge parts agree both ways everywhere.

| rate λ | irrep | genuine | pure gauge | U(2)-invariant? | brane symmetry of the U(2)-invariant part |
|---|---|---|---|---|---|
| −0.228 | (1,1) | 0 | 2 | yes | — (gauge) |
| 0 | (0,0) | 0 | 1 | yes | the dilation r∂ᵣ (scaling) |
| 0 | (1,1) | 1 | 0 | yes | **S₃-even**: the 8 nearly-Kähler deformations (obstructed, Foscolo) |
| 0.772 | (1,1) | 0 | 2 | yes | — (gauge) |
| 1 | (1,1) | 1 | 0 | yes | Z₃-even, **odd** under the brane swap τ |
| 1, 1.292, 2 | (3,0) | 0 | 1, 2, 1 | no | — |
| 1.685, 2, 2.685 | (2,2) | 0 | 3 each | yes | — (gauge) |
| 1.772 | (1,1) | 2 | 0 | yes | 2-dimensional standard rep of S₃ (no even vector) |
| **2.179** | **(2,2)** | **3** | 0 | yes | **one S₃-even direction: the main mode** |
| 2.292, 3 | (3,0) | 2, 1 | 0 | no | — |
| 2.865, 3.211, 3.865 | (4,1) | 0 | 2, 4, 2 | no | — |
| 3 | (2,2) | 3 | 0 | yes | Z₃-even, τ-odd |
| 3.446 | (4,1) | 3 | 0 | no | — |
| 3.639, 4 | (3,3) | 0 | 4, 5 | yes | — (gauge) |
| 3.685 | (2,2) | 3 | 0 | yes | one S₃-even direction |

- **Symmetries used (doc 115 table, rechecked).**
  - The right 3-cycle R_c preserves φ_C and commutes with the circle.
  - τ = R_s∘σ (a Weyl transposition composed with complex conjugation) preserves φ_C and **inverts** the circle (σ(GEN) = −GEN). It is the three-brane analogue of doc 137b's swap w.
  - R_c and τ generate an S₃ that permutes the three fixed S²'s, i.e. the three branes. All signs on φ_C hold to 3e-15.
- **The lowest U(2)-invariant positive-rate genuine mode is rate 1 in (1,1).** It is Z₃-even but τ-odd, so it is allowed only if the configuration is not swap-symmetric (unequal charges). This mirrors the two-brane case, where the (1,1) modes at rates 1 and 1.772 were w-odd.
- **Predictions registered in advance.**
  - P1 (function Laplacian = (4/3)(k²+kl+l²+3k+3l)): passes on all 8 irreps that have functions.
  - P2 (no genuine mode in (−3, 0)): passes.
  - P3 (rate 0 = the scaling plus one su(3)): passes. The scaling is counted as gauge, because it is L_{r∂ᵣ}φ_C = 3φ_C; doc 137b counted it the same way.
  - P5 (U(2) invariants only in (k,k), one each): passes.
  - **P4 failed: the prediction was wrong.** P4 copied doc 115's statement that rate 1.772 in (1,1) is pure gauge. Both ways here find it **genuine** (2 copies). The pure-gauge (1,1) modes sit at rate **0.772** (μ = 18). These are the gradients of the harmonic functions r^{1.772} that doc 115 cites. So doc 115's sentence used the function's rate (1.772) where the 3-form's rate is one lower (0.772). This does not affect doc 115's conclusions, which concern the window (−3, 0]. Doc 115 is not edited; the correction is recorded here and on the status page.

## Stage B: order by order (Q2)
Main mode η₁: closed to 1.1e-14, d(Θ′η₁) = 0 to 2.2e-14, real up to a global phase to 2e-14. Its S₃ evenness is fitted to 2e-14.

| level | rate | way 1 worst residual | way 2 (QR) | source way 1 vs way 2 | contour N vs 2N | sectors reached | random sources (min) |
|---|---|---|---|---|---|---|---|
| 2 | 4.358 | 1.8e-13 | all solvable | 4.1e-14 | 7.7e-15 | (0,0)…(4,4) | 0.22 |
| 3 | 6.537 | 1.5e-12 | all solvable | 3.5e-12 | 2.4e-14 | (0,0)…(6,6) | 0.14 |
| 4 | 8.716 | 1.6e-10 | all solvable | 2.0e-10 | 1.0e-13 | (0,0)…(8,8) | 0.21 |

- **Level-2 third route (no sampling).** The exact Hessian is contracted with η₁⊗η₁ and V⊗V is split by Casimir, solving inside the irreducible copy that carries the invariant vector. The source norms match way 1 to ≤ 1.5e-14 after the 1/|u| normalisation, the solvability verdicts agree in every sector, and 100% of v⊗v is covered.
- **Controls.**
  - K1: random sources fail (minimum 0.10).
  - K2: the S₃-even pure-gauge mode at rate 1.685 in (2,2) is solvable at levels 2–4 (worst 2.6e-11; way 2 passes).
  - K3: the Foscolo obstruction is reproduced (above). Its (1,1) sector is solved by an r⁰ log r term, i.e. it would need a non-conical correction.
  - K4: the exact scaling is solvable at levels 2–4.
- **Fit quality.** The relative fit residual is ≤ 1.5e-13 for every sampled source (60 points in way 1, an independent 70 in way 2). The fit condition number is at most 8.9e3 (level 4).

## Disclosures and audit against the pre-registered criteria (commit 4246b91)
1. **A rule that was not pre-registered: "the source is already closed".** In the trivial sector (0,0), d of the projected source vanishes up to round-off. With a zero right-hand side, the relative residual tests measure only noise.
   - I added the rule after the first level-2 control runs (absolute threshold 1e-11·max(1,|s|)). Those first control runs printed "fails" in (0,0); the lines are kept in `/workspace/sam3-3cone-progress.txt`.
   - The absolute threshold proved too tight once the sources grew. At level 4 the (0,0) noise was 1.2e-9 against coefficients of 17, and run 1 flagged it as unsolvable.
   - I stopped run 1 (files kept in the work folder; summary in `results145_stageB.json` → `run1_disclosure`). I replaced the rule with a relative one, |D₄s| ≤ 1e-9·‖D₄‖·|s|, using the pre-registered two-way accuracy, and **reran everything from level 2** (run 2).
   - **The separation is ten orders of magnitude.** In (0,0), |D₄s|/(‖D₄‖|s|) ≤ 5e-12 at every level, both ways. In every other sector it is ≥ 0.066.
   - Why (0,0) is exactly closed was not proved here; it is observed to round-off, two ways.
2. **Way-2 contour settings were changed twice; neither was pre-registered.**
   - (a) Run 1 used radius ρ = 0.25/max|η_k|. At level 3 way 2 then "failed" only through the (0,0) issue. At level 4 it lost precision: the source agreed only to 3.2e-7, because roundoff is amplified as 1/ρ⁴.
   - (b) Run 2 chooses ρ by Σρᵏ max|η_k| = 0.3. With N = 32 against 64 points, the level-2 aliasing estimate was 1.6e-10, just above the 1e-10 rule.
   - (c) The final runs use N = 64 against 128, and every way-2 check passes (aliasing ≤ 2.7e-12). All first-pass numbers are recorded in the progress file.
3. **Prediction P4 failed** (see Stage A). It was a prediction copied from doc 115, and the correction is to doc 115's wording, not to its conclusions.
4. **Way 2 is not fully independent.**
   - It uses a different sample set (seed 2, 70 points), a separately coded Hitchin map (B from wedge products, an explicit metric and Hodge star), Cauchy contour coefficients instead of power-series algebra, and a QR range test instead of SVD.
   - It reuses η₁…η_{n−1} from way 1 and the same cone operator matrices.
   - The level-2 third route uses no sampling and no fit.
5. **Selection was done by the pre-registered rule.** Stage A ran before Stage B, and the rule picked (2,2) at 2.1789 with exactly one S₃-even direction, so no basis choice was needed.
6. **Kernel choice.** Free kernel components are minimum-norm, as in docs 137c–137e.
7. **Level 5 was not run.** It needs the irrep (10,10) (dimension 1331), built from a 4356-dimensional product space. That takes about 3 GB or more of memory, and only about 3 GB was free on the shared box while other jobs were running. It is free compute and can run when the box is quieter. The criteria made level 5 optional ("if practical").
8. **Hom_T was computed two ways** (weight matching and the Kronecker null space), and they agree to 1e-15.

## Comparison with the two-brane case (docs 137b–137e)
| | two branes, C(CP³) | three branes, C(SU(3)/T²) |
|---|---|---|
| circle | Sp(1) U(1), centraliser U(2) | diag(λ⁻², λ, λ), centraliser U(2) |
| brane permutation | w (swap, inverts the circle) | S₃ = ⟨R_c, τ⟩ (τ inverts the circle) |
| lowest swap-odd U(2) mode | rate 1 in (1,1) | rate 1 in (1,1) (Z₃-even, τ-odd) |
| main (symmetric) mode | rate 1 in (2,0) | rate 2.1789 in (2,2) |
| survives | through level 4, with r⁴ log r at the rate-4 resonance (137e) | through level 4, pure powers (no resonance hit) |

- The value 2.1789 also occurs on CP³, in (2,2) there. Both irreps have function-Laplacian eigenvalue 32, which gives the same μ. That is a coincidence of Casimir values, not a link between the two problems.

## Three-zero readout (our own test)
- The S₃ that permutes the three branes is what selects the mode: the cyclic part R_c together with the circle-inverting swap τ. That is a structural role for the three-fold symmetry. No special cross-ratio or scale appears, so **no fourth point is found within this framework**. The doc 125 fourth point stays parked, not closed.

## Translation and assumptions
**(1) Mapping, checked two ways.**
- Atiyah–Witten's circle diag(λ⁻², λ, λ) ↔ GEN = diag(−2i, i, i), with centraliser U(2) (null space of the four generators).
- The three branes ↔ the three U(1)-fixed S²'s (which slot holds e₁) ↔ permuted by the right Weyl action. The S₃ action was checked on sampled sections, with the sign on φ_C fixed by doc 115's table and rechecked to 3e-15.
- The nearly-Kähler flag ↔ the 3-symmetric normal metric g = −B/12: |ReΩ|² = 4 and dImΩ = 2ω² to 4e-15 (doc 137b sign convention); the function Laplacian equals the Casimir.

**(2) Assumptions this framework adds:**
- [D] Karigiannis–Lotay homogeneous deformation theory (Lemma 4.38, Prop 6.1).
- [D] Torsion-free G2 ⇔ dφ = 0 = dΘ(φ), with Θ extended holomorphically.
- [A] A local formal expansion at the tip only, with only the main mode switched on.
- [A] U(2)-invariance and S₃-evenness (equal charges).
- [A] Minimum-norm kernel choices.
- [AN] Sampled sections with least-squares projection.
- [AN] The (0,0) "already closed" rule (disclosure 1).

**(3) What depends on what:**
- The mode list needs only [D] and the numerics (two ways).
- "Main mode = 2.1789" also needs [A]-symmetry.
- "Survives through order 4" needs all of the above. It says nothing about convergence of the series, level 5 and beyond, several modes switched on together, or a global solution.

## The finite-circle (ALC) version
- **Not run.** It is a cohomogeneity-≥3 PDE problem, like E1 for two branes (docs 137 and 142). Doc 137's cost estimate ($20–150 per attempt on rented compute) is the best available guide. **Any paid run needs Shawn's approval first.**
- A free low-resolution trial in the style of doc 143 is possible, but doc 143 showed that such trials are resolution-limited.

## Open doors
1. Level 5 and beyond for the flag-cone main mode (free; needs about 3 GB of free memory).
2. The other modes: the τ-odd rate-1 (1,1) mode (unequal charges), the second S₃-even (2,2) mode at 3.685, and the Z₃-only modes. Also several modes switched on together.
3. The finite-circle three-brane (ALC) solve: paid, only with Shawn's approval. A free low-resolution trial first, if wanted.
4. Why the (0,0) source is exactly closed (a proof would remove disclosure 1).
5. The doc 125 fourth point stays **parked, not closed**.

Negatives here would mean **not found within the local formal-expansion framework at the flag-cone tip**. Nothing in this doc is a negative: within that framework, the expansion continues through fourth order.

*Still: not constructed, not disproven.*
