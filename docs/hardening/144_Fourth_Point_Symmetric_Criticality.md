# Doc 144 — The fourth point re-opened: which brane positions can any symmetric potential pin?

**Originator: Shawn Dykes** (pt1541u: "The fourth point."). Pre-registered criteria: `experiments/doc144/criteria144.json` (commit 5f6d48b, pushed before any doc 144 code).
Scripts (commit 08b4019; free, local, about 2 minutes in total): `a1_normaliser144.py` → `a1_results144.json`; `a23_monodromy144.py` → `a23_results144.json`; `a4_drift144.py` → `a4_results144.json`, per-job record `a4_jobs.jsonl`; summary `log144.txt`. Tests: `tests/test_doc144.py` (7).

## Question
Every vacuum found in docs 129–138b puts our brane at x = +1 (a = 0, the mirror point). x = −1 (the half-period) was reached only with tuned flux, and then the position was flat (doc 131). Doc 138b's census had 2 of 34 vacua elsewhere. Before adding yet another potential, doc 144 asks a question that covers all of them at once: **which positions on the brane circle are forced to be critical points of every potential the model allows, by its exact symmetries** (Michel's principle of symmetric criticality)? Concretely:
- **A1.** Do fractional translations or other affine symmetries of the DGKT orientifold act on our brane's knob and create new symmetric points, such as y = L/3 or L/6 (x = e^{2πi/3} or e^{iπ/3})?
- **A2.** Is the half-period (x = −1) a symmetric point of the DGKT model for untuned flux, once the position is treated as a true circle variable? (Doc 129 C7 flagged this periodic completion as not computed.)
- **A3.** Method check: do symmetric deformations keep the vacuum at the symmetric point, and do symmetry-breaking ones move it?
- **A4.** Are the two off-mirror census vacua of doc 138b pinned (knob independent of the model's continuous constants) or do they drift?

## Why this framework (choice recorded in the criteria before any code)
| option | already done? | extra assumptions it adds | chance / cost |
|---|---|---|---|
| Full Kähler potential + tadpoles | yes, doc 128 (NOT_FOUND) | — | no new information |
| M-theory/G2 with the circle size dynamical (re-test doc 127's ½) | partly (doc 127 global SUSY; docs 130–131 with x₇ in the periods) | [A] a strip membrane instanton that doc 128 B4 found does not contribute; [A] the hidden mobile locus; [A] N=1 SUGRA with the Hitchin K; [A] illustrative constants | low / medium |
| Flux + non-perturbative terms in T⁷/S3 | largely (doc 131; doc 138; doc 138b census, 34 vacua) | [A] condensate sectors not derived; [A] racetrack constants | low / medium-high |
| Argument from the 137-series rate-1 tip mode | the 137 series has only the circle scale; no displacement enters | [A] identifying the mode amplitude with a and ε; [A] three-crossing matching = the paid global ALC solve | low / high |
| **F144: symmetric criticality** (chosen) | never done: fractional translations and the DGKT half-period monodromy were not checked | [A] the doc 128/129 open–closed Kähler form as the local form; [A] symmetries limited to affine lattice maps; [R] Michel/Palais symmetric criticality (a theorem) | low–moderate / minutes; one answer covers every potential with these symmetries |

## Verdict: NOT_FOUND_WITHIN_FRAMEWORK (as predicted). Not significant. The fourth point stays parked, not closed.
- **No new symmetric point.** The full affine normaliser acts on the knob only as t → ±t (mod the period), so its only fixed points on the circle are t = 0 and the half-period.
- **The half-period is not symmetric for untuned DGKT flux.** Taking our brane once around its circle changes the superpotential by ΔW ∝ p (the H-flux), and p ≠ 0 is forced by the tadpole. So x = −1 is a symmetric point only in the doc 131 tuned case, where the whole circle is flat.
- **Hence x = +1 is the only position that symmetry alone pins.** This explains, in one statement, why docs 129–138b all landed there.
- **The two off-mirror census vacua drift** when the model's constants change by 1%, so their positions are not pinned numbers.
- Any pinned value other than x = +1 would therefore need a mechanism that is not a symmetry, such as doc 127's degree ratio in a consistent model. None was found here.

## Results (each checked two ways)
| check | result | way 1 | way 2 |
|---|---|---|---|
| A1 normaliser | DGKT's T, Q, σ (hep-th/0505160 eqs. 1–4, read this session) generate a group of order **54**, which includes 3 pure translations by the Z3 point (p, p, p), p = (1+α)/3. Of 216 holomorphic, Ω-preserving linear parts × 46,656 translations × 6 torus permutations, **1,458** normalise it: index **27** (translations by Z3 points, times torus permutations). | exhaustive brute force in exact integer arithmetic (translations ×6, mod 6) | factorised torus-by-torus solve, confirmed by floating-point action on random points: same 1,458 |
| A1 knob action | every survivor acts as **t₁ → ±t_j + 0** (j = 1, 2, 3; 486 each). There is no fractional shift and no reflection about a new point, so `new_symmetric_point = false`. A Z3-point translation moves the brane by Re p = ½, a full transverse period. | exact reduction h = γ⁻¹g to a direction-preserving map | sample points on D(t), apply g, recover t′ for every γ: identical sets |
| A1 completeness | translations outside (1/6)Λ cannot normalise: the T condition (det(1 − α²) = 3) puts c in (1/3)Λ up to Γ | argument | the brute force over (1/6)Λ finds nothing outside (1/3)Λ + Γ |
| A2 monodromy | keeping K invariant under Φ → Φ + Lt₁ forces N → N + k(2ΦL + t₁L²) (unique up to a real constant). Then **ΔW_DGKT = −2pk(2ΦL + t₁L²) ≠ 0 unless p = 0**. Same for the half-period mirror Φ → −Φ + Lt₁. M-theory: ΔW ∝ (N₀ + 4N_D), zero exactly at the doc 131 tuning N_D = −kN₀ (control passes) and nonzero otherwise (control fails as it should). | sympy | positivity: a positive brane metric K_{ΦΦ̄} on the circle forces ∫K_uu > 0, so no periodic K exists (doc 129 K: 0.23845 numeric vs 0.23851 analytic); all 200 random periodic candidates have a negative metric somewhere |
| A2 numeric | the doc 129 reduced potential V*(u) has nonzero slope at the half period in both normalisations: dV/du / \|V\| = −0.036, −0.018 (SUSY branch) and +0.158, +0.089 (non-SUSY branch) | continuation in u | analytic ΔW above |
| A3 method check | 10 random σ-even deformations (W += a₂Φ² + a₄Φ⁴, K quartic): 40/40 SUSY solutions at \|Φ\| ≤ 3e-17. Odd deformation: F_Φ(0) = 0.3 ≠ 0 | numeric SUSY solves | analytic F_Φ(0) = 0 for any even W (exactly 0.0) |
| A4 drift | off-mirror vacuum 1 (FE_uplift_gluino): \|Δκ\| from 9.2e-6 to 1.4e-3; vacuum 2 (FD_xi_gluino): 9.7e-4 to 4.7e-3 (κ = Φ/T₁; constants varied by ±1%; 12/12 re-converged). Both **DRIFTS**. Control: 3 automatic vacua keep \|Φ\| ≤ 1.2e-10 (20/20). | re-solve from the old vacuum | linear response −H⁻¹∂_λ∇V: agrees to ≤ 1.2% of each drift |

## Disclosures (plain)
- **The order of Γ.** Before the run, an internal code check expected DGKT's group to have order 18. The stated generators actually give 54, because σQσ is Q⁻¹ times a translation by the Z3 point. This expectation was not part of the criteria. It was corrected to 54 and is recorded. The extra translations move the knob by a full period, so the result does not change.
- **Two bugs fixed before the recorded run.** (i) The first knob comparison picked one gauge representative per survivor in each way, so the two ways disagreed only by the σ sign. It now compares full sets. (ii) The exact reduction first accepted only z → ±z, not z → ±z̄. Both were caught because the two ways disagreed.
- **The registered odd-deformation control was vacuous.** With complex a₁ the SUSY solver found no solutions in 10 of 10 sets. The reason is that W is purely imaginary at the vacuum, so F_Φ = a₁ + K_ΦW needs Im a₁ = 0. Literally the control passes ("all solutions have \|u\| > 1e-6"), but it shows nothing. A **supplementary check (not pre-registered)** with real a₁ moves the vacuum to \|u\| = 0.15–1.37 in 10 of 10 sets, as expected. A complex-a₁ gradient search did not converge and is reported only.
- A typo crash (scalar flux passed to the doc 129 model) was fixed before the recorded run.
- A sympy-less system Python was tried first; all recorded runs use the repo's virtual environment.

## Translation and assumptions
**(1) Mapping of Shawn's idea.** The fourth point is the knob x = e^{2πiy/L}, our brane's position on its transverse circle (docs 125, 130). "The math pins it" is translated as "every potential with the model's symmetries is critical there" (symmetric criticality) or "a vacuum there does not move when continuous constants change" (A4).

**(2) Assumptions this adds that Shawn's idea does not require:**
- [R] the DGKT orientifold (eqs. 1–4) and its flux structure; [D] the doc 129 and doc 130/131 four-dimensional models.
- [A] the doc 128/129 open–closed Kähler form X = n − k u²/v₁ as the local form (only its positivity is used in way 2 of A2).
- [A] symmetries are affine lattice maps that preserve Ω and the fluxes (equal e_a when tori are permuted). U-dualities, non-geometric maps and the T⁷/S3 twisted-sector normaliser were not included.
- [A] for A4, the doc 138 census models and constants.

**(3) What depends on what.** "No new symmetric point" depends only on the DGKT geometry and A1's search space, which is complete by the A1 argument. "x = −1 not symmetric" needs p ≠ 0 and K positivity. "Drifts" is about these two vacua only.

## Limits
- This shows what symmetry can pin. It does not rule out a pinning by a non-symmetric mechanism (a degree-ratio relation like doc 127's) in a model not tested here.
- It covers the DGKT IIA geometry and the doc 130/131 M-theory four-dimensional model. The geometric normaliser of T⁷/S3 acting on its resolution moduli was not computed.

## Open doors (kept open on purpose)
1. Non-symmetric pinning: a doc 127-type degree-ratio relation in a consistent model with justified instanton terms.
2. U-dualities and non-geometric symmetries, which could add fixed points beyond the affine ones.
3. The T⁷/S3 affine normaliser acting on the twisted (resolution) moduli.
4. Non-supersymmetric and higher-derivative corrections, and the global ALC solve (paid, only with approval).
5. The doc 125 fourth point stays **parked, not closed**.

Negatives here mean **not found within F144** (symmetric criticality over the affine normaliser of the DGKT orientifold, the brane-circle monodromy in the docs 129–131 models, and the doc 138b census vacua), not "impossible".
