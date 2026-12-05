# Doc 143 — Low-resolution U(2)-invariant (cohomogeneity-3) trial continuation of the rate-1 squashing mode

**Originator: Shawn Dykes.** Pre-registered criteria: `experiments/doc143/criteria143.json` (commit 85f3bc5, pushed before any code, scratch included).
Code: `experiments/doc143/` — `basis143.py` (U(2)-invariant Sp(2)-harmonic basis), `flow143.py` (Hitchin flow, Hitchin-dual Taylor arithmetic), `run143.py` (series, controls, shooting), `prod143.py` (must-fail controls), `analyze143.py` (cross-run comparisons), `make_results143.py` → `results143.json`; drivers in `experiments/doc143/drivers/`; raw run log `log143.txt`. Tests: `tests/test_doc143.py` (3, light). Free, local CPU (shared box), about 2 h wall.

**A low-resolution trial is evidence only, not proof, whatever it shows.**

## Question
Start on the Atiyah–Witten cone C(CP³), leave it along the rate-1 squashing mode (irrep (2,0), U(2)-invariant, swap-even; docs 137b–137d, 142), using the formal series as inner data, and continue outward toward a torsion-free G₂ structure inside the U(2)-invariant (cohomogeneity-3) class. Does it settle (AC), look ALC, or go singular?

## Verdict
**Pre-registered label: UNDETERMINED** (a control fails: the Bryant–Salamon control at Casimir ≤ 110 with the Radau integrator, plus a literal miss of the non-(0,0) leakage threshold at both levels). **Independently, RESOLUTION_LIMITED**: the two angular levels disagree by far more than 5% at the end of the runs. No classification (SETTLES_AC, ALC_CANDIDATE, SINGULAR) is reached.

- **Trusted window, t ≲ 0.5** (scale-free units, mode amplitude 1 in the Schur L² norm): the two levels agree to ≤ 1%, the compatibility drift is < 1e-3 at C ≤ 110, and the integrators agree to ≤ 7e-5. Inside that window the numerical solution **equals the order-7 formal series** to < 5e-4 (C ≤ 110). So the trial adds no reliable information beyond the series. Within this window none of the end-state conditions is met: Hitchin λ ≈ −3.97, Lefschetz condition number ≤ 2.4, circle scaled-length log-slope ≈ 0 (−0.075 for a1 = +1, +0.002 for a1 = −1). The solution moves steadily away from the cone (distance ≈ 5.5 t) for both signs.
- **Beyond t ≈ 0.6** the runs leave the trusted regime. The compatibility constraint (ω∧a = 0 and normalisation) drifts by 1e-3 to 0.25 because of aliasing. The independent 7-d check C3 tracks that drift (C3 ≈ 0.5 × compat). Each run then stops with a step-size failure while ω degenerates (Lefschetz condition 1e6–1e10, metric no longer positive). Those end points are **not** reliable G₂ data:

| End radius t_end (scale-free) | a1 = +1, δ0 = 0.02 | a1 = +1, δ0 = 0.04 | a1 = −1, δ0 = 0.02 | a1 = −1, δ0 = 0.04 |
|---|---|---|---|---|
| C ≤ 60, Ns 240, DOP853 | 2.727 | 2.735 | 2.041 | 2.043 |
| C ≤ 60, Ns 240, Radau | 2.734 | — | 2.049 | — |
| C ≤ 60, Ns 480, DOP853 | 2.728 | — | 1.973 | — |
| C ≤ 110, Ns 400, DOP853 | 1.175 | 1.176 | 1.296 | 1.294 |
| C ≤ 110, Ns 400, Radau | 1.169 | — | — | — |

  The inner radius barely matters (≤ 0.15%), and the integrators agree to 0.2–0.5%. But **the angular levels differ by 132% (a1 = +1) and 57% (a1 = −1)**, and the stopping radius *moves inward* with resolution. That is the signature of an under-resolved breakdown, not a converged singularity.
- **Plain words:** at the resolution a free CPU run allows, the computation is trustworthy only as far as the formal series already reaches. Past that, it breaks down in a way that depends on resolution. Settling, an ALC end and a genuine finite-radius singularity were all **not found within this framework**. That is neither a positive nor a negative result for the shape; it measures how far the cheap method gets.

## Checks against the pre-registered criteria (each two ways where required)
| Item | Registered | Result | Status |
|---|---|---|---|
| K0 linear spectrum | rates 1 (2,0), 2.1789 (2,2), 2.6235 (2,0), 3 (2,2) to 1e-6 | On the closed subspace: **1** (2,0), **2.178908** (2,2), **4** (4,0); at C ≤ 110 also 4.761356 (4,2)×3, 6.310708 (4,4), 6.904326 (6,0). **2.6235 and 3 are absent.** Two ways: Hitchin-gauge DF spectrum; doc 137c `first_order_checks` on doc 137b's modes: dΘ′ relative error 4.99 and 12.97, π₁ = 5.67, π₇ = 3.10, i.e. closed and coclosed but **not torsion-free**. Rate-1 constraint residual < 1e-13. | Literal miss, explained: correction to doc 137b (below) |
| K1 series | solvable through 3rd order, residual < 1e-8 | Solvable through **7th** order at both levels, residual ≤ 2.4e-14 (3rd-order defect scales as δ⁴, ratio 16.0). An order-4 resonance in (4,0) needs a δ⁴ log δ term (Schur norm 0.0630 / 0.0608 / 0.0591 at C60 Ns240 / C60 Ns480 / C110). The order-2 coefficient is identical at all three (1.648534), a sample-independence check. | Pass (with log term disclosed) |
| C1 Bryant–Salamon | A, B error < 1e-8 with DOP853 1e-11 and Radau 1e-10; non-(0,0) < 1e-10 | C ≤ 60: A,B 8.6e-11 (DOP853) / 2.9e-10 (Radau); leakage 1.3e-10 / 1.6e-8. C ≤ 110: A,B 3.6e-9 (DOP853) / **2.8e-4 (Radau)**; leakage 2.2e-7 / **0.017**. | **Fails** at C ≤ 110 (Radau); leakage misses literally at both levels |
| C2 must-fail | (a) non-closed perturbation detected, residual > 1e-4; (b) wrong sign fails BS by > 1e-2 | (a) unscaled closure residual stays 4.6e-3 (C60) / 6.2e-3 (C110), detected; (b) BS error 1.0, the solver fails, detected (both levels) | Pass |
| C3 independent 7-d check | < 1e-8 at ≥ 3 radii | Cone and BS: ≤ 8e-15. Along runs: < 1e-8 only for t ≤ 0.05 (C ≤ 110); then C3 ≈ 0.5 × compatibility drift, e.g. 1.2e-4 at t = 0.49, 0.11 at the end. At C ≤ 60 it is about 250× larger at t = 0.05 (aliasing). | Literal miss beyond t ≈ 0.05; diagnosed |
| Radial convergence | DOP853 vs Radau < 1e-4 | t ≤ 0.5: ≤ 8e-10 (C60), ≤ 6.6e-5 (C110). End radius: 0.2–0.5% | Pass in window; fails at end points |
| Angular convergence | two highest levels agree to < 5% | t ≤ 0.5: ≤ 0.55% (+1), ≤ 1.03% (−1); > 5% from t ≈ 0.8; end radii 132% / 57% apart | **Fails → RESOLUTION_LIMITED** |
| Inner radius | δ0 ∈ {0.02, 0.04} | ≤ 6.7e-4 for t ≤ 0.5; end radii within 0.15% | Pass |
| Samples | doubled Ns changes numbers < 1e-3 | C ≤ 60, a1 = +1: 3.3e-4 (t ≤ 0.5), end 1e-4. a1 = −1: 7.1e-3 (t ≤ 0.5), end 3.3% | Fails for a1 = −1 |
| C ≤ 170 | if within budget | Basis construction reached irrep (6,4) (810-dimensional; 2156 s cumulative), but the build process ended without writing its basis (no error in its log; cause not established). A rebuild alone exceeds the 10-minute chunk. Spectrum, series and shots not run: see Limits | Not run (stated limit) |

## Correction to doc 137b (disclosed)
Doc 137b's U(2)-invariant swap-even rate-2.6235 (2,0) mode and rate-3 (2,2) mode are closed and coclosed **but not torsion-free** (checked two ways, see K0). The genuine growing rates on the closed subspace are the ones listed in K0. Docs 137c–137d's verdict (rate-1 mode unobstructed through third order) stands. This doc extends it through 7th order in Hitchin gauge, with one δ⁴ log δ term in (4,0). The log term is an indication only, from a least-squares projection with about 4% aliasing across sample counts. It is relevant to doc 137e (a log term is not an obstruction).

## Translation and assumptions
- **Equations.** The torsion-free condition is dφ = 0 = dΘ(φ), written as Hitchin flow in the Gaussian-normal gauge: φ = α + dt∧β and ψ = Θ(φ) = ½β² + dt∧α̂. Variables are scaled as a = α/t³ and s = σ/t⁴, with τ = log t (the σ-form: da/dτ = dω(s) − 3a, ds/dτ = dâ(a) − 4s, where ½ω² = s is solved by Newton's method). Closedness is exact. Compatibility (ω∧a = 0, normalisation) is preserved by the continuum flow but not by the discretisation, so it is monitored. [A] gauge choice.
- **Symmetry.** U(2)-invariance and swap-evenness are imposed: equal brane charges, as in docs 137b and 142. [A]
- **Discretisation.** Sp(2)-harmonic Galerkin on CP³, truncated at Casimir C. Pointwise nonlinear maps are least-squares projected from Ns random samples (aliasing). [AN]
- **Inner data.** A log-aware formal series through order 7. Free coefficients of the other genuine modes are set to zero, and resonant kernel components are zero (min-norm). [A]
- **Units.** t is scale-free: the mode amplitude is fixed to 1 in the sample-independent Schur L² norm, so t = 1 is where the linear perturbation is O(1). Changing a1's magnitude only rescales t.
- **Ill-posedness.** Marching outward in t is a Cauchy problem for an elliptic system. Every truncation error grows like t^λmax, with λmax = 4 at C ≤ 60 and 6.90 at C ≤ 110. This is why the BS control degrades with resolution and the integrator tolerance, and why higher resolution does not simply help a marching method.
- **Wording.** Negatives are "not found within this framework"; nothing here is ruled out.

## Disclosures (bugs and choices)
1. **Normalisation bug (fixed).** The first runs normalised the mode by its coefficient norm, which depends on the sample count. It was replaced with the Schur L² norm, and every run was redone in the new units. Superseded numbers (e.g. "t ≈ 5.5–8" and "λ event at t ≈ 0.48/0.50", from third-order data) appear in the progress file and are not used.
2. **Third-order inner data were inadequate** at C ≤ 110: growing modes at rates 4.76–6.90 > 4 are excited spuriously. This was upgraded to order 7, which changed the outcomes.
3. **b-form drift.** The first (α, β) formulation drifted off d(β²) = 0 through aliasing; the σ-form was adopted.
4. **Crashes fixed.** A singular Newton matrix now returns NaN, so the integrator rejects the step. An eigvalsh crash on a non-finite metric is now guarded. The reported end time comes from the dense solution, not the output grid.
5. **Process slip.** `pkill -f` matched my own shell and aborted one command (no data lost). I now kill by PID.
6. **Must-fail (a) measure.** The scaled closure residual decays like t⁻³ by construction, so the unscaled |dα|/|α(t0)| is used. This was a choice made after registration.
7. **Earlier progress-file values** for the order-4 log coefficient (0.131, 0.159) are raw coefficient norms, which are basis-dependent. The Schur norms above replace them.

## Limits
- Two angular levels only (C ≤ 60 and C ≤ 110). **C ≤ 170 was not feasible within the free budget and the 10-minute chunk rule.** Building its basis took about 45 min on the shared box (load about 25 on 8 cores), and that build ended without saving (cause not established), so a rebuild would not fit a 10-minute chunk. A single C ≤ 170 shot is projected at well over 10 minutes. Round-off amplification, about e^{λmax Δτ} with λmax higher than 6.9, would also make its runs less reliable than C ≤ 110 under the same marching method, as the C ≤ 110 Radau BS failure already shows.
- Only the zero choice of the free rate-2.18 coefficient was explored.
- Low resolution: evidence only, not proof.

## What a paid run would need (estimate, not requested)
- A boundary-value or relaxation solve of the cohomogeneity-3 problem (fixing the inner series at small t and an AC/ALC ansatz at large t), not radial marching. Alternatively, marching with spectral filtering and extended precision.
- Casimir ≥ 250–400, with sample counts set by dealiasing (e.g. 3/2-rule quadrature on CP³ rather than random least squares).
- Order of magnitude: tens of CPU-core-hours to a few hundred, i.e. about **$20–150** of rented compute, consistent with docs 137 and 142. It needs Shawn's approval; nothing was spent.

*Still: not constructed, not disproven.*
