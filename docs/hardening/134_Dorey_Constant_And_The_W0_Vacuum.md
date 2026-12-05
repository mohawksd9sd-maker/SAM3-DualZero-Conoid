# Doc 134 — Fixing Dorey's additive constant in the compact model: is there a W = 0 vacuum once the volumes are dynamical?

**Originator: Shawn Dykes.** Pre-registered criteria: `experiments/doc134/criteria134.json` (commit d78a86d, pushed before any code).
Script: `experiments/doc134/constant134.py` → `results134.json`, `log134.txt` (commit 5001400; free, about 8 min). Tests: `tests/test_doc134.py` (4).

## Question
- Doc 133 left one way out of the runaway: an all-three-masses (N=1*) vacuum with W_eff = 0.
- W_eff = m₁m₂m₃(e_k(τ) + C(τ)), and Dorey's additive function C(τ) was left unfixed.
- Can C be fixed in the compact T⁷/S3 model, and does a supersymmetric W = 0 vacuum then exist at finite volumes?

## Verdict: W0_VACUUM_EXCLUDED_IN_FRAMEWORK (as predicted). Not significant as new physics.
- **C is fixed to zero.**
  - The gauge coupling is τ = T0, the complexified volume of the fixed T³ (doc 133). The 4d S-duality is then the SL(2,Z) acting on T0.
  - [A] That SL(2,Z) is assumed to be a symmetry of the compact model (it is the U-duality of M-theory on the fixed T³; Hull–Townsend hep-th/9410167, verified, for U-duality in general).
  - Given that symmetry, W must have modular weight 2, and Dorey's argument (sec. 3, verified) forces C = 0.
- **With C = 0, W = 0 happens only at isolated couplings.** A vacuum's W vanishes only where its e_k(τ) = 0. Those points are exactly the j = 1728 points, the SL(2,Z) images of τ = i:
  - the dyonic vacuum at τ = i;
  - the monopole vacuum at τ = ±1 + i;
  - the Higgs vacuum at τ = (±1 + i)/2.
- **None of those points is a supersymmetric vacuum.**
  - Every zero is simple. There, ∂W/∂T0 is the gluino condensate times the masses, and it is nonzero, so the F-term of T0 does not vanish.
  - The F-terms of the other volumes already force W = 0 (doc 133).
  - So no supersymmetric W = 0 vacuum exists at finite volumes within this framework. The N=1* vacua run away, and the masses flow back to zero (the doc 132 situation, where a = 0 holds).

## Results (each checked two ways)
| Test | Result | Way 1 | Way 2 |
|---|---|---|---|
| C1 C fixed | C = 0 | no weight-2 holomorphic modular form (dim M₂ = 0); E2 fails modularity by exactly 6τ/(πi) (residual 4e-31), while E4 is modular (1e-30) | vacuum sum: the e_k are permuted by S and T with weight 2 (error 0) and sum to 0 (2e-32), so 3m₁m₂m₃C would itself be a weight-2 form, which is impossible |
| C2 zeros of W | 7 roots in the search window, all with j = 1728 and E6 = 0 (≤ 9e-30), all simple (\|e′\| = 0.254 or 1.016) | numeric root search | j-invariant and E6 test |
| C3 supersymmetry with dynamical volumes | 0 supersymmetric points (3 vacua × 2 normalisations h = 1 and h = η⁻¹², 6 starts each) | analytic: at τ = i, W = 0 but \|∂W/∂T0\| ∝ 0.254 ≠ 0; F_T0 = 0.028 (h = 1) and 0.65 (h = η⁻¹²) at a sample point | numeric supergravity F-term search with K = −4 log Im T0 − Σ log Im T_i |
| C4 exploratory: bulk fluxes added | 0 supersymmetric points with Im T > 1 in 4 random integer-flux trials (8 starts each) | numeric search | (no hits to re-verify) |
| C5 three-zero record | the Higgs vacuum (x = −1 on Dorey's torus) has W = 0 at τ = (±1 + i)/2, a strong coupling of g² = 8π, but ∂W/∂T0 ≠ 0 there; the τ = i zero sits at the S-fixed dyonic point x = −e^{−π} | theta constants | direct Weierstrass ℘ (agree to 7e-32) |

**Disclosure.** The numeric searches (C3, C4) are small: 6–8 starts per case. The decisive argument is the analytic one: W = 0 plus a simple zero implies F_T0 ≠ 0. The numerics are the second way, not a proof of absence.

## Three-zero readout (our own test)
- Even Dorey's Higgs point x = −1 can have W = 0, but only at the strongly coupled τ = (±1 + i)/2, and it is not a supersymmetric vacuum there.
- **x = −1 is not selected as a vacuum within this framework,** on the brane circle (doc 133) or on Dorey's torus.

## Translation and assumptions
**(1) Mapping, checked two ways.**
- τ_YM = T0 (doc 133 N3: calibration and metric volume).
- 4d S-duality = SL(2,Z) on T0.
- W_eff = A·h(T0)·e_k(T0)/(T₁T₂T₃), with masses ∝ 1/T_i (doc 133).

**(2) Assumptions this framework adds that Shawn's idea does not require:**
- [A] SL(2,Z) on T0 is an exact symmetry of the compact T⁷/S3 model. **If it is not, C is not fixed**, and a tuned double zero of e_k + C remains possible (open door).
- [A] Unit normalisation τ = T0.
- [A] N=1 supergravity on the diagonal slice, with the doc 130 triangle masses.
- [A] Any supergravity normalisation factor h(T0) is holomorphic and nowhere zero. Two choices were tested; the zero structure doesn't depend on h.

**(3) What depends on what:**
- "C = 0" depends on the symmetry assumption.
- "No supersymmetric W = 0 vacuum" depends on C = 0 and on the zeros being simple (verified).

## Open doors
1. **The SL(2,Z) assumption:** if the compact model breaks S-duality on T0, C(τ) is free; a tuned double zero would then be needed.
2. Non-supersymmetric minima near the W = 0 points (supersymmetry broken by the gluino condensate): potential not mapped.
3. Bulk-flux AdS vacua with three masses: a wider search than the 4 exploratory trials.
4. Carried over: the polarised brane at small volume (deferred by Shawn); the tuned-coincidence slice (doc 135, next); a resolved, smooth G2 version; frameworks without N=1 supersymmetry; the richer three-zero structure. The doc 125 fourth point stays parked, not closed.

Negatives here mean **not found within the T⁷/S3 + N=1 supergravity framework with S-duality on T0 assumed**, not "impossible".
