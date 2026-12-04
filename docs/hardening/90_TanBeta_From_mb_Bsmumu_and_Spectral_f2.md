# 90. tan β from m_b with the full Δ_b; Bs→μμ settled; f₂ is fixed by Newton's constant (calculation note)

**Date:** 4 December 2026 (America/Chicago)
**Originator of the SAM-3 / Dual-Zero framework and of the questions:** Shawn Dykes.
**Status:** calculation note on top of docs 83 and 88–89. Not a paper.

**Results:**
1. tan β = 59–60 ± 2–3. The doc 88 Bs→μμ cut was an artefact; Bs→μμ excludes only the large-m0 edge.
2. The literal spectral-action soft terms are excluded once f₂ is fixed by gravity, so the doc 88 line does **not** become a point.

Not significant.

**Code:** `experiments/doc90/`:
- `db90.py`: the doc 83 chain at fixed M_S. It solves tan β from the spectral H_d condition and varies one threshold ingredient at a time. Output: `results_db90.json`, `log_db90.txt`.
- `ss_hd90.py`: imposes the same H_d condition inside SOFTSUSY 4.1.13, with couplings read at Q = Λ via SLHA MODSEL 12. It solves tan β, then computes m_A and Bs→μμ (micrOMEGAs `flav88`). Output: `results_sshd90.json`.
- `cmp90.py`: chain-vs-SOFTSUSY couplings at M_S and Λ. Output: `results_cmp90.json`.
- `hdscan90.py`: a 13×13 plane scan with tan β solved at every point. Output: `results_hdscan90.json`.
- `relic90.py`: micrOMEGAs relic density along the new bino–stau crossover. Output: `results_relic90.json`.
- `f2_90.py`: f₂ from the Einstein–Hilbert term of the same spectral action. Output: `results_f2_90.json`.
- `sum90.py`: the summary. Output: `results_sum90.json`.

**Tests:** `tests/test_doc90.py`.
Labels as in doc 88: [D] derived/computed here, [U] assumed, [C] chosen, [I] measured input, [R] cited.

## 1. How tan β is fixed in this model

**The H_d condition.** The spectral boundary gives one trace condition per Higgs doublet at Λ (docs 69–73, [D]):
- **H_u:** (3+n+8) y_t² = K, which gives the M_t prediction.
- **H_d:** (3+8) y_b² + y_τ² = K.

Here K = (2/3) I₂ g₂² = (20/3) g₂², with I = 6 + 4.

**How tan β follows.** Given m_b(m_b) = 4.183 ± 0.007 GeV and m_τ [I], y_b and y_τ at M_S depend on tan β through:

ŷ_b = y_b^SM (1+δ_ne)/(cos β (1+Δ_b)),  ŷ_τ = y_τ^SM/(cos β (1+Δ_τ))

So the H_d condition fixes tan β. This uses the resummed form, which is exact for the tan β-enhanced terms.

**The Δ_b contributions** (doc 72 code; non-degenerate m_Q, m_D, m_U; checked against BGSS F̃₉ in doc 70) [D]:
- gluino–sbottom: (2α_s/3π) M₃ μ tan β I(m_Q², m_D², M₃²);
- higgsino–stop: (y_t²/16π²) μ A_t tan β I(m_Q², m_U², μ²);
- wino–squark: −(3/2)(g²/16π²) M₂ μ tan β I(m_Q², M₂², μ²).

## 2. Result from the doc 83 chain (EFT, logs resummed) [D]

At the doc 83 solutions the chain reproduces tan β to better than 0.01.

| point | tan β | Δ_b | gluino | higgsino | wino | Δ_τ | tan β at Δ_b = 0 |
|---|---|---|---|---|---|---|---|
| (0.5, 0) | 60.49 | 0.106 | +0.248 | −0.075 | −0.067 | −0.059 | 56.22 |
| (0.75, −0.2) | 59.96 | 0.090 | +0.227 | −0.073 | −0.064 | — | 56.27 |
| (0.3, −0.6) | 61.93 | 0.139 | +0.328 | −0.110 | −0.078 | — | 56.37 |
| (0.8, −0.6) | 60.41 | 0.102 | +0.262 | −0.091 | −0.069 | — | 56.26 |
| (0, 0) | 61.22 | 0.123 | +0.278 | −0.083 | −0.072 | — | 56.28 |

**Uncertainty budget**, one ingredient at a time, for (0.5, 0):

| source | Δ tan β |
|---|---|
| gluino Δ_b ±15 % (two-loop SUSY-QCD) [C] | ±1.5 |
| Δ_τ ×0 … ×2 (the chain's Δ_τ is approximate) | +1.1 / −1.3 |
| m_b(m_b) ±0.007 | ±0.08 |
| α_s ±0.0009 (via SOFTSUSY; the chain's SMDR grid fixes α_s) | ±0.37 |

Resummation matters: not resumming would move tan β by +0.5 to +0.9.

## 3. The same condition imposed inside SOFTSUSY (full one-loop, exact sparticle masses) [D]

SOFTSUSY's own full one-loop m_b and m_τ corrections and two-loop MSSM running to Λ give:
- tan β(M_S) = 58.1–58.9 at the five benchmarks;
- 1.8–3.0 units below the chain;
- M_S matched to doc 83, and the H_d condition satisfied to better than 5×10⁻⁴.

`cmp90.py` locates the gap. At equal tan β, SOFTSUSY's y_b(M_S) is 2.8 % larger and its y_τ(M_S) is 6.1 % larger than the chain's. That is a threshold-scheme difference: fixed-order thresholds at M_Z in SOFTSUSY versus EFT matching at M_S with an approximate Δ_τ in the chain. We do not resolve it here, so it enters as a theory error: half the gap, added in quadrature.

**Combined (benchmark mean of chain and SOFTSUSY):**
- **tan β = 59.3 ± 2.3** at (0.5, 0);
- 59.1 ± 2.0 at (0.75, −0.2);
- 60.4 ± 2.8 at (0.3, −0.6);
- 59.5 ± 2.2 at (0.8, −0.6);
- 59.8 ± 2.6 at (0, 0).

## 4. Bs→μμ is settled: no cut except the large-m0 edge [D]

**Why doc 88 was wrong.** Doc 88 put the chain's tan β = 60.49 into SOFTSUSY. Its Yukawas at Λ then violate the H_d condition by +23 % (11y_b² + y_τ² − K = +0.72), which drives m_Hd² too low and m_A too light.

**The consistent procedure** imposes the spectral condition in the same code that computes m_A. The Yukawas at Λ are then pinned by K. A shift in Δ_b changes tan β, but it leaves y_b(Λ), y_τ(Λ), m_A and the tan³β/m_A² combination nearly fixed.
- Varying the gluino Δ_b by ±15 % moves Bs→μμ by less than 0.2 % ([D], test).
- What remains is controlled by the y_b/y_τ split (Δ_τ) and by M_t.

Bs→μμ is normalised as in doc 88 [C]. The limit is BR < 3.87×10⁻⁹ (LHCb Nov 2026 + 2σ).

| point | tan β(M_S) SOFTSUSY | m_A (TeV) [variants] | BR(Bs→μμ) ×10⁹ [variants] | verdict |
|---|---|---|---|---|
| (0.5, 0) | 58.17 | 3.56 [3.33, 3.79] | 3.58 [3.51, 3.65] | allowed |
| (0.75, −0.2) | 58.14 | 3.19 [2.87, 3.42] | 3.71 [3.61, 3.81] | allowed |
| (0.3, −0.6) | 58.90 | 3.86 [3.63, 3.87] | 3.70 [3.68, 3.79] | allowed (2 variants τ̃-tachyonic) |
| (0.8, −0.6) | 58.52 | 3.06 [2.80, 3.32] | 3.91 [3.76, 4.08] | marginal (straddles the limit) |
| (0, 0) | 58.32 | 3.95 [3.77, 4.16] | 3.55 [3.49, 3.61] | allowed |

**Plane scan with tan β solved at every point** (169 points, 133 valid):
- tan β(M_S) = 57.2–59.3 across the plane.
- Bs→μμ excludes 34 points, all at m0/M½ ≥ 0.7 and mostly at m0 ≥ 0.9.
- **Doc 88's conditional statement ("only m0 ≲ 0.45 survives") is withdrawn.**

**New spectral feature.** At the lower, consistent tan β the stau gets heavier. For m0/M½ ≳ 0.8 the bino becomes the LSP (47 of 133 points), with a stau–bino crossover strip near m0 ≈ 0.8. micrOMEGAs on that strip:
- Ω h² = 5.3 at Δm = 2 GeV;
- 9–17 for Δm = 55–150 GeV;
- 30–38 away from the strip.
- The stau-LSP side has Ω h² ≥ 1.15.

The doc 89 conclusion stands: no neutral LSP has the correct thermal relic density.

**Spectra at the H_d-consistent benchmarks (SOFTSUSY) [D]:**

| point | τ̃₁ | B̃ | gluino | t̃₁ | m_A | M_h (doc 88 calibrated) |
|---|---|---|---|---|---|---|
| (0.5, 0) | 2.68 [2.36–2.95] | 3.85 | 15.7 | 11.4 | 3.56 | 124.65 ± 1.0 |
| (0.75, −0.2) | 3.59 [3.21–3.91] | 3.82 | 15.6 | 11.6 | 3.19 | 124.90 ± 1.0 |
| (0.3, −0.6) | 0.84 [0.76–1.26] | 3.70 | 15.1 | 10.4 | 3.86 | 123.72 ± 1.0 |
| (0.8, −0.6) | 3.17 [2.74–3.52] | 3.56 | 14.7 | 10.7 | 3.06 | 125.12 ± 1.0 |
| (0, 0) | 1.53 [1.30–1.72] | 3.92 | 16.0 | 11.3 | 3.95 | 124.11 ± 1.0 |

Masses are in TeV except M_h (GeV). The τ̃₁ range comes from the threshold variants. Across the threshold variants (tan β 59.0–62.0 at (0.5, 0)) the chain's M_h moves only within 124.56–124.90 GeV, i.e. ≤ ±0.2 GeV [D].

## 5. Can the spectral line become a point? f₂ is not free [D]

**Gravity fixes f₂.** The same functional Tr f(D/Λ) that gives the gauge kinetic terms and the BvdBvS soft terms also gives the Einstein–Hilbert term. In the CCM normalisation [R: form of the a₂/a₄ coefficients]:
- 1/(2κ₀²) = (96 f₂Λ² − f₀c)/(24π²);
- g² f₀/(2π²) = 1/4;
- c = Tr(MM†) ≥ 0;
- f₂ = ∫₀^∞ f(u) du > 0 for the positive cutoff function that the spectral action principle requires.

Therefore:

f₂Λ² ≥ π² M̄_P²/8 = 7.3×10³⁶ GeV²,  (f₂/f₀)Λ² ≥ g² M̄_P²/4 = 6.9×10³⁵ GeV²

using our g(Λ) = 0.684.

**Consequences:**
- The doc 88 parameter δ = −4(f₂/f₀)Λ²/M² is **derived**: δ ≤ −4.1×10²⁸. The valid window was δ ∈ [−0.7, 0.4].
- The universal scalar term is m² ≈ −(1.7×10¹⁸ GeV)², a tachyon above Λ itself. This is the same hierarchy problem as the CCM Higgs term, μ₀ = 1.2×10¹⁸ GeV.
- Restoring TeV soft masses needs a cancellation of 1 part in 10²⁹.
- f₂ = 0 (the doc 88 "δ = 0 point") is impossible for a positive f.

**The trilinear normalisation is moot.** The A-terms do not enter the tree-level scalar masses, so no A normalisation rescues the literal boundary; we therefore did not derive it.

**Conclusion.** The literal BvdBvS boundary with spectral-action gravity is excluded. The universal (m0, A0) plane of docs 75–90 therefore rests on an assumption [U]: the f₂Λ² scalar term is cancelled or absent, for example because gravity is not taken from the same spectral action, or by an unidentified supersymmetric cancellation. That is an open structural problem of the framework, now stated explicitly.

## 6. Verdicts

| item | result |
|---|---|
| (1) tan β | 59–60 ± 2–3, dominated by two-loop Δ_b and the EFT-vs-fixed-order threshold difference |
| (1) Bs→μμ | Applied self-consistently, it no longer cuts the benchmark region; only m0/M½ ≳ 0.7–0.9 (and marginally (0.8, −0.6)) is excluded. Not a selector. |
| (2) f₂ | Derived from Newton's constant. The literal spectral boundary is excluded by 29 orders of magnitude, so there is no point. |
| significance | Not significant: no sharp prediction emerged. Doc 90 removes a false cut (doc 88) and exposes a real structural problem (the f₂ term). |

## 7. Citation inventory

- **[R]:** CCM spectral-action coefficients; BvdBvS soft-term form; SOFTSUSY and micrOMEGAs internals; Bs→μμ SM value.
- **[C]:** two-loop Δ_b ±15 %; Δ_τ ×0…2; the Bs→μμ normalisation.
- **[I]:** m_b, m_τ, α_s, M_t, M̄_P, LHCb 2026.
- **[D]:** everything else.
