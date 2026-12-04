# 93. The gravitino mass, gravitino dark matter and BBN (calculation note)

**Date:** 4 December 2026 (America/Chicago)
**Originator of the SAM-3 / Dual-Zero framework and of the questions:** Shawn Dykes.
**Status:** calculation note on top of docs 84–92. Not a paper. Nothing earlier is changed.

**Labels:** [D] derived/computed here, [R] standard result used (cited), [A] assumption, [C] approximation or choice, [I] measured input.

## 0. Result

1. **m₃/₂ is not pinned.**
   - SAM-3 fixes M½ and Λ, and therefore one number: Λ/(√3 M̄_P) = 1.761×10⁻³ [D, from the doc 83 Λ].
   - It does not fix the mediation coupling k or the mediation scale M_med. So m₃/₂ = (M½/k)(M_med/Λ) × 1.761×10⁻³.
   - With M_med ≥ Λ [A1] and k ≤ 4π [A2], m₃/₂ ≥ 1.04 GeV (δ = 0 point). An independent floor comes from freeze-in by superpartner decays: m₃/₂ ≥ 0.85 GeV, if T_R ≫ m_sparticle.
   - The "natural" value (k = 1, M_med = Λ) is 13.1 GeV at δ = 0 and 13.6–15.0 GeV at the stau benchmarks.
   - Loop (gauge) mediation with M_mess ≥ Λ gives m₃/₂ ≥ 0.9 TeV and is excluded by every window below.
2. **The dark-matter + BBN test is passed, but only inside a window.**
   - δ = 0 point, bino NLSP: m₃/₂ ∈ [1.0, 9.5] GeV (conservative) or [1.0, 19.2] GeV (our network, nominal).
   - The natural 13.1 GeV fails the conservative criterion (the cited KKMT curve) and fails outright in the three bino variants with a heavier stau, where Ω_NTP > Ω_DM.
   - Stau-NLSP variants and the five benchmarks: m₃/₂ ∈ [~1, 35–357] GeV, with the natural value inside everywhere.
3. **T_R windows.** Gravitino DM needs T_R ≈ 5×10² – 3.5×10⁴ GeV (δ = 0 bino) or up to 2.8×10⁷ GeV (stau NLSP). **Thermal leptogenesis (T_R ≳ 3×10⁹ GeV [R]) is excluded at every point.**
4. **Prediction?** Nothing sharp.
   - For the bino-NLSP δ = 0 point, a fraction f = m₃/₂/(20.8 GeV) of the dark matter is warm, equivalent to a 5–6 keV thermal relic. That is allowed by current Lyman-α bounds.
   - No collider signal: the NLSP is at 3.1–3.5 TeV, and the bino decays at cτ ≈ 6×10⁴ km.
   - No link to Bs→μμ.
   - The δ = 0 point is **not killed**; it needs k ≳ 1.4 (m₃/₂ ≲ 9.5 GeV) to pass the conservative criterion.
   - **Not significant.**

## 1. Files

- `experiments/doc93/dm93.py`: parts A–C. Outputs: `results_dm93.json`, `results_pts93.json` (the δ = 0 variants re-solved with doc 92 `pt92`), `log_dm93.txt`.
- `experiments/doc93/post93.py`: freeze-in, the cited-curve cut and the combined windows. Outputs: `results_post93.json`, `log_post93.txt`.
- **Tests:** `tests/test_doc93.py` (5 tests).

## 2. What SAM-3 says about m₃/₂ [D / A]

**What the model contains.**
- The spectral action has no supergravity multiplet; doc 89 established this. Supergravity is added [A0]; the model's own relic numbers force a superweak LSP (doc 89).
- In any F-term breaking, m₃/₂ = F/(√3 M̄_P) [R]. The gaugino mass at Λ is M½ = kF/M_med, with k the coupling of the SUSY-breaking spurion to the gauge kinetic function. Hence:

m₃/₂ = (M½/k) · (M_med/Λ) · Λ/(√3 M̄_P),  Λ/(√3 M̄_P) = 1.761×10⁻³ [D]

**Bounds:**
- **[A1] M_med ≥ Λ.** The soft terms are a boundary condition at Λ (docs 75–92), so they must be generated at or above Λ.
- **[A2] k ≤ 4π** (naive dimensional analysis).
- Together: m₃/₂ ≥ M½/(4π) × 1.761×10⁻³ = **1.04 GeV** (M½ = 7438 GeV, δ = 0) and 1.08–1.20 GeV at the benchmarks.
- **Natural point** k = 1, M_med = Λ: **13.10 GeV** (δ = 0), 14.4 GeV at (0.5, 0), with √F = 7.4×10⁹ GeV.
- **Gravity mediation** (M_med = M̄_P, k = 1): 4.3 TeV, above the NLSP. A stable charged stau or an overclosing bino results, so it is excluded (doc 89, confirmed).
- **Gauge mediation** (k = Nα/4π, M_mess ≥ Λ): m₃/₂ = 4.4 TeV/N, i.e. 0.88 TeV even for N = 5. That is above every cosmological ceiling found below (≤ 357 GeV), so it is excluded.
- **Anomaly-mediated corrections** at m₃/₂ = 13 GeV are below 0.3 GeV, which is negligible.

**Verdict.** The model fixes only the ratio m₃/₂·k·Λ/M_med. k and M_med are free, so m₃/₂ is a range, not a number.

## 3. Gravitino dark matter at the δ = 0 point [D]

**Spectra.** The doc 92 route-4 point and its variants were re-solved with `pt92`; the NLSP abundance comes from micrOMEGAs (`relic81`).

| variant | NLSP | m_NLSP (GeV) | Ω_NLSP h² | tan β |
|---|---|---|---|---|
| base | B̃ | 3511 | 20.2 | 59.4 |
| Δ_b^g̃ −15% | B̃ | 3515 | 41.6 | 57.7 |
| Δ_τ × 0 | B̃ | 3516 | 42.5 | 60.6 |
| A × 0.5 | B̃ | 3410 | 35.5 | 58.9 |
| Δ_b^g̃ +15% | τ̃ | 3271 | 1.19 | 61.0 |
| Δ_τ × 2 | τ̃ | 3109 | 0.95 | 58.0 |
| A × 1.5 | τ̃ | 3070 | 0.68 | 60.1 |

**Bino decays.**
- **Widths [D, goldstino coupling]:**
  - Γ(B̃→γG̃) = c_W² m⁵/(48π m₃/₂² M̄_P²)(1−x²)³(1+3x²);
  - Γ(B̃→ZG̃) = the same with s_W² and an m_Z phase-space factor [C];
  - B̃→hG̃ is suppressed by bino–higgsino mixing, (m_Z s_W/μ)² ~ 3×10⁻⁵, and is neglected.
- **Lifetime:** τ = 0.189 s × (m₃/₂/13.1 GeV)² at the base point.
- **Hadronic BR:** B_h = s_W²·BR(Z→had) + c_W²·(γ*→qq̄, leading log, Q > 2 GeV) = 0.162 + 0.023 = 0.185 [C for the γ* part].
- **Hadrons per event:** Z → qq̄ PYTHIA yields at Q = m_Z (doc 87 tables), boosted by E_Z/m_Z = 19.3, then passed through the doc 87 nucleon cascade. Per hadronic event: π⁺ 8.4, π⁻ 8.3, K⁻ 1.2, p 1.2, n 0.27, p̄ 0.53, n̄ 0.51, ⁴He destroyed 0.32.

**BBN, own network** (AlterBBN + the doc 87 injection patch; criterion as in doc 87: Yp < 0.2529, |ΔD/H| < 6%, ³He/D < 1):
- The bino releases n_X/n_b ≈ 2.4×10⁻⁴ per baryon at the base point.
- The binding constraint is Yp, through p→n conversion by the stopped π⁻ and K⁻. It fails at τ ≈ 0.2–0.6 s.
- Ceilings (grid step ×1.17):

| variant | nominal m₃/₂ ceiling (τ) | conservative (τ) |
|---|---|---|
| base | 19.2 GeV (0.41 s) | 13.9 GeV (0.21 s) |
| heavier-stau bino variants | 11.9 GeV (0.15–0.18 s) | 10.1 GeV (0.11–0.13 s) |
| stau variants | ≥ 341 GeV | 290–341 GeV (τ ≈ 180–190 s, set by D/H) |

- The ×10 ⁴He-breakup stress test changes nothing for the bino: the constraint is p↔n conversion, not ⁴He breakup.
- **[C]** The network starts at T = 2.3 MeV. Decays before that are dropped, which is justified because the weak rates re-equilibrate n/p then. The SBBN Yp of this network (0.2470) leaves a margin of 0.0059 to the cut.

**BBN, cited curve [R]** (KKMT u-ū, M = 1 TeV, doc 77 digitisation):
- At the base point B_h·m·Y = 1.37×10⁻⁸ GeV. That already exceeds the curve's first point (10⁻⁸ GeV at τ = 0.1 s).
- The cited constraint therefore demands τ < 0.1 s, i.e. **m₃/₂ ≤ 9.5 GeV** (8.9–9.5 across the bino variants).
- At the natural 13.1 GeV it is violated by a factor of 4.9.
- Our network is about 5–10× more lenient in this p↔n regime. A 1 TeV u-ū jet also carries more hadrons than one boosted Z decay [C].
- **We take the cited curve as the conservative criterion.**

**Ω_NTP = Ω_NLSP·m₃/₂/m_NLSP:**
- Base: Ω_NTP = 0.0755 at 13.1 GeV, and Ω_NTP ≤ 0.12 requires m₃/₂ ≤ 20.8 GeV.
- Heavier-stau bino variants: ≤ 9.9–11.5 GeV. The natural value gives f = Ω_NTP/Ω_DM = 1.1–1.3, so it overproduces and fails.

**Free streaming [D, numerical integral] and Lyman-α [I].**
- The bino decays at T ≈ 2 MeV into gravitinos with u = p/m = 134. The comoving free-streaming length is 0.065 Mpc; the present mean velocity is 1.1×10⁻⁸ c.
- Matching the mean velocity to a thermal relic [C] gives m_WDM,eq ≈ 5.2 keV at the base point (5.2–6.2 keV across variants), nearly independent of m₃/₂.
- Mixed cold + warm bounds [I] (Sherwood-Relics, PRD 2025, 10.1103/4k29-h99l: f_max = 0.16, 0.35, 0.50, 0.67 at 1, 2, 3, 4 keV; pure WDM > 5.47 keV) allow f ≈ 0.93 at 5.2 keV.
- Lyman-α ceiling: m₃/₂ ≤ 20.4 GeV (base), 9.8–11.2 GeV (variants), close to the Ω_NTP ceiling.

**Freeze-in from superpartner decays** (post93.py; X → SM + G̃ with goldstino widths; freeze-in yield formula [R], Hall et al.):
- Ω_FI h² = 0.10 GeV/m₃/₂ if T_R exceeds the superpartner masses. This gives a floor m₃/₂ ≥ 0.85 GeV (≥ 0.94–1.28 GeV at the stau benchmarks, scaled by (M½/7438)³ [C]).
- It is close to the NDA floor of 1.04 GeV.

**Thermal production** (doc 84 collision term [R: Pradler–Steffen], one-loop couplings and M_i = M½ g_i²/g_U²):
- Validated against the doc 84 full running at (0.5, 0): 1.52×10⁶ vs 1.58×10⁶ GeV.
- T_R windows for Ω h² = 0.120:
  - δ = 0 bino: 4.8×10² GeV (m₃/₂ = 1 GeV) to 3.5×10⁴ GeV (m₃/₂ = 13 GeV); including freeze-in, 2.8×10⁴ GeV at the natural value;
  - stau variants: 5×10² – 2.8×10⁷ GeV.
- **[C]** The collision-term formula assumes T_R ≫ M₃ = 14.6 TeV. Below a few × 10⁴ GeV it overestimates Ω_TP, so the true required T_R is higher and the lower window edges are unreliable.

## 4. Stau benchmarks [D, with doc 84/87 inputs]

Windows: lower edge = max(NDA, freeze-in); upper edge = the doc 87 combined conservative ceiling.

| point | m_τ̃ (GeV) | window m₃/₂ (GeV) | set by | natural m₃/₂ | τ at natural | Ω_NTP | T_R at natural (GeV) | T_R window (GeV) |
|---|---|---|---|---|---|---|---|---|
| (0.5, 0) | 2776 | 1.15–246 | hadronic | 14.4 | 0.74 s | 0.005 | 9.3×10⁴ | 5×10² – 1.2×10⁷ |
| (0.75, −0.2) | 3806 | 1.16–257 | Ω_NTP | 14.6 | 0.16 s | 0.007 | 9.1×10⁴ | 5×10² – 6.2×10⁵ |
| (0.3, −0.6) | 873 | 1.13–35.5 | CBBN | 14.2 | 233 s | 0.0005 | 9.7×10⁴ | 5×10² – 6.3×10⁵ |
| (0.8, −0.6) | 3354 | 1.08–356 | Ω_NTP | 13.6 | 0.26 s | 0.005 | 9.3×10⁴ | 5×10² – 1.4×10⁶ |
| (0, 0) | 1572 | 1.28–96.8 | hadronic | 15.0 | 13.9 s | 0.001 | 9.6×10⁴ | 5×10² – 4.2×10⁶ |

The natural value lies inside every stau window, as doc 89 found.

## 5. Does anything sharp come out?

1. **Thermal leptogenesis is excluded at every point.** The highest T_R compatible with gravitino DM is 2.8×10⁷ GeV, against 3×10⁹ GeV needed [R]. The doc 85 low-T_R baryogenesis route is required. This is robust, but it is generic to gravitino DM with a 15 TeV gluino, not specific to SAM-3.
2. **Mixed warm dark matter at δ = 0 (bino NLSP).** f_warm = m₃/₂/20.8 GeV, with m_WDM,eq ≈ 5–6 keV. If m₃/₂ ≈ 9.5 GeV, f ≈ 0.46, which is inside current Lyman-α limits. A future bound f < 0.3 at 5 keV would push m₃/₂ below ~6 GeV. That is not a sharp test, because m₃/₂ is free in [1, 9.5] GeV.
3. **No collider signal.** The bino NLSP at 3.5 TeV decays outside any detector (cτ ≈ 5.7×10⁷ m at 13 GeV). The stau-NLSP variants (3.1–3.3 TeV) are beyond the HL-LHC HSCP reach (doc 86).
4. **No link to Bs→μμ.** The decay chain does not involve tan β.
5. **The δ = 0 point survives.** It does need m₃/₂ ≤ 9.5 GeV (conservative) or ≤ 19 GeV (own network), i.e. k ≥ 1.4 or k ≥ 0.7 at M_med = Λ. In the heavier-stau bino variants it needs k ≥ 1.3, since the natural value overproduces DM.

## 6. Verdicts

| item | result |
|---|---|
| m₃/₂ derived? | No. Only m₃/₂ = 1.76×10⁻³ (M½/k)(M_med/Λ) is derived. Range ≈ 1–20 GeV (δ = 0 bino), 1–357 GeV (stau points); natural 13–15 GeV. |
| gravitino DM | Possible at every point inside the windows. T_R ≤ 3.5×10⁴ GeV (δ = 0 bino) or ≤ 2.8×10⁷ GeV. |
| BBN | Passes inside the windows. For the δ = 0 bino the natural 13.1 GeV fails the cited KKMT criterion (factor 4.9) and passes our network. |
| δ = 0 point | Not killed. Needs m₃/₂ ≲ 9.5 GeV conservatively. |
| significance | Not significant: no sharp, model-specific, falsifiable prediction. |

## 7. Citation inventory

- [R] m₃/₂ = F/(√3 M̄_P);
- [R] goldstino couplings (widths re-derived, doc 84);
- [R] Pradler–Steffen collision term (doc 84);
- [R] freeze-in yield formula (Hall, Jedamzik, March-Russell, West 0911.1120);
- [R] KKMT hadronic-BBN curve (doc 77 digitisation);
- [R] thermal-leptogenesis T_R bound (doc 84);
- [I] Lyman-α mixed-DM bounds (Sherwood-Relics 2025);
- [I] PDG s_W², BR(Z→had); Planck Ω_c h²;
- [R] AlterBBN network (doc 87 patch).

Everything else is computed in `dm93.py` and `post93.py`.
