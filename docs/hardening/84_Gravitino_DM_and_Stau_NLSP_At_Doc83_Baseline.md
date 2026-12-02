# 84. Gravitino dark matter vs T_R, and the charged-stau NLSP, at the doc 83 baseline (calculation note)

**Date:** 2 December 2026 (America/Chicago)
**Originator of the SAM-3 / Dual-Zero framework and of the questions:** Shawn Dykes.
**Status:** calculation note, conditional on the doc 75–83 setup and on an *assumed* gravitino LSP [U] with a *free* mass [C] (the spectral action has no supergravity). Not a paper; not significant.
**Code:** `experiments/doc84/grav84.py` (formulas and in-model checks), `run84.py` (driver); results `results_grav84.json`, log `log_run84.txt`. **Tests:** `tests/test_doc84.py`.

Labels: **[D]** computed here for this model, **[U]** assumed, **[C]** chosen, **[I]** experimental input, **[R]** published, not re-derived.

## 1. Inputs

- Spectrum: the five doc 77 `v4_ewsb2` spectra scaled to the **doc 83 baseline M_S** (full SMDR, two-loop gauge-threshold logs, M_W output): M_S = 10.8–11.9 TeV. The stau mass is doc 77's physical τ̃₁ (SOFTSUSY, L–R mixing and loops) times M_S(doc 83)/M_S(doc 77 v4) [D, linear rescale].
- Gauge couplings g_i(T_R): our own 3-loop MSSM running from the doc 83 M_S match [D]; gaugino masses M_i(T_R) from the one-loop invariant M_i/g_i² [D]. Example at T = 10⁷ GeV: (g′, g, g_s) = (0.394, 0.642, 0.853).
- Stau yield Y = κ·10⁻¹³ (m_τ̃/100 GeV) with κ = 0.14–0.45 from our own micrOMEGAs freeze-out (doc 81) [D, computed on the v4-scale spectrum, applied at the rescaled mass].
- Ω_c h² = 0.120 ± 0.001 [I, Planck 2018].

## 2. Checks done in-model [D]

| piece | source form | our result |
|---|---|---|
| collision-term group factors c_i = d(G)(C_A + Σ_chiral S) | Pradler–Steffen (hep-ph/0608344) Table 1: 11, 27, 72 [R] | **11, 27, 72** from this model's field content (vector-like pair at Λ ≈ 7×10¹⁵ GeV ≫ T_R, so absent) |
| g_* of the MSSM plasma | — | 228.75 counted from the field content |
| ω_i/c_i (Boltzmann solution, C ∝ T⁶, entropy conserved) | 0.001625–0.001636 [R] | **0.0016301** (agrees to < 0.4 %) |
| Γ(τ̃ → τ G̃) = m⁵/(48π m_G² M̄_P²) | Feng–Su–Takayama [R] | rederived from the goldstino coupling m²/F, F = √3 m_G M̄_P (the F relation is [R]); numerically identical |

**Not checked [R]:** the HTL constants k_i = (1.266, 1.312, 1.271) and the collision-term form itself (Pradler–Steffen; valid for g_i ≪ 1, i.e. T ≫ 10⁶ GeV — g_s ≈ 0.85 here, so the result is marginal at the low-T_R end); the CBBN bound τ ≲ 5×10³ s (Pospelov hep-ph/0605215); the hadronic-BBN bounds and 4-body BR (doc 77 by-eye curves from KKMT arXiv:1709.01211 and Steffen hep-ph/0605306, worst case E_had = 0.5 m); the leptogenesis requirement T_R ≳ 3×10⁹ GeV (as quoted in hep-ph/0608344).

## 3. Gravitino dark matter: T_R that gives Ω_TP + Ω_NTP = 0.120 [D, with the [R] pieces above]

m_G scanned from 0.1 GeV to m_τ̃. Allowed = Ω_NTP < 0.12, τ_τ̃ < 5×10³ s, hadronic and τ-meson BBN ratios < 1.

| point | M_S [TeV] | m_τ̃ [GeV] | m_χ̃₁/m_τ̃ | κ | allowed m_G [GeV] | binding limit | T_R,max for DM [GeV] | at m_G, τ_τ̃, Ω_NTP h² |
|---|---|---|---|---|---|---|---|---|
| (0.5, 0) | 11.7 | 2776 | 1.46 | 0.43 | ≤ 121 | hadronic BBN | 5.6×10⁶ | 121 GeV, 52 s, 0.039 |
| (0.75, −0.2) | 11.9 | 3806 | 1.06 | 0.45 | ≤ 255 (T_R peaks at 167) | hadronic BBN | 5.8×10⁶ | 167 GeV, 21 s, 0.078 |
| (0.3, −0.6) | 10.8 | 873 | 4.44 | 0.14 | ≤ 13.8 | hadronic BBN | 9.8×10⁴ | 13.8 GeV, 220 s, 0.0005 |
| (0.8, −0.6) | 11.0 | 3354 | 1.12 | 0.37 | ≤ 188 | hadronic BBN | 1.2×10⁷ | 188 GeV, 50 s, 0.063 |
| (0, 0) | 11.6 | 1572 | 2.62 | 0.21 | ≤ 35.6 | hadronic BBN | 6.2×10⁵ | 36 GeV, 78 s, 0.003 |

**Verdict: gravitino DM is possible at every point (pass), but only with T_R ≲ 10⁵–1.2×10⁷ GeV. That is 2.5–4.5 orders of magnitude below the ~3×10⁹ GeV that standard thermal leptogenesis needs → tension (as in doc 76, now computed with our own couplings, gaugino masses, c_i and ω_i).** The heavy gluino (≈ 1.3 M_S ≈ 14–15 TeV) drives Ω_TP through the M_3²/(3 m_G²) goldstino term. The CBBN bound is never the binding one in the allowed window; hadronic BBN (external, by eye) sets the m_G ceiling. Light gravitinos (m_G ≲ 1 GeV) need T_R of only a few hundred GeV, below M_S, where the MSSM-plasma formula does not apply.

## 4. Charged-stau NLSP [D]

- **NLSP:** the τ̃₁ is the lightest MSSM sparticle at all five points (m_χ̃₁/m_τ̃ = 1.06–4.44, doc 77 ratios, unchanged by the rescale). With a gravitino LSP it is a charged NLSP, and it is not dark matter: pass as a consistency statement.
- **Mass:** 0.87–3.8 TeV at the doc 83 M_S (down from 1.3–6.1 TeV at the old v4 M_S).
- **Lifetime:** τ_τ̃ = 7×10⁻⁶–0.012 s (at m_G = 0.1 GeV) up to 21–220 s (at the largest allowed m_G). Every point has a window where **CBBN (τ < 5×10³ s) passes**; inside it, hadronic BBN is the limit.
- **(0.3, −0.6)** is the tightest: its light stau (873 GeV) and low yield give the smallest m_G window (≤ 14 GeV) and the lowest T_R,max (10⁵ GeV) — tension, not exclusion.
- **Collider:** with τ ≫ μs the stau is detector-stable; at 0.87–3.8 TeV it is well above the published LHC long-lived charged-slepton limits, which lie below 1 TeV [R, not recast here].

## 5. What this is, and what it is not

The gravitino route stays consistent — this is a pass with a strong tension (low T_R, no thermal leptogenesis), with the gravitino and its mass assumed, not derived. Nothing here is mathematically significant; it confirms doc 76/77/81 with in-model c_i, ω_i, couplings and spectrum at the doc 83 M_S, and moves the T_R ceiling from "≲ 2×10⁶" to 10⁵–1.2×10⁷ GeV depending on the point.
