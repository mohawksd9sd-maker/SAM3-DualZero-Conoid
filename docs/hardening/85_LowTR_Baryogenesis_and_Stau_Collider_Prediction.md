# 85. Low-T_R baryogenesis, and the long-lived stau as a collider prediction (calculation note)

**Date:** 2 December 2026 (America/Chicago)
**Originator of the SAM-3 / Dual-Zero framework and of the questions:** Shawn Dykes.
**Status:** calculation note on top of doc 84 (gravitino LSP [U] with free mass [C]; T_R,max for gravitino DM = 9.8×10⁴–1.2×10⁷ GeV). Not a paper; not significant.
**Code:** `experiments/doc85/` — `bary85.py` (flat directions, Affleck–Dine and non-thermal-leptogenesis yields), `dy85.py` (LO Drell–Yan τ̃τ̃* written here, no generator), `run85.py`; results `results85.json`, log `log_run85.txt`. **Tests:** `tests/test_doc85.py`.

Labels: **[D]** computed here, **[U]** assumed, **[C]** chosen, **[I]** measured input, **[R]** published, not re-derived (unchecked).

Inputs: Y_B = 8.7×10⁻¹¹ (η_B = 6.1×10⁻¹⁰) [I, Planck 2018, arXiv:1807.06209]; √Δm²₃₁ = 0.0501 eV [I]; sphaleron factor 28/79 [R, Harvey–Turner formula (8N_f+4N_H)/(22N_f+13N_H); our code reproduces 28/79 (SM) and 8/23 (MSSM). We use the SM value because all sparticles (≥ 0.87 TeV) are gone at T_sph ≈ 130 GeV].

## 1. SAM-3 content relevant here [D from earlier docs]

- MSSM chiral content; R-parity is a grading of the finite spectral triple (doc 76), so W_RPV = 0.
- ν_R with Majorana masses exists (CCM finite triple; type-I seesaw, doc 04), but **the ν_R masses are not derived** [U]. The lightest light-neutrino mass m₁ is not fixed (doc 38: normal ordering, m₁ → 0 allowed).
- B−L is not gauged below Λ in the doc 75–84 candidate, and no extra symmetry forbids R-even higher operators.

## 2. (a) Affleck–Dine [D, with O(1) factors absorbed in aδ_eff]

**Flat directions and lifting order** (gauge-invariance necessary conditions and R-parity checked in code; the explicit non-vanishing of each contraction is from the standard classification [R]):

| direction | B−L | lifting term | n |
|---|---|---|---|
| LH_u | −1 | (LH_u)² / M (seesaw; M = v_u²/m_ν) | 4 |
| udd, QdL, LLe | −1 | Φ² / M³ | 6 |
| QQQL, QuQd, QuLe, uude | 0 | Φ / M (B−L = 0, so these give no surviving B after sphalerons) | 4 |

**Yield derived here:** φ_osc = (m_φ M^{n−3})^{1/(n−2)} at H = m_φ; n_osc ≈ 2 aδ m_A φ_osc^n / (M^{n−3} m_φ); inflaton matter-domination until T_R gives Y = n_osc T_R / (4 M_P² m_φ²). For n = 4: **Y_L = aδ (m_A/m_φ) M T_R / (2 M_P²)**. m_φ = 0.4 M_S ≈ 4.3–4.8 TeV (slepton scale) [C].

| point | T_R,max [GeV] | LH_u: m₁ needed (m_A = m_φ) | LH_u: m₁ (m_A = m₃/₂) | udd (M = M_P): Y natural | aδ needed |
|---|---|---|---|---|---|
| (0.5, 0) | 5.6×10⁶ | 5.8×10⁻⁸ eV | 1.5×10⁻⁹ eV | 2.6×10⁻⁵ | 9×10⁻⁶ |
| (0.75, −0.2) | 5.7×10⁶ | 6.0×10⁻⁸ eV | 2.1×10⁻⁹ eV | 2.7×10⁻⁵ | 9×10⁻⁶ |
| (0.3, −0.6) | 9.8×10⁴ | 1.0×10⁻⁹ eV | 3.3×10⁻¹² eV | 4.8×10⁻⁷ | 5×10⁻⁴ |
| (0.8, −0.6) | 1.2×10⁷ | 1.2×10⁻⁷ eV | 5.1×10⁻⁹ eV | 5.6×10⁻⁵ | 4×10⁻⁶ |
| (0, 0) | 6.1×10⁵ | 6.4×10⁻⁹ eV | 4.9×10⁻¹¹ eV | 2.9×10⁻⁶ | 8×10⁻⁵ |

**Verdict (a): yes, possible.** LH_u works at every point if the lightest neutrino is essentially massless, m₁ ≲ 10⁻¹²–10⁻⁷ eV. That is allowed by SAM-3 (doc 38 allows m₁ → 0) and implies Σm_ν ≈ 0.059 eV, the lower edge of doc 38's range: a testable correlation. φ_osc ≈ 10¹² GeV < M_P. The n = 6 directions overproduce at natural parameters (by 10³–10⁵) and need a small effective phase or extra dilution.
**Unchecked [U]:** thermal corrections to the AD potential (early oscillation, thermal log term); the A-term size (it depends on mediation, which SAM-3 does not fix); Q-ball formation for the squark directions (udd, QdL: the heavy gluino likely makes K < 0, so Q-balls would form, decaying late into stau NLSPs and then gravitinos — not computed). The LH_u condensate does not couple to the gravitino directly (Planck-suppressed).

## 3. (b) Non-thermal leptogenesis from inflaton → N₁N₁ [D, with the CP bound [R]]

Derived: Y_L = (3/2) BR ε₁ T_R / m_inf. Davidson–Ibarra ε₁ ≤ 3 M₁ m₃ / (16π v_u²) [R], best case M₁ = m_inf/2, BR = 1 ⇒ **T_R ≥ 3.3×10⁶ GeV**.

- Works (narrowly) at (0.5, 0), (0.75, −0.2) and (0.8, −0.6), with m₃/₂ in the windows 89–109, 109–206 and 81–188 GeV respectively, so that T_R(m₃/₂) from doc 84 stays above 3.3×10⁶.
- **Fails** at (0.3, −0.6) (T_R,max = 9.8×10⁴) and (0, 0) (6.1×10⁵).
- It needs M₁ ≫ T_R to avoid washout (say M₁ ≳ 3×10⁷ GeV [C]), m_inf ≥ 2M₁ ≳ 7×10⁷ GeV, and near-maximal CP. SAM-3 has the ν_R sector but derives neither M₁ nor the inflaton [U]. Direct inflaton → gravitino decay is not computed [U].

## 4. Stau collider prediction [D, LO]

Drell–Yan γ*/Z → τ̃_R τ̃_R* at LO, CT14lo PDFs [I], μ = m_ττ. **Validation:** the same code gives σ(Z→ℓℓ, 66–116 GeV, 13 TeV) = 1.39 nb against the ATLAS measurement of 1.981 nb [I, arXiv:1603.09222]. So our LO sits ~30 % low; read K ≈ 1.4 as the size of the missing higher orders (not computed). γγ-initiated production and heavier-sparticle cascades are not included (squarks and gluinos are at 11–15 TeV).

| point | m_τ̃ [GeV] | τ range [s] (allowed m₃/₂) | cτ min | σ 13.6 TeV [fb] | σ 14 TeV [fb] | N, Run 3 (300 fb⁻¹) | N, HL-LHC (3000 fb⁻¹) |
|---|---|---|---|---|---|---|---|
| (0.5, 0) | 2776 | 3.6×10⁻⁵ – 42 | 11 km | 5.5×10⁻⁷ | 7.7×10⁻⁷ | 2×10⁻⁴ | 2×10⁻³ |
| (0.75, −0.2) | 3806 | 7.4×10⁻⁶ – 49 | 2.2 km | 1.9×10⁻⁹ | 3.4×10⁻⁹ | 6×10⁻⁷ | 1×10⁻⁵ |
| (0.3, −0.6) | 873 | 0.012 – 220 | 3500 km | 1.2×10⁻² | 1.3×10⁻² | 3.6 | 40 |
| (0.8, −0.6) | 3354 | 1.4×10⁻⁵ – 50 | 4.2 km | 2.6×10⁻⁸ | 4.0×10⁻⁸ | 8×10⁻⁶ | 1×10⁻⁴ |
| (0, 0) | 1572 | 6.1×10⁻⁴ – 71 | 180 km | 2.3×10⁻⁴ | 2.7×10⁻⁴ | 0.07 | 0.8 |

(N is σ_LO × L, before efficiency.) The stau is **detector-stable at every point** (cτ ≥ 2 km).

**Published limits [R]:** ATLAS excludes stable directly produced staus below 420 GeV (36.1 fb⁻¹, CDS record "Search for charged stable massive particles with the ATLAS detector"). ATLAS 140 fb⁻¹ (CDS 2870112) excludes 260–440 GeV at τ = 10 ns. All five points are above these.

**Verdict (2):** only (0.3, −0.6) is testable. HL-LHC gives ~40 LO events (~55 with K ≈ 1.4), or ~10–30 after an HSCP efficiency of 0.3–0.5 [C]. With background near zero, HL-LHC can confirm or kill that point (Run 3 alone gives ~1–2 events after efficiency: marginal). (0, 0) gives < 1 event, and the three heavy points are out of LHC reach. Those four are not falsifiable at the LHC.

## 5. What this is, and what it is not

Low-T_R baryogenesis is possible. Affleck–Dine via LH_u works at all five points if m₁ ≲ 10⁻¹²–10⁻⁷ eV (Σm_ν ≈ 0.059 eV). Non-thermal leptogenesis works only at three points, and only with T_R ≥ 3.3×10⁶ GeV and underived N₁/inflaton masses. HL-LHC can test only (0.3, −0.6). Expected-order results; nothing here is mathematically significant.
