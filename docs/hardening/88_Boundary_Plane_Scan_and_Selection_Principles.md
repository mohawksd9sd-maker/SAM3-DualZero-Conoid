# 88. Can the model select its own point? Boundary-plane scan, selection principles, and the literal spectral boundary (calculation note)

**Date:** 4 December 2026 (America/Chicago)
**Originator of the SAM-3 / Dual-Zero framework and of the questions:** Shawn Dykes.
**Status:** calculation note on top of docs 72–87. Not a paper. **Result: no region is pinned. Not significant.**
**Code:** `experiments/doc88/`:
- `valid88.py`, `valid88b.py`: doc 75 route-2 chain (one-loop soft running, tree EWSB, exact unification) at 12 new plane points. Output: `results_valid88*.json`, `log_valid88*.txt`.
- `scan88.py`: SOFTSUSY 4.1.13 (two-loop soft running, two-loop EWSB) grid at the doc 83 scale. It runs 3021 points, m0/M½ ∈ [0, 1.5], A0/M½ ∈ [−1.6, 1.2], plus our micrOMEGAs 6.2.4 driver `flav88.c` for b→sγ, Bs→μμ, Δa_μ, Δρ and B→τν. Output: `results_scan88_{coarse,fine}.json`.
- `stau88.py`: non-degenerate stau threshold correction to λ(M_S). Output: `results_stau88.json`.
- `vac88.py`, `vacscan88.py`: tree-level stau–Higgs charge-breaking (CCB) vacua and an O(4) bounce on an optimised path. Output: `results_vac88.json`.
- `ma88.py`: m_A and Bs→μμ as functions of tan β. Output: `results_ma88.json`.
- `bc88.py`, `bcfine88.py`: the literal Boyle–van den Dungen–van Suijlekom (BvdBvS) spectral-action soft terms as non-universal input. Output: `results_bc88.json`, `results_bcfine88.json`.
- `sum88.py`: calibration, χ², and the summary. Output: `results_sum88.json`.

**Tests:** `tests/test_doc88.py`.

Labels: **[D]** computed here, **[U]** assumed, **[C]** chosen, **[I]** measured input, **[R]** published theory number (citation-only).

## 0. What the benchmark parameters physically are (audit)

**Fixed by the model [D, docs 72–83]:**
- Λ ≈ 7.4×10¹⁵ GeV, from the vector-like Pati–Salam pair.
- M_S ≈ 11 TeV, from exact triple gauge unification (doc 83).
- tan β ≈ 60, from m_b.
- μ > 0.
- M_t and M_h are outputs.

**Not fixed, the 2D plane:** the soft-term shape at Λ, (m0/M½, A0/M½), assumed universal [C].
- Physically these are the f₂/f₀ moment of the spectral cutoff function plus the gaugino–fermion structure of D_F (BvdBvS, arXiv:1409.5983/5984 [R]).
- The five benchmarks of docs 75–87 are five hand-chosen points in this plane.
- Nothing upstream in the Dual-Zero / conoid construction fixes them. We checked every doc 72–87 input: the plane is the only freedom left, apart from the f-moment.

**Selection principles tested here, each computed rather than cited:**
- M_h, M_t, M_W and α_s as hard inputs over a continuous plane;
- vacuum metastability;
- g−2, b→sγ and Bs→μμ;
- the literal spectral boundary condition.

**Not tested as selectors, with reasons:**
- **Unification precision:** exact by construction at every point (it fixes M_S), so it cannot select.
- **b–τ (t–b–τ) Yukawa unification:** the Pati–Salam/spectral H_d condition is already used up: it fixes tan β from m_b (doc 70, [D]). So it does not constrain (m0, A0) at the level computed here. The residual plane dependence through the large-tan β Δ_b thresholds was **not** recomputed [open]; see §5 for why that matters.
- **Honest fine-tuning:** Δ_EW ≈ 0.86–2.1×10⁴ over the valid window [D]. It is flat to within a factor of 2.5, so it is not a selector. All of it is tuned at the 10⁻⁴ level.

## 1. Inputs updated to the newest data (checked 4 Dec 2026)

| input | value used | source | status |
|---|---|---|---|
| M_t | 172.60 ± 0.27 GeV | PDG 2026 [I] | updated to PDG 2026 |
| M_h | 125.13 ± 0.11 GeV | PDG 2026 [I] | updated to PDG 2026 |
| M_W | 80.3625 ± 0.0077 GeV | PDG 2026 [I] | updated to PDG 2026 |
| α_s(M_Z) | 0.1180 ± 0.0009 | PDG 2026 [I] | unchanged |
| BR(Bs→μμ) | (3.25 ± 0.285)×10⁻⁹ | LHCb Run 1–3, arXiv:2611.00230 (Nov 2026) [I] | updated (HFLAV 3.34 ± 0.27 before) |
| Δa_μ = exp − SM | (38 ± 63)×10⁻¹¹ | FNAL final 2025 + Theory Initiative WP25 (lattice HVP) [I/R] | updated (no anomaly left) |
| BR(b→sγ) | (3.49 ± 0.19)×10⁻⁴ | HFLAV [I] | unchanged |

**Stau and collider limits (CMS/ATLAS HSCP), DESI Σm_ν, Hyper-K/JUNO:** not re-searched in this doc; the doc 86 HSCP limits are kept. None of these touches (m0, A0): every stau in the plane is ≥ 0.74 TeV, and the neutrino and proton-decay sectors do not depend on the soft terms.

## 2. The allowed plane is larger than doc 75 said [D]

Doc 75 used one-loop soft running and tree EWSB, and allowed m0 ≲ 0.85 with A0 ∈ [−0.6, 0.4]. The full SOFTSUSY run at the doc 83 scale (M½ = 8350 GeV, tan β = 60.49, Λ = 7.43e15) gives a larger window.

**Window:** 1368 of 3021 points are valid, with m0/M½ ∈ [0, 1.2] and A0/M½ ∈ [−1.6, 1.2].
- The edges are a τ̃ tachyon (low m0, large |A0|) and an m_A² < 0 / H± tachyon (large m0, tan β-driven).
- In the doc 75 chain, three new points fail: (0.3, −1.0) and (0, −0.6) with a tachyonic sfermion, and (0.9, −0.3) with m_A² < 0. (0.85, −0.6) works. (0.15, −0.5) works in doc 75 but is τ̃-tachyonic in SOFTSUSY. So the window edge depends on the chain.

**Spectrum over the valid window:**
- τ̃₁ is 0.74–3.9 TeV;
- gluino 15.85–16.25 TeV;
- t̃₁ 11–12.5 TeV;
- B̃ about 3.9 TeV;
- μ ≥ 6 TeV;
- τ̃₁ is the LSP at 1367 points; one point, (0.95, −0.5), has a B̃ LSP.

## 3. M_h and M_t over the plane, calibrated to the full doc 83 chain [D]

**Why a calibration.** A full doc 83 unification solve takes more than 5 min per point. So we ran the doc 75 chain at 18 working points (5 benchmarks, 4 doc 75 extras, 9 new) and calibrated it to doc 83 at the 5 benchmarks.
- Offset: M_h(83) = M_h(75) − 1.992 GeV. The spread over the 5 points is 0.068 GeV, so the calibration is tight [D].
- M_t offset: −0.007 GeV.

**New correction, the non-degenerate stau threshold [D].** We computed the τ̃ λ-threshold with separate m_L3 and m_E3:

2h_τ⁴X̃²(F₁(x) − X̃²F₂(x)/12)

Doc 75 used a degenerate version. The difference ΔM_h is:

| point | ΔM_h |
|---|---|
| (0.5, 0) | −0.07 |
| (0.75, −0.2) | −0.03 |
| (0.8, −0.6) | −0.05 |
| (0, 0) | −0.17 |
| (0.3, −0.6) | −0.61 (the lightest stau, with h_τX̃ ≈ 1.9; caution) |
| (0.15, −0.5) | −0.49 |

**Theory uncertainty on M_h:** σ_th = 0.99 GeV, from three parts:
- method spread 0.85 (SMDR vs EFT vs SOFTSUSY-type, docs 77/83);
- matching scale 0.40;
- stau and higher-order terms 0.30.

**Theory uncertainty on M_t:** σ = 0.43 (Q band) ⊕ the α_s propagation.

**Result** (M_h and M_t from the calibrated chain, χ² over M_h ⊕ M_t):
- M_h ranges over 123.19 → 125.37 GeV. The lowest value is at (0.15, −0.5) (SOFTSUSY-tachyonic) and the highest at (0.85, −0.6). Among the benchmarks it runs from 123.72 at (0.3, −0.6) to 125.12 at (0.8, −0.6). M_h rises with m0, because the stau drag shrinks.
- M_t is 171.17–171.65 GeV, a pull of −1.1σ to −1.7σ everywhere. This is a framework-level tension, not a plane effect.
- **Δχ²_max over the plane = 3.37, or 2.05 over SOFTSUSY-valid points only. Both are below the 2D 95 % value of 6.18. M_h and M_t do not pin any region.**
- Matching M_t needs α_s ≈ 0.1196, which is 1.8σ above PDG.

**M_W.** As an output, M_W is 80.3425–80.3450, which is −2.3σ to −2.6σ from PDG 2026. This follows from the low M_t.
- If M_W = 80.3625 is used as the input instead (doc 82 scheme), every M_h rises by 1.3 GeV:
  - (0, 0) 125.43
  - (0.3, −0.6) 124.94
  - (0.5, 0) 126.01
  - (0.75, −0.2) 126.27
  - (0.8, −0.6) 126.43
- The slope is 0.066 GeV per MeV of M_W. The scheme ambiguity (1.3 GeV) is about the same size as the variation across the plane (1.4 GeV among benchmarks), which is the deeper reason nothing can be pinned.

## 4. Vacuum metastability [D, tree level]

**Method:**
- Full tree potential in (H_u, H_d, τ̃_L, τ̃_R), with F terms and D terms, at Q = M_S, using SOFTSUSY's running parameters.
- Multi-start search for CCB minima.
- O(4) bounce on a 3-mode optimised path. This gives an upper bound on S.
- Longevity criterion: S > 400 [C].

**Results** (62 points with a bounce):
- 36 points have a CCB vacuum deeper than the EW vacuum. At the other 26 the EW vacuum is the global minimum.
- One bounce failed numerically at (0.6, −0.2): the path had no barrier because the tree potential is nearly flat in the Higgs direction. It is excluded, not counted.
- S_min = 433 at (0.25, −0.65), at the stau-tachyon edge. Four points are below 600, all at m0 ≤ 0.25 with A0 ≤ −0.4.
- Benchmarks: (0.3, −0.6) has S = 645 (a marginal pass); (0, 0) 1256; (0.5, 0) 4.5×10⁴.
- The Kitahara–Yoshinaga fit [R] is stricter. It flags the same 6 light-stau-edge points, μ tan β 3–34 % above its ceiling: (0.25, −0.65), (0.05, −0.5), (0.15, −0.5), (0, −0.4), (0.1, −0.4), and benchmark (0.3, −0.6) at 1.03. Our tree-level bounce passes them, with S = 433–645.

**Conclusion:** our bounce excludes no scanned point; the KY fit would remove a sliver at the light-stau edge (m0 ≲ 0.3, A0 ≲ −0.4), including benchmark (0.3, −0.6). Either way it trims an edge and is not a selector.

## 5. g−2, b→sγ, Bs→μμ [D, micrOMEGAs on our spectra]

**g−2:** Δa_μ ≤ 2.7×10⁻¹¹ everywhere, against an error of 63×10⁻¹¹. The 2025 final result removed the anomaly, so g−2 cannot select.

**b→sγ:** 3.28–4.80×10⁻⁴. It exceeds 2σ (4.09×10⁻⁴) at only 7 points, all at the m_A ≲ 0.25 TeV edge.

**Bs→μμ** is the only real cut. We normalise micrOMEGAs to the SM value 3.64×10⁻⁹ at the decoupled point [C], and require BR < exp + 2σ = 3.87×10⁻⁹.
- 867 of 1368 points fail; all of them have m_A ≲ 3.6 TeV.
- The surviving region is m0/M½ ≲ 0.45 (any A0 ∈ [−0.75, 1.0]), with τ̃₁ at 0.74–2.4 TeV, gluino 15.9 TeV, t̃₁ 11.0–11.7 TeV and M_h(calibrated) 123.7–124.3 GeV.
- Three of the five benchmarks would fail: (0.5, 0), (0.75, −0.2) and (0.8, −0.6).

**But the cut is not robust (`ma88.py`) [D].** m_A at tan β ≈ 60 is controlled almost entirely by tan β.
- At (0.5, 0), m_A falls 4.05 → 3.45 → 2.78 → 2.04 TeV as tan β goes 57 → 58.8 → 60.49 → 61.9.
- One unit of tan β (1.7 %) toggles the Bs→μμ verdict.
- The large-tan β Δ_b threshold makes tan β-from-m_b uncertain by more than that.

**Side fix.** This also resolves the doc 77 vs doc 88 m_A mismatch: doc 77 ran SOFTSUSY at the old doc 76 scale (M½ = 15.4 TeV, tan β = 58.8). At the doc 83 scale m_A is about 2.8 TeV, not 5.8 TeV.

**Verdict:** Bs→μμ is a conditional selector [C]. If tan β is really ≥ 60.5, it pushes the model to low m0, a light stau (≤ 2.4 TeV) and M_h ≈ 124 (the bottom of the M_h band). That makes the M_h pull worse, so the two observables pull in opposite directions. Pinning it needs tan β to ±0.5, which we do not have.

## 6. The literal spectral boundary condition: the plane collapses to a line [D, with [U] normalisations]

Using the BvdBvS soft terms exactly, instead of universal (m0, A0):

m²_ij = 2(r_iN_i + r_jN_j)M² − 4(f₂/f₀)Λ²

Here r₁ = 3/11 and r₂ = r₃ = 1/6 (NCMSSM). This gives non-universal m²/M²:

| field | m²/M² |
|---|---|
| Q | 5/3 |
| U, D | 1.545 |
| L, H | 1.212 |
| E | 12/11 |

and A_t/M = 1.106, A_τ/M = 0.879. The trilinear normalisation and sign are [U].

The only freedom left is δ = −4(f₂/f₀)Λ²/M², plus the overall sign s of the trilinears.

**Results [D]:**
- s = +1 is invalid: an H± tachyon at δ = 0, for both the NCMSSM and the Higgs-doubled variant (r₂ = 3/20, r₁ = 1/4).
- s = −1 is valid for δ ∈ [−0.7, +0.4] (NCMSSM) or [−0.7, +0.6] (Higgs-doubled).
- At δ = 0 (f₂ = 0), NCMSSM:
  - τ̃₁ = 3921 GeV, nearly degenerate with B̃ = 3955 GeV;
  - gluino 16.3 TeV, t̃₁ 12.5 TeV, m_A = 2.74 TeV;
  - SOFTSUSY M_h = 127.8, which is about 125.6–126.0 ± 1 after the heavy-stau SOFTSUSY → doc 83 offset;
  - Bs→μμ = 4.28×10⁻⁹ (normalised), which fails the cut, subject to the same tan β caveat.
- τ̃ is the LSP for δ ≤ 0 and B̃ for δ ≥ +0.02.

**This is the most predictive structure found:** "τ̃₁ ≈ 3.9 TeV within 35 GeV of a 3.95 TeV bino" if f₂ = 0. But it rests on:
- the A-term normalisation [U];
- f₂ = 0 [U];
- M½ and tan β held at the doc 83 (0.5, 0) values rather than re-solved.

None of these is derived, so it is not a prediction.

## 7. Answer to hurdle (A)

**No.** M_h, M_t, M_W and α_s together do not pin a region:
- Δχ² ≤ 3.4 across the plane;
- the theory error (about 1 GeV, plus a 1.3 GeV M_W-scheme ambiguity) is comparable to the entire M_h variation (1.4 GeV);
- metastability, g−2 and b→sγ are non-selective;
- Bs→μμ selects only if tan β is known to about 1 %.

**What the plane does predict robustly (all valid points):**
- gluino 15.9–16.3 TeV;
- t̃₁ 11–12.5 TeV;
- B̃ about 3.9 TeV;
- τ̃₁ 0.74–3.9 TeV, the LSP among MSSM states;
- M_h = 123.2–125.4 (± 1.0) GeV in the M_W-output scheme;
- M_t = 171.2–171.7 GeV (a −1.1σ to −1.7σ tension).

None of these is reachable at the LHC except via the long-lived stau, and only at the light end (doc 86).

## 8. Citation inventory after doc 88

**Computed here [D]:**
- plane validity;
- M_h, M_t and M_W across the plane;
- the stau threshold;
- CCB bounces;
- flavour and g−2 (micrOMEGAs on our own SLHA);
- the m_A(tan β) dependence;
- the spectral-BC line;
- the relic density on that line.

**Still citation-only [R]:**
- BvdBvS r_i and the soft-term form (1409.5983/5984);
- the Kitahara–Yoshinaga CCB fit (cross-check only);
- the SM Bs→μμ value (Czaja–Misiak);
- the Theory Initiative's a_μ(SM);
- SOFTSUSY's and micrOMEGAs' internal loop formulae.

**Chosen [C]:**
- S > 400;
- the Bs→μμ normalisation;
- σ_th(M_h) = 0.99.

## 9. What this is, and what it is not

**It is:**
- a continuous scan of the only free plane;
- the first full-chain flavour and vacuum check;
- an input refresh to PDG 2026 and LHCb Nov 2026.

**It is not:** a selection of the realised point. Hurdle (A) stays open. The two live leads are:
1. computing tan β from m_b with a full Δ_b uncertainty (this decides Bs→μμ);
2. deriving the BvdBvS A-term normalisation and f₂ (this would turn the spectral line into a point).
