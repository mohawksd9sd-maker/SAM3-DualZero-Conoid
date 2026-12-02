# 80. Where the 1.7 GeV Higgs matching spread comes from; stau-LSP options inside the model (calculation note)

**Date:** 1 December 2026 (America/Chicago)
**Originator of the SAM-3 / Dual-Zero framework, of candidate #10's setting and of the questions:** Shawn Dykes.
**Status:** calculation note, conditional on exactly the doc 75–77 assumptions (SUSY + one vector-like pair, Dual-Zero as regulator only). Not a derivation of the Standard Model masses.
**Code:** `experiments/doc80/` — `spread80.py` (swap one group of SMDR couplings into the Buttazzo-v4 matching at a time), `spread80_mw.py` (v4 evaluated at SMDR's own electroweak point), `lsp80.py` (SOFTSUSY m₀ scan for the LSP). Results `results_*.json`, logs `log_*.txt`. **Tests:** `tests/test_doc80.py`.
**Points:** doc 77's loop-EWSB spectra for (m₀/M½, A₀/M½) = (0.3, −0.6) and (0.5, 0). α_s = 0.1180.

Labels: **[D]** derived, **[U]** assumed, **[C]** chosen, **[R]** read from a published source.

## 1. Higgs matching spread

**Both matchings are linear fits of the MS-bar couplings at Q = M_t** (`open_routes_72/common.py`). At the same pole inputs (M_t = 172.5, M_h = 125.1, α_s = 0.1180) they differ by:

| coupling | SMDR − v4 |
|---|---|
| λ | +0.09 % |
| y_t | −0.10 % |
| g₃ | −0.15 % |
| g₂ | −0.025 % |
| g_Y | **+0.108 %** |
| y_b, y_τ | −1.8 %, −2.1 % |

**Decomposition [D].** Start from v4, swap one group to its SMDR value, re-solve exact unification for the same spectrum:

| swapped | (0.3, −0.6): M_S / M_t / M_h | (0.5, 0): M_S / M_t / M_h |
|---|---|---|
| none (v4) | 16.6 TeV / 171.69 / 125.76 | 18.6 / 171.42 / 126.25 |
| λ (+ its M_h inverse) | 16.6 / 171.69 / 125.71 | 18.6 / 171.42 / 126.19 |
| y_t (+ its M_t inverse) | 16.5 / 171.86 / 125.74 | 18.5 / 171.58 / 126.22 |
| y_b, y_τ | 16.6 / 171.70 / 125.77 | 18.6 / 171.42 / 126.25 |
| g₃ | 19.0 / 171.46 / 125.97 | 21.3 / 171.19 / 126.46 |
| g₂ | 15.0 / 171.70 / 125.48 | 17.0 / 171.42 / 125.99 |
| **g_Y** | **9.9 / 171.74 / 124.28** | **10.7 / 171.44 / 124.66** |
| all (= SMDR) | 10.1 / 171.68 / 124.13 | 11.0 / 171.38 / 124.53 |

**So the spread is not in how λ is extracted (≤ 0.06 GeV), not in y_t, and not in y_b/y_τ.** About 1.5 of the 1.6–1.7 GeV comes from the 0.1 % difference in g_Y(M_t). Exact unification turns that into a factor ~0.6 in M_S, and M_h follows ln M_S.

**Why g_Y differs [D].** The two fits use different electroweak inputs. The v4 fit is evaluated at its reference M_W = 80.384 GeV (the pipeline default). SMDR takes G_F, α, Δα_had and M_Z and **predicts M_W = 80.349843 GeV** (PDG convention) at this point (`open_routes_72/smdr/SMDR-1.3/log_172.5_125.1.txt`).

**Like-for-like comparison [D].** Evaluate v4 at SMDR's own M_W = 80.349843 (no other change, nothing chosen by M_h). Then g_Y differs by −0.000101 and g₂ by +0.000107, both about 4× smaller than before:

| point | v4 at M_W(SMDR): M_S / M_t / M_h | SMDR | method spread |
|---|---|---|---|
| (0.3, −0.6) | 7.9 TeV / 171.76 / 123.57 | 10.1 / 171.68 / 124.13 | **0.56 GeV** |
| (0.5, 0) | 8.9 / 171.44 / 124.06 | 11.0 / 171.38 / 124.53 | **0.47 GeV** |

**The method spread drops from 1.6–1.7 GeV to about 0.5 GeV once both use the same electroweak point.** The residual is mostly g₃ (−0.15 %) plus the remaining ~0.03 % in g₂, g_Y.

**What replaces it: the electroweak input.** With v4, M_W = 80.370 / 80.384 / 80.398 GeV gives:
- M_h = 124.91 / 125.76 / 126.55 at (0.3, −0.6);
- M_h = 125.40 / 126.25 / 127.04 at (0.5, 0);
- M_S = 12.2–25.2 TeV across that range.

That is **about 0.06 GeV of M_h per MeV of M_W**. The PDG 2024 world average is M_W = 80.3692 ± 0.0133 GeV [R] (PDG 2024 average, CDF 2022 excluded). Its error alone is ≈ ±0.8 GeV in M_h. The SM-predicted M_W (SMDR, 80.350) and the measured one (80.369) differ by 19 MeV, worth about 1.1 GeV.

**Honest status.**
- Method spread at fixed inputs: about 0.5 GeV (2 points checked, not all 5).
- The input choice (M_W measured vs M_W from G_F) and the M_W error are now the dominant M_h uncertainty, because unification fixes M_S from g_Y.
- Across both methods and M_W from 80.350 to 80.384: **M_h ≈ 123.6–126.7 GeV, M_t ≈ 171.4–171.8 GeV, M_S ≈ 8–19 TeV.** The spread is better understood, not narrowed in the quoted range.
- To reduce it further would need: one consistent electroweak input set fed to the same code at all steps (e.g. full SMDR inside the unification loop, not linear fits); the MSSM→SM gauge-coupling thresholds at M_S at the same order; and a decision, stated in advance, on which M_W definition is the input.

## 2. Charged stau LSP

Only options already inside the doc 75 assumptions:
- **R-parity violation: excluded [D]** by the BvdBvS spectral R-grading (doc 76).
- **Sneutrino LSP: not realised.** The τ-sneutrino is heavier than the stau at every scanned point (10.7–15.2 TeV vs stau 3.8–8.5 TeV).
- **Neutralino (bino) LSP from the existing boundary parameter m₀ [C].** SOFTSUSY scan at the (0.5, 0) point's M½ = 15.4 TeV, tan β = 58.8, Λ:
  - valid bino-LSP points exist only in a narrow window: m₀/M½ = 0.9 (A₀ = 0), and 0.9–1.0 (A₀ = −0.6). Bino 7.38–7.40 TeV, stau 1.02–1.14× heavier;
  - above that the points are invalid (charged-Higgs tachyon or unbounded-from-below potential);
  - the pole m_A there is only 2.1–3.9 TeV, back near the LHC ττ reach at tan β ≈ 59;
  - ~~overclosure taken from the CMSSM strip of arXiv:1404.5061~~ **Superseded by doc 81** (Shawn's rule: published math is not assumed for this model). micrOMEGAs on our own SOFTSUSY spectra, with stau coannihilation and standard radiation-era freeze-out, gives **Ω h² = 32–119** at these points and **≥ 17.5** anywhere in the bino window, so it overcloses [D];
  - these points were **not** re-solved with exact unification (M_t, M_h not computed there).
- **Gravitino LSP: still the only consistent route, and it is assumed [U] with a chosen mass [C]** (docs 76–77: 4 of 5 points pass hadronic BBN; T_R ≲ 2×10⁶ GeV). The new M_W sensitivity of M_S (×~2 over 28 MeV) feeds directly into the stau lifetime, so those BBN verdicts carry that uncertainty too.

**Verdict: nothing derived inside the model solves the charged-stau LSP.** A neutralino LSP needs a chosen m₀ in a narrow window and then overcloses (computed in doc 81: Ω h² ≥ 17.5); the gravitino route works only as an added assumption.

*Credit: Shawn Dykes (originator). Computations: Grok Bot. No paper or public write-up is implied by this note.*
