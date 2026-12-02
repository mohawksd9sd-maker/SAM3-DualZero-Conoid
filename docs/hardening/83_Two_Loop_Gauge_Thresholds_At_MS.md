# 83. Two-loop gauge-coupling threshold logs at M_S (calculation note)

**Date:** 1–2 December 2026 (America/Chicago)
**Originator of the SAM-3 / Dual-Zero framework and of the questions:** Shawn Dykes.
**Status:** calculation note, conditional on the doc 75–82 setup (SUSY + one vector-like pair at Λ, Dual-Zero as regulator only). Not a paper. The result is not mathematically significant.
**Code:** `experiments/doc83/` — `inputs83_DECISION.md` (baseline fixed ~23:10 CT on 1 Dec, before any of these M_h values were computed); `gauge2l83.py` (two-loop logs from this model's field content); `check83.py`; `unif83.py` (the doc 82 unification loop, with `M_S_phys = M_S(Q)/c`); `run_chain83.sh`. Results `results_check83.json`, `results_unif83.json`; log `log_unif83.txt`. The doc 82 `grid82_base.json` is reused, not recomputed. Also: the `M_S_phys` storage bug in `experiments/doc82/unif82.py` and `results_unif82_qvar.json` is corrected here (M_h was never affected).
**Tests:** `tests/test_doc83.py`.

Labels: **[D]** computed here for this model, **[U]** assumed or not computed, **[C]** chosen or estimated, **[I]** experimental input, **[R]** taken from a published source and not re-derived.

## 0. Baseline, fixed in advance

Same electroweak inputs as doc 82 (`inputs82_DECISION.md`): SMDR v1.3 ReferenceModel G_F, M_Z, α = 1/137.035999178, Δα_had = 0.02783, α_s(M_Z) = 0.1180 [I]; **M_W is an output**. Same five doc 77 `v4_ewsb2` spectra, same 3-loop SM and MSSM running, same two-loop λ and y_t thresholds. The only physics change is in the gauge-coupling match at M_S, recorded in `inputs83_DECISION.md` before the runs.

M_W-input scheme variants were not rerun (not cheap). The doc 82 slope is reused when the honest range is discussed, and is labelled as such.

## 1. Two-loop logs, and what is not included [D, U]

The one-loop BGSS factors fg_i of `thr72` are kept. On top of them, the two-loop *logarithms* of stepwise decoupling are added [D]:

α_i⁻¹(MSSM, Q) = α_i⁻¹(MSSM, 1L BGSS) + δ₂_i,

δ₂_i = Σ_p (Σ_j b_ij^p g_j² − c_i^p) ln(m_p/Q) / (32π³).

The per-state coefficients b_i^p, b_ij^p and the Yukawa (including gaugino-Yukawa) traces c_i^p are derived in `gauge2l83.py` from the MSSM field content of this model — the vector-like pair lives at Λ, so it is not in the M_S threshold. Couplings in δ₂ are the 1L-thresholded MSSM values at Q. A vertex with several heavy fields is assigned the heaviest mass (a stepwise-decoupling approximation) [C]. Light and heavy Higgs states are split by s_β² / c_β². Spectrum masses are held fixed in units of the physical M_S; they are not run between thresholds [C, same convention as doc 77].

`check83.py` reproduces, from this field content, the repo's own one- and two-loop SM and MSSM gauge β-function coefficients, including the y_t, y_b and y_τ terms, to a relative error of ~10⁻¹⁴, and it reproduces the mass-log derivatives of the one-loop BGSS fg_i to 1.4 % (the remainder is BGSS's linearisation in α) [D].

**Not included, and set to zero in the baseline [U]:** two-loop non-logarithmic threshold constants, including the two-loop DR→MS gauge conversion and finite two-loop mass-ratio functions. A size estimate [C] of (α_i/4π)² · O(10) is of order 10⁻⁴ in fg_3, comparable to the logs that *are* included. Those constants are therefore not guaranteed to be smaller than the shift reported below.

## 2. The five points, full SMDR, baseline [D]

M_W at the solution is 80.3425–80.3450 GeV, as in doc 82. All twenty jobs (five points × {Q = M_S, M_S/2, 2M_S, and v4 at the same M_W}) succeeded.

| point | M_S [TeV] | M_t | M_h | M_W (output) | ΔM_h vs doc 82 |
|---|---|---|---|---|---|
| (0.5, 0) | 11.7 | 171.36 | 124.72 | 80.3431 | +0.18 |
| (0.75, −0.2) | 11.9 | 171.29 | 124.92 | 80.3425 | +0.17 |
| (0.3, −0.6) | 10.8 | 171.65 | 124.33 | 80.3450 | +0.19 |
| (0.8, −0.6) | 11.0 | 171.44 | 125.17 | 80.3433 | +0.16 |
| (0, 0) | 11.6 | 171.46 | 124.28 | 80.3439 | +0.19 |

The two-loop logs shift fg_1 by ~+10⁻⁵, fg_2 by ~+10⁻⁴ and fg_3 by ~−10⁻⁴ relative to the one-loop factors at the same point. The unification scale moves up by 0.65–0.74 TeV; most of the 0.16–0.19 GeV rise in M_h is from that higher M_S, not from a direct threshold on λ.

## 3. Q-scale band [D]

Physical masses fixed, matching scale Q = M_S/2, M_S, 2M_S (spectrum / c, same convention as docs 77 and 82).

| point | M_h at Q = M_S/2 / M_S / 2M_S | band vs central (doc 83) | band in doc 82 |
|---|---|---|---|
| (0.5, 0) | 124.32 / 124.72 / 125.03 | −0.40 / +0.31 | −0.47 / +0.37 |
| (0.75, −0.2) | 124.53 / 124.92 / 125.23 | −0.40 / +0.31 | −0.45 / +0.36 |
| (0.3, −0.6) | 123.94 / 124.33 / 124.62 | −0.39 / +0.29 | −0.44 / +0.35 |
| (0.8, −0.6) | 124.80 / 125.17 / 125.46 | −0.38 / +0.28 | −0.43 / +0.34 |
| (0, 0) | 123.87 / 124.28 / 124.60 | −0.41 / +0.32 | −0.47 / +0.38 |

The widest Q band shrank from −0.47 / +0.38 GeV to −0.41 / +0.32 GeV.

## 4. Method spread: full SMDR versus v4 at the same M_W [D]

| point | full SMDR M_h (baseline) | v4 at that M_W | spread | doc 82 spread |
|---|---|---|---|---|
| (0.5, 0) | 124.72 | 123.84 | 0.88 | 0.89 |
| (0.75, −0.2) | 124.92 | 124.05 | 0.88 | 0.89 |
| (0.3, −0.6) | 124.33 | 123.51 | 0.82 | 0.83 |
| (0.8, −0.6) | 125.17 | 124.32 | 0.85 | 0.87 |
| (0, 0) | 124.28 | 123.42 | 0.86 | 0.88 |

The method spread is 0.82–0.88 GeV, against 0.83–0.89 GeV in doc 82. It did not shrink in any useful way. The two-loop gauge logs are common to both matchings, so they were not expected to cancel the leftover g₃ / g₂ / g_Y difference between full SMDR and the Buttazzo-v4 fit.

## 5. Did the honest range narrow?

No. The pieces rerun here (baseline, the Q band, and v4 at the baseline M_W) run from **M_h 123.42–125.46**. The upper end of the doc 82 honest range, 127.61, came from the M_W = 80.384 input variant at (0.8, −0.6), which was not rerun. Reusing the doc 82 shift of +2.60 GeV from that point's baseline to M_W = 80.384 would put the new baseline 125.17 at about 127.8. The lower end moves only from 123.21 to 123.42 (the new v4 value at (0, 0)). The M_W input still dominates, and the honest range does not narrow.

## 6. What this is, and what it is not

The gauge thresholds at M_S are now at the same *logarithmic* two-loop order as the selected λ and y_t pieces, with the two-loop constants left at zero and marked unchecked. The Q band shrank by about 0.06 GeV on each side; M_h at the baseline moved up 0.16–0.19 GeV, mostly because M_S moved; the method spread and the honest range did not change in any way that matters. That is an expected-order correction, not a significant result.
