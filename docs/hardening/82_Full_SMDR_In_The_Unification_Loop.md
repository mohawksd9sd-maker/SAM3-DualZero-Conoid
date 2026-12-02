# 82. One electroweak input set, with full SMDR, inside the unification loop (calculation note)

**Date:** 1 December 2026 (America/Chicago)
**Originator of the SAM-3 / Dual-Zero framework and of the questions:** Shawn Dykes.
**Status:** calculation note, conditional on the doc 75–81 assumptions (SUSY + one vector-like pair at Λ, Dual-Zero as regulator only). Not a derivation of the Standard Model masses.
**Code:** `experiments/doc82/` — `inputs82_DECISION.md` (the M_W definition, fixed at 18:26 CT, before any of these M_h values were computed); `grid82.py` (SMDR v1.3 `calc_fit` on an (M_t, M_h) grid); `smdr82.py` (spline interpolation and inversion); `unif82.py` (exact unification, same five doc 77 spectra and the same `thr72` thresholds and 3-loop running as docs 77–81); `check_interp82.py`. Results `grid82_*.json`, `results_unif82_*.json`, `results_interp82.json`; logs `log_*82*.txt`.
**Tests:** `tests/test_doc82.py`.

Labels: **[D]** computed here for this model, **[U]** assumed, **[C]** chosen, **[I]** experimental input, **[R]** taken from a published source and not re-derived.

## 0. The M_W definition, fixed in advance

**Baseline, chosen before any doc 82 unification was run:** the inputs are (G_F, M_Z, α(0), Δα_had^(5)(M_Z), α_s(M_Z)), and **M_W is an output** [I, values from SMDR v1.3 `ReferenceModel.dat`].
Reasons, none of which refer to M_h (see `inputs82_DECISION.md`):
1. G_F and M_Z are measured far more precisely than M_W, and this is the standard SM-parameter set.
2. It is SMDR's native scheme, so one code supplies every MS-bar coupling at Q = M_t and inverts λ → M_h with the same inputs.
3. It keeps the experimental M_W tension out of the inputs.

**Input variations**, shown as sensitivity, not as a choice of result: the same loop with M_W used as an input instead of G_F, by re-solving G_F′ so that SMDR's M_W (PDG convention) equals 80.3559, 80.3692 (PDG 2024 average [I]), 80.3825 (±1σ about that average) and 80.384 (the old Buttazzo-v4 reference).

## 1. Method [D]

- Every MS-bar(Q = M_t) coupling, and the inverses M_t(y_t) and M_h(λ), come from **full SMDR v1.3 `calc_fit`**, not from the linear fits of docs 72–81. A 17 × 4 grid in (M_t, M_h) is interpolated with bicubic splines. Off-grid checks against direct `calc_fit` calls give relative errors ~10⁻⁹ or smaller; the inverted M_h agrees to ~10⁻⁷ GeV. (The old linear SMDR fit is off by up to ~4×10⁻⁴ in λ at the corners of the same points.)
- M_h from the downward run is fed back into the matching until |ΔM_h| < 0.01 GeV (2–3 iterations).
- The five spectra are the doc 77 `v4_ewsb2` points (loop EWSB, two-loop soft), unchanged.
- SM and MSSM running stay at three loops (`sm3=True`, `mssm3=True`), as in docs 77–81.

**Gauge-coupling thresholds at M_S are not at the same loop order.** `thr72.thresholds72` still uses the one-loop BGSS formulae (dg1–dg3) for g′, g₂ and g₃. The Higgs quartic has selected two-loop pieces (α_t α_s, α_t²) and y_t has the two-loop SQCD piece; those are already higher order than the gauge thresholds. The 3-loop running on either side of M_S is one order higher again. This is as far as the existing code goes. The one-loop gauge factors at Q = M_S are fg₂ ≈ 1.0042–1.0048 and fg₃ ≈ 0.9979–0.9989 (a 0.2–0.5 % shift). They are not re-derived here [R, BGSS].

A comparison matching, `v4mw`, evaluates the Buttazzo-v4 linear fit at the **same M_W** that the full-SMDR scheme uses (predicted, or imposed). It is a method comparison, not a second baseline.

**JSON note.** In `results_unif82_qvar.json` the field `M_S_phys` was written as Q × c, which is the physical M_S only for c = 1. For the Q = M_S/2 and Q = 2M_S runs, the matching scale is `M_S` and the physical scale is `M_S / c`. The tables below use that correction. The M_h, M_t and threshold values are unaffected. **Fixed in doc 83:** `unif82.py` now stores `M_S_phys = M_S / c`, and `results_unif82_qvar.json` was corrected in place (`res.M_S_phys` and the `hist[].M_S` entries now hold the physical M_S).

## 2. The five points, full SMDR, baseline (M_W is an output) [D]

M_W at the solution is 80.3427–80.3452 GeV, a few MeV below SMDR's 80.3498 GeV at the reference point (M_t, M_h) = (172.5, 125.1), because the solved (M_t, M_h) are lower.

| point | M_S [TeV] | M_t | M_h | M_W (output) |
|---|---|---|---|---|
| (0.5, 0) | 11.0 | 171.38 | 124.54 | 80.3432 |
| (0.75, −0.2) | 11.2 | 171.31 | 124.75 | 80.3427 |
| (0.3, −0.6) | 10.1 | 171.67 | 124.14 | 80.3452 |
| (0.8, −0.6) | 10.4 | 171.46 | 125.01 | 80.3435 |
| (0, 0) | 10.9 | 171.47 | 124.09 | 80.3440 |

**Baseline, full SMDR only: M_h = 124.09–125.01 GeV, M_t = 171.31–171.67 GeV, M_S = 10.1–11.2 TeV.**

## 3. M_W used as an input — sensitivity, not a choice of result [D]

| point | M_h / M_t / M_S [TeV] at M_W = 80.3559 | 80.3692 (PDG 2024) | 80.3825 | 80.384 |
|---|---|---|---|---|
| (0.5, 0) | 125.46 / 171.31 / 15.1 | 126.34 / 171.24 / 21.2 | 127.14 / 171.17 / 29.7 | 127.22 / 171.16 / 30.8 |
| (0.75, −0.2) | 125.69 / 171.25 / 15.6 | 126.56 / 171.18 / 21.8 | 127.34 / 171.11 / 30.5 | 127.43 / 171.10 / 31.7 |
| (0.3, −0.6) | 124.92 / 171.61 / 13.2 | 125.82 / 171.52 / 18.6 | 126.62 / 171.43 / 26.0 | 126.71 / 171.42 / 27.1 |
| (0.8, −0.6) | 125.89 / 171.40 / 14.2 | 126.75 / 171.32 / 19.9 | 127.53 / 171.25 / 27.9 | 127.61 / 171.24 / 29.0 |
| (0, 0) | 124.96 / 171.41 / 14.7 | 125.86 / 171.33 / 20.6 | 126.68 / 171.25 / 28.8 | 126.76 / 171.24 / 29.9 |

That is about **0.06 GeV of M_h per MeV of M_W**, as in doc 80. The PDG 2024 average 80.3692 ± 0.0133 GeV [I] alone moves M_h by about ±0.8 GeV at a given point. The gap between the G_F-implied M_W (~80.343 at the solution) and the measured 80.3692 is about 26 MeV, worth about 1.8 GeV.

## 4. Matching-scale variation (full SMDR, baseline inputs) [D]

Same physical spectrum, matched at Q = M_S/2 and Q = 2M_S, as in doc 77. Physical M_S stays within 2 % of the Q = M_S value.

| point | M_h at Q = M_S/2, M_S, 2M_S | ΔM_h |
|---|---|---|
| (0.5, 0) | 124.07 / 124.54 / 124.91 | −0.47 / +0.37 |
| (0.75, −0.2) | 124.30 / 124.75 / 125.12 | −0.45 / +0.36 |
| (0.3, −0.6) | 123.70 / 124.14 / 124.49 | −0.45 / +0.35 |
| (0.8, −0.6) | 124.58 / 125.01 / 125.35 | −0.43 / +0.34 |
| (0, 0) | 123.61 / 124.09 / 124.46 | −0.47 / +0.38 |

The Q-scale piece is about **−0.47 / +0.38 GeV**, close to doc 76's −0.37 / +0.29 (that was v4).

## 5. Method spread: full SMDR versus v4 at the same M_W [D]

| point | full SMDR M_h (baseline) | v4 at that M_W | spread | full SMDR at M_W = 80.3692 | v4 at 80.3692 | spread |
|---|---|---|---|---|---|---|
| (0.5, 0) | 124.54 | 123.65 | 0.89 | 126.34 | 125.35 | 0.99 |
| (0.75, −0.2) | 124.75 | 123.86 | 0.89 | 126.56 | 125.57 | 0.98 |
| (0.3, −0.6) | 124.14 | 123.31 | 0.83 | 125.82 | 124.86 | 0.95 |
| (0.8, −0.6) | 125.01 | 124.14 | 0.87 | 126.75 | 125.79 | 0.96 |
| (0, 0) | 124.09 | 123.21 | 0.87 | 125.86 | 124.87 | 0.99 |

**The method spread is 0.83–0.89 GeV at the baseline M_W, and 0.95–0.99 GeV at the PDG M_W.** That is larger than doc 80's 0.47–0.56 GeV, which was linear-SMDR versus v4 at a *fixed* M_W = 80.349843, and only at two points. Two reasons, neither of them a reduction:
- The self-consistent baseline M_W is ~80.343, about 7 MeV below 80.3498. v4's g_Y is more M_W-sensitive, so v4 drops by ~0.4 GeV relative to that fixed-M_W comparison, and the spread grows.
- The residual (full SMDR versus v4, after M_W is matched) is still ~0.8–1.0 GeV. It is mostly the same leftover as in doc 80 (g₃ and the remaining g₂, g_Y difference, plus now the difference between full SMDR and its linear fit). The one-loop gauge thresholds at M_S, which both methods share, do not cancel it.

## 6. Did the honest range narrow?

No. The previous quote (doc 80), already covering both methods and M_W from 80.350 to 80.384, was **M_h ≈ 123.6–126.7 GeV, M_t ≈ 171.4–171.8 GeV, M_S ≈ 8–19 TeV**.

What we have now, all five points:
- Full SMDR, baseline only: M_h 124.09–125.01, M_t 171.31–171.67, M_S 10.1–11.2 TeV. This slice is tighter, but it is not the honest range, because the M_W input was always supposed to be shown as a variation.
- Full SMDR across the stated M_W inputs (G_F-implied through 80.384): **M_h 124.09–127.61, M_t 171.10–171.67, M_S 10.1–31.7 TeV**.
- Including the v4 comparison at the same M_W, and the Q-scale band on the baseline: **M_h 123.21–127.61, M_t 171.10–171.76, M_S 7.3–31.7 TeV**.

The upper end is higher than 126.7 because (0.8, −0.6) was not in doc 80's two-point M_W scan, and because full SMDR sits ~0.9 GeV above v4 at the same M_W. The quoted range has **widened**, not narrowed. The internal method disagreement is better controlled (one EW set, full SMDR, all five points) but it is not smaller, and the M_W input still dominates.

## 7. Status

The loop now uses one pre-declared electroweak input set and full SMDR at every matching step. The remaining theory pieces that are not at the same order, and that still limit M_h, are the one-loop gauge thresholds at M_S and the residual ~0.9 GeV method difference versus v4. The experimental M_W uncertainty and the G_F-versus-measured-M_W gap remain larger than both.

Nothing here changes the charged-stau or gravitino conclusions of docs 80–81, and no paper is implied.

*Credit: Shawn Dykes (originator). Computations: Grok Bot.*
