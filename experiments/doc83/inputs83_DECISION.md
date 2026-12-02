# Doc 83 input decision (fixed before any doc 83 M_h was computed)

Written 2026-12-01 ~23:10 CT, before any doc 83 unification run.  Framework and questions: Shawn Dykes.

Labels: [I] external input, [D] decision, [C] computed here, [U] unchecked.

1. EW / SM inputs: identical to doc 82 baseline (`experiments/doc82/inputs82_DECISION.md`): SMDR v1.3 ReferenceModel
   G_F, M_Z, alpha = 1/137.035999178, Delta alpha_had = 0.02783, alpha_s(M_Z) = 0.1180 [I]; M_W is an OUTPUT.
   The doc 82 full-SMDR grid `grid82_base.json` is reused unchanged (not recomputed) [D].
2. Spectra: the same five doc 77 `v4_ewsb2` spectra (r2_0.5_0, r2_0.75_-0.2, b2_0.3_-0.6, b2_0.8_-0.6, b2_0_0) [D].
   Running: 3-loop SM and 3-loop MSSM (thr72 FULL), unchanged.  lambda, y_t thresholds unchanged (2L as in doc 77).
3. Change in doc 83 (the only physics change) [D]: gauge-coupling thresholds at M_S get the two-loop
   LOGARITHMS on top of one-loop BGSS fg1..fg3:
   alpha_i^-1(MSSM) = alpha_i^-1(MSSM, 1L BGSS) + delta2_i,
   delta2_i = sum_p (sum_j b^p_ij g_j^2 - c^p_i) ln(m_p/Q) / (32 pi^3),
   with b^p_ij, c^p_i derived in `gauge2l83.py` from the field content and CHECKED (`check83.py`) against the repo's
   own full SM and MSSM two-loop gauge RGE coefficients and the one-loop BGSS log structure [C].
   Couplings in delta2 are the MSSM ones at Q (g_i after 1L threshold, y_t/s_b, y_b/(c_b(1+Delta_b)),
   y_tau/(c_b(1+Delta_tau))).  Light/heavy Higgs split by s_b^2 / c_b^2.  A vertex with several heavy states gets the
   heaviest mass (stepwise-decoupling approximation) [D].
4. NOT included (set to zero) [U]: two-loop non-logarithmic threshold constants, including the two-loop DR->MS
   gauge conversion and finite two-loop mass-ratio functions; no running of the spectrum masses between the states
   (physical masses fixed, as in doc 77).  Their possible size is estimated separately, not added to the baseline.
5. Q variation: Q = M_S/2 and 2 M_S with spectrum masses / c (doc 77/82 convention).  Stored M_S_phys = M_S(Q)/c
   (fixes the doc 82 Q*c storage bug).
6. Method spread: v4 (Buttazzo-fit) matching evaluated at the full-SMDR M_W, as doc 82, with the same 2L gauge
   thresholds.  M_W-input scheme variants: NOT rerun (each is a further 5 x ~10 min; doc 82 slope reused) [D].
