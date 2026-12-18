# Convergence work for the SAM-3 G₂ cone expansions (Phases 1–4)

*Shawn Lee Dykes (independent researcher, Booneville, Arkansas, USA). License: CC-BY-4.0.*

**Status: convergence of the formal tip expansions is open, neither proved nor refuted.** Nothing in this folder proves convergence or divergence, and no complete G₂ metric, conically singular G₂ manifold or gluing is constructed or claimed. Labels used in the reports: **[P]** proved, **[C]** / **[V]** computed or verified numerically, **[O]** open.

This folder collects the working record of the convergence investigation carried out on 11–12 December 2026, so that the computations behind the published summaries can be checked: the Phase 1 and Phase 2 reports with their engine and numerics, the Phase 3 report with its scripts, results and logs, and the Phase 4 report with its scripts and per-level results for orders N = 2 to 23 and the Route B results. The published write-ups are [`docs/13_convergence_and_small_divisors.md`](https://github.com/mohawksd9sd-maker/sam3-g2-flagcone/blob/main/docs/13_convergence_and_small_divisors.md) in the flag-cone repository and [`docs/11_phase4_convergence_route_b.md`](https://github.com/mohawksd9sd-maker/sam3-g2-s3s3cone/blob/main/docs/11_phase4_convergence_route_b.md) (with PDF) in the S³×S³-cone repository.

## Contents

| folder | contents |
|---|---|
| `phase1_phase2/` | `PHASE1_REPORT.md` (11 Dec 2026: literature, structural facts, Routes A/B/C, small-divisor evidence), `PHASE2_REPORT.md` (11 Dec 2026: K-reduction, solution-operator norms ‖T_j‖ for j ≤ 40, Route B recommended), `engine/` (the Phase 1–2 code: a copy of the released S³×S³ `checks/` and `vendor/`, plus `lean.py`, `validate_lean.py`, `tj_norms.py`, `tj_analysis.py`, `k_check.py`), `numerics/` (stored results and logs) |
| `phase3/` | `PHASE3_REPORT.md` (12 Dec 2026), `genreport.py` (writes that report from the results), `stark/` (Phase 3 scripts), `results/` (seed-pencil sectors skipped earlier, levels j = 7 and 8, ‖T_j‖ to j ≤ 60, small-divisor scans to j ≤ 10⁷, Route B window scan), `logs/` (run logs and the Windows launch scripts) |
| `phase4/` | `PHASE4_REPORT.md` (12 Dec 2026: actual nonlinear recursion to N = 23 and the Route B reduction), `genreport4.py`, `stark/` (Phase 4 scripts, including `nl_s3s3.py`, `mellin_routeB.py`, `hess_const.py`), `nl/` (`header.json`, `level_2.json` … `level_23.json`, `mellin_routeB.json`, `hessian_const.json`, and the report sections `sec_*.md`) |
| `SOURCE_MANIFEST.md` | every file, its source in the working package, SHA-256 hashes before and after publication, and each textual edit |

The Phase 4 working report (`phase4/PHASE4_REPORT.md`) is the source record behind the published Phase 4 document; the published document is a rewritten version with the same numbers and the same list of open items.

## Main findings (as recorded in the reports)

- Small divisors are present **[C]**: the distance from jλ₁ to the nearest indicial root tends to 0 along a subsequence, so the solution-operator norms ‖T_j‖ have no uniform bound, and a naive term-by-term majorant (Route A) does not close as it stands.
- The actual nonlinear recursion on C(S³×S³), computed for N = 2 to 23 **[C]**, shows that the worst-case small-divisor spikes do not appear in the real coefficients: at the near-resonant levels the actual gain is 290× to 9332× smaller than the model worst case. For N ≥ 4 the actual gain in every sector is ≤ 1.31.
- The growth ratios ‖η_N‖/‖η_(N−1)‖ rise from 1.6188 (N = 10) to 1.7581 (N = 23) with shrinking increments; the fits cannot yet distinguish a positive radius of convergence from radius 0. **Formal series convergence is not established and not refuted.**
- Route B (weighted Mellin resolvent plus a fixed point in weighted b-Sobolev spaces) avoids small divisors on a fixed non-indicial line Re λ = μ. On the exact cone, sup ‖T(2λ₁ + iτ)‖ = 4.0008 over the K-invariant sectors a = 2 to 60 **[C]**.
- The Phase 4 report says a background recursion job (`nl_s3s3.py 30`) was still running past N = 23 when it was written. No levels beyond N = 23 are in the saved files.

## What is still open (from section 6 of the Phase 4 report)

Existence of the K-invariant torsion-free G₂ deformation of the cone tip at rate λ₁ by Route B is **[O]**, conditional on Lemmas A, NB and K (and on Lemma G if the result is phrased in Fredholm language).

1. **Lemma A (uniform resolvent) [O].** sup over τ ∈ ℝ and over all sectors of ‖T(μ + iτ)‖ < ∞, for μ = 2λ₁ (K-family) and for μ in (λ₁, 2.520797) (full problem). Numerically the per-sector supremum tends to 1 (1.0072 at a = 60).
2. **Lemma NB (nonlinear admissibility with cutoff) [O].** For closed u small in H^k_μ, the source with the cutoff must be admissible, or the inadmissible part absorbed. The formal version is proved and verified.
3. **Lemma K (product constant) [O].** The explicit constant K_k in the product estimate for the weighted b-Sobolev spaces on (0,1] × S³×S³, k ≥ 4, which makes the contraction threshold ε₀ explicit.
4. **Lemma G (gauge) [O].** The sector-wise minimum-norm gauge must be equivalent to an elliptic slice, so that Lockhart–McOwen Fredholm theory applies literally.
5. **Lemma R-completeness [O] in general.** M(λ) degenerates only at γ-roots and T-singular rates, for all sectors. Verified for a+b+c ≤ 18 and for the K-family with a ≤ 120; not proved in general.
6. **Formal series convergence, as an independent check [O].** More levels (N ≥ 30 with an enlarged lean basis), or an analytic majorant that uses the observed suppression.

On the flag cone C(SU(3)/T²) itself, the dedicated Route B resolvent scan, the high-order nonlinear recursion, and the analogous lemmas remain **[O]**.

## Publication notes

- The files are the working records as saved, with only the edits listed in `SOURCE_MANIFEST.md`: local absolute paths of the computers used for the runs were replaced by the placeholders `<STARK-work-folder>` and `<work>/`, and one incidental side note in the Phase 3 report (and in its report-writing script) that named local folders was reworded without the folder names. No number, formula, table or mathematical statement was changed.
- The Phase 1 and Phase 2 reports describe themselves as internal planning notes written before publication; they are published here as part of the complete record, unchanged apart from the edits above.
- The Phase 3 and Phase 4 scripts locate the engine through relative paths of the original run layout (`../sam3-convergence/engine` beside `stark/`), and some scripts contain absolute paths of the original machines. They are included as the record of the computation; rerunning them may need those paths adjusted.
- The binary coefficient files `eta_N.pkl` mentioned in the Phase 4 file list were not part of the working package and are not included; the per-level JSON diagnostics are included.
