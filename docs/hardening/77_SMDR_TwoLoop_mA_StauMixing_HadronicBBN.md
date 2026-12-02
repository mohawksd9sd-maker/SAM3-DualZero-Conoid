# 77. Doc 76's leftovers: SMDR rerun, two-loop m_A, stau L–R mixing, hadronic BBN, doc 70 figure (exploratory)

**Date:** 1 December 2026 (America/Chicago)
**Originator of the SAM-3 / Dual-Zero framework, of candidate #10's setting and of the questions:** Shawn Dykes.
**Status:** exploratory and conditional, on exactly the doc 75/76 assumptions. The Dual-Zero regulator is unchanged.
**Code:** `experiments/doc77/`:
- `ss77.py` runs SOFTSUSY 4.1.13 at the doc 76 points with EWSB/Higgs loop order (Block SOFTSUSY 7) = 1 and 2, and reads the physical τ̃₁, χ̃⁰₁ (Block MASS);
- `rerun77.py` re-solves exact unification with Buttazzo-v4 and SMDR matching, and varies the SMDR matching scale;
- `bbn77.py` does the stau-mass update and the hadronic-BBN check;
- `fig77.py` makes the figure.

Results: `results_ss77.json`, `results_rerun77.json`, `results_bbn77.json`; log `log_rerun77.txt`.
**Figure:** `docs/hardening/figures/77_smdr_stau_bbn.svg` (and `.png` locally).
**Tests:** `tests/test_doc77.py` (no SOFTSUSY binary needed).
**Points:** the five doc 75/76 route-2 points (m₀/M½, A₀/M½) = (0.5, 0), (0.75, −0.2), (0.3, −0.6), (0.8, −0.6), (0, 0); α_s = 0.1180, μ > 0. Pulls use σ(M_t) = 1.218 GeV, σ(M_h) = 1.763 GeV around 172.5 / 125.1 GeV (repo convention).

Labels: **[D]** derived, **[U]** assumed, **[C]** chosen, **[F]** fitted, **[R]** read by eye from a published figure.

---

## Plain-language summary (for Shawn)

- **(a) SMDR rerun: done.** With SMDR matching (Martin–Robertson, arXiv:1907.02500; the repo's linearised fit to SMDR v1.3 `calc_fit` runs, doc 72) the five points give **M_t = 171.32–171.68 GeV and M_h = 124.08–125.01 GeV**. Buttazzo-v4 gives 171.36–171.69 and 125.76–126.67. **Both schemes keep all five points within 1σ in both masses**, but on opposite sides of 125.1 for M_h. The scheme gap is **1.63–1.71 GeV in M_h**, the same size doc 75 found. So doc 76 didn't shrink it, and it's still the biggest M_h error.
- **New and important: the SUSY scale fixed by unification depends on the scheme.** Exact unification needs M_S ≈ 16.6–19.0 TeV with Buttazzo-v4 but **10.1–11.2 TeV with SMDR**. That's a factor of about 1.7 from small differences in the SM couplings at M_t. Any number that scales with M_S (sparticle masses, the stau lifetime, the gravitino benchmark) carries this factor of 1.7.
- **(b) Two-loop m_A shift: small.** A correction to doc 76: its "one-loop EWSB" run actually used SOFTSUSY's one- *plus* two-loop tadpoles. Splitting them, the two-loop tadpoles raise m_A by **+2.8 to +4.2 %** and μ by under 0.1 %. They move M_h by **−0.013 to −0.019 GeV** and M_t by less than 0.01 GeV. Doc 76's numbers stand, and m_A ≈ 8 TeV stays far beyond the LHC A/H → ττ searches.
- **(c) Stau L–R mixing does *not* fix the charged-stau LSP.** The mixing angle is tiny, |θ| = 0.010–0.022. At TeV masses, m_τ(μ tan β − A_τ) is small next to m²_L − m²_E. The tree-level mixing lowers the stau by only 0.01–0.6 %. Including SOFTSUSY's loop corrections, the physical τ̃₁ is 1–12 % *lighter* than the unmixed value. **The stau stays the lightest MSSM sparticle at all five points** (m_χ̃/m_τ̃ = 1.06–4.44), so mixing makes the problem slightly worse. The gravitino-LSP route of doc 76 is still needed.
- **(d) Hadronic BBN.** Using Steffen's 4-body branching ratio and the 2018 Kawasaki–Kohri–Moroi–Takaesu bounds, both read by eye:
  - **Four points pass** at the benchmark m₃/₂, with both matchings.
  - **Point (0.3, −0.6) is marginal to excluded.** Its physical stau is 12 % lighter, so its lifetime roughly doubles to about 70 s, which lands on the hadronic "cliff" at about 60 s. It needs **m₃/₂ ≲ 20 GeV** in the worst case. With SMDR's lower M_S it is excluded at its benchmark (τ ≈ 300 s).
  - At m₃/₂ = 100 GeV, (0, 0) is also excluded (it needs m₃/₂ ≲ 90 GeV).
- **(e) Doc 70 figure.** The PNG on GitHub was the **pre-erratum** version (blob `06a0019`, from commit ebf36b3). The corrected one (local blob `28f18bc`) was never mirrored, because the GitHub API mirror only carries text files. Fix: `report_70_fig.py` now also writes **`docs/hardening/figures/70_susy_thresholds.svg`**, a text file, and that is published. The doc 77 figure is published as SVG for the same reason.

**What this is not:** a derivation of M_t or M_h. Everything rests on [U] SUSY in the spectral action, [U] BvdBvS-type universal soft terms, [C] μ > 0, [C] m₀ and A₀, and [U]+[C] a gravitino with a chosen mass.

---

## 1. SMDR rerun (item a)

Same physical spectrum ratios as doc 76's loop-corrected point (Block SOFTSUSY 7 = 2), unification re-solved for each matching:

| point | Buttazzo-v4: M_S / M_t / M_h | SMDR: M_S / M_t / M_h | SMDR, Q = M_S/2 … 2M_S: M_t ; M_h | scheme ΔM_h |
|---|---|---|---|---|
| (0.5, 0) | 18.6 TeV / 171.42 / 126.25 | 11.0 TeV / 171.38 / 124.53 | 171.02–171.67 ; 124.06–124.91 | 1.71 |
| (0.75, −0.2) | 19.0 / 171.36 / 126.46 | 11.2 / 171.32 / 124.75 | 170.95–171.61 ; 124.29–125.12 | 1.71 |
| (0.3, −0.6) | 16.6 / 171.69 / 125.76 | 10.1 / 171.68 / 124.13 | 171.35–171.94 ; 123.69–124.48 | 1.63 |
| (0.8, −0.6) | 17.5 / 171.50 / 126.67 | 10.4 / 171.46 / 125.01 | 171.11–171.74 ; 124.58–125.35 | 1.66 |
| (0, 0) | 18.2 / 171.51 / 125.78 | 10.8 / 171.48 / 124.08 | 171.13–171.75 ; 123.60–124.46 | 1.70 |

Pulls:
- **Buttazzo-v4:** M_t −0.66 to −0.94σ, M_h +0.38 to +0.89σ.
- **SMDR:** M_t −0.67 to −0.97σ, M_h −0.05 to −0.58σ.

The SMDR matching-scale band (±0.4 GeV in M_h, ±0.3 GeV in M_t) is the same size as doc 76's Buttazzo band.

**Reading.** M_t is scheme-stable to 0.05 GeV. M_h is not. With M_h = 125.1 and both schemes, the honest statement is **M_h = 124.1–126.7 GeV across points and schemes**, an error of about ±1 GeV, as before.

The M_S shift (×0.59 under SMDR) happens because exact unification is exponentially sensitive to the low-scale couplings. It is a real systematic of the "unification fixes M_S" step (doc 73) and is recorded here as such. **It is not removed by this doc.**

## 2. Two-loop tadpoles and m_A (item b)

SOFTSUSY at the same inputs, with Block SOFTSUSY 7 = 1 (one-loop tadpoles) and 7 = 2 (one + two-loop). m²_A/M²_S:

| point | tree | 1-loop | 1+2-loop | Δm_A (2-loop) | ΔM_h after re-solve |
|---|---|---|---|---|---|
| (0.5, 0) | 0.067 | 0.234 | 0.247 | +2.9 % | −0.014 GeV |
| (0.75, −0.2) | 0.047 | 0.211 | 0.225 | +3.3 % | −0.016 |
| (0.3, −0.6) | 0.099 | 0.227 | 0.245 | +4.0 % | −0.017 |
| (0.8, −0.6) | 0.050 | 0.208 | 0.226 | +4.2 % | −0.019 |
| (0, 0) | 0.090 | 0.252 | 0.266 | +2.8 % | −0.013 |

- The two-loop step is about 10 % of the one-loop lift, so the series converges.
- Doc 76's "±0.3 GeV for higher-order EWSB" [C] was conservative. The measured two-loop effect on M_h is 0.02 GeV.
- **Correction to doc 76's wording:** its `ewsb1L` variant was SOFTSUSY's tree → (1+2)-loop shift, not one-loop only. Its numbers are unchanged, since this table shows the difference is negligible.

## 3. Stau L–R mixing (item c)

Two checks:
- the tree-level 2×2 stau matrix, with SOFTSUSY's m_L3, m_E3, A_τ, μ, tan β and y_τ at M_S;
- SOFTSUSY's physical τ̃₁ (Block MASS: mixing plus one-loop self-energies).

| point | θ_LR | tree mixing factor | physical/unmixed | m_τ̃₁ (GeV, v4 M_S) | m_χ̃⁰₁/m_τ̃₁ |
|---|---|---|---|---|---|
| (0.5, 0) | −0.015 | 0.9996 | 0.988 | 4417 | 1.46 |
| (0.75, −0.2) | −0.010 | 0.9999 | 0.990 | 6101 | 1.06 |
| (0.3, −0.6) | −0.022 | 0.9942 | 0.878 | 1345 | 4.44 |
| (0.8, −0.6) | −0.012 | 0.9998 | 0.989 | 5321 | 1.12 |
| (0, 0) | −0.021 | 0.9982 | 0.968 | 2466 | 2.62 |

**Answer:**
- Mixing can only push τ̃₁ **down**, since level repulsion lowers the lighter eigenvalue. Here it is negligible.
- The loop corrections push it down further.
- So the charged-stau-LSP problem **is not fixed by mixing [D]**. The point closest to a neutral LSP is (0.75, −0.2), with a 6 % gap.
- A bino LSP at about 6 TeV from larger m₀ was not computed. A thermal TeV-scale bino would generically over-close, so it isn't pursued here, and that is a statement, not a computed result.

The gravitino-LSP route of doc 76 is still the only one consistent within the framework, since RPV is excluded there.

## 4. Hadronic BBN on the long-lived stau (item d)

**Inputs:**
- τ_τ̃ and Y_τ̃ = κ·10⁻¹³ (m/100 GeV), κ = 0.4–1.5, as in doc 76 (Feng–Su–Takayama; Pradler–Steffen), with the physical m_τ̃ from §3.
- **Hadronic branching ratio:** BR(τ̃_R → τ G̃ q q̄), m_qq̄ > 2 GeV, from Steffen, JCAP 0609:001 (hep-ph/0605306), Fig. 5 [R]. The envelope for m₃/₂ ≪ m_τ̃ gives 2.5×10⁻³ at 1.35 TeV and 6.5×10⁻³ at 6 TeV.
  - Steffen assumes m_B̃ = 1.1 m_τ̃. Our binos are 1.06–4.4× heavier, which should lower the BR, so this is conservative.
  - E_had = (0.1–0.5) m_τ̃ [C].
- **Bounds** from Kawasaki, Kohri, Moroi, Takaesu, PRD 97 (2018) 023502 (arXiv:1709.01211) [R], both read by eye, ±0.3 dex:
  - Fig. 12, u ū, m_X = 1 TeV, for the 4-body hadrons;
  - Fig. 13, τ⁺τ⁻, 1 TeV, for mesons from τ decay (n/p conversion, τ ≲ 100 s).
- One stau decay counts as half of an X → ττ decay with M = m_τ̃.
- Verdict per ratio of injection to bound: < 0.1 pass, 0.1–1 marginal, > 1 excluded.

| point | τ_τ̃ (benchmark m₃/₂) | hadronic ratio (κ, E_had range) | τ_τ̃ at m₃/₂ = 100 GeV | ratio | SMDR M_S: τ ; ratio | m₃/₂ max (worst case) |
|---|---|---|---|---|---|---|
| (0.5, 0) | 0.22 s | 0.002–0.04 pass | 3.5 s | 0.01–0.22 | 1.0 s ; 0.002–0.04 | > 300 GeV |
| (0.75, −0.2) | 0.045 s | 0.001–0.02 pass | 0.70 s | 0.02–0.29 | 0.21 s ; ≤ 0.02 | > 300 GeV |
| **(0.3, −0.6)** | **70 s** | **0.16–2.9 marginal/excl.** | 1.4×10³ s | 10–190 **excl.** | **295 s ; 0.8–14 excl.** | **≈ 20 GeV** |
| (0.8, −0.6) | 0.079 s | ≤ 0.013 pass | 1.4 s | 0.02–0.28 | 0.35 s ; ≤ 0.035 | > 300 GeV |
| (0, 0) | 3.8 s | 0.003–0.05 pass | 65 s | 0.7–12 **excl.** | 17 s ; ≤ 0.016 | ≈ 90 GeV |

The τ-meson (n/p) channel is ≤ 0.05 at every Buttazzo-v4 benchmark; under SMDR it is 0.06–0.23 (marginal) for (0.3, −0.6).

**Reading:**
- The gravitino route survives hadronic BBN at four of five points with the gaugino-mediation-like benchmark m₃/₂ ≈ 23–25 GeV [C].
- Point (0.3, −0.6) needs m₃/₂ ≲ 20 GeV. That is below its benchmark and inside the window where Ω_NTP is small. Under SMDR matching it is excluded at the benchmark.
- This is an order-of-magnitude check, not a recast. A proper one would fold Steffen's hadronic spectrum into the KKMT shower code.
- **Update (doc 81):** the yield κ = 0.4–1.5 was replaced by our own micrOMEGAs freeze-out yield on these spectra, κ = 0.14–0.45. The verdicts hold or loosen: (0.3, −0.6) becomes pass/marginal at its v4 benchmark, with m₃/₂ ≲ 29 GeV. The BBN bounds and BR are still [R].

## 5. Doc 70 figure (item e)

- **What was wrong:** GitHub carried the pre-erratum `70_susy_thresholds.png`. The erratum PNG was never mirrored, because the API mirror only takes text.
- **The fix:** `experiments/two_loop_pati_salam/report_70_fig.py` now also saves an SVG (add-only change). **`docs/hardening/figures/70_susy_thresholds.svg` is the current, post-erratum figure.** It is identical in content to the local PNG blob `28f18bc`.
- **What still needs doing:** a normal `git push` from a machine with credentials should also replace the stale PNG.

## 6. What changed and what did not

- **Changed.**
  - SMDR rerun done: M_h is 124.1–125.0 GeV with SMDR and 125.8–126.7 with Buttazzo, and all points are within 1σ in both.
  - M_S fixed by unification is scheme-sensitive by a factor of about 1.7 (new systematic).
  - The two-loop m_A shift is small (+3–4 %).
  - The stau stays the LSP after mixing (−1 to −12 % mass).
  - Hadronic BBN: four of five points pass; (0.3, −0.6) needs m₃/₂ ≲ 20 GeV.
- **Unchanged.**
  - M_t ≈ 171.3–171.7 GeV.
  - The about 1.7 GeV scheme spread in M_h.
  - The gravitino route is still needed.
  - Leptogenesis is still ruled out by T_R ≲ 2×10⁶ GeV.
  - The Dual-Zero regulator is untouched.
- **Not done.**
  - A full recast of hadronic BBN.
  - The bino-LSP alternative at larger m₀.
  - A three-loop/EFT treatment that would actually shrink the Buttazzo–SMDR gap, for example the full SMDR code inside the unification loop rather than the linearised fit.

*Credit: Shawn Dykes (originator). Computations: Grok Bot. External codes and data are cited where used. The faith layer of Shawn's framework is kept separate and is not used in any number here.*
