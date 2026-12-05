# Doc 97: The CPT-symmetric universe ("Big Bang = central junction"), recomputed and checked against 2025–26 data (calculation note)

**Date:** 4 December 2026 (America/Chicago)
**Originator of the questions and of the "Big Bang as the central zero" reading:** Shawn Dykes. The framework is Boyle, Finn & Turok (PRL 121 (2018) 251301; Ann. Phys. 438 (2022) 168767 = arXiv:1803.08930) and Boyle & Turok (arXiv:2302.00344) [R].
**Status:** calculation note. **Result: the dark-matter mass is reproduced. The massless-lightest-neutrino and r = 0 predictions are consistent with data but not yet testable. The dimension-zero-field tilt n_s = 0.958 is disfavoured at 3.2–5.5σ by 2025 CMB data. Not significant for us (it is someone else's model, and the result is negative).**
**Code:** `experiments/doc97/cpt97.py`. Results are in `results_cpt97.json` and `log_cpt97.txt`.
**Tests:** `tests/test_doc97.py`. Labels as in doc 96.

## Summary in plain words
- **Why this reading fits [AN].** The universe after the Bang is the CPT mirror of the universe before it. The Bang is the junction where the two sheets meet. It is never "empty": radiation passes straight through it.
- **Dark matter [D].** From first principles (the exact Landau–Zener pair creation plus the CPT-selected vacuum), a stable right-handed neutrino matches the observed dark matter at **M₁ = 4.9 × 10⁸ GeV**, which reproduces the published 4.8 × 10⁸. It interacts only gravitationally, so it cannot be tested.
- **Neutrinos [D].** The lightest neutrino is massless, which gives Σm_ν = 0.0588 eV (normal ordering) and m_ββ = 1.5–3.7 meV.
  - Consistent with DESI DR2 (< 0.0642 eV) and with KamLAND-Zen.
  - Not distinguishable from "normal ordering with a small m₁" until σ(Σm_ν) ≲ 0.005 eV, which is beyond the 2030s surveys.
- **Tensors.** r = 0 is consistent with r < 0.033–0.036 [I]. A detection by Simons Observatory, the South Pole Observatory or LiteBIRD (σ(r) ~ 10⁻³, 2030s [I]) would falsify it.
- **Primordial tilt (dimension-zero fields) [D].** With our own SM running, n_s = 1 − 7α₃(M_P)/π = **0.958**. 2025 data give 0.968–0.974 ± 0.003, so it is **3.2σ to 5.5σ off**. The predicted amplitude also falls 3× short if the measured tilt is used.
  - An independent 2026 critique reports a ghost in these fields [R: arXiv:2603.05683].
  - So the 2023 perturbation mechanism is strongly disfavoured. The CPT-universe core (DM, m₁ = 0, r = 0) survives.

## 1. Pair creation through the junction [D]
- A fermion of mass m in radiation domination has conformal-time mass μ(τ) = m a(τ) = γτ, with γ = m a′ = m √(π²g*/90)(aT)²/M̄_P.
- The mode equation is the Landau–Zener problem i∂_τu = [[γτ, p],[p, −γτ]]u. Its creation probability is |β|² = e^{−πp²/γ}.
- Integrated numerically: p/√γ = 0.2, 0.5, 0.8, 1.2 gives 0.881912 / 0.455939 / 0.133905 / 0.010847, against the exact 0.881911 / 0.455938 / 0.133906 / 0.010847.

## 2. Dark-matter mass [D]
- The CPT-selected vacuum has |β₊| = sin(λ/2), with sin λ = e^{−πp²/2γ} [R: BFT eq. (126)].
- So n a³ = (γ/π)^{3/2} (g_h/2π²) I, where I = ∫q²(1 − √(1−e^{−q²}))/2 dq = 0.12593 and g_h = 2 (Majorana).
- Then ρ_DM/s = m^{5/2}(π²g*/90)^{3/4} g_h I / (π^{3/2} 2π² (2π²/45) g*_s M̄_P^{3/2}).
- Setting this equal to Ω_c h² = 0.120 (ρ_DM/s = 4.373 × 10⁻¹⁰ GeV [I]) gives **M₁ = 4.92 × 10⁸ GeV** (g* = 106.75).

| variant | M₁ (GeV) |
|---|---|
| g* = 110.25 | 4.94 × 10⁸ |
| Ω_c h² = 0.118 | 4.89 × 10⁸ |
| in–out vacuum (not CPT) | 2.97 × 10⁸ |

- The 2.5 % offset from the published 4.8 × 10⁸ is consistent with their older Ω_c h² and g* inputs [U].
- It is a sharp number, but there is no way to test it (gravity-only couplings) [E].

## 3. Lightest neutrino massless [D]
- One ν_R is the stable DM, so only two ν_R give masses, and the lightest active neutrino is exactly massless [R].
- With NuFIT 6.0 normal ordering [I]: Σm_ν = √Δm²₂₁ + √Δm²₃₁ = **0.0588 eV**, and m_ββ ∈ [1.50, 3.72] meV.
- Inverted ordering with m₃ = 0 would give Σ = 0.1004 eV, which DESI DR2 + CMB excludes (< 0.0642 eV, 95 % [I]). So the framework requires normal ordering.
- Comparison with generic models: any normal-ordering model has Σ ≥ 0.0588, and this one sits exactly at the floor. Telling it apart needs σ(Σ) ≲ 0.005 eV [C]. Projected 2030s errors are ~0.015–0.02 eV [I]. Not decidable soon.

## 4. Primordial perturbations from dimension-zero fields [D vs I]
- Our two-loop SM gauge running from M_Z gives at M_Pl = 1.22 × 10¹⁹ GeV: α_Y = 0.0182, α₂ = 0.0203, α₃ = 0.0189. Boyle–Turok used 0.0181 / 0.0203 / 0.0189.
- From their eqs. (4), (13) and (15): c_β = −0.00308, P_R(k_P) = 8.7 × 10⁻¹¹, **n_s = 0.9579**. At M̄_P: n_s = 0.9564.
- Data comparison (pull = (data − prediction)/σ, at M_Pl):

| data set [I] | n_s | pull |
|---|---|---|
| Planck+ACT+SPT "CMB-SPA" (2025) | 0.9684 ± 0.0030 | **+3.5σ** |
| SPA + BICEP/Keck (arXiv:2512.10613) | 0.9682 ± 0.0032 | +3.2σ |
| ACT DR6 P-ACT-LB (2025) | 0.9743 ± 0.0034 | **+4.8σ** |
| CMB-SPA + DESI DR2 | 0.9728 ± 0.0027 | **+5.5σ** |
| Planck 2018, no running (for reference) | 0.9649 ± 0.0042 | +1.7σ |

- They compared against Planck with running (0.9587 ± 0.0056). With 2025 data and no running, the prediction fails.
- **Amplitude.** Self-consistent A_s = 1.26 × 10⁻⁹ (0.60 × measured). If the measured tilt is used instead, A_s = 6.5 × 10⁻¹⁰ (0.31 ×). Tilt and amplitude cannot both match.
- The extrapolation over about 63 e-folds of scale assumes n_s is exactly constant [R: their own caveat].
- **Verdict:** the 2023 dimension-zero mechanism is disfavoured at ≥ 3.2σ by every 2025 combination [D]. With the 2026 ghost/unitarity critique [R], the perturbation sector of the framework is in trouble. The CPT-mirror cosmology itself is not refuted.

## 5. Tensors
- The prediction is r = 0. Data: r < 0.036 (BK18), < 0.034 (SPA+BK 2025), < 0.033 (BK+SPTpol+SPT-3G+Planck+WMAP 2026) [I]. Consistent.
- A detection at σ(r) ~ 10⁻³ in the 2030s would falsify it [I].

## Failures and limits
- [E] The only sharp number that can be tested now (n_s from dimension-zero fields) fails.
- The surviving numbers are untestable (M₁) or not decidable before the late 2030s (Σ = 0.0588, r = 0).
- [U] Whether the n_s tension is already discussed in the literature was not checked.
- Not significant for this project: the result is negative, and the model is Boyle–Finn–Turok's, not ours. **No paper or post.**

---

## Add-on (doc 148, 5 December 2026): was the n_s tension already discussed?

**Not found in the sources searched.**
- **What was searched.** The 19 papers INSPIRE lists as citing arXiv:2302.00344 (abstracts). Full texts of the five closest: Cline–Hell 2603.05683, Bateman–Turok 2607.00096, Boyle–Turok–Vaibhav 2509.09346, Valtin–Ganz–Domènech 2604.27568, Buoninfante et al. 2412.08696. The ACT DR6 extended-models paper 2503.14454. The reviews Kallosh–Linde 2505.13646 and McDonough–Ferreira 2512.05108. None of these discusses the 0.958 vs 2025-data tension.
- **Their own comparison.** Boyle–Turok compared against Planck's 0.9587 ± 0.0056, with running treated as extra parameters, as noted in §4 above.
- **Caveat.** McDonough–Ferreira report that n_s shifts upward when DESI BAO data are added, most of all for ACT, tied to the CMB–BAO tension. So the +4.8σ/+5.5σ pulls above lean on that combination; the CMB-only +3.5σ does not.
- **Details and links:** doc 148 §D. This is a literature check, not a new calculation.
