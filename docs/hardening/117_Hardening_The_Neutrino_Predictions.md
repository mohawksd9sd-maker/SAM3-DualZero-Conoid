# Doc 117: Hardening the neutrino predictions

**Originator:** Shawn Dykes, who asked for the neutrino check alongside the shape attack ("If you want to do the neutrinos, that's fine"). The Koide thread for charged leptons stays parked (docs 106–112).

- **Script:** `experiments/doc117/nu117.py`. It writes `results_nu117.json` and `log_nu117.txt`. Runtime is about 5 s (400 000 Monte Carlo draws, fixed seeds).
- **Tests:** `tests/test_doc117.py` (9 tests).
- **Labels:** [D] computed here · [R] literature, opened this run · [R2] secondary source only (search summary or conference slide, not the paper) · [I] measured input · [A] assumption · [E] failure or negative result · [U] unknown.

## Bottom line

- **Not significant.** The framework's neutrino numbers are: normal ordering, plus a lightest mass of about 0.36 meV, plus measured oscillation splittings. The geometry supplies only "three states". The single extra number (m₁) comes from the Koide relation, which is borrowed from the charged leptons and not derived (docs 106–112).
- **What Koide adds is invisible.** Compared with "normal ordering with m₁ = 0", Koide moves Σ by +0.37 meV, m_β by +0.008 meV and the m_ββ edges by about ±0.25 meV. Every planned cosmology or β-decay experiment has a resolution at least 40 times coarser. So **no experiment can test the Koide part of the neutrino prediction, now or in the planned future.**
- **What is testable is generic.** Normal ordering, Σ ≈ 0.059 eV, m_β ≈ 9 meV and m_ββ ≈ 1–4 meV would also follow from any model with normal ordering and m₁ ≲ 2 meV.
- **Bands** (NuFIT 6.0, normal ordering, Koide with −√m₁), 1σ and 3σ:

| quantity | central | 1σ | 3σ (Monte Carlo) | 3σ box (all corners) |
|---|---|---|---|---|
| m₁ (meV) | 0.364 | 0.353–0.375 | 0.331–0.396 | 0.325–0.402 |
| m₂ (meV) | 8.662 | 8.551–8.772 | 8.326–8.979 | – |
| m₃ (meV) | 50.13 | 49.94–50.34 | 49.51–50.77 | – |
| Σ (eV) | 0.0592 | 0.0589–0.0594 | 0.0584–0.0599 | 0.0582–0.0601 |
| m_β (meV) | 8.85 | 8.75–8.96 | 8.53–9.16 | 8.28–9.42 |
| m_ββ lower edge (meV) | 1.25 | 1.15–1.37 | 0.94–1.60 | 0.79–1.77 |
| m_ββ upper edge (meV) | 3.97 | 3.86–4.07 | 3.66–4.30 | 3.49–4.49 |

  The full m_ββ band over Majorana phases and the 3σ box is **0.79–4.49 meV**.

## 0. Inputs and provenance

**Oscillation data [R, I].** NuFIT 6.0 (arXiv:2410.05380v2, Table 1), re-read this run. Baseline is normal ordering with the IC24 + Super-Kamiokande atmospheric table, the best fit of that analysis:

| parameter | best fit | 1σ | 3σ range |
|---|---|---|---|
| sin²θ₁₂ | 0.308 | +0.012 / −0.011 | 0.275 → 0.345 |
| sin²θ₁₃ | 0.02215 | +0.00056 / −0.00058 | 0.02030 → 0.02388 |
| Δm²₂₁ (10⁻⁵ eV²) | 7.49 | ±0.19 | 6.92 → 8.05 |
| Δm²₃₁ (10⁻³ eV²) | +2.513 | +0.021 / −0.019 | +2.451 → +2.578 |

Three alternative input sets are propagated the same way, as a systematics check:
- **NuFIT 6.0, IC19 without SK** (same table, other variant) [R].
- **JUNO, 207.2 live days** (arXiv:2609.37895, posted 29 Sep 2026): sin²θ₁₂ = 0.3036 ± 0.0064, Δm²₂₁ = (7.388 ± 0.078)×10⁻⁵ eV², Δm²₃₁ = +2.509 (+0.027/−0.025)×10⁻³ eV² for normal ordering. θ₁₃ is taken from NuFIT 6.0 [R].
- **NuFIT 7.0, preliminary** (M. Maltoni, PIC 2026, 6 Oct 2026, conference slides, not a paper): θ₁₂ = 33.47°, Δm²₂₁ = 7.414×10⁻⁵, Δm²₃₁ = +2.512×10⁻³, θ₁₃ = 8.62°, with the quoted 1σ and 3σ offsets [R2]. The slides place JUNO in the global fit.

**Sampler [D].**
- Each parameter is drawn as z ~ N(0,1) and mapped through a piecewise-linear curve through the published (−3σ, −1σ, best, +1σ, +3σ) values. Both published intervals are therefore reproduced by construction, and the check passes at a maximum relative deviation of 3.7×10⁻⁴ (finite-sample noise).
- **Assumption [A]:** the four inputs are independent. NuFIT publishes correlations, and neglecting them is small here because every output depends mostly on Δm²₃₁ and Δm²₂₁, but it is not exact.
- δ_CP and θ₂₃ do not enter any of these observables.
- m_ββ is |Σᵢ mᵢUₑᵢ²| with the two Majorana phases free (NuFIT eq. 18). Its lower edge is max(0, 2·max term − sum of terms), its upper edge the plain sum. **This assumes Majorana neutrinos with light-neutrino exchange [A]. For Dirac neutrinos m_ββ does not exist.**

## 1. How Koide fixes m₁ [D]

**Condition [A].** Q = Σmᵢ / (Σ sᵢ√mᵢ)² = 2/3, the same relation as the charged leptons, with sᵢ = ±1 allowed per state (Brannen-style). Overall sign is irrelevant, so there are four sign patterns for each ordering.

**Normal ordering.** The masses are m₁, √(m₁²+Δm²₂₁), √(m₁²+Δm²₃₁), and the root is found by vectorised bisection for every Monte Carlo draw (and by a 1e-7…1 eV grid scan for the root count).
- **(+++) has no root.** At m₁ = 0, Q = 0.5853 < 2/3, and Q only falls as m₁ grows.
- **(−++) has exactly one root:** m₁ = 0.3642 meV, m = (0.364, 8.662, 50.13) meV, Σ = 0.05916 eV, m_β = 8.852 meV, m_ββ ∈ [1.252, 3.966] meV. This reproduces doc 105 and doc 112 exactly.
- **(+−+) and (++−) have no root.**
- **Sensitivity.** m₁ moves by +0.011 meV per +1σ of Δm²₂₁ and by −0.002 meV per +1σ of Δm²₃₁. So m₁'s band is dominated by the solar splitting, and JUNO's sharper Δm²₂₁ narrows it (3σ: 0.343–0.374 meV).

**Inverted ordering.** Only one root exists, with the minus sign on √m₃ (doc 107's branch):
- m₃ = 2.92 meV (3σ 2.88–2.95), m = (49.17, 49.93, 2.92) meV;
- **Σ = 0.1020 eV (3σ 0.1007–0.1033)**, m_β = 48.9 meV;
- m_ββ from 18.2 to 48.4 meV (3σ edges 14.6 and 49.0 meV).
- All other IO patterns, including all-plus, have no root.

**Alternative +√m₁ (all-plus) sign:** no solution for either ordering [E]. So "the sign of √m₁" is not a free dial. The minus sign is the only one that gives any normal-ordering root.

**Other input sets.** The Koide m₁ stays at 0.359–0.364 meV, Σ at 0.0590–0.0594 eV, m_β at 8.81–8.87 meV and m_ββ,max at 3.91–3.97 meV for all four normal-ordering sets. The prediction is stable against which fit is used.

## 2. What Koide adds beyond "normal ordering, m₁ = 0" [D]

| | NO, m₁ = 0 | NO + Koide | difference |
|---|---|---|---|
| Σ (meV) | 58.78 | 59.16 | +0.37 |
| m_β (meV) | 8.844 | 8.852 | +0.008 |
| m_ββ lower (meV) | 1.496 | 1.252 | −0.244 |
| m_ββ upper (meV) | 3.717 | 3.966 | +0.249 |

- The oscillation-data error on Σ itself is 0.24 meV (1σ), so Koide's shift is about 1.6σ of the *input* error but only **0.016 of Euclid+Planck's forecast σ(Σ) = 23 meV and 0.012 of Simons Observatory + DESI's 30 meV**.
- **m_ββ cannot vanish** because m₁ is below the cancellation funnel: with central mixing and free phases, m_ββ can be zero for a lightest mass between **2.35 and 6.45 meV**. The Koide value (0.36 meV) is below it. So "m_ββ > 0.9 meV" follows from "normal ordering and m₁ < 2.35 meV", not from Koide specifically [D].
- Reading the Σ limit back onto m₁: Σ = 0.0599 eV (top of the Koide 3σ band) corresponds to m₁ = 1.04 meV; Σ = 0.0642 eV (the DESI DR2 limit) to m₁ = 4.2 meV; Σ = 0.100 eV to m₁ = 21.8 meV. A m_β of 40 meV needs m₁ = 39 meV (Σ = 0.1425 eV) [D].

## 3. Comparison with current bounds (each opened this run)

### 3a. Cosmology: Σ

| analysis (ΛCDM + Σmν unless noted) | 95% limit | source |
|---|---|---|
| DESI DR2 BAO + CMB | **Σ < 0.0642 eV** (σ(Σ) = 0.020 eV); 3.0σ tension with the NO minimum 0.059 eV in the effective-mass analysis | arXiv:2503.14738 and Phys. Rev. D 112, 083513 (Constraints on neutrino physics from DESI DR2 BAO and DR1 full shape) [R] |
| DESI DR2 + CMB, w₀w_a CDM | Σ < 0.163 eV | same [R] |
| CMB-SPA (Planck + ACT DR6 + SPT-3G D1) + DESI | **Σ < 0.055 eV**; ΛCDM fits "rule out" the normal and inverted hierarchies at 96.6% and 99.9%; Δχ² of 5.1 (2.3σ) for moving Σ to zero versus the NO minimum | arXiv:2506.20707, eq. 106 and following text [R] |
| SPT-3G D1 lensing + CMB-SPA + DESI | Σ < 0.072 eV with the SPT + Planck + ACT lensing set; 0.067 eV with Planck + ACT lensing only; 0.058 eV with a MUSE-based lensing set (their footnote: the earlier ACT-based analysis gets 0.055 eV for that last combination, the difference being the optical-depth treatment) | arXiv:2608.31136 [R] |
| CMB-SPA + DESI + DES-Y5, NDI isocurvature allowed | 0.052 eV adiabatic, 0.057 eV with isocurvature; 0.092 eV with a hierarchy-informed prior | arXiv:2606.17994 [R] |
| Planck + SPT/ACT lensing + DESI (geometry/growth split) | Σ < 0.0597 eV; negative effective mass preferred (Σ_geo = −0.07 ± 0.10 eV) | arXiv:2610.20977 (14 Oct 2026) [R] |

**Reading.** The framework's Σ = 0.0592 eV (3σ 0.0584–0.0599) sits **5.0 meV below the DESI DR2 + CMB limit, 4.2 meV above the CMB-SPA + DESI limit, and 0.4 meV above the oscillation minimum 0.0588 eV**. The tension with the tightest cosmology is the same as for any normal-ordering model (the NO minimum is itself 3.8 meV above 0.055 eV). It does not discriminate the framework from anything else, and relaxing ΛCDM (w₀w_a) removes it. The IO Koide branch (Σ = 0.102 eV) is excluded by every ΛCDM limit above, but **not** by the w₀w_a limit 0.163 eV.

### 3b. Kinematic: m_β

- **KATRIN** (arXiv:2406.13516, Science 388 (2025) 180): m_ν² = −0.14 (+0.13/−0.15) eV², m_ν < 0.45 eV at 90% (Lokhov–Tkachov; 0.31 eV by Feldman–Cousins). Still the world's best at the 2026 talks I opened (Wiesinger 23 Jun 2026; Köhler 16 Nov 2026) [R, R2]. The full 1000-day dataset (231 million electrons) is taken. Statistical sensitivity is 0.28 eV, the target is below 0.3 eV, and **the final result is aimed at 2027** [R2].
- **I found and rejected one source:** a web page that quotes a "KATRIN final result m_β < 0.32 eV, arXiv:2602.09142". That arXiv number is an unrelated calcium-hydride ion paper, and the KATRIN collaboration slides from June and November 2026 say 0.45 eV. I did not use it.
- **Prediction m_β = 8.85 meV (3σ 8.5–9.2)** is **51× below** 0.45 eV. Project 8's stated goal is 40 meV (arXiv:2203.07349), still **4.5× above** the prediction, and I found no verified date for it.

### 3c. Neutrinoless double-beta decay: m_ββ (Majorana, light exchange)

| experiment | result | m_ββ limit | source |
|---|---|---|---|
| KamLAND-Zen 800 + 400 | T½ > 3.8×10²⁶ yr (¹³⁶Xe, 90%) | **28–122 meV** | arXiv:2406.11438, Phys. Rev. Lett. 135, 262501 [R] |
| LEGEND-200 + GERDA + MAJORANA | T½ > 1.9×10²⁶ yr (⁷⁶Ge, 90%) | 75–200 meV (frequentist, 12 NME calculations); 320 meV Bayesian ab-initio | arXiv:2505.10440 [R] |

- **Prediction m_ββ ≤ 4.3 meV (3σ)** is **6.5–28× below** KamLAND-Zen's range and 17–46× below LEGEND-200's.
- **LEGEND-1000** (design 3σ discovery sensitivity 1.3×10²⁸ yr, operation about 2030 if funded; the funding step CD-1 is not yet final) [R2]. Scaling LEGEND-200's limit as T^(−1/2) [A] gives about **9–24 meV**, still **2.1–5.6× above** the predicted upper edge. **No approved or proposed experiment reaches the predicted m_ββ band.** The nEXO CD-1 review is reported paused [R2].
- LEGEND-200 reported a background excess in the first year and redeployed in 2025 with a cleaner array (arXiv:2603.12884) [R].

### 3d. Mass ordering

- **NuFIT 6.0:** with the Super-Kamiokande table, normal ordering is preferred by Δχ² = 6.1; without it, the two orderings fit almost equally (abstract of arXiv:2410.05380) [R].
- **JUNO, 207.2 days** (arXiv:2609.37895): combined with Daya Bay and long-baseline constraints, **normal ordering is favoured at ≥ 2.1σ one-sided** over all δ_CP, Bayes factor 10.18. JUNO alone does not decide it [R].
- **NuFIT 7.0 preliminary:** Δχ²(IO−NO) = 5.0 (IC23) and 11.6 (IC24+SK) [R2].
- **No result establishes the ordering yet (Dec 2026).**
- **Projected:** JUNO reaches a median 3σ rejection of the wrong ordering after about 6.5 years × 26.6 GW (arXiv:2405.18008) [R]. Data taking began in August 2025, so the early 2030s [R2 for the start date]. Combined fits with DUNE and Hyper-Kamiokande are reported as pushing this toward 5σ about 2030–31 [R2, conference slides].

### 3e. Future Σ reach

- Euclid + Planck: σ(Σ) = 23 meV; Euclid alone 56 meV; about 4σ evidence for non-zero Σ if LiteBIRD and CMB Stage-IV are added (arXiv:2405.06047) [R].
- Simons Observatory (enhanced LAT) with DESI BAO: σ(Σ) = 0.03 eV, or 0.015 eV with a tight optical-depth prior [R2].
- CMB-S4: DOE and NSF ended support in July 2025 [R2]. So it cannot be counted on as a timeline item.

## 4. Falsifiers

"Branch" means a framework branch from §1. The normal-ordering Koide branch is called NO-K and the inverted one IO-K.

| observation | what it kills | which experiment, rough timeline | realistic? |
|---|---|---|---|
| **Inverted ordering established** | NO-K dies. IO-K survives with Σ = 0.102 eV, which today is excluded by ΛCDM cosmology but not by w₀w_a. So this alone does **not** falsify the framework; it moves it to the IO branch and makes the cosmology conflict worse | JUNO ≥ 3σ in the early 2030s; DUNE, Hyper-K, KM3NeT/ORCA sooner or comparable | Yes, this is the most decisive near-term test of the normal-ordering branch. Current data go the other way (≥ 2.1σ for NO) |
| **0νββ detected at m_ββ ≳ 10 meV** | NO-K (upper edge 4.3 meV, 3σ). IO-K's range (14.6–49 meV) would fit | LEGEND-1000, KamLAND2-Zen, nEXO; scaled reach 9–24 meV, about 2030+ if funded | Possible only if the true value is large. A *null* result at 10–20 meV would *kill IO-K* and leave NO-K untouched |
| **Σ detected well above the band** | NO-K, once Σ ≳ 0.09 eV at a significance that Euclid or Simons Observatory can reach (σ about 15–30 meV). m₁ = 4 meV already gives Σ = 0.0642 eV, so cosmology cannot resolve m₁ below about 10 meV | Euclid + Planck about 2030, DESI DR3 and Simons Observatory | Only for a gross deviation |
| **Σ measured below the oscillation minimum 0.0588 eV, robustly** | The *entire* three-neutrino normal-ordering family, including NO-K. Currently CMB-SPA + DESI gives 0.055 eV at 95% (2.3σ for Σ → 0 in that analysis) | DESI DR3, Simons Observatory, Euclid | Not a test of this framework alone: it hits every model with these oscillation parameters, and the favoured readings are a dark-energy or systematics issue |
| **m_β measured above 9.2 meV** | NO-K (3σ top 9.2 meV). A m_β of 40 meV would need m₁ = 39 meV; IO-K (48.9 meV) would fit | Project 8 Phase IV goal 40 meV; KATRIN cannot (final about 0.3 eV, 2027) | No planned experiment is sensitive to 9 meV |
| **m₁ ≠ 0.36 meV** | Koide's contribution | Impossible to measure: the Koide shift in Σ is 0.37 meV, in m_β 0.008 meV | **No** |
| **Δm²₂₁ or Δm²₃₁ moves** | Shifts m₁ by +0.011 meV per σ of Δm²₂₁. Irrelevant for tests | JUNO is already at 1.1% on Δm²₂₁ | Not a test |
| **Dirac neutrinos** | No m_ββ at all; the m_ββ band is moot | any limit that rules out Majorana mass | not accessible |

**The honest summary:** the only claim with a real near-term test is "normal ordering" (JUNO, DUNE, Hyper-K, KM3NeT/ORCA), which is a generic claim and is currently favoured by about 2σ. The Koide-specific content (m₁ = 0.36 meV and the specific IO alternative) has no experiment that can touch it.

## 5. Free choices, counted honestly [D]

- **Discrete:**
  - Ordering: 2 options.
  - Sign pattern for √m: 4 options.
  - That is **8 branches**. Only **2 have any Koide root**: NO with (−++) and IO with (++−).
  - Of those, only **1 survives** the DESI DR2 + CMB ΛCDM limit, and it is the one with Σ near the oscillation minimum.
- **Continuous:** 0 fitted. Q = 2/3 is not fitted here. It is borrowed from the charged leptons and has not been derived (docs 106–112).
- **Data inputs:** 4 (θ₁₂, θ₁₃, Δm²₂₁, Δm²₃₁). Outputs: m₁, Σ, m_β and the m_ββ band.
- **Phases:** 2 Majorana phases, free. They only fill the m_ββ band, which is already included. δ_CP is not used.
- **Post-hoc selection:** the sign and the ordering were chosen after seeing that only one NO pattern gives a root and that DESI excludes the IO root (doc 107). The existence of a root in 2 of 8 branches is not itself a test.
- **Scope:** the Koide relation here is applied to neutrino *masses* with a negative square root for one state. That sign has no derived meaning in this framework [A]. It is a convention that makes a root exist.

## 6. What a confirmation would and would not mean

- **Would mean:** the ordering is normal, the lightest neutrino is very light (below about 2 meV), and the sum of masses is close to the oscillation minimum.
- **Would not mean:** that Koide holds for neutrinos, that the three-zero or G₂ geometry is right, or that SAM-3 is preferred over any other model with a very light lightest neutrino. Those inputs give the same Σ, m_β and m_ββ within the Koide-vs-zero shift in §2, which no experiment resolves.
- **A single clean confirmation is therefore weak evidence for the framework:** it matches the generic expectation of normal ordering and m₁ ≈ 0.
- **A disconfirmation of the *normal-ordering* part** (inverted ordering established, or an 0νββ signal at 10–50 meV) would be informative for the branch choice, and the IO branch would then face the cosmology conflict.

## 7. Failures and caveats [E/U]

- Koide for charged leptons is not derived from the geometry (docs 106–112), so everything here inherits that gap. The "borrowed" Q = 2/3 is the one bridge between the geometry's three states and any number.
- The inputs are treated as independent and Gaussian-like (through the published 1σ/3σ points). NuFIT's non-Gaussian tails and correlations beyond those points are not modelled.
- The NuFIT 7.0 numbers come from conference slides (preliminary) and should be updated when the paper appears.
- Experimental timelines for LEGEND-1000, nEXO, Project 8, DUNE, Hyper-K, KM3NeT/ORCA and Simons Observatory come from secondary sources marked [R2]. They are rough and funding-dependent, and I did not verify them from a primary document.
- The LEGEND-1000 reach of 9–24 meV is my scaling of the LEGEND-200 limit by T^(−1/2) [A], not a published figure.
- This doc does not touch the neutrino seesaw of doc 95 (M_R3 ≈ 1.3–1.6×10¹⁴ GeV); its low-energy consequences (normal ordering, m_ββ ≤ 6.5 meV with a free lightest mass 0.1–4.2 meV) overlap this doc's band and likewise do not separate SAM-3 from generic seesaw models.

## 8. Verdict

**Not significant.** Nothing here is a new, sharp, checkable prediction beyond Koide plus data. The numbers are stable and solid as a normal-ordering benchmark: m₁ = 0.364 (0.331–0.396) meV, Σ = 0.0592 (0.0584–0.0599) eV, m_β = 8.85 (8.5–9.2) meV, m_ββ in 0.9–4.3 meV. The only near-term test is normal versus inverted ordering. **No paper and no public post.**
