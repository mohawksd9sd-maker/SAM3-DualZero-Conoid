# 87. The stau's hadronic branching ratio and our own hadronic-BBN constraint (calculation note)

**Date:** 4 December 2026 (America/Chicago)
**Originator of the SAM-3 / Dual-Zero framework and of the questions:** Shawn Dykes.
**Status:** calculation note on top of docs 84–86 (gravitino LSP [U] with free mass [C]; τ̃₁ NLSP, cτ ≥ km). Not a paper; not significant.
**Code:** `experiments/doc87/`:
- `br87.py` and `run_br87.py`: 4-body amplitude, BR and dBR/dQ. Output: `results_br87.json`, `log_br87.txt`.
- `pythia87.py`: PYTHIA 8.318 hadron yields. Output: `results_pythia87.json`, `log_pythia87.txt`.
- `inj87.py`: the nucleon cascade, injection and the m_G scan. Output: `results_inj87.json`, `log_inj87.txt`.
- `alterbbn_inj_patch87.diff` and `inj_bbn.c`: our source-term patch and driver for AlterBBN (v1.4-based).

**Tests:** `tests/test_doc87.py`.

Labels: **[D]** computed here, **[U]** assumed, **[C]** chosen, **[I]** measured input or published experimental limit, **[R]** published theory number, not re-derived (citation-only).

This doc replaces the last two citation-only hadronic items in docs 77/84:
- the by-eye stau hadronic BR [R];
- the KKMT hadronic-BBN curves [R], which set the doc 84 gravitino ceiling.

## 1. Hadronic branching ratio τ̃_R → τ G̃ q q̄ [D]

**Couplings.** Goldstino non-derivative couplings, with F = √3 m_G M̄_P [R, standard]:
- τ̃–τ–G̃ Yukawa m²_τ̃/F;
- B̃–G̃–B vertex C[q̸, γ^μ] with C = M₁/(2√2 F). We fix the normalisation by computing Γ(B̃→G̃γ+G̃Z) = M₁⁵/(16πF²) ourselves; the ratio check is exactly 1.

**Diagrams.**
- stau emission;
- tau emission;
- bino exchange.

The full current couples to B = c_W A − s_W Z, and q q̄ is attached through γ*/Z.

**Rate.** dΓ/dQ² = Γ₃^{(−g)}(Q) · Q² Σ_q N_c(|A_q|²+|B_q|²)/(12π²)·(1+α_s/π). The Ward identity Q_μ J^μ = 0 holds to 10⁻¹⁰.

**Inputs.**
- α = 1/128, s²_W = 0.2312, α_s(M_Z) = 0.118 [I].
- Quark thresholds.
- Q_min = 2 GeV [C]; Q_min = 1 GeV adds 3–8 %.
- The relative sign η of the bino-exchange term is not fixed by us, so we bracket it as η = ±1.
- A 1 TeV stau with M₁ = 1.1 TeV gives 1.4–1.9 × 10⁻³, consistent with the published curve (Steffen-type) [R, used only as a check].

| point | m_τ̃ [GeV] | M₁ [GeV] | BR_had (η = +1) | BR_had (η = −1) | doc 77 by-eye |
|---|---|---|---|---|---|
| (0.5, 0) | 2776 | 4054 | 3.56 × 10⁻³ | 3.97 × 10⁻³ | 1–6 × 10⁻³ [R] |
| (0.75, −0.2) | 3806 | 4044 | 4.34 × 10⁻³ | 4.97 × 10⁻³ | " |
| (0.3, −0.6) | 873 | 3873 | 1.29 × 10⁻³ | 1.55 × 10⁻³ | " |
| (0.8, −0.6) | 3354 | 3765 | 3.98 × 10⁻³ | 4.52 × 10⁻³ | " |
| (0, 0) | 1572 | 4119 | 2.33 × 10⁻³ | 2.65 × 10⁻³ | " |

- The table is at m_G = 1 GeV, Q > 2 GeV. Up to the doc 84 m_G ceilings the BR changes by less than 2 %.
- The spectrum dBR/dQ is stored per point. It peaks at the Z, with a long tail to Q ≈ m_τ̃.
- Every decay (rate 1, not BR_had) also gives a τ lepton. Its hadronic decays are counted separately (§2).

## 2. Hadron yields [D, PYTHIA 8.318]

**qq̄ events.** e⁺e⁻ → γ*/Z → q q̄ at √s = Q for 12 values of Q from 2 to 3600 GeV, with 3000 events each and the default Monash tune [C]. Per event:

| Q [GeV] | n | n̄ | p | p̄ | π⁺ | π⁻ | K⁻ |
|---|---|---|---|---|---|---|---|
| 2 | 0.008 | 0.008 | 0.02 | 0.02 | 0.86 | 0.86 | 0.15 |
| 91.2 | 0.53 | 0.51 | 0.51 | 0.53 | 8.4 | 8.3 | 1.17 |
| 1000 | 1.49 | 1.46 | 1.42 | 1.44 | 21.4 | 21.3 | 2.67 |
| 3600 | 2.35 | 2.27 | 2.31 | 2.39 | 33.3 | 33.2 | 4.03 |

- We also store neutron kinetic-energy spectra.
- The qq̄ system is boosted to the stau rest frame with γ = 0.6 (m² + Q²)/(2mQ) [C, average over the three-body kinematics].

**τ decays (e⁺e⁻ → τ⁺τ⁻).**
- Per τ: π⁺ 0.48, π⁻ 0.48, K⁻ 0.011, no nucleons.
- Charged hadrons carry 27 % of E_τ, neutrinos 45 %, and the remainder is electromagnetic.
- For τ̃ the τ⁻ decay products are used and π⁺ and π⁻ are summed; at these energies the yields are charge-symmetric.

## 3. Injection into BBN [D, simplified, with [C]/[I] inputs]

1. **Charged particles** (p, p̄, π±, K±) stop electromagnetically before any nuclear interaction while T ≳ 20 keV (t ≲ 3×10³ s). Our ratio of stopping time to collision time is 10⁻⁸ at 1 MeV, 8×10⁻⁴ at 30 keV and 3.9 at 10 keV.
   - Stopped π⁺/π⁻/K⁻ convert n → p and p → n with thermal σv:
     - 1.7 mb (π⁺n);
     - 1.5 mb × Coulomb–Sommerfeld factor (π⁻p);
     - 0.5 × 10 mb (K⁻p);
     - [I, Reno–Seckel-type data, ±30 %].
   - The conversion competes with π/K decay.
   - Stopped p̄ and n̄ annihilate on p : n : ⁴He with weights 1 : 1 : 2.52 [I]. Annihilation on ⁴He gives T or ³He with equal probability [C].
2. **Neutrons** (and n̄ before annihilation) undergo a recursive cascade, down to 20 MeV [C]:
   - np and n⁴He elastic and inelastic cross-section fits [I, ±30 %];
   - 0.30 D, 0.35 T and 0.35 ³He per ⁴He breakup [C; varied 0.15–0.60];
   - the survivors thermalise and enter the network as free neutrons.
   - Per primary neutron, ⁴He destroyed / thermal neutrons surviving: 1 GeV: 0.57 / 0.80; 10 GeV: 0.60 / 0.28; 100 GeV: 0.60 / 0.09.
3. **Electromagnetic energy** (γ, e from τ and π⁰) cannot photodissociate anything while E_C = m_e²/(22T) < 2.22 MeV, which holds until T = 5.3 keV, t = 4.7 × 10⁴ s [D]. Every combined ceiling below has τ ≤ 1.5 × 10³ s.
4. **Network.** AlterBBN with our source terms added inside its implicit step: decays per baryon R(t) = n_X0 e^{−t/τ}/τ, with n_X0 = Y_τ̃(doc 81/84)/(n_b/s).
   - ⁴He breakup is scaled to the ⁴He abundance at time t, since there is no ⁴He before about 200 s.
   - Settings: η = 6.10 × 10⁻¹⁰, N_ν = 3.046, τ_n = 879.4 s [I].
   - SBBN output: Yp = 0.2470, D/H = 2.454 × 10⁻⁵, ³He/H = 1.03 × 10⁻⁵, ⁷Li/H = 5.4 × 10⁻¹⁰.
   - Criterion [C]: Yp < 0.2529 (Aver et al. +2σ [I]), |Δ(D/H)|/(D/H) < 6 % (Cooke et al. [I] plus rate error), and ³He/D < 1.0 [I/C].
5. **Variants.**

| variant | η | D fraction | σ(n⁴He) | ⁴He-breakup yields |
|---|---|---|---|---|
| nominal | +1 | 0.30 | ×1.0 | — |
| conservative | −1 | 0.60 | ×1.3 | — |
| optimistic | +1 | 0.15 | ×0.7 | — |
| stress test | −1 | — | — | ×10 or ×100 |

The ×100 stress test is the size of the discrepancy found in §5.

## 4. Results: m_G ceilings, lifetime windows, T_R [D]

D/H is the binding abundance everywhere.

**Hadronic ceiling alone.** m_G in GeV with τ at the ceiling:

| point | nominal | conservative | optimistic | ×10 | ×100 | doc 84 (cited curves) |
|---|---|---|---|---|---|---|
| (0.5, 0) | 304 (346 s) | 246 (223 s) | 379 (553 s) | 286 | 198 (143 s) | 109 |
| (0.75, −0.2) | 572 (264 s) | 474 (177 s) | 710 (428 s) | 573 | 378 (110 s) | ≥ 255 |
| (0.3, −0.6) | none below 436 (τ > 10⁴ s, outside model) | same | same | 70 (5.8 × 10³ s) | 21.7 (546 s) | 13.8 |
| (0.8, −0.6) | 467 (326 s) | 379 (209 s) | 579 (524 s) | 441 | 301 (130 s) | 188 |
| (0, 0) | 163 (1.7 × 10³ s) | 97 (583 s) | none below 786 (outside model) | 96.5 | 78.8 (385 s) | 33.9 |

**Combined ceiling.** The combined ceiling is the minimum of three limits:
- the hadronic ceiling (this doc);
- the CBBN limit τ < 1.1–1.5 × 10³ s (doc 86, our own, conservative);
- Ω_NTP < 0.120 (doc 84).

The window is 0.1 GeV < m_G < ceiling. T_R max is the largest reheating temperature that still allows Ω_G = Ω_DM (doc 84 machinery).

| point | combined m_G ceiling [GeV], nominal (band) | τ max [s] | set by | T_R max for DM [GeV] | doc 84: ceiling / T_R max |
|---|---|---|---|---|---|
| (0.5, 0) | 304 (246–370) | 346 (223–524) | hadronic (Ω_NTP if optimistic) | 1.19 × 10⁷ | 120.5 / 5.6 × 10⁶ |
| (0.75, −0.2) | 256.8 | 50 | Ω_NTP | 5.75 × 10⁶ | 254.8 / 5.75 × 10⁶ |
| (0.3, −0.6) | 35.5 | 1.47 × 10³ | CBBN (doc 86) | 7.0 × 10⁵ | 13.8 / 9.8 × 10⁴ |
| (0.8, −0.6) | 356 | 184 | Ω_NTP | 1.31 × 10⁷ | 188.1 / 1.16 × 10⁷ |
| (0, 0) | 147 (97–147) | 1.37 × 10³ (583–1367) | CBBN; hadronic if conservative | 1.07 × 10⁷ (4.7 × 10⁶) | 35.6 / 6.1 × 10⁵ |

- At every doc 84 ceiling, in every variant, |ΔD/H|/(D/H) ≤ 0.15 % and ΔYp ≤ 5 × 10⁻⁵. The old windows all pass.
- **No point is excluded, and no window shrinks.** Every window widens, except (0.75, −0.2), where Ω_NTP was and still is the limit.
- Under the ×100 stress test every ceiling still lies above the doc 84 value. The tightest case is (0.3, −0.6) at 21.7 GeV.

## 5. Comparison with the cited curves [D vs R]

- **Lifetime.** Our hadronic ceilings sit at τ ≈ 180–550 s for the three heavy points. The KKMT B_h-type curves used in doc 84 cut off at about 40–60 s. The lifetime allowed is therefore 4–10× longer, and the m_G ceiling 2–3× higher, about 5× at (0, 0).
- **Injected energy.** Expressed as the doc 84 "had ratio" (0.5 m · BR_had · Y over the cited bound), our ceilings correspond to ratios of 24–410. At equal lifetime our qq̄-induced bound is roughly 25–400× weaker than the cited curve.
- **τ-meson curve.** The cited τ-meson curve gives ratios of 0.3–2.5 at our ceilings, so it is consistent. In our network the ceiling comes mostly from p ↔ n conversion by the stopped π±/K⁻ from the τ in every decay. This contribution is not suppressed by BR_had, and it reproduces the cited meson curve to within a factor 2–3.
- **Likely reasons** for the qq̄ discrepancy:
  - our cascade has no energetic secondary nucleons from inelastic scattering and no n̄ cascade;
  - injected D/T/³He is reprocessed in the network;
  - the simplified boost.
- **Stress test.** Multiplying our ⁴He-breakup yields by 100 brings the qq̄ part to the cited strength, and the ceilings still lie above doc 84 (§4). The conclusions do not depend on this discrepancy.

## 6. Survival

- **Doc 84 windows:** all survive and widen. T_R max for gravitino DM rises at (0.5, 0), (0.3, −0.6) and (0, 0), by factors of 2.1, 7 and 17. The doc 85 low-T_R baryogenesis requirement is unaffected, because it needs smaller T_R, not larger.
- **Doc 86 testable point (0.3, −0.6):** survives. m_G ≤ 35.5 GeV gives τ ≤ 1.5 × 10³ s, and the stau stays detector-stable across the whole window (cτ ≥ km, docs 85–86). The HSCP prediction is unchanged: σ₁₄ = 0.011–0.015 fb, with 15–20 selected events at HL-LHC.

## 7. Citation inventory after doc 87

**Still [R] or [I]:**
- F = √3 m_G M̄_P and the goldstino Feynman rules (standard).
- AlterBBN nuclear rates [I/R].
- Meson σv and NN / n⁴He cross-section fits [I, ±30 %].
- The D/T/³He fractions per ⁴He breakup [C].
- Planck, Aver and Cooke observations [I].

**Not computed:**
- higgsino exchange (it is suppressed, since the bino is pure, N₁₁ = 0.99998);
- hadrodissociation of D and ³He by fast nucleons;
- nonthermal ⁶Li production;
- proton cascades after 10⁴ s;
- photodissociation after 4.7 × 10⁴ s.

The last three lie beyond every combined ceiling. ⁶Li and ⁷Li are reported, not used.

**Replaced here:**
- the doc 77 by-eye BR_had;
- the KKMT hadronic curves and the τ-meson curve (doc 84 had_ratio / taumeson_ratio).

## 8. What this is, and what it is not

- The hadronic stau BR, 1.3–5.0 × 10⁻³, and the hadronic-BBN constraint are now computed for this model. They make the gravitino windows looser, not tighter.
- The cited curves were the conservative choice. Our simplified treatment disagrees with them by up to ~400× in injected energy, but even a ×100 stress test leaves every doc 84 window intact.
- Not significant. The windows depend on an assumed gravitino LSP and on chosen benchmark points. Nothing here is a prediction of SAM-3 that could fail.
