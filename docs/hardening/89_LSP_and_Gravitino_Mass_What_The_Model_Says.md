# 89. The LSP and the gravitino mass: what the model itself says (calculation note)

**Date:** 4 December 2026 (America/Chicago)
**Originator of the SAM-3 / Dual-Zero framework and of the questions:** Shawn Dykes.
**Status:** calculation note on top of docs 84–88. Not a paper. **Result: the gravitino mass is not predicted. Not significant.**
**Code:** `experiments/doc89/grav89.py`. Output: `results_grav89.json`. It uses the doc 83, 84, 87 and 88 outputs.
**Tests:** `tests/test_doc89.py`.
Labels as in doc 88.

## 1. Does the SUSY-breaking mechanism predict m_3/2?

**No [D, from the construction].**
- In the spectral-action route (BvdBvS, 1409.5983/5984 [R]), the soft terms are explicit terms in the finite Dirac operator D_F: gaugino masses as off-diagonal D_F entries, plus the f₂Λ² scalar term.
- There is no supergravity multiplet and no F-term vacuum expectation value. So there is no super-Higgs mechanism and no m_3/2 = F/(√3 M̄_P) relation.
- The gravitino is not in the spectrum unless supergravity is added by hand [U]. That is what docs 84–87 assumed.

## 2. If supergravity is added: which mediation fits the model's structure? [D/C]

Soft terms set at Λ = 7.4×10¹⁵ GeV with M½ ≈ 8 TeV allow three options.

**(a) Gravity mediation.** This gives m_3/2 ~ M½ ~ 8 TeV, which is 2–9× the stau mass (table below). The τ̃₁ would then be the true LSP and stable. Our own yields give a stable-stau abundance Ω_τ̃h² of:

| point | Ω_τ̃h² (stable stau) |
|---|---|
| (0.5, 0) | 0.90 |
| (0.75, −0.2) | 1.78 |
| (0.3, −0.6) | 0.030 |
| (0.8, −0.6) | 1.13 |
| (0, 0) | 0.14 |
| spectral line, δ = 0 | 2.6–2.8 |

Even 10⁻⁵ of this, as a stable charged relic, is excluded by heavy-isotope searches [I]. Several points also overclose outright. **So gravity mediation, with its natural m_3/2 ≳ m_soft, is excluded by the model's own numbers.**

**(b) Gauge mediation.** Getting m_3/2 below the doc 87 BBN ceiling needs M_mess ≤ (0.8–8)×10⁻² Λ, that is 0.6–6×10¹⁴ GeV. But the model fixes its soft boundary at Λ. GMSB is not consistent with the spectral boundary unless the messenger scale sits more than 12× below Λ [D].

**(c) Gaugino or Planck-suppressed mediation.** The gauginos get masses from the cutoff-scale structure and the scalars from running, which is the BvdBvS spirit. The natural estimate is:

m_3/2 ≈ M½ Λ / (√3 M̄_P) [C]

This is an estimate, not a derivation.

| point | M½ (GeV) | m_3/2 (GeV) | τ(τ̃→τG̃) | doc 87 ceiling (conservative) | inside? |
|---|---|---|---|---|---|
| (0.5, 0) | 8170 | 14.4 | ~1 s | 246 | yes |
| (0.75, −0.2) | 8269 | 14.8 | <1 s | 257 | yes |
| (0.3, −0.6) | 8038 | 13.9 | 224 s | 35.5 | yes |
| (0.8, −0.6) | 7720 | 14.1 | <1 s | 356 | yes |
| (0, 0) | 8543 | 14.5 | 13 s | 96.8 | yes |

At every benchmark, the estimate m_3/2 ≈ 14–15 GeV is inside the doc 84/87 BBN windows. Non-thermal gravitinos from stau decay give Ω_NTP = Ω_τ̃ m_3/2/m_τ̃, about 5×10⁻⁴ to 7×10⁻³. Gravitino dark matter therefore has to be thermal, which needs T_R ~ 10⁵–10⁶ GeV (doc 84/85 machinery).

**This is consistent, but it is not a prediction:**
- the coefficient is O(1)-uncertain [C];
- the mechanism is not derived from the spectral action;
- a factor of 2–3 either way stays inside most windows.

## 3. Neutral-LSP alternatives within the model [D]

| candidate | where tested | result |
|---|---|---|
| sneutrino | doc 88 scan, 1368 valid points | never the LSP: m_ν̃τ − m_τ̃1 ≥ 3.4 TeV |
| higgsino | same | never: μ − M₁ ≥ 2.1 TeV (μ ≥ 6 TeV) |
| wino | same | never: M₂ ≈ 2M₁ |
| bino, universal plane | same | LSP at 1 of 1368 points, (0.95, −0.5) |
| bino, literal spectral line | doc 88 δ scan with micrOMEGAs | LSP for δ ≥ +0.02; Ω h² = 5.2 at Δm(τ̃−B̃) = 15 GeV, up to 50 (43–420× overclosure) |
| stau-coannihilation strip | same | does not reach 0.12: at m ≈ 3.95 TeV even exact degeneracy leaves Ω h² ≥ 2.6 |
| axino | — | absent: the model has no Peccei–Quinn sector [U] |

The obstruction is structural [D]. Exact unification fixes M½ ≈ 8 TeV, so the bino is about 3.9 TeV. A thermal bino or stau at that mass overcloses for any coannihilation partner in the model. **No region of the model gives a neutral LSP with the correct thermal relic density.**

## 4. Answer to hurdle (B)

**The model's MSSM-LSP is the charged τ̃₁ almost everywhere.** A stable τ̃₁ is excluded, and so is every neutral MSSM alternative (by spectrum or by relic density). The only consistent completion is a lighter super-weak particle, i.e. a gravitino.
- The spectral action does not supply one.
- A gaugino-mediation-type estimate puts m_3/2 ≈ 14–15 GeV, inside all doc 87 windows.

**So "gravitino LSP" is no longer a free assumption:**
- it is the only option the model's own spectrum and relic numbers leave open [D];
- its mass is estimated [C], not predicted.

## 5. Citation inventory after doc 89

- **[R]:** BvdBvS soft-term structure; heavy-isotope bounds on charged relics [I].
- **[C]:** the gaugino-mediation O(1) coefficient.
- **[D]:** everything else above (our SOFTSUSY spectra, our micrOMEGAs relic densities, the doc 84/87 windows).
