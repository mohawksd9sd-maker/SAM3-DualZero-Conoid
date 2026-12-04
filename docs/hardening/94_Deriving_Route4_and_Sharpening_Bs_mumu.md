# Doc 94 — Can the route-4 conditions be derived? Sharpened B_s → μμ at the δ = 0 point

Originator of the framework and questions: **Shawn Dykes**. Labels: [D] derived here, [R] cited result, [A] assumption,
[U] unknown/uncontrolled, [AN] analogy, [C] convention/choice, [I] input data, [E] error/failure.
Code: `experiments/doc94/susy94.py` (part A), `experiments/doc94/bs94.py` (part B); tests: `tests/test_doc94.py`.

## Summary in plain words

* **Not derived.** Doc 92's route-4 conditions (boson cutoff with f_B(0) = 0 and the same area as the fermion cutoff) are
  exactly equivalent to one statement: the boson weight is a *Mellin multiplier* m(s) of the fermion weight with
  m(0) = 0 and m(1) = 1 [D]. The simplest is m(s) = s, i.e. **f_B = −x f_F′ = ½ Λ∂_Λ f_F(D²/Λ²)** — "the bosons see the
  scale variation of what the fermions see". This principle is natural-looking, but no standard spectral-action
  structure produces it: one cutoff on a super-Dirac operator cancels everything (McKean–Singer); one cutoff on the
  physical operators gives m ≡ 1 (route 3); and the fermion determinant gives ζ(0) ≠ 0 (also route 3) [D]. It has to be
  added as **a new postulate**. The SUSY scalar potential (condition ii) is not derived either.
* **Sign problem:** route 4 removes route 3's wrong-sign strong-force term, because the gauge kinetic terms then come
  only from the fermion trace (positive). But with MSSM fermions the three coefficients are (4.4, 6, 6), not equal [D].
* **B_s → μμ at δ = 0:** **(3.90 ± 0.17) × 10⁻⁹** (R = BR/BR_SM = 1.070 ± 0.032). This is 1.8σ above our average of
  LHCb 2026 + CMS + ATLAS (3.36 ± 0.24), 1.9σ above the new LHCb Run 1–3 value alone, and in agreement with CMS (0.1σ).
  If the exclusive |V_cb| is used the tension drops to 0.5σ.
* **Significance:** none. The HL-LHC (~3.6 % combined) cannot separate this point from the SM, whose 7 % gap is smaller
  than the theory error alone (needs ≤ 2.3 % total). If today's central value holds, the HL-LHC would disfavour the
  point at ≈ 2.5σ with today's theory errors, or ≈ 3σ if V_cb and the SUSY-threshold errors halve. Expected around 2040 [I].
  No paper or post.

---

## Part A — looking for a principle

### A1. The conditions are a Mellin multiplier [D]

Write moments f_k = ∫₀^∞ u^{k/2−1} f(u) du (f₀ ≡ f(0)). Any scale-covariant linear map f_F → f_B (commutes with
u → λu) is diagonal in the Mellin transform M[f](s) = ∫u^{s−1}f du: M[f_B](s) = m(s) M[f_F](s). The moments are
f_k = M[f](k/2), and f(0) is the residue of M[f] at its pole s = 0. Hence f₀^B = m(0) f₀^F and f₂^B = m(1) f₂^F. So route 4 ⇔ **m(0) = 0, m(1) = 1**.
* Minimal local choice m(s) = s ⇔ f_B = −x f_F′(x). Then f₄^B = 2 f₄^F, f₆^B = 3 f₆^F. Checked for exp, Gaussian,
  a compact C¹ bump and a smooth step (all ratios to 10⁻¹⁰; test_dilatation_multiplier…).
* Doc 92's ad hoc f_B = (2u − u²/2)e^{−u} is m(s) = s(3−s)/2 acting on e^{−u} (max deviation 7 × 10⁻¹⁰). It also has
  m(2) = 1, i.e. it additionally equalises f₄. So doc 92's choice was one member of this family [D].
* Interpretation [D]: Λ ∂_Λ Tr f_F(D²/Λ²) = 2 Tr f_B(D²/Λ²) with m(s) = s; so m(s) = s says the bosonic action is the
  **dilatation (scale-) variation of the fermionic spectral weight**. Verified on S⁴ with the exact scalar-Laplacian spectrum to 10⁻⁸.

### A2. Check on S⁴ with exact spectra [D]

Scalar Laplacian on unit S⁴ (eigenvalues l(l+3), degeneracy (2l+3)(l+1)(l+2)/6, Λ = 40, l < 8000):
the Λ⁰ coefficient of Tr f(Δ/Λ²) for the fermion-type cutoff reproduces f₀·a₄ = 0.32222 ((1/6)(5R²−2Ric²+2Riem²)/360)
— exp 0.32234, Gaussian 0.32222, smooth step 0.32211 (expected 0.32211 since its f(0) = 0.9997). With f_B = −x f_F′ the
same coefficient is −1.2 × 10⁻⁴ (exp, finite-Λ remainder), 1.2 × 10⁻⁷ (Gaussian), −3 × 10⁻⁷ (smooth step): the bosonic
a₄ term is switched off as intended.
[E] The compact bump (1−u)³ (only C¹ at u = 1) gives 0.304 / 0.546 instead: a non-smooth cutoff has an oscillating
remainder and no valid asymptotic expansion. Excluded from A2 and the tests; route 4 needs a smooth f_F.

### A3. Candidate origins, one by one

1. **Super-Dirac operator Q on a Z₂-graded triple with one cutoff [D].** If bosons and fermions are paired by Q
   (spectra equal off the kernel), Str f(Q²/Λ²) = f(0)·index(Q) for any f (McKean–Singer). Checked on the monopole
   S² (Dirac + Laplace pairs, charges n = 0,1,2,5): Str = 0, 1, 2, 5 for both exp and Gaussian cutoffs, while Tr ≈ 5000.
   Everything, gravity and gauge kinetic terms included, cancels. This is the opposite of what is wanted: it cannot give
   f_B ≠ f_F. Using Q² vs QQ† or D² vs D·D† does not help — on a paired complex they are isospectral off the kernel.
2. **One cutoff on the physical bosonic and fermionic operators (Δ_B, D_F²) [D].** That is m ≡ 1 — route 3 (doc 92),
   gauge coefficients ∝ b = (6.6, 1, −3): the wrong-sign strong term.
3. **Superspace heat kernel / supertrace [D/AN].** The superheat-kernel expansion of the supertrace is again a supertrace
   with one weight; in components it gives one f for all fields (m ≡ 1) or, on shell with pairing, McKean–Singer. A
   bosonic piece that vanishes at zero requires the weight itself to be f_B = −x f′, i.e. the postulate. [U] We did not
   find a superspace construction that produces the derivative weight; none in the literature we know [R: Chamseddine–
   Connes; Beenakker–van den Broek–van Suijlekom].
4. **Fermion action ⟨Jψ, Dψ⟩ and Tr f(D/Λ) from one functional [D].** Integrating out the fermions gives
   −½ log det(D²/Λ²); its scale derivative is ζ_D²(0) = a₄ − n₀ (n₀ = zero modes); on S⁴ for a scalar test operator
   ζ(0) = 0.322 − 1 = −0.678 ≠ 0. That produces log Λ gauge terms with the fermion-loop beta coefficients — route-3
   type, not route 4. Writing log x = −∫ (e^{−tx} − e^{−t})dt/t gives a weight whose Mellin multiplier is Γ(s)-like,
   not s.
5. **What does give it.** Postulate **S_B = ½ Λ∂_Λ S_F[f]** (bosonic action = scale variation of the fermionic spectral
   weight) [A]. Equivalently, the boson cutoff is the dilatation generator applied to the fermion cutoff. This is one
   extra axiom beyond the spectral action as it stands.

**Conclusion A [D]:** route 4 cannot come from the spectral action as it stands — the three standard structures give
m ≡ 1, McKean–Singer, or ζ(0) ≠ 0. A new postulate is required: "S_B = ½ Λ∂_Λ S_F", or more generally any m(s) with
m(0) = 0, m(1) = 1.

### A4. What the postulate predicts

* Gauge kinetic terms then come only from the fermion trace: coefficients ∝ (2/3) Σ_F T(R). SM fermions (4, 4, 4)
  [unified]; MSSM fermions (gauginos + matter + higgsinos) (4.4, 6, 6): positive (route 3's sign problem gone) but not
  unified [D]. So the postulate solves the sign problem but breaks the spectral-action gauge-coupling unification at Λ
  unless the gaugino/higgsino contribution is excluded [A, unmotivated].
* Λ⁴ term not cancelled: coefficient ∝ f₄(n_F − 2n_B) instead of f₄(n_F − n_B) [D]; cosmological constant unchanged
  as a problem.
* Λ⁻² (a₆) terms: weight 3f₆ instead of f₆, sign of the boson part flips relative to route 3 — suppressed by 1/Λ²,
  untestable.
* **Condition (ii), the SUSY potential: not derived [E].** The a₄ quartic is fixed by Yukawa traces, SUSY's by D- and
  F-terms; the spectral action reproduces the latter only with auxiliary fields and parameter conditions
  [R: Beenakker, van den Broek, van Suijlekom, "Supersymmetry and Noncommutative Geometry", 2016]. The dilatation
  postulate does not touch the quartic (it is in a₄, where m acts only through f₀^B = 0).
* Nothing new and testable comes out. Not significant.

---

## Part B — B_s → μμ at the doc 92 δ = 0 point

Point: doc 92 route 4, δ = 0, s = −1, A-normalisation 1: tan β(M_Z) = 59.4, m_A = 3260 GeV, μ = 8.08 TeV,
m_χ₁ = 3511 GeV (bino LSP), m_τ̃₁ = 3701 GeV.

### B1. SUSY/SM ratio R [D with micrOMEGAs C]

R = BR(micrOMEGAs)/3.41289 × 10⁻⁹ (micrOMEGAs' own SM value) = **1.0703**. Each variation re-solves the H_d
boundary condition with SOFTSUSY (doc 90/92 method), so tan β, m_A move consistently:

| variation | tan β | m_A | R | ½ΔR |
|---|---|---|---|---|
| m_b(m_b) ± 0.007 [I: PDG] | 59.32/59.49 | 3249/3272 | 1.0708/1.0697 | 0.0006 |
| α_s ± 0.0009 [I] | 59.76/59.05 | 3191/3332 | 1.0826/1.0587 | 0.0120 |
| M_t ± 0.30 [I] | 59.42/59.39 | 3345/3173 | 1.0657/1.0760 | 0.0051 |
| gluino Δ_b ± 10 % [C: two-loop size] | 60.49/58.64 | 3420/3031 | 1.0625/1.0925 | 0.0150 |
| Δ_τ ± 20 % [C] | 59.15/59.64 | 3321/3111 | 1.0600/1.0879 | 0.0139 |
| parametric total | | | | **0.024** |
| NP calculation (LO Higgs penguin, 30 % of R−1) [C] | | | | 0.021 |
| **total** | | | | **0.032** |

Doc 92 used Δ_τ × 0/× 2 (3.72–4.10); that was over-conservative because SOFTSUSY already computes the one-loop Δ_τ;
the remaining two-loop uncertainty is ~20 % [C]. tan β scheme: tan β is fixed by the H_d condition at M_S, so the scheme
dependence enters through m_b, Δ_b, Δ_τ and α_s, all included.
(Note: Δ_b +10 % makes τ̃₁ (3415) lighter than χ₁ — the LSP identity at δ = 0 is marginal, as in doc 93.)

Structural, not in the error [U]: A-normalisation 0 / 0.5 / 1.5 → R = 1.021 / 1.053 / 1.081; s = +1 → 0.941.

### B2. SM prediction

Bobeth et al. formula [R: PRL 112 (2014) 101801] with 2024–26 inputs [I]: f_Bs = 230.3 ± 1.3 MeV (FLAG 2024,
arXiv:2411.04268), |V_cb| = (42.16 ± 0.51) × 10⁻³ (inclusive), M_t = 172.57 ± 0.29, α_s = 0.1180 ± 0.0009,
τ_H = 1.620 ± 0.007 ps, |V_tb V_ts/V_cb| = 0.982 ± 0.001 [C, unitarity]:
**3.686 ± 0.119 × 10⁻⁹** (V_cb 0.089, f_Bs 0.042, M_t 0.019, τ_H 0.016, non-parametric 0.06). Consistent with
Czaja–Misiak 2024: 3.64 ± 0.12 [R], which we adopt. The exclusive |V_cb| lowers it by ≈ 10 % [R].

**Prediction: BR = 1.0703 × 3.64 = 3.90 ± 0.17 × 10⁻⁹** (model 0.12, SM 0.13); with exclusive V_cb 3.51.

### B3. Data [I] and comparison

| measurement | BR × 10⁹ |
|---|---|
| LHCb Run 3, 18 fb⁻¹ (arXiv:2611.00230, Nov 2026) | 3.31 +0.31+0.15 −0.30−0.13 |
| LHCb Run 1+2+3 (same paper) | 3.25 +0.26+0.13 −0.25−0.12 |
| CMS full Run 2 (PLB 842 (2023) 137955) | 3.83 +0.38+0.19+0.14 −0.36−0.16−0.13 |
| ATLAS Run 1 + 2015–16 (JHEP 04 (2019) 098) | 2.8 +0.8 −0.7 |
| last official LHC combination (2020) | 2.69 +0.37 −0.35 |

There is no newer official ATLAS–CMS–LHCb combination. Our own BLUE average [C] (symmetrised errors, f_s/f_d parts
fully correlated: 3 % LHCb, 0.135 CMS, 3 % ATLAS): **3.36 ± 0.24** (weights 0.66/0.26/0.09).

| pull of … vs | δ = 0 point | SM | δ = 0, exclusive V_cb |
|---|---|---|---|
| LHCb 2026 | +1.9σ | +1.3σ | +0.8σ |
| our average | +1.8σ | +1.05σ | +0.5σ |
| CMS 2023 | +0.1σ | −0.4σ | −0.7σ |

Structural variants vs the average: A0 1.2σ, A0.5 1.6σ, A1.5 1.95σ, s = +1 0.2σ.

### B4. HL-LHC

Projected [I: arXiv:2503.24346; CMS-NOTE-2025-004]: LHCb Upgrade II (300 fb⁻¹) 0.16, CMS (3 ab⁻¹) 0.22, ATLAS
0.33–0.40 (× 10⁻⁹) → combined ≈ 0.12 (3.6 %) [C, uncorrelated approximation].
* **Separating the point from the SM:** the gap is 0.26 × 10⁻⁹ (7 %); a 3σ separation needs ≤ 0.085 total (2.3 %).
  The SUSY-threshold error alone (0.08) and the SM theory error (0.12) already exceed that — impossible at the HL-LHC
  without |V_cb| to ≲ 0.5 % and a NLO SUSY calculation [D].
* **Excluding the point if the central value stays at 3.36:** 2.5σ with today's theory errors; ≈ 3.2σ if the V_cb error
  halves and the SUSY threshold errors shrink to ~10 % [C]. LHCb Upgrade II data at 300 fb⁻¹ around 2040–41, after Run 5
  [I: CERN schedule, approximate].

### Labelled failures/limits
[E] condition (i) only as a postulate; condition (ii) not at all. [E] bump3 excluded (non-smooth). [U] 30 % NP
calculation error and the structural A-normalisation spread. [C] BLUE with symmetrised errors. Not significant: no
paper or post.
