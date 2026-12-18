# SAM3-DualZero-Conoid

> **Looking for the $G_2$ flag-cone deformation mode $C(\mathrm{SU}(3)/T^2)$ and convergence work?**
> **Cleaner, standalone pure-mathematics version of the $G_2$ flag-cone work:** go to [`mohawksd9sd-maker/sam3-g2-flagcone`](https://github.com/mohawksd9sd-maker/sam3-g2-flagcone) (v1.1.0) to see the cleaner version, with the self-contained exposition in [`docs/00`](https://github.com/mohawksd9sd-maker/sam3-g2-flagcone/blob/main/docs/00_exposition_motivation_methodology.md).
> See [`docs/FLAG_CONE_EXPOSITION_AND_CONVERGENCE.md`](docs/FLAG_CONE_EXPOSITION_AND_CONVERGENCE.md) and the standalone pure-mathematics repositories:
> **Full exposition in this repository (motivation, main result, significance, and methodology in detail):** [`docs/FLAG_CONE_FULL_EXPOSITION.md`](docs/FLAG_CONE_FULL_EXPOSITION.md). Convergence of the formal series remains open.
> **Convergence working record (Phases 1–4) in this repository:** [`convergence/`](convergence/README.md) holds the Phase 1 and Phase 2 reports, the Phase 3 report with its scripts, results and logs, and the Phase 4 report with its scripts, per-level results for N = 2 to 23 and Route B results. Convergence remains open (neither proved nor refuted).
> - **Flag cone $C(\mathrm{SU}(3)/T^2)$** (exposition, methodology, all-orders non-resonance, flag-cone small-divisor scan to $j \le 10^7$): [`mohawksd9sd-maker/sam3-g2-flagcone`](https://github.com/mohawksd9sd-maker/sam3-g2-flagcone) (v1.1.0, Zenodo concept DOI [`10.5281/zenodo.25094186`](https://doi.org/10.5281/zenodo.25094186))
> - **Companion cone $C(\mathbb{CP}^3)$**: [`mohawksd9sd-maker/sam3-g2-cp3cone`](https://github.com/mohawksd9sd-maker/sam3-g2-cp3cone) (v1.0.0, Zenodo DOI [`10.5281/zenodo.25108131`](https://doi.org/10.5281/zenodo.25108131))
> - **Companion cone $C(S^3 \times S^3)$ & Phase 4 convergence / Route B study**: [`mohawksd9sd-maker/sam3-g2-s3s3cone`](https://github.com/mohawksd9sd-maker/sam3-g2-s3s3cone) (v1.1.0, Zenodo DOI [`10.5281/zenodo.25254812`](https://doi.org/10.5281/zenodo.25254812))

**Geometric / spectral research on a right conoid with Dual-Zero regularisation**

Honesty rule: unproven statements are labelled as such. Null results stay null.

## Originator and credit

SAM-3 / Dual-Zero framework originated by Shawn Lee Dykes. Please cite this repository (see [`CITATION.cff`](CITATION.cff)) when using or building on this work.

**Complete summary of all tests and findings (final write-up, 6 December 2026, docs 1–163):** [`docs/FINDINGS_SUMMARY.md`](docs/FINDINGS_SUMMARY.md) — short technical summary, plain-language overview, every result with why it was run, its registered verdict and what it means, the integrity rules, and the open doors.

**Start here:** [`BOTTOM_LINE.md`](BOTTOM_LINE.md) — what is proven, what the unification experiments showed, and the missing principle.

**GUT / TOE targets:** [`ROADMAP_TOE_GUT.md`](ROADMAP_TOE_GUT.md) — what has been established, and what must still be found for an authentic GUT and an authentic TOE, with falsifiable tests.  Research targets, not claims.

---

## Citation

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24868110.svg)](https://doi.org/10.5281/zenodo.24868110)

originator: Shawn Dykes.

Latest version (always current): https://doi.org/10.5281/zenodo.24868109 — includes a readable PDF summary. Original deposit: https://doi.org/10.5281/zenodo.24868110.

## Start here (outsiders)

1. **[`BOTTOM_LINE.md`](BOTTOM_LINE.md)** — short public statement of where the work stands
2. **[`ROADMAP_TOE_GUT.md`](ROADMAP_TOE_GUT.md)** — research targets for an authentic GUT and an authentic TOE
3. **[`PUBLIC_STATUS_SUMMARY.md`](PUBLIC_STATUS_SUMMARY.md)** — proved vs numerical vs not derived
4. **[`papers/SAM3_Core_Geometry_and_Spectral_Results.tex`](papers/SAM3_Core_Geometry_and_Spectral_Results.tex)** — current core paper (November 2026)
5. **[`STATUS_CLAIMS_AND_RESIDUALS.md`](STATUS_CLAIMS_AND_RESIDUALS.md)** — SSOT
6. **[`docs/AUDIT_CORE_SOLIDIFICATION_NOV2026.md`](docs/AUDIT_CORE_SOLIDIFICATION_NOV2026.md)** — audit of claims vs evidence
7. **[`docs/hardening/18_DualZero_Definition_Lock.md`](docs/hardening/18_DualZero_Definition_Lock.md)** — Dual-Zero as a definition

**Core-first:** unification and RH narratives are secondary. The Riemann hypothesis is a proposal only; a non-circular identification test in this repository found no evidence that Dual-Zero critical points match zeta zeros.

---

## Locked metric (from the embedding)

$$
f(u,v)=\sqrt{u^2+4\ell_0^2\cos^2(2v)}
$$

($4\ell_0^2$ only — not $16\ell_0^2$.) This, the exact $C_4$ isometry, the curvature formula, $C_0=2\pi\ln 2$, $E_0(m_2)>E_0(m_1)$, the exact formula $E_0(m;U)=(j_{\nu,1}/U)^2$, and the APS index $0$ of the untwisted Dirac operator on the truncated conoid, are proved in the core paper.

---

## Reproduce the core paper

```bash
python -m venv .venv
source .venv/bin/activate   # Windows: .venv\Scripts\activate
pip install -r requirements.txt
python code/core_reproducibility.py
pytest -q
```

Key reproduced numbers (unit metric $\ell_0=1$):

- $C_0=2\pi\ln 2\approx 4.35517218$ (proved on the unit metric; the older band $4.43$–$4.45$ does **not** reproduce)
- $E_0(m;U)=(j_{\nu,1}/U)^2$ with $\nu=\sqrt{m^2+1/4}$; $E_0(0)=\pi^2/U^2$.  At $U=20$: $0.024674,\,0.039801,\,0.067954,\,0.103387$ for $m=0,1,2,3$
- APS index of the *untwisted* Dirac operator on the truncated conoid (bounding spin structure) is $0$, not $3$.  See doc 44.
- The tip $u=0$ is a geodesic boundary of length $8\ell_0$ with four metric-degeneracy points, not a cone; it does not give a derived index of $3$.  $|K|$ is unbounded near the nodes (the older bound $1/(4\ell_0^2)$ is withdrawn).  See doc 46.
- Complete-conoid total curvature $\int K\,dA=-2\pi$.  Raw conoid $\times F$ is 2D, not a 4D CCM model (doc 45).
- Flat-torus Hermitian Dirac, $N=24$: $\max|\lambda-\lambda_{\mathrm{exact}}|\approx 0.00202$, convergence slope $\approx-1.995$
- $G_N=64\pi\ell_0^2/45$ is a **convention lock**, not an independent derivation
- $\omega_0\approx 0.927$ and the exponent $4/13$ are **not derived**

Exploratory, not core: alternative surfaces and internal spaces are surveyed in [`docs/hardening/47_Alternative_Geometries_Exploratory.md`](docs/hardening/47_Alternative_Geometries_Exploratory.md) and `experiments/alt_geometries/`.  They do not change the locked theorems.  No alternative examined there derives the integer 3 from the conoid.

A follow-up, also exploratory, develops the product conoid × magnetized surface × Pati–Salam in [`docs/hardening/48_PS_Conoid_Product.md`](docs/hardening/48_PS_Conoid_Product.md) and `experiments/ps_conoid_product/`.  The flux and the surface moduli remain unfixed; the integer 3 is still a choice.

A broader survey of candidate principles (index theory, modular invariance, regularized determinants, orbifold zero modes, NCG classification, and others), with four computations, is in [`docs/hardening/49_Missing_Principle_Survey.md`](docs/hardening/49_Missing_Principle_Survey.md) and `experiments/missing_principle/`.  Nothing tested there derives a unique flux \(M=3\) or a unique area.  Two conflicting mechanisms can fix \(\tau\): maximizing \(\det'\Delta\) selects the hexagonal torus; \(C_4\) compatibility selects the square torus.

A further round of candidate tests (standard \(T^6\) orbifolds, tadpoles, \(T^2/\mathbb{Z}_N\) for \(N=2,3,4,6\), the product spectral action including the tip, and a declared coincidence scan) is in [`docs/hardening/50_Further_Candidate_Tests.md`](docs/hardening/50_Further_Candidate_Tests.md) and `experiments/further_candidates/`.  No accidental fit was found.  The bottom line is unchanged.

A review of the SAM-2, desktop math-model, and May 14, 2026 Dual-Zero lines is in [`docs/hardening/51_SAM2_Lines_Review.md`](docs/hardening/51_SAM2_Lines_Review.md) and `experiments/sam2_review/`.  Original desktop sources are not in this repository.  The well-posed regulator is the current definition \(\varepsilon(n)=\omega_0(-1)^n n^{-n}\) with the symmetric average \(\operatorname{Reg}_2\); the SAM-2 ultrafilter entity and the May 2I / 12-bridge generation claims do not survive honest checks.  Nothing in that review derives the flux or the moduli, or changes the locked core.

The standalone Dual-Zero axiom, and a no-fitting selection test on magnetized \(T^2\), unfluxed \(T^2\), \(T^2/\mathbb{Z}_4\), a monopole sphere, and the Pati–Salam / CCM product, is in [`docs/hardening/52_DualZero_Axiom_Selection_Test.md`](docs/hardening/52_DualZero_Axiom_Selection_Test.md) and `experiments/dual_zero_axiom/`.  Nothing is selected without tuning.  The missing principle is unchanged.

Information-conserving Dual-Zero arithmetic (paired visible + exact residual) is in `dual_zero_arith/` and [`docs/hardening/53_DualZero_Information_Conserving_Arithmetic.md`](docs/hardening/53_DualZero_Information_Conserving_Arithmetic.md).  It removes rounding and truncation loss only, not modelling error.  A re-run of the numerical claims in the model lines is in [`docs/hardening/54_DualZero_Rerun_of_All_Models.md`](docs/hardening/54_DualZero_Rerun_of_All_Models.md) and `experiments/dual_zero_toe/`.  No genuine change: exact zeros stayed zeros, fits stayed fits, and no unique flux or moduli appeared.  Research targets for an authentic GUT and an authentic TOE are in [`ROADMAP_TOE_GUT.md`](ROADMAP_TOE_GUT.md).

Two-loop Pati–Salam unification with thresholds, and its spin-offs, are in `experiments/two_loop_pati_salam/` and docs 55–58: [`55`](docs/hardening/55_Two_Loop_Unification.md) (two-loop meeting at \(m_R\approx3.9\times10^{13}\), \(\Lambda\approx1.2\times10^{15}\) GeV — a zero-dof consistency check, not a prediction), [`56`](docs/hardening/56_Gauge_Group_From_Axioms.md) (PS/SM from assumed NCG axioms; a spectral regulator such as Dual-Zero cannot select them), [`57`](docs/hardening/57_Proton_Decay_PS.md) (baryon number exact in the spectral PS model; \(K_L\to\mu e\) passes), [`58`](docs/hardening/58_Higgs_and_Mass_Relations.md) (parameter-free top and Higgs relations miss: \(M_t\approx186\), \(m_H\approx168\) GeV).  A search for the missing pieces is in [`59`](docs/hardening/59_Missing_Pieces_Search.md): no zero-parameter repair of the masses; best gauge-group lead is the quanta-of-geometry Clifford principle.  The full two-loop Higgs-sector calculation ([`60`](docs/hardening/60_Two_Loop_Higgs_Sector.md)) confirms the top miss: \(M_t=190.4\pm1.2\) GeV (15σ), \(m_H=180.5\pm1.8\) GeV.  The search for structure that lowers \(y_t\) ([`61`](docs/hardening/61_Top_Yukawa_Structure_Search.md)) finds no zero-parameter fix.  Extra Higgs-coupled fermions in \(F\) fit the top with one parameter but leave \(m_H\ge140\) GeV.  Lattice internal spaces ([`62`](docs/hardening/62_Lattice_Internal_Spaces_Flower_of_Life.md): the hexagonal "Flower of Life" lattice and its orbifolds, and \(D_4\)/K3) force neither 3 generations nor the needed extra trace.  No principle tested in [`63`](docs/hardening/63_Principles_Forcing_Vector_Like_Fermions.md) forces vector-like fermions.  With the gauge trace counted, the fitted Higgs is 149–161 GeV.  The ω₀³ near miss gives \(M_t=171.8\) GeV but is numerology.  Cube flavour symmetries and the cube as internal space ([`64`](docs/hardening/64_Cube_Flavour_and_Biblical_Inspired_Structures.md)) leave the top at 190.4 GeV; A₄'s tribimaximal mixing is a real prediction but θ₁₃ excludes it at 39σ.  A displaced internal modulus that rings and settles ([`65`](docs/hardening/65_Ripple_Then_Settle_Modulus.md)) is allowed with natural parameters only if heavy (≳ 100 TeV, decays before BBN), predicts no observable α variation, and does not change the top or Higgs.  Coupled ripples and a finite "bounded" universe ([`66`](docs/hardening/66_Coupled_Ripples_and_Bounded_Pond.md)) change none of this.  Small T³/dodecahedral spaces lower the CMB quadrupole (Δχ² ≈ −2 to −3), but those sizes are excluded by matched-circle searches and curvature limits.  A systematic test of derived mechanisms ([`67`](docs/hardening/67_Spectral_Dial_and_Derived_Mechanisms.md): σ singlet, PS without first order, a₆ heat-kernel terms, thresholds, gravity, outliers) finds that the top "dial" is an a₄ theorem: nothing derived moves M_t below 189 GeV.  A matter-content search ([`68`](docs/hardening/68_Matter_Content_Search.md)) proves y_t/g ≥ 1 for Higgs-blind content. The best zero-parameter top is 187.1 GeV, and every non-SUSY content that fixes the top leaves M_h = 147–161 GeV.  Multistage breaking, SUSY spectral models and their combinations ([`69`](docs/hardening/69_Multistage_SUSY_TopFirst.md)) end in a no-go for derived solutions: SUSY gives M_t ≈ 179–185 GeV.  Matching 172.5 / 124 GeV needs SUSY at ~10 TeV plus one vector-like pair with a fitted Yukawa (c ≈ 0.88 y_t), which is a 2-parameter fit.  Adding the standard one-loop SUSY thresholds ([`70`](docs/hardening/70_SUSY_Thresholds_Candidate10.md)) moves that "universal-Yukawa" candidate from 168.4 to 170.5 GeV, which is 1.6σ low, with M_S fitted to M_h = 125.1 (degenerate spectrum, X_t = 0, μ > 0).  Reaching 172.5 exactly also needs a stop mixing of X_t ≈ −2 M_S, so it is still a 2-number fit.  Testing Shawn's "time is a medium with reflecting banks" idea against data ([`71`](docs/hardening/71_Time_As_A_Medium.md)) finds no signal: the best Planck TT echo has Δχ² = 5.9 (linear) / 8.6 (log), with global p = 0.98 / 0.59. CCC-style rings in WMAP are ordinary, GW echoes are absent in GWTC-2/3, and dispersion is bounded to |n−1| < 3×10⁻¹⁹ (GRB 090510) and α drift to ~10⁻⁸. Dual-Zero, top and Higgs are unchanged.

Later docs 72–79, and the Yang–Mills check:
- [`72`](docs/hardening/72_Open_Routes_Top_Higgs.md) adds higher orders and open routes.
- [`73`](docs/hardening/73_Unification_Fixed_SUSY_Scale_Top_Mass.md): exact unification fixes M_S, and the conditional M_t is about 171.9 GeV.
- [`74`](docs/hardening/74_Sound_From_The_Banks.md) tests Shawn's sound-from-the-banks ideas against Planck. Nothing is significant.
- [`75`](docs/hardening/75_Higgs_Zero_Dial_Routes.md): RG running from a universal soft boundary at Λ fixes X̂_t ≈ −1. That gives M_t ≈ 171.3–171.7 and M_h ≈ 125.0–127.2 GeV, both within about 1σ with nothing fitted to either. **This is conditional:** it assumes SUSY, universal soft terms and μ > 0. It has a stau LSP and a light m_A as open problems, and an M_h theory error of about ±2 GeV. It is not a derivation of the Standard Model masses.
- [`76`](docs/hardening/76_Stau_LSP_TwoLoop_Soft_and_mA.md) follows up doc 75's open problems.
  - Two-loop soft running is small: it moves M_h by up to −0.2 GeV.
  - The light m_A was a tree-level-EWSB artefact. With one-loop tadpoles m_A ≈ 8 TeV, beyond the LHC ττ searches.
  - Re-solved: M_t = 171.4–171.7 and M_h = 125.8–126.7 GeV, both within 1σ. M_h theory error is about ±0.5 GeV before the about 1.6 GeV matching-scheme spread.
  - The stau LSP is not solved by anything derived: RPV is excluded by the spectral R-grading, and a gravitino LSP works only as an added assumption with T_R ≲ 2×10⁶ GeV.
  - **Still conditional** on doc 75's assumptions.
- [`77`](docs/hardening/77_SMDR_TwoLoop_mA_StauMixing_HadronicBBN.md): SMDR rerun of the doc 76 points gives M_t = 171.3–171.7 and M_h = 124.1–125.0 GeV (Buttazzo: 125.8–126.7), both within 1σ. The ~1.7 GeV scheme gap remains, and the unification-fixed M_S is scheme-sensitive by a factor of ~1.7. The two-loop m_A shift is small (+3–4 %). Stau L–R mixing does not remove the charged-stau LSP. Hadronic BBN: 4 of 5 points pass with a gravitino LSP; (0.3, −0.6) needs m₃/₂ ≲ 20 GeV. Conditional, as doc 75.
- [`78`](docs/hardening/78_BH_Log_Coefficient_From_DualZero_Alone.md): Dual-Zero alone does **not** give Sen's black-hole log coefficient. The coefficient is regulator-independent: it is fixed by the light field content and the black hole's symmetries, not by Dual-Zero.
- [`79`](docs/hardening/79_Hilbert_Polya_Spectral_Statistics_Test.md): Hilbert–Pólya test of the conoid Dirac spectrum against 5000 zeta zeros. Negative: the spectrum is clustered and time-reversal invariant, not GUE. A match would not have been a proof.
- Shawn Dykes's Yang–Mills mass-gap idea (Dual-Zero might force a gap that survives \(a\to 0\)) was tested on SU(2): [`experiments/doc77/ym/RESULTS.md`](experiments/doc77/ym/RESULTS.md). **No Dual-Zero-only gap is shown to survive the continuum limit.** That is the expected result, and it is not a Clay proof. No further lattice jobs.
- Three-cone G₂ shape (docs 113–120), plain-language status: [`docs/THREE_CONE_SHAPE_STATUS.md`](docs/THREE_CONE_SHAPE_STATUS.md). Not constructed and not disproven; no paid compute justified yet.

The older script `code/reproduce_status_locked.py` mostly asserts hardcoded constants against themselves; do not treat it as evidence.

---

## Dual-Zero (definition)

- Generator $\varepsilon(n)=\omega_0(-1)^n n^{-n}$
- $\omega_0$ is an **input** until a derivation exists (it does not, as of November 2026)
- Dual average $\operatorname{Reg}_2$ on spectral mode data is a proposed regularisation, not a theorem about $\zeta(s)$

Canonical definition: [`docs/hardening/18_DualZero_Definition_Lock.md`](docs/hardening/18_DualZero_Definition_Lock.md)

---

## Authority table

| Topic | Document |
|-------|----------|
| Bottom line | `BOTTOM_LINE.md` |
| Public summary | `PUBLIC_STATUS_SUMMARY.md` |
| SSOT | `STATUS_CLAIMS_AND_RESIDUALS.md` |
| Core paper | `papers/SAM3_Core_Geometry_and_Spectral_Results.tex` |
| November 2026 audit | `docs/AUDIT_CORE_SOLIDIFICATION_NOV2026.md` |
| $\omega_0$, $G_N$ prefactor, Dirac | `docs/hardening/42_...` |
| Exact $E_0$, APS index $0$, unification attempts | `docs/hardening/44_...` |
| Almost-commutative product with CCM $F$ | `docs/hardening/45_...` |
| Singular tip $u\to 0$ | `docs/hardening/46_...` |
| Alternative geometries (exploratory) | `docs/hardening/47_...` |
| Pati–Salam product (exploratory) | `docs/hardening/48_...` |
| Missing-principle survey (exploratory) | `docs/hardening/49_...` |
| Further candidate tests (exploratory) | `docs/hardening/50_...` |
| SAM-2 / May-clone Dual-Zero review (exploratory) | `docs/hardening/51_...` |
| Dual-Zero axiom selection test (exploratory) | `docs/hardening/52_...` |
| Dual-Zero information-conserving arithmetic (exploratory) | `docs/hardening/53_...` |
| Dual-Zero re-run of model claims (exploratory) | `docs/hardening/54_...` |
| GUT / TOE research targets | `ROADMAP_TOE_GUT.md` |
| Dual-Zero (definition) | `docs/hardening/18_...` |
| Paper supersession | `papers/SUPERSESSION.md` |

**RH:** proposal only.  
**Unification, CKM, Higgs mass:** not derived from the conoid.  The product with the CCM finite triple $F$ is 2D unless an extra 4D (or $\Sigma^2$) factor is assumed; a spectator conoid does not change the CCM coupling ratios or the Higgs relation at $\Lambda$ (doc 45).

**Last update:** 23 November 2026 (America/Chicago).
