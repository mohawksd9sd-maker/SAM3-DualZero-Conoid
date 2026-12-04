# Doc 95: Avenue scout, the spectral seesaw, and the "no true nothing" postulate (calculation note)

**Date:** 4 December 2026 (America/Chicago)
**Originator of the SAM-3 / Dual-Zero framework, the questions, and the motivation for §3 (no true nothing, three zeros, junction field, light vs dark):** Shawn Dykes.
**Status:** calculation note. Not a paper. **Result: no sharp, model-specific, testable number was found. Not significant.**
**Code:** `experiments/doc95/nu95.py` (seesaw), `experiments/doc95/vac95.py` (postulate checks). Results are in `results_nu95.json` and `results_vac95.json`; logs are in `log_*95.txt`. The input point `pt92_base_doc94.slha` is the doc 92/94 route-4 δ = 0 SOFTSUSY output.
**Tests:** `tests/test_doc95.py`.
**Labels:** [D] derived/computed here, [R] cited result, [A] assumption, [U] unknown, [AN] analogy, [C] choice/approximation, [I] measured input, [E] failure.

## Summary in plain words

- **Scout (§1).** Ten avenues are ranked below. Proton decay is the sharpest, but it is a null prediction that doc 57 already derived. The top *open* avenue is the neutrino sector. It is the only place where a spectral-action relation (n = 1, the same relation that gives the top mass) fixes a new coupling.
- **Neutrinos (§2).** The relation fixes the Dirac neutrino Yukawa, so the heaviest right-handed neutrino comes out at **M_R3 ≈ 1.3–1.6 × 10¹⁴ GeV ≈ Λ/48**.
  - None of the low-energy consequences tells SAM-3 apart from generic seesaw models:
    - normal ordering (DESI does that on its own);
    - lightest mass 0.1 meV – 4.2 meV;
    - m_ββ ≤ 6.5 meV, below next-generation reach;
    - μ→eγ ≲ 10⁻¹⁸;
    - lightest N at 10⁴–10⁷ GeV, so thermal leptogenesis is impossible, consistent with docs 85/93.
- **"No true nothing" (§3).** As a precise postulate it gives three things:
  1. a sign: the vacuum term must be > 0. This forbids route 3's exact zero and route 4's negative sign. The observed Λ_cc > 0 agrees, but the magnitude is off by 10¹¹⁰.
  2. a minimum size of 2/Λ ≈ 5 × 10⁻³² m. It must be Lorentz-invariant: LHAASO rules out linear Lorentz violation at Λ by a factor of 10⁴.
  3. "three zeros" with 0 ∼ ∞ (the projective line), read literally for the cutoff, forces f(0) = 0. That kills the gauge kinetic terms, so it is ruled out for the cutoff. The structure can only live elsewhere (§3.3).
  - The "junction field" reduces to known physics: vacuum energy or a thawing quintessence scalar.
  - Its photon coupling (the "light opposes dark" translation) is **not fixed**. The spectral action gives no φF F̃ at tree level, so the 0.28° birefringence hint is fit, not predicted.
- **Significance:** none. No paper or post.

---

## 1. Avenue scout (ranked)

Scores: (a) chance of a *sharp, SAM-3-specific* number; (b) time to a test. The ranking weighs (a) first, then (b).

| # | avenue | what SAM-3's extra structure fixes | (a) | (b) | status |
|---|---|---|---|---|---|
| 1 | Proton decay | B is exact in the spectral action: there is no ε_ABCD term and no X/Y or colour-triplet states (doc 57 [D]). That predicts **no p→e⁺π⁰ or ν̄K⁺ at any perturbative order**. It differs from SUSY GUTs, but not from high-scale SUSY without a GUT. The Planck-suppressed QQQL coefficient is unknown [U]. | high (null) | JUNO running since Jan 2026; Hyper-K from 2028 (e⁺π⁰ reach 6–7.8 × 10³⁴ yr); DUNE about 2031 [I] | done in doc 57; nothing new to compute |
| 2 | **Neutrino seesaw via n = 1** | The trace relation behind the M_t result requires Tr Y_ν†Y_ν = Tr Y_u†Y_u (Pati–Salam: Y_ν = Y_u) [D, docs 58/69/73]. That fixes y_ν3(Λ) | medium | now (NuFIT 6.0, DESI DR2, KamLAND-Zen, MEG II) | **pursued, §2** |
| 3 | m_t / M_h / M_W triangle | M_t comes out within 1σ (doc 73); M_W is an output (doc 82) | medium | now; HL-LHC | done (docs 73, 82); M_W is SM-like, not distinctive |
| 4 | "No true nothing" postulate (+ three zeros, junction field) | sign of the vacuum term; minimum size; excludes inversion-symmetric cutoffs | low–medium (sign only) | the sign is already known (Λ_cc > 0) | §3 |
| 5 | Junction field coupled to photons (birefringence) | the spectral action gives *no* φF F̃ at tree level (§3.5), so the coupling is free | low | now (ACT DR6 + Planck β = 0.277° ± 0.057° [I]); Simons Observatory, LiteBIRD later | §3.5 |
| 6 | Electron/neutron EDMs (tan β ≈ 59) | the CP phases are free entries of D_F [U], so there is no sharp number. M_S ~ 10 TeV with O(1) phases is constrained by JILA 2023 (d_e < 4.1 × 10⁻³⁰ e cm) [I], as for any high-scale SUSY | low | now; next generation ~10⁻³¹ | not pursued |
| 7 | Strong CP | the a₄ term has no F F̃ (§3.5), but θ̄ = θ − arg det M_q is not fixed, and there is no axion in the spectral action [D/U] | low | n2EDM about 2027–30 | not pursued |
| 8 | Higgs self-coupling / vacuum stability | the theory below M_S is the SM; λ(M_S) > 0 from SUSY matching, so the vacuum is stable [D, generic]. δλ₃/λ₃ ~ v²/M_S² ~ 10⁻⁴ | very low | HL-LHC ±30–50 %, then FCC | generic |
| 9 | Gravitational waves from doc 85's baryogenesis | the heavy spectrum gives no strong first-order transition, so there is no stochastic signal [D, qualitative] | very low (null) | LISA about 2035+ | generic null |
| 10 | Cosmological constant / f₀ magnitude | ρ_Λ⁽spectral⁾ ~ 48 f₄Λ⁴/π², which is 10¹¹⁰ times the observed value | fails [E] | — | in §3.1 |

## 2. The spectral seesaw (top open avenue)

### 2.1 Chain [D]
- The M_t result of docs 69–73 uses the H_u trace condition with n = (Tr Y_ν†Y_ν)/(Tr Y_u†Y_u) = 1. In Pati–Salam with one bidoublet this is the matrix identity **Y_ν = Y_u at Λ** [R: CCvS; doc 58].
- One-loop MSSM running from the doc 92/94 point (M_S = 11.7 TeV, tan β = 59.2) gives at Λ = 7.43 × 10¹⁵ GeV: g ≈ 0.68 for all three couplings, **y_t = 0.546**, y_b = 0.469, y_τ = 0.844.
  - y_t/g₂ = 0.807 against the spectral boundary √(5/9) = 0.745. The 8 % gap comes from the one-loop running against the docs' three-loop chain with thresholds [C].
  - The H_d condition closes to 3 % (11 y_b² + y_τ² = 3.13 vs (20/3) g² = 3.05).
  - The band below uses both y_ν3(Λ) = 0.546 (data-run) and y_ν3(Λ) = 0.504 (boundary).

### 2.2 Third generation (the trace fixes this much) [D]
- Running y_ν down from Λ with ν_R active gives y_ν3(M_R) = 0.530.
- The Weinberg operator runs from M_R to M_Z with factor 0.914 (MSSM to M_S, then SM [C]).
- m₃ = √Δm²₃₁ = 0.0501 eV (normal ordering, m₁ → 0; NuFIT 6.0 IC24+SK [I]).
- Result: **M_R3 = 1.55 × 10¹⁴ GeV = Λ/48** (1.33 × 10¹⁴ with the boundary y_t).
- DESI DR2 + CMB gives Σm_ν < 0.0642 eV [I], which means NO with m₁ < 4.2 meV, so m₃ ∈ [0.0501, 0.0503]. M_R3 is therefore pinned to about 15 %, dominated by the y_t(Λ) uncertainty.
- IO is excluded by DESI regardless of SAM-3 (Σ_min = 0.099 eV).
- M_R3 ≈ Λ/48 is not a number the spectral action predicts. The Majorana entry (or the σ coupling) is free [R: doc 58; CC2012]. It is a consistency value: M_R3 < Λ is satisfied [D].

### 2.3 Full matrix Y_ν = Y_u (inverse seesaw) [D, with A]
- Y_ν = V_L† diag(y_u, y_c, y_t)(M_R), with eigenvalues (2.9 × 10⁻⁶, 1.43 × 10⁻³, 0.530).
- V_L is either 1 or V_CKM (the PS motivation: Y_e = Y_d) [A].
- Inverse seesaw: M_R = v_u² Y_νᵀ m_ν⁻¹ Y_ν, scanned over δ_CP and the Majorana phases, 400 draws per lightest mass.
- [A] Requiring every Majorana mass to be ≤ Λ (D_F entries below the cutoff) gives:
  - **NO: m₁ ≥ 0.09 meV (V_L = 1) / 0.10 meV (CKM). IO: m₃ ≥ 0.49 meV.** For m₁ → 0 the heaviest M_R reaches 7 × 10¹⁷ GeV > Λ.
  - Combined with DESI: m₁ ∈ [0.1, 4.2] meV and Σm_ν ∈ [0.0589, 0.0642] eV.
  - m_ββ ∈ [0.08, 6.5] meV. That is the generic NO band, below LEGEND-1000/nEXO reach. KamLAND-Zen 2025 sets m_ββ < 28–122 meV [I].
  - Lightest right-handed neutrino: M₁ ∈ [2 × 10⁴, 10⁷] GeV. Thermal leptogenesis needs M₁ ≳ 10⁹ GeV (Davidson–Ibarra [R]), so it is impossible. That is consistent with the doc 93 T_R bound and the doc 85 low-T mechanism.
  - LFV: off-diagonal slepton masses come from running between Λ and M_k, with mass-insertion BR estimates [R, about a factor 3]. The boundary values are those of the doc 92 point, with m_ν̃R = m_ẽR and A_ν = A_t [A].
    - BR(μ→eγ) ≤ 1.3 × 10⁻²⁹ (V_L = 1) or ≤ 1.0 × 10⁻¹⁸ (CKM).
    - BR(τ→μγ) ≤ 2.4 × 10⁻¹⁵.
    - MEG II 2025: < 1.5 × 10⁻¹³ [I: arXiv:2504.15711]. For contrast, a PMNS-like Y_ν would give 2 × 10⁻¹⁴, so the PS structure is what makes LFV invisible.

**Verdict, §2:** the spectral relation pins M_R3 ≈ Λ/48. Every observable consequence is either generic (NO, Σm_ν, m_ββ) or out of reach (m₁ ≥ 0.1 meV, LFV ≤ 10⁻¹⁸). No sharp test. [E: no discriminating number]

## 3. "No true nothing", three zeros, the junction field

### 3.1 Postulate and the vacuum term
- **Postulate N0 [A]:** the spectral triple may not be empty or zero-dimensional. Equivalently, the spectrum of D below the cutoff is non-empty, so the spectral action of the vacuum satisfies Tr f(D²/Λ²) ≥ f(λ_min²/Λ²) > 0 for positive f.
- Consequence: the Λ⁴ (cosmological) term of the action has a fixed **positive** sign [D].
- Numbers (f₄ = 1, CCM coefficient 48/π² [R]):

| version of the action | Λ⁴ term (GeV⁴) |
|---|---|
| standard spectral action | +1.5 × 10⁶⁴ |
| route 3 supertrace (n_F = n_B) | exactly 0 |
| route 4 (m(s) = s, coefficient ∝ n_F − 2n_B) | −1.5 × 10⁶⁴ |
| observed (DESI DR2: H₀ = 68.36, Ω_Λ = 0.699 [I]) | 2.6 × 10⁻⁴⁷ |

- So N0 **forbids the route-3 exact cancellation and the route-4 negative sign** [D]. The sign agrees with the observed Λ_cc > 0. The magnitude misses by **10¹¹⁰** [E]: this is the cosmological-constant problem, unchanged.
- Honest reduction: at the level of "the vacuum is not empty", N0 is the known statement that the QFT/spectral vacuum carries zero-point energy. The only new content is the sign rule on the routes.

### 3.2 Minimum size [D]
- On S⁴ of radius a the Dirac spectrum is |λ| = n + 2 over a. The exact count below Λa = 1.9, 2.1, 3.1 is 0, 8, 40.
- So N0 requires **a ≥ 2/Λ = 5.3 × 10⁻³² m**, about 3300 Planck lengths.
- This is a diffeomorphism-invariant bound, not a lattice. If it were read as linear Lorentz violation at E_QG = Λ, LHAASO's GRB 221009A bound E_QG,1 > 1.0 × 10²⁰ GeV [I: PRL 133 (2024) 071501] would exclude it by a factor of **1.3 × 10⁴**. So the minimum length must be Lorentz-invariant.
- It has no low-energy signature [U]. A related known result is volume quantisation (Chamseddine–Connes–Mukhanov 2014 [R]).

### 3.3 Three zeros (+0, −0, and the central 0∼∞) [D/AN]
- **Matching structure:** the real projective line ℝP¹ (−∞ ≡ +∞) sitting inside the Riemann sphere ℂP¹. On ℝP¹ a path from the negative side to the positive side passes through either 0 or ∞. Joining 0 with ∞ is the inversion z → 1/z, whose fixed set |z| = 1 is the "junction".
- **In the spectral action**, the natural inversion is D ↔ Λ²D⁻¹ (UV ↔ IR), i.e. a cutoff with f(u) = f(1/u).
  - Then the Mellin transform satisfies M(s) = M(−s). Checked numerically for e^{−u−1/u}: M(±1) = 0.2797 and M(±2) = 0.5075.
  - A finite trace needs f(∞) = 0, hence **f(0) = f₀ = 0**. That removes the a₄ term: the gauge and Higgs kinetic terms and the quartic.
  - So the literal 0∼∞ identification on the cutoff is **excluded** [D].
- **Other readings:**
  - A two-sheeted branch point (√z), or a conifold / cosmological bounce with a_min > 0, is the same "never empty" statement as §3.2 [AN].
  - With a_min = 2/Λ it adds no constraint beyond N0, and no observable [U].
- **Net:** the three-zeros picture adds one negative result (no inversion-symmetric cutoff) and nothing testable.

### 3.4 The junction field: minimal properties
- A field that fills the vacuum without breaking Lorentz invariance must be **spin 0** (or a non-dynamical 4-form). A constant value gives **w = −1**, i.e. it *is* vacuum energy [D].
- To be distinct it must roll: mass ≲ H₀ ~ 10⁻³³ eV.
  - The natural spectral candidate is the Chamseddine–Connes dilaton (D → e^{−φ/2} D e^{−φ/2}) [R: J. Math. Phys. 47 (2006) 063504].
  - Its couplings are fixed by the Λ-dependent terms: the Einstein–Hilbert term, the cosmological term and the Higgs mass. The a₄ (gauge) terms are scale-invariant and do not couple to it at tree level [R].
  - Whether the Einstein-frame matter coupling is universal and how strong it is was not derived here [U]. If it is universal, Cassini requires α_c < 3.4 × 10⁻³ [R/I].
- **Against DESI:** thawing quintessence (exponential potential) tuned to w₀ = −0.752 (DESI DR2 + CMB + DESY5 [I]) gives λ = 1.25 and CPL w_a ≈ −0.33.
  - DESI prefers w_a = −0.86 (+0.23 −0.20), with w₀ + w_a < −1 (phantom crossing). A single canonical thawing field cannot cross, so it fits only partly (about 2.5σ off in w_a) [D].
  - This is generic quintessence, not a SAM-3 prediction.
- **Inflaton or Higgs vev?** An inflaton is not required by N0. The Higgs vev is an SU(2) doublet, not a singlet, so it is not the junction field [D].
- **Reduction:** vacuum energy (if constant) or generic quintessence/dilaton (if rolling). Nothing distinct and measurable is predicted.

### 3.5 "Light opposes dark": a photon coupling of the junction field
- **(1) Does the spectral action fix it?** No.
  - The a₄ term contains tr(Ω_μν Ω^μν). Computed: tr(σ₀₁σ₂₃) = 0, while tr(γ₅σ₀₁σ₂₃) = 4. A parity-odd F F̃ needs γ₅, and for the photon the chiral parts cancel: Σ(Q_L² − Q_R²) = 0 per generation.
  - The dilaton enters as a scalar (e^φ D). So **g_φγ = 0 at tree level** [D]. Loop or anomaly couplings would need extra chiral matter charged under φ [U].
  - A φF² coupling is also absent at tree level (the a₄ term is scale-invariant).
- **(2) Birefringence.** β = (g_φγ/2)Δφ. For the thawing field above, Δφ = 0.436 M̄_P since recombination.
  - The ACT DR6 + Planck joint value β = 0.277° ± 0.057° (4.8σ with instrumental priors, 3.5σ dust-robust [I: arXiv:2608.06480]; ACT DR6 alone 0.215° ± 0.074° [I: arXiv:2509.13654]) needs **g_φγ = 9.1 × 10⁻²¹ GeV⁻¹ = 0.022/M̄_P**.
  - This is a fit with one free number, not a prediction [E]. Known in the literature [R: Fujita, Murai, Nakatsuka, Tsujikawa, PRD 103 (2021) 043509].
- **(3) Consistency.**
  - φF F̃ does not change α and gives no long-range scalar force, so clocks and fifth-force tests do not constrain it.
  - If the same field had a φF² coupling ζ/M̄_P, today's roll (φ̇/M̄_P = 5.0 × 10⁻¹¹ yr⁻¹) and the clock bound |α̇/α| ≲ 10⁻¹⁸ yr⁻¹ [I, order of magnitude] require ζ < 2 × 10⁻⁸. That is consistent with the spectral action's tree-level ζ = 0.
  - For w₀–w_a, see §3.4.
- **Verdict:** consistent with the data, but the coupling is free, so it is not a prediction.

## 4. Failures and limits
- [E] No sharp SAM-3-specific testable number in any open avenue.
- [C] The seesaw uses one-loop running; y_t(Λ) carries an 8 % one-loop-vs-chain gap, which enters the M_R3 band. Non-universal y_τ running of κ was neglected (tan β = 59, about a few-% effect on the mixing).
- [A] The bound M_k ≤ Λ; V_L ∈ {1, CKM}; LFV boundary choices.
- [U] The dilaton's matter coupling and the Planck-suppressed proton-decay coefficients.
- **Not significant. No paper or post.**
