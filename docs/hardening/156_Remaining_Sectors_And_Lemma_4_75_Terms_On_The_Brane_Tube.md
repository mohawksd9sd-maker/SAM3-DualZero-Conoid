# Doc 156: The remaining form sectors of the two-speed test, and doc 122's boundary leftovers term by term

**Originator:** Shawn Dykes (doc 151 open doors: "the same test on the 1-form and 3-form parts" and "the term-by-term check of doc 122's boundary leftovers, doc 151 only checked the main term"; t1554u, t1556u). No paid or cloud compute was used, and nothing was posted.

- **Number note.** This work was first committed locally as doc 155. Another session pushed a different doc 155 (interactions at order ε² and ε³) first, so this one was renumbered to **156** before pushing. The pre-registration text still says "155 is the next free number"; that sentence is left as written.
- **Files** (in `experiments/doc156/`):
  - `criteria156.json`: the pre-registered criteria, committed **before** any code;
  - `amendment156.json`: an add-only correction to the pre-registration, also committed **before** any code (see Disclosures, item 1);
  - `engine156.py`: a small exterior-calculus engine (finite differences, numeric Hodge star) and the Taub-NUT forms;
  - `far156.py`: the computation, which writes `results156.json` and `log156.txt` (runtime about 5 minutes);
  - `run1_first_pass.log`: notes on the first pass of the boundary test, kept (Disclosures, item 2).
- **Tests:** `tests/test_doc156.py` (6 tests, about 14 s).
- **Labels:** [P] proven · [D] computed · [R] literature · [A] assumption · [AN] analogy · [I] heuristic · [U] unknown.

## Question

Doc 151 solved only one part of the brane-tube model: decaying harmonic **functions** on R³ × Taub-NUT (they fade at rate −4 along the brane, and the tube boundary terms at −7). But KL Lemma 4.75, which doc 122 §4 relies on, uses a **1-form** X, a **4-form** Θ(φ̃) and the **3-form** φ. Two questions:

1. Do the other form sectors of R³ × Taub-NUT also fade at the ordinary rate along the brane?
2. Lemma 4.75 uses **two** integrations by parts, ∫ dX∧dX∧φ = ∮ X∧dX∧φ (eq. 145) and ∫ ζ∧dX = ∮ Θ∧dX (eq. 147). Do **both** boundary terms vanish on the tubes?

## Verdict: SLOW_SECTOR_FOUND_CONDITION_NEEDED, as pre-registered. Not significant on its own.

| test | result |
|---|---|
| S1: structure | Taub-NUT has one square-integrable harmonic 2-form **F** = d(V⁻¹η). It is closed, anti-self-dual and **not** parallel. The three Kähler forms ω_a are closed, self-dual and parallel. So in every "parallel" sector the Hodge Laplacian acts as the scalar Laplacian, and the 1-forms of type I_a df also reduce exactly to scalar problems. Two ways agree to 10⁻¹⁰ (7D), and the controls break as they must. |
| S2: the one slow sector | A 3-form c(t) dt_i∧F has Δ(cF) = (Δ_t c)F exactly, so its far field along the brane is the Green function of R³: **c = Q/(4πD), rate μ = −1** (measured −1.0000), and on generic rays **ν = −3** (−2.984 at distances up to 320). This is the **lower end of the FHN window (−3, −1)**, not inside it. Every other sector fades at −4. |
| S3: both boundary terms, term by term | On the tubes, both terms vanish in every case tested: slope **−1** for the F-sector tail, **−3** for a faster F-sector control, and exponent **≤ −9** for the scalar-sector candidate (−9.07 on the tube, −5.93 in the bulk). **But** on the rest of the sphere, any field whose dX has an F-component leaves a non-vanishing boundary term: it grows like **R** for the slow tail and tends to a **nonzero constant** for the fast control. Only the dt₁₂₃ channel of φ contributes. |

**Effect on docs 121–122:** unchanged conditional status. The tubes themselves add nothing (this now covers both integrations by parts, not only the f·∂f term). But doc 122 §4 needs **one extra condition** in the F-sector: dX must have no F-component on the end (equivalently, a zero tail charge). Whether the real deformation has one is **not** computed here (section 4).

## 1. The sector map [P/D]

Forms on R³_t × Taub-NUT split by their degree on Taub-NUT. The Hodge Laplacian on a product is exactly Δ_t ⊗ 1 + 1 ⊗ Δ_TN, so the far field along the brane is set by the zero modes of Δ_TN on forms.

| sector | what it is | far field along the brane | status |
|---|---|---|---|
| (i) coefficient × parallel form (dt^I ⊗ {1, ω_a, vol}): 3 of the 7 one-form directions (dt_i) and 10 of the 35 three-form components | scalar Laplacian on the coefficient | **−4**, tube terms −7 (doc 151) | [P] reduction, checked numerically; rate from doc 151 |
| (ii) 1-forms I_a df | Δ(I_a df) = I_a d(Δf) | **−4**, inherited from f | [P] reduction, checked numerically; rates measured from the doc 151 solution |
| (iii) the F-sector: a(t) ∧ F | Δ(cF) = (Δ_t c)F, F is a bound state | **−1** (Green function of R³) | [P] + [D] |
| (iv) the continuum part of Λ²₋ and the "ker D" 1-forms | not reduced to scalar problems | predicted −4 from a spinor and threshold argument | **[U] not solved here** |

The reason sector (iii) is special: a bound state (an L² harmonic form) of the transverse space behaves, along the brane, like a **field living on the brane**, and fields on a 3-dimensional brane fade like 1/D. In string language this is the brane's own worldvolume gauge field. F is circle-invariant, decays like r⁻² and has ‖F‖² = 4π·ℓ·q (= 4π² here).

## 2. S1 and S2: structure and the slow sector

**Set-up.** Taub-NUT in Gibbons–Hawking form: V = 1 + q/r (q = 1/2), dA = *₃dV, η = dτ + A, circle length ℓ = 4πq, ω_a = η∧dx_a − (V/2)ε_abc dx_b∧dx_c, φ = dt₁₂₃ + Σ dt_a∧ω_a.

**S1, way 1 (exact symbolic derivatives, sympy):** curl A − ∇V = 0 (2·10⁻¹⁷); *F = −F (4·10⁻¹⁷); *ω_a = +ω_a (2·10⁻¹⁶); ∇ω_a = 0 by symbolic Christoffel symbols (1.4·10⁻¹⁷); **control:** ∇F ≠ 0 (0.034), so F is not parallel; ‖F‖² = 39.478418 = 4πℓq exactly. (The symbolic "dF = 0" is zero by construction, so it is a weak check; the real closure test is way 2.)

**S1, way 2 (a separate numeric engine: 4th-order finite differences and a numeric Hodge star in 4D and 7D):**
- dF = 1.5·10⁻¹¹; *F/F = −1; ΔF = 1.2·10⁻⁶ relative; Δω_a = 1.7·10⁻¹⁰; ‖F‖² by quadrature 39.478365 (1.3·10⁻⁶ from exact).
- 7D scalar reductions for a non-harmonic f(t, x): Δ₇(f ω_a) − (Δ₇f) ω_a = 2.5·10⁻¹⁰ relative; Δ₇(I_a df) − I_a d(Δ₇f) = 3.1·10⁻¹⁰ relative.
- **Controls that must differ:** (1+r)F is not harmonic (0.49); (1+r) f ω_a fails the reduction (0.67); (1+r) I_a df fails the commutation (0.45).

**S2, way 1:** the product identity Δ₇(cF) = (Δ_t c)F is exact, and the Poisson solution of Δ_t c = source is c(D) = Q/(4πD) outside the source. **Way 2:** the 7D engine gives Δ₇(cF) − (Δ_t c)F = 3.8·10⁻⁶ relative for c = exp(−|t|²), the same for the 3-form c dt₁∧F, and 9·10⁻⁷ for the harmonic c = 1/|t|; the control (1+r)cF fails (1.7). A numerical shell-theorem solve gives c(D)·D/(Q/4π) = 1.000000 at D = 5…160.

**Rates of |cF|** for the tail c = Q/(4πD): along the brane (fixed r) **μ = −1.0000**; on generic rays **ν = −2.984** (prediction −3 ± 0.05; the small difference is the q/r correction in V and F's profile at finite distance); ν − (μ − 2) = 0.016. So the corner rule ν = μ − 2 holds here too. The doc 151 scalar-sector control has μ = ν = −4, clearly different.

**What this does to doc 151's window [I].** Doc 151's count (9 modes, only μ = 0 in the window μ ∈ (−1, 1)) is untouched: a weight strictly inside (−1, 1) meets no new root. But the F-sector's μ = −1 sits exactly at the lower edge of that window, so the window cannot be widened downward without letting in the 1/D tail. (The constant-coefficient F-sector modes dt_i∧F, with μ = 0, number 3 per brane, the same as doc 121's shifts. Whether they are the same modes is plausible but not shown here [AN].)

## 3. S3: both boundary terms of Lemma 4.75, term by term

**Candidates** [A, constructed for the test]. In the F-sector a natural field is X = c(t) V⁻¹η, so dX = dc∧V⁻¹η + cF, with the 4-form Θ = −c V⁻¹ dt₁₂₃∧η (so dΘ = dX∧φ on the dt₁₂₃ channel). Smooth cores keep Stokes valid: slow c = (Q/4π)(s²+1)^(−1/2) (tail charge Q); fast control c = (Q/4π)(s²+1)⁻¹.

**Way 1 (boundary).** The 6-form integrals over S_R = {|t|² + r² = R²}, reduced to a 1D quadrature through the flux (*β)(∇ρ), split into the tube (r < 2) and the rest. The orientation was calibrated on a known flux (i_E vol with E = t_i ∂_{t_i} gives 3·Vol(B_R); ratio 0.9999998).
**Way 2 (Stokes).** The volume integrals of dX∧dX∧φ (eq. 145) and ζ∧dX (eq. 147) over {ρ < R}, a 2D quadrature with integrand from the engine. Boundary and volume agree to **6.9·10⁻⁷** (slow) and **1.7·10⁻⁴** (fast), over R = 10…320. B1 and B2 come out **equal** at every R, as they must for these candidates (magnitudes shown; the overall sign is an orientation convention).

| candidate | tube part: slope in R | rest of the sphere: slope in R | total |
|---|---|---|---|
| F-sector, **slow** tail (c ~ Q/4πD) | **−1.000** (−9.9·10⁻³ at R = 320) | **+1.051** (→ +1) | grows: B/(Q²ℓqR) = 0.74, 0.86, 0.93, 0.96, 0.98, 0.99 at R = 10…320 |
| F-sector, **fast** control (c ~ s⁻²) | **−3.001** (−9.7·10⁻⁸ at R = 320) | **+0.038** (→ 0) | tends to the constant ‖F‖²∫c² d³t = 2.467 (2.450 at R = 320, 99.3 %) |
| scalar sector, X = I_a df (doc 151 solution) | exponent **−9.07** (bound) | exponent **−5.93** (bound) | all vanish |

**Term-by-term table** (Stokes volume integrals of dX∧dX∧φ over ρ < 20; "a" is the dc∧V⁻¹η part of dX and "b" is the cF part; channel 0 is dt₁₂₃, channel 1 is Σ dt_a∧ω_a):

| term | channel 0 | channel 1 |
|---|---|---|
| a∧a | 2·10⁻²⁵ | 2·10⁻¹² |
| a∧b (and b∧a) | 2·10⁻¹² | −9·10⁻¹³ |
| **b∧b** | **−53.83** | 0 (exactly) |

So a **single** term carries the whole boundary integral: (cF)∧(cF)∧dt₁₂₃ = −|cF|² vol. The dt_a∧ω_a channels vanish because F is anti-self-dual and ω_a self-dual, so F∧ω_a = 0.

**Why the "rest" term cannot be removed [I/P].** The potential V⁻¹η of F cannot be made to decay: for any potential λ′ of F, ∮ λ′∧F over the circle at transverse infinity equals ‖F‖² = 4πℓq ≠ 0, so |λ′| cannot fall faster than r⁰ while |F| ~ r⁻². Hence **any** F-component in dX makes ∮ X∧dX∧φ tend to −‖cF‖² or grow, on the part of the sphere far from the brane. That is a statement about the bulk of the end, where the FHN window applies, not about the tubes. It was pre-registered wrongly (the first wording predicted the faster candidate would vanish on the whole sphere); see Disclosures, item 1.

## 4. What it means for doc 122 §4 [I]

- **The tubes are fine, for both integrations by parts.** Every tube term fades (slopes −1, −3, ≤ −9). Doc 151's verdict for the tubes holds term by term in the sectors tested.
- **One extra condition in the F-sector.** Lemma 4.75's decay hypothesis cannot hold on the end for a deformation whose dX has an F-component. The tail amplitude (the "charge" Q) is a Gauss-law quantity proportional to ∫ ζ∧F over the filled-in region, where ζ = dΘ. If that vanishes, there is no slow tail. This is a statement of **what is needed**: whether Q or the F-component of dX is zero for the actual deformation is a global quantity that was **not** computed.
- **Probably not an issue for doc 122's own ξ [I].** Doc 122 §4 works with functions (h, f), which live in the scalar sectors (i)–(ii). But I did not re-derive that the lemma's X and Θ for that ξ have no F-component, so this is a pointer, not a result.
- **Not an obstruction to the +1.** It sharpens an assumption.

## Disclosures

1. **A pre-registered prediction was wrong and was corrected before any code (`amendment156.json`).** The first wording said the faster control would give a vanishing boundary term (slope −1) over the whole sphere. Working out the hand algebra, I found that X = cV⁻¹η does not decay across Taub-NUT, so the part of the sphere far from the brane contributes a non-vanishing term for any c. The amendment (committed before any code) replaced it with a tube/rest split, regularised candidates, and the corrected predictions, all of which the run then met (tube slopes −1 and −3, rest slopes +1 and 0).
2. **Volume quadrature refined after the first S3 run.** The first volume integral (polar quadrature, 24 × 24 nodes per segment) disagreed with the boundary integral by 4.7 % at R = 320, because it under-resolved the thin tube and F's r⁻² profile; the pre-registered Stokes tolerance (10⁻³) failed. I redid it in (r, s) coordinates with geometric r-segments. The boundary results and slopes were identical in both runs (`run1_first_pass.log`).
3. **A test-code bug.** The first S1 run printed pass = False because the sign test compared a float with the integer −1 using ==. Every number was fine; the test now uses |ratio + 1| < 10⁻⁶.
4. **Weak check noted.** The symbolic dF = 0 is zero by construction; the real test of closure is the engine's 1.5·10⁻¹¹.
5. **Constructed candidates.** X = cV⁻¹η is my construction for the F-sector, with Q = 1 (all boundary terms scale like Q²). It is not a solution of the full G₂ equations. The tube/rest split uses r_tube = 2; the tube part scales like 1/R for any choice.
6. **Not solved [U].** The continuum part of Λ²₋ and the "ker D" 1-forms (sector iv); a coupled solve of the full 7D Hodge system; the nonlinear terms.
7. **Software.** Run with the existing interpreter `/workspace/sam3-work/.venv/bin/python` (read-only use).

## Open doors (nothing is closed)

1. Does the actual doc 122 deformation have an F-component in dX (is the tail charge ∫ζ∧F zero)? This needs the actual first-order data from docs 121–122; small and free.
2. Solve sector (iv) numerically (the continuum part of Λ²₋ and the "ker D" 1-forms) to confirm the −4 prediction.
3. A proof of the two-weight (quasi-fibred-boundary) theory for G₂; watch for FHN's promised paper on Dirac-type fixed loci.
4. Everything listed after docs 148, 150 and 153 stays open. Door one's global solve is paid (only with approval). Doc 139 stays reserved.
5. The doc 125 fourth point stays **parked, not closed**.

Negatives here mean **not found within the tested framework**, never "impossible".

---

## Addendum (doc 157, add-only)

Open door 1 was run in doc 157. The obstruction element ξ has no F-part (it is pure Λ²₇, F is pure Λ²₁₄). The F-part of dX is the F-component of the torsion, and for a bending form a_i dt^i∧F that torsion is exactly (div a) dt₁₂₃∧F. Doc 122's order-ε bending cancels it by its own equation, and the actual bending's tail has zero monopole charge: it is a dipole 1/r tail in Λ³₂₇, which does not feed f or X. So the extra condition of this doc holds at order ε. Order ε² is open (it needs h₂), and the cross terms between the F-sector 4-form and the non-F parts of dX were not checked. See doc 157.

## Addendum (doc 161, add-only)

The F×non-F cross terms of this doc's two integrations by parts (Θ_F ∧ dX_S and the other mixed pieces) were checked in doc 161. They vanish as R → ∞ when dX_S has no net F-charge, on the tubes and on the rest; a control with an F-component grows. Combined with this doc's F×F analysis and doc 157's zero tail charge at order ε, the boundary terms of Lemma 4.75 are under control in the tested face model at that order. Order ε² is still open. See doc 161.
