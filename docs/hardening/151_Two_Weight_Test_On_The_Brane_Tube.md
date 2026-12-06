# Doc 151: The two-speed (two-weight) fading test on the brane tube, and doc 122's leftover boundary step

**Originator:** Shawn Dykes (doc 148 open doors 1 and 4; t1554u "Gonna do all the smaller tests first"; t1556u). No paid or cloud compute was used, and nothing was posted.

- **Files** (in `experiments/doc151/`):
  - `criteria151.json`: the pre-registered criteria, committed and pushed at f6f8e60 **before** any doc 151 code;
  - `twoweight151.py`: the computation, which writes `results151.json` and `log151.txt` (runtime about 7 s); committed with the results at c1083a6;
  - `run1_first_pass.log`: the first-pass output, kept (see Disclosures).
- **Tests:** `tests/test_doc151.py` (5 tests).
- **Labels:** [P] proven · [D] computed · [R] literature · [A] assumption · [AN] analogy · [I] heuristic · [U] unknown.

## Question

Doc 148 found that doc 121's brane-shift modes fade at rate −2 away from the branes but do not fade at all along them. So the far-region step needs a "two-speed" (two-weight) theory, with one fading rate for the main part of the far region and one for each brane tube. Two questions were pre-registered:

1. On the model shape right around one brane, does an admissible two-weight window exist? If so, does it give exactly doc 121's count (9 modes, 3 in the symmetric sector)?
2. Doc 122's leftover step: in its cone-point argument (§4, the KL Lemma 4.75 integration by parts), do the boundary terms on the brane tubes vanish far out?

## Verdict: WINDOW_EXISTS_AND_TUBE_TERMS_VANISH, as pre-registered. Not significant on its own.

| test | result |
|---|---|
| T1: face roots and corner rule | Along the brane, the allowed fading rates are **μ = m − 1** for a bending of degree m, plus μ = −2, −3, … from the singular branch. There is **no** rate strictly between −2 and 0. The rate along the brane and the rate away from it are tied by **ν = μ − 2**. The window ν ∈ (−3, −1) (FHN) therefore corresponds to μ ∈ (−1, 1), which contains only μ = 0: the **3 rigid shifts per brane, 9 in all**, exactly doc 121's count. Two ways agree to 3·10⁻¹⁵, and the non-harmonic control breaks as it must. |
| T2: fading of decaying harmonic functions on R³ × Taub-NUT | They fade at the **ordinary rate −4 along the brane too**, with the same Gauss-law size in every direction. The ratio is 1.023 at distance 100 and drifts to 1.007 by 300, like q/D. Flat control: error 7·10⁻⁴. The infinite-circle control fades differently (−5 along the brane, −2.5 across it), so the test has teeth. |
| T3: doc 122's boundary terms on the tubes | The tube part fades at rate **−7.1**, the rest at −4.0. Their ratio at D = 20 and 100 is 3·10⁻³ and 2·10⁻⁵. The total flux equals the source to 0.1 % (Gauss law). The tubes add nothing to the integration by parts in the limit. |

**Effect on docs 121–122:** both stay conditional, because no G₂ theorem was proven here. But the far-region assumption is narrowed again. In the tested linear model, a two-weight window **exists** and gives **exactly** doc 121's count, and doc 122's boundary step works on the tubes. What remains is to build that two-weight theory for the full G₂ equations (section 5).

## T1. Face roots, the corner rule, and the count

**Set-up [A]** (the IIA linear model of docs 121–122):
- Bend one brane by a normal field n(t) = J∇ψ(t).
- To first order, h changes by δh(t₀, y) = (4q/π²) ∫ (y·n(t)) / (|t₀ − t|² + |y|²)³ d³t, with q = 1/2.
- McLean's linearisation (doc 122) requires Δψ = 0 on the brane.

**Way 1 (closed form, [P]).** For harmonic n, the mean-value property gives δh = q n(t₀)·y/|y|³ exactly. Then:
- along the brane, at fixed y with |t₀| = R → ∞: δh ~ R^{m−1}, so μ = m − 1;
- in a generic direction (|y| ~ |t₀| ~ R): δh ~ R^{m−1}·R/R³, so ν = m − 3 = μ − 2.

**Way 2 (direct quadrature [D]).** The integral was computed with a 160 × 32 × 64 product rule (the s = |y| tan u substitution is exact), at R = 10…160:

| profile ψ | μ along the brane (quadrature / closed form / predicted) | ν generic (quadrature / closed form / predicted) | quadrature vs closed form |
|---|---|---|---|
| m = 1, translation | 0.0000 / −0.0000 / 0 | −2.0000 / −2.0000 / −2 | 3.3·10⁻¹⁵ |
| m = 2, tilt | 1.0000 / 1.0000 / 1 | −1.0000 / −1.0000 / −1 | 3.4·10⁻¹⁵ |
| m = 3 | 2.0000 / 2.0000 / 2 | 0.0000 / 0.0000 / 0 | 3.8·10⁻¹⁵ |
| control: ψ = t₁⁴ (not harmonic) | 2.886 / 3.000 | 1.000 / 1.000 | **42** (the closed form fails, as required) |

The m = 1 row reproduces doc 148 B2 (rate 0 along the brane, −2 generic).

**Face roots and window [P].**
- Harmonic ψ on R³ has degrees m ≥ 0 or −1 − m′.
- Constant ψ gives n = 0, so the regular roots are μ = 0, 1, 2, … and the singular ones are μ = −2, −3, …. The interval **(−2, 0) is root-free**.
- The FHN window ν ∈ (−3, −1) becomes μ ∈ (−1, 1) and contains only μ = 0.
- Its dimension is the number of degree-1 harmonic ψ modulo constants: 3 per brane, **9 in total**. In the SO(2)-symmetric sector it is 3 (doc 121).
- The excluded neighbours match doc 121's reasons:
  - tilts (μ = 1 ↔ ν = −1) change the asymptotic planes;
  - the m′ = 0 singular branch (μ = −2 ↔ ν = −4) is the decaying kind doc 122's bending belongs to.

**What it means [I].** Take the two-weight space with main-face weight in (−3, −1), brane-face weight just below 0, and the rigid face shifts added by hand. It has no root on either weight, and it counts exactly doc 121's modes. So in this linear model, the "two-speed" bookkeeping doc 148 asked for is consistent.

## T2. Do decaying harmonic functions fade slowly along the brane? No.

**Set-up.** Use the exact one-brane M-theory structure R³ × Taub-NUT, with V = 1 + q/r (docs 122/124). Circle-invariant functions obey Δ_t f + V⁻¹ Δ_x f = −g. The source g is a unit Gaussian, and Q_V = ∫ V g d⁶x.

- **Way 1 (Gauss law plus the zero-energy argument [I/P]).** The total flux at infinity equals Q_V. The bounded transverse harmonic function on Taub-NUT is constant, so the leading far field is Q_V/(4π³D⁴) in **every** direction, along the brane included.
- **Way 2 (axisymmetric finite volumes [D]).** In (s = |t|, r = |x|): 378 × 378 stretched grid, Dirichlet wall at 2000, solved with a sparse direct solver.

| case | rate along the brane (r = 0.5 / 1.5) | diagonal | across (s = 0) | size vs Gauss law at D = 100 |
|---|---|---|---|---|
| **R³ × Taub-NUT** | −4.050 / −4.039 | −3.987 | −3.957 | 1.023 / 1.022 / 0.995 / 0.981 |
| flat control (V = 1) | −3.999 / −3.994 | −4.000 | −4.000 | error vs the exact shell-theorem answer 7·10⁻⁴ |
| infinite-circle control (V = q/r, i.e. R³ × R⁴) | −4.997 / −4.990 | −4.84 | −2.494 | very different, as required |

- **Extended distances (not pre-registered):** the Taub-NUT ratio drifts toward 1 like q/D. Along the brane it goes 1.023, 1.016, 1.010, 1.007 at D = 100, 150, 225, 300; across, 0.981 → 0.993. That fits a 1/D correction from V's q/r tail.
- **Reading [I].** At finite circle size, nothing fades slowly along the brane: decaying harmonic functions fade at the bulk rate −4 everywhere. (At infinite circle size, the AC limit of doc 120, the behaviour is different, and the test sees it.)

## T3. Doc 122's leftover step: boundary terms on the brane tubes

Using the T2 solutions, B(D) = ∫_{S_D} f · (V-weighted normal flux) was computed on spheres of radius D. It was split into the tube part (r < 2) and the rest, using an angular quadrature with 20 001 points:

| case | tube part, rate | rest, rate | tube/rest at D = 20 → 100 | flux / Q_V |
|---|---|---|---|---|
| R³ × Taub-NUT | **−7.10** | −3.99 | 2.95·10⁻³ → 1.97·10⁻⁵ | 1.0010 at every D |
| flat control | −7.00 | −4.00 | 1.70·10⁻³ → 1.36·10⁻⁵ | 1.0010 |

- **Way 1 (bookkeeping):** rest ~ D⁻⁴·D⁻⁵·D⁵ = D⁻⁴, and tube ~ D⁻⁴·D⁻⁵·(tube cross-section)·D² = D⁻⁷. Way 2 (the table) agrees.
- **Reading [I].** The integrations by parts in doc 122 §4 (KL Lemma 4.75) pick up no extra contribution from the brane tubes in the limit. This was checked for the representative term f·∂f of a decaying harmonic function, not term by term for the whole lemma.

## Disclosures

1. **AC control wall.** In the first pass (`run1_first_pass.log`) the infinite-circle control gave rate −5.43 along the brane, against a pre-registered tolerance of ±0.2 around −5. Its far wall at r = 2000 sits at R⁷ distance √(4qr) ≈ 63, closer than the probe points. The wall was moved to r = 2·10⁵ for that control only, giving −4.997. The control already differed clearly from Taub-NUT in the first pass (−5.4 vs −4.0 along the brane; −2.5 vs −4.0 across).
2. **Extra check.** The extended-distance check (D up to 300) was added after the first pass and was not pre-registered.
3. **Edge of tolerance.** The Taub-NUT rates (−4.05 along the brane, −3.96 across) sit within the pre-registered ±0.05 but near its edge. Read together with the drift in item 2, this is a q/D finite-distance effect, not a slow face.
4. **Software.** Run with the existing interpreter `/workspace/sam3-work/.venv/bin/python` (read-only use).

## 5. Translation and assumptions

**(1) What was tested.**
- T1 is the IIA linear brane model of docs 121–122.
- T2 and T3 use the exact one-brane M-theory face model R³ × Taub-NUT, circle-invariant functions only.
- The three-brane system enters only through doc 148, whose partner terms fade at rate −3 on each face.

**(2) Assumptions this adds [A]:**
- the full G₂ deformation operator behaves on each face like these model operators (h-sector and functions);
- the 1-form and 3-form sectors were **not** computed.

**(3) Still not done [U]:**
- a two-weight G₂ deformation theorem (Fredholm theory, moduli, adiabatic gluing);
- the form sectors of the face model.

So docs 121–122 remain **conditional**; this doc narrows, but does not remove, the assumption.

## Open doors (nothing is closed)

1. The 1-form and 3-form sectors of the face model R³ × Taub-NUT (free, small): same two-weight test for closed and coclosed 3-forms.
2. A proof of the two-weight theory for G₂ (mathematics; QFB analysis of Kottke–Rochon is the candidate framework, doc 148).
3. Literature watch: FHN's promised paper on Dirac-type fixed loci.
4. Everything listed after docs 148 and 150 stays open. Door one's global solve is paid (only with approval). Doc 139 stays reserved.
5. The doc 125 fourth point stays **parked, not closed**.

Negatives here mean **not found within the tested framework**, never "impossible".

---

## Addendum (doc 156, add-only)

Open door 1 (the form sectors) was run in doc 156. Doc 151's count of 9 modes stands. But the claim that nothing fades slowly along the brane holds only for the function-type sectors: the sector built on Taub-NUT's square-integrable harmonic 2-form F fades like 1/D along the brane (μ = −1, ν = −3). Doc 151's boundary check covered the main term only; doc 156 checks both integrations by parts term by term. The tube parts vanish in every sector tested, but the F-sector adds one extra condition on the end. See doc 156.
