# Doc 148: The far-region assumption — does FHN-type ALC theory cover branes that reach infinity?

**Originator:** Shawn Dykes (doc 121 caveat 2; doc 137 open door 2; t1553u: "Other tests can we run before the thirteen?"). No paid or cloud compute was used, and nothing was posted.

- **Files** (in `experiments/doc148/`):
  - `criteria148.json`: the pre-registered criteria, committed and pushed at 818e506 **before** any doc 148 code;
  - `far148.py`: the light numerics, which write `results148.json` and `log148.txt` (runtime about 15 s), committed at 9aedb2e.
- **Tests:** `tests/test_doc148.py` (5 tests).
- **Labels:** [P] proven · [D] computed · [R] literature, read this session · [A] assumption · [AN] analogy · [I] heuristic · [U] unknown.

## Question

Docs 121–122 found that the brane-displacement count has one free parameter to spare (the "+1"), and that it survives the next correction. Both rest on one unproven step: that the Foscolo–Haskins–Nordström (FHN) theory of ALC G₂ spaces (spaces where a circle of fixed size sits over a cone far out) still works when the circle **shrinks to zero along branes that run off to infinity**. Three questions were pre-registered:

- (a) Is that extension already a theorem somewhere?
- (b) If not, do the specific linear and small-circle steps docs 121–122 used actually hold for these brane ends?
- (c) Does a variant with compact branes and net D6 charge give the same "+1"?

A cheap literature check for doc 97 (goal 2) is recorded in section D.

## Verdict: SHARPENED_CONDITIONAL. Not significant.

| test | result |
|---|---|
| (a) literature | **Not found in the sources searched.** No theorem covers circle actions whose fixed set reaches infinity. FHN even defer the *compact* case to "a future paper", and no such paper appears in their arXiv listings through 5 December 2026. |
| (b) the steps | **They hold only with a two-weight framework: STEPS_HOLD_ONLY_WITH_MULTI_WEIGHT.** Away from the branes, doc 121's rates are reproduced exactly. Along each brane the brane-translation mode does **not** decay (rate 0), so FHN's single-rate window does not contain it as written. What is left after removing that brane's own rigid shift decays fast (rate −3). The small-circle error in the brane tubes decays at rate −2. |
| (c) compact branes | **NOT_REPRODUCED_WITHIN_TESTED_FRAMEWORK.** Flat space has no compact special Lagrangian branes, which was checked two ways. The known compact example (a 3-sphere brane in the smoothed conifold) has no crossings and no position parameter. Compact branes move only by their b₁, so the "+1", which is a translation, does not carry over automatically. |
| doc 97 n_s | **Not found in the sources searched** (section D). |

**Effect on docs 121–122:** their status is unchanged (POSITIVE-CONDITIONAL and SURVIVES-CONDITIONAL). The assumption is now stated precisely (section 5), and nothing found contradicts the "+1". Nothing is upgraded or withdrawn, and the door stays parked.

## A. Literature [R]

Every source below was fetched this session (5 December 2026, America/Chicago).

- **FHN17**: Foscolo–Haskins–Nordström, *Complete non-compact G₂-manifolds from asymptotically conical Calabi–Yau 3-folds*, https://arxiv.org/abs/1709.04904 (Duke 2021). Its construction uses a **principal** circle bundle, so the circle never degenerates. On fixed points it says:
  - "one natural way to obtain such solutions is to permit Dirac-type singularities along a smooth compact special Lagrangian submanifold L in B. This case will be treated in a future paper";
  - "A systematic analytic treatment of such circle-invariant collapse with unbounded curvature is therefore more complicated and we will not consider it further in the current paper. At the linear level it would involve studying solutions to the Calabi–Yau monopole equations with Dirac-type singularities along a smooth compact 3-manifold."
  - Its example of a non-free circle action is "collapse to the Candelas–de la Ossa–Stenzel AC metric on the smoothing of the conifold … The fixed point set of the circle action is a smooth compact 3-manifold (a 3-sphere …)".
  - So even **compact** fixed sets are deferred. Non-compact ones are not discussed.
- **FHN26**: *Complete noncompact G₂-manifolds with ALC asymptotics*, https://arxiv.org/abs/2604.14704.
  - Definition 1.3: an ALC end is asymptotic to a circle bundle over the exterior of a cone. Circle fibrations over orbifolds are ruled out by definition, and §4.5 adds Seifert fibrations. Neither allows the circle to shrink to a point along a locus outside a compact set.
  - Theorem D (moduli at rates ν ∈ (−3, −1)) and Theorem E (principal bundles over AC Calabi–Yau 3-folds) are stated for these ends.
  - §10 states the Fredholm theory with conical points "without proof" (their words: "We summarise this theory in the following statements without proof").
- **KL**: Karigiannis–Lotay, *Deformation theory of G₂ conifolds*, https://arxiv.org/abs/1212.6457. It covers AC and conically singular ends only.
- **arXiv author listings** (export API, sorted by date). Latest Foscolo papers: 2609.28280 (IIB cohomogeneity one, with García-Fernández) and 2604.14704 (FHN26). Haskins and Nordström in math.DG: 2604.14704, then 2501.05437 (Sp(2)-invariant Laplacian-flow solitons). **None treats Dirac-type fixed loci.**
- **Abstract searches** ("circle-invariant" with G₂; "Dirac singularities" with "special Lagrangian"; ALC with G₂ and fixed; "intersecting D6" with G₂) found no theorem. The nearest papers are physics (e.g. Behrndt–Dall'Agata–Lüst–Mahapatra, hep-th/0207117, *Intersecting 6-branes from new 7-manifolds with G₂ holonomy*) or about other questions (Sá Earp–Stein 2506.15482; Lejmi 2611.22931).
- **Singular Calabi–Yau monopoles** (the linear problem FHN17 names): Yang Li, https://arxiv.org/abs/2503.12075, extracts abelian monopoles with Dirac singularity along a calibrated cycle as a large-mass limit. This concerns gauge fields on a fixed AC Calabi–Yau, not G₂ metrics.
- **The candidate analytic framework: quasi-fibred boundary (QFB) metrics.**
  - Kottke–Rochon, https://arxiv.org/abs/2103.16650. Fully elliptic QFB operators are Fredholm, and the Hodge–de Rham operator of *certain* QFB metrics is Fredholm.
  - Companions: https://arxiv.org/abs/2103.16655 (L² cohomology) and https://arxiv.org/abs/2206.07262 (products of manifolds with fibred corners).
  - Rochon, https://arxiv.org/abs/2507.09451 (in French), shows that maximal-order Taub-NUT deformations of the Euclidean metric are QFB. These are hyperkähler.
  - Our brane end looks like R³ × Taub-NUT near each brane and ALC elsewhere. That is the fibred-corner shape QFB is built for [I]. **No G₂ moduli or adiabatic theorem in the QFB class was found.**

**Answer to (a): not found in the sources searched.** This does not say the extension is false or new. It says no stated, proven theorem covering it was found.

## B. The steps docs 121–122 used, tested on the brane end [D]

Model as in docs 121–122 [A]: h = 1 + Σ q/ρ_k with q = 1/2 and ε = 1, circle length 2π h^{-1/2}, hexagonal planes and doc 121's relative displacement. Each check is done two ways.

### B1. The brane end is not FHN-ALC, but it is ALC away from thin tubes

| check | way 1 | way 2 | result |
|---|---|---|---|
| circle length near brane 0, at R = 10, 10², 10³, 10⁴ | direct evaluation at distance d = 10⁻¹…10⁻⁴ | log-slope in d | 2.56 → 0.88 → 0.28 → 0.089 at every R; slope 0.498 (→ 0 like d^{1/2}). Not a circle bundle outside any compact set [D] |
| fraction of each sphere S_R where the circle is shorter than 2π/√2 | tube formula 16 d₀³/(πR³), with a partner-brane correction using doc 122's distance (√3/2)\|t\| | Monte Carlo on S⁵ (4·10⁶ points; 6.4·10⁷ at R = 64) | MC / corrected formula = 0.995, 1.033, 0.945, 0.987 at R = 8, 16, 32, 64; last-pair MC slope −3.02. The collapse set is a vanishing fraction ~R⁻³ [D] |

**Reading [I].** Far out, the space looks like an ALC end except in tubes of fixed width around the three brane rays. Inside those tubes it is R³ × Taub-NUT. The tangent cone is still R⁶. This is a fibred-corner (QFB-type) end, not FHN's model end.

### B2. Rates of the relative brane-translation mode

| ray | closed form | finite differences | rate |
|---|---|---|---|
| generic direction (doc 121's check) | −2.0000 | −2.0000 | −2, inside FHN's window, as doc 121 found |
| along brane 0, at fixed distance d = 1 | 0.0003 | 0.0003 | **0**: the mode does not decay along the brane (relative δh/h: 0.02) |
| along brane 0, after removing brane 0's own rigid shift | −3.000 (fixed directions), −3.000 (20 random directions) | — | decays; the two partner terms are each ~R⁻² with opposite signs and cancel (checked at R = 10²…10⁴) |
| SU(2)-angle control (hyperkähler lift, doc 122) | generic −2, brane face 0, remainder −2.00 (20 random directions) | same | the same pattern |
| compact control (point source in R⁶) | −5.0000 | −5.0000 | uniform decay, no rate-0 face: the test tells the cases apart |

Closed form against finite differences: maximum relative difference 3·10⁻⁷ (hexagonal) and 6·10⁻⁶ (SU(2) control).

**What it means [I].**
- Doc 121 counted the 9 brane translations as lying in FHN's window because they decay at rate −2. That is true **away from the branes**.
- Along each brane, translating that brane does not decay at all: its Taub-NUT core moves rigidly out to infinity. In FHN's single-rate spaces these modes are not in the window (rate 0 is above −1).
- They are in the window only in a **two-weight** sense: decaying on the main part of the end, and decaying on each brane tube **up to a rigid shift of that tube's model**. A rigid shift is an isometry of R³ × Taub-NUT.
- The six global translations that doc 121 subtracts behave the same way. So the bookkeeping 9 − 8 = +1 stays consistent inside such a framework, but it needs that framework to be justified.
- The SU(2)-angle control has the same pattern. Its lift is hyperkähler (doc 122), and explicit toric hyper-Kähler metrics are standard M-theory lifts of branes at angles (Gauntlett–Gibbons–Papadopoulos–Townsend, https://arxiv.org/abs/hep-th/9702202) [AN]. So a rate-0 face by itself is not a sign of trouble.

### B3. The small-circle (adiabatic) error inside a brane tube

Along brane 0's ray, the field from the other two branes was computed two ways: doc 122's exact distance formula, and numeric distances with finite-difference gradients. Its value decays at rate −0.9999 (formula −1) and its gradient at rate −1.9997 (formula −2). On the brane itself the two ways agree to 1.2·10⁻¹⁶.

**Reading [I].** Inside each tube the geometry is R³ × Taub-NUT with a slowly drifting constant. The error from gluing that model in comes from derivatives, so it decays at rate −2. Doc 122's order-ε step is consistent inside the tubes, provided the tube weight allows rate −2.

### B4. Not checked here

Doc 122's Q4 argument integrates by parts at infinity (KL Lemma 4.75). On the brane tubes the boundary terms were **not** checked. The tubes are a fraction ~R⁻³ of each sphere (B1), which suggests they are harmless for functions that decay at the same rate [I]. That remains [A].

## C. A compact-brane variant with net D6 charge

- **C1 [P/D, two ways]. Flat C³ has no compact special Lagrangian.**
  - Way 1 (sympy): Re Ω₀ = d Re(z₁ dz₂∧dz₃) exactly.
  - Way 2 (Stokes check): the integral of Re Ω₀ over a random embedded 3-sphere is −7.6·10⁻¹⁵, against a volume of 163.3.
  - A calibrated closed 3-cycle would have to give its volume. So any compact-brane variant needs a curved base.
- **C2 [P, single-method]. Net D6 charge is visible at infinity only if H² of the base's link is nonzero.**
  - The link S⁵ of C³ has H² = 0. The conifold link S²×S³ has H² = Z.
  - FHN26 Theorem C (quoted in doc 137): with a *flat* circle bundle at infinity the space is a product. So a non-trivial compact variant needs net charge and a curved base such as the smoothed conifold.
- **C3 [R + P]. Compact branes move only by b₁.**
  - McLean's theorem: the deformations of a compact special Lagrangian L form a smooth space of dimension b₁(L). This is as stated by Salur, https://arxiv.org/abs/math/9906048, citing McLean, Comm. Anal. Geom. 6 (1998) 705–747.
  - Translations come from degree-1 harmonic functions on R³. On a compact L, harmonic functions are constant, so translation-type moduli do not exist.
  - The known compact example (FHN17's 3-sphere in the smoothed conifold) has b₁(S³) = 0. It is a single brane with no crossings and no C(CP³) points.
- **Answer to (c): NOT_REPRODUCED_WITHIN_TESTED_FRAMEWORK.**
  - A variant reproducing the "+1" would need compact special Lagrangians that cross pairwise at the hexagonal angle, carry net charge, and have b₁ ≥ 1 deformations that move the crossings. None was found in the sources searched, and none was constructed.
  - Even the compact case has no theorem yet (FHN17's "future paper"). So this route does not remove the need for an unproven extension either.

## D. Goal 2: is the doc 97 n_s tension already in the literature? [R]

**Answer: not found in the sources searched.**

Doc 97 found that the Boyle–Turok dimension-zero mechanism predicts n_s = 0.958, while 2025 CMB data give 0.968–0.974.

- **INSPIRE** (API, 5 December 2026) lists 19 papers citing arXiv:2302.00344. None of their abstracts mentions the spectral index or the ACT/SPT values.
- **Full texts** of the closest five were searched for spectral index, tilt, n_s, 0.958/0.96/0.97 and ACT:
  - Cline–Hell, *Pathologies of dimension-zero scalar fields*, https://arxiv.org/abs/2603.05683 (the ghost critique doc 97 already cites);
  - Bateman–Turok, https://arxiv.org/abs/2607.00096;
  - Boyle–Turok–Vaibhav, https://arxiv.org/abs/2509.09346;
  - Valtin–Ganz–Domènech, https://arxiv.org/abs/2604.27568;
  - Buoninfante et al., https://arxiv.org/abs/2412.08696.
  - **None discusses the n_s tension.**
- **The ACT DR6 extended-models paper** (https://arxiv.org/abs/2503.14454) does not mention Boyle, Turok's dimension-zero fields or the CPT universe. Its only Turok hit is an unrelated 2000 reference.
- **The reviews** Kallosh–Linde (https://arxiv.org/abs/2505.13646) and McDonough–Ferreira (https://arxiv.org/abs/2512.05108) do not mention it either.
- **Boyle–Turok's own comparison** (https://arxiv.org/abs/2302.00344, eq. 16) was "compared to the Planck satellite's estimate ns = 0.9587 ± 0.0056 … when the first and second logarithmic derivatives of ns are treated as additional parameters". That matches doc 97's note.
- **Context worth recording.** McDonough–Ferreira report that n_s "constraints … shift upward when CMB data is combined with the latest baryon acoustic oscillation (BAO) data from" DESI, "with the largest shift exhibited by ACT", tied to the CMB–DESI BAO tension.
  - So doc 97's largest pulls (+4.8σ, +5.5σ) lean on that combination.
  - Its CMB-only pull (+3.5σ for CMB-SPA) does not.
- **Excluded.** Web-search summaries asserting a tension were **not** counted, since they are not sources.

## Disclosures

1. **B1(i).** The first-run code threshold ("circle length < 0.02 at d = 10⁻⁴") was ill-chosen, because the length scales like d^{1/2}. It was replaced by the pre-registered statement itself (→ 0, log-slope 1/2).
2. **B1(ii).** The first run (R = 8, 16, 32) gave an MC slope of −3.30 against the plain tube formula. A partner-brane correction to the formula (doc 122 distance) and an R = 64 point were then added. All numbers are kept in the log.
3. **B2 prediction miss.** The pre-registered prediction for the remainder was rate −2; the measured rate was −3 (faster). After seeing that, random directions and an extended R grid were added, and the pass rule was set to "decays at least like R⁻²". The extended grid was added because the SU(2) control's 40–320 fit gave −1.90 from a near-cancelling leading term; on 1280–20480 it gives −2.00.
4. **Tolerance.** The closed-form versus finite-difference tolerance was loosened from 10⁻⁶ to 10⁻⁴ (round-off at step 10⁻⁵; the SU(2) control reaches 6·10⁻⁶).
5. **Compact control.** Its finite difference first returned NaN from cancellation (h − 1 ~ 10⁻¹¹). It was fixed by differencing h − 1.
6. **Software.** sympy is not installed system-wide. The script and tests were run with the existing interpreter `/workspace/sam3-work/.venv/bin/python` (read-only use). The C1 test skips if sympy is absent.
7. **Single-method items:** C2, and the B4 non-check.

## 5. Translation and assumptions

**(1) The assumption, restated precisely.** Docs 121–122 need a G₂ deformation theory and a small-circle (adiabatic) theory for circle-invariant G₂ ends with three ingredients:
- (i) ALC behaviour away from the branes;
- (ii) R³ × Taub-NUT tubes of fixed width along each brane ray, with moduli allowed to be rigid shifts of each tube's model;
- (iii) C(CP³) conical points.

The natural setting for that theory is QFB-type analysis (Kottke–Rochon), which exists for some operators but has no G₂ moduli theorem yet [U].

**(2) Assumptions this framework adds that Shawn's idea does not require:**
- [A] the IIA superposition model far out (docs 121–122);
- [A] that a two-weight theory, if it exists, has the rate window behaving as in FHN26 on the main face.

**(3) What depends on what:**
- "Not found" (a) depends on the sources listed.
- The rate-0 face (B2) is exact for the model: closed form, plus finite differences.
- The +1 bookkeeping depends on (1).
- (c) depends on McLean's theorem and on the sources searched.

## Open doors (nothing is closed)

1. **The two-weight linear test (free, next).** Compute the indicial roots of the Laplacian / Dirac operator on the brane-tube model R³ × Taub-NUT fibred over the brane's 2-sphere at infinity. Check that a weight window exists in which the face shifts count as moduli and the main-face rates match FHN26's (−3, −1).
2. **Literature watch.** FHN17's promised paper on Dirac-type fixed loci; any G₂ result in the QFB class.
3. **Compact variant.** Look for compact special Lagrangians in an AC Calabi–Yau that cross pairwise at the hexagonal angle with b₁ ≥ 1. Not found here.
4. **Doc 122 Q4 boundary terms on the brane tubes** (B4).
5. **n_s.** Re-check INSPIRE later; books, talks and non-arXiv sources were not searched.
6. **Unchanged:** door one's global ALC solve (paid, $20–150 per attempt, only with approval); doc 125's fourth point stays **parked, not closed**; doc 139 stays reserved.

Negatives here mean **not found within the tested framework** or **not found in the sources searched**, never "impossible".

---

## Addendum (doc 151, add-only)

Open doors 1 and 4 were tested in doc 151.
- **Door 1.** On the model around one brane, a two-weight window exists. The rate along the brane is μ = m − 1, the rate away from it is ν = μ − 2, and no root lies in (−2, 0). The window holds exactly the 3 rigid shifts per brane, 9 in all, as doc 121 counted.
- **Door 4.** On R³ × Taub-NUT, decaying harmonic functions fade at the bulk rate −4 along the brane too, and the tube boundary terms fade at rate −7. So doc 122's integration-by-parts step picks up nothing from the tubes.
- **Still open.** The form sectors and a G₂ theorem.

---

## Addendum (doc 156, add-only)

Doc 156 ran the two-speed test on the remaining form sectors of R³ × Taub-NUT. Every sector tested fades at the bulk rate −4 along the brane, except the sector built on Taub-NUT's one square-integrable harmonic 2-form F: its far field along the brane is the Green function of R³ (rate μ = −1, generic rate ν = −3, the lower end of the FHN window). Doc 122's boundary terms on the tubes vanish term by term, but the F-sector needs one extra condition on the end (no F-component of dX). Still open: whether the actual deformation meets it, the continuum part of Λ²₋, and a G₂ theorem.
