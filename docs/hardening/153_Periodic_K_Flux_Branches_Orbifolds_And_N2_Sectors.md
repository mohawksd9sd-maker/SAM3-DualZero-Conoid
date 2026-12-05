# Doc 153: Periodic Kähler potential on flux branches, the orbifold without the second Z₃, and N=2 sectors

**Originator:** Shawn Dykes. This doc covers small leftover tests from the audit:
- doc 129 open doors 2 (periodic / multi-branched Kähler potential) and 4 (orbifolds without the second Z₃);
- doc 128 open door 2 (orbifolds with N=2 sectors).

It **builds on doc 144**, which already showed that no periodic K exists on the brane circle and computed how the superpotential shifts. That is not redone here.

- **Pre-registration:** `experiments/doc153/criteria153.json`, committed before any code.
- **Script:** `experiments/doc153/branches153.py` → `results153.json`, `log153.txt`. Runtime about 45 s.
- **Tests:** `tests/test_doc153.py` (4 tests).
- **Labels:** [D] computed · [R] literature · [A] assumption · [U] unknown.

**Bottom line.**
1. **The half period is not rescued by switching flux branches.** Doc 144's superpotential shift contains a term linear in the brane position with a fixed coefficient. No DGKT flux multiplies such a term, so no flux branch absorbs it. **Not found within F153.**
2. **Without the second Z₃ (the BGK orbifold of doc 128):**
   - 6 extra mixed Kähler forms appear, 3 of them in the orientifold-odd sector (6 odd forms in total);
   - but **none couples to our brane** (MRZ coupling m = 0, checked two ways). The reason is a parity fact: a form that the orientifold flips must vanish on a brane parallel to the O6 plane;
   - so the MRZ "position times Kähler modulus" term does not arise for our brane. A full vacuum search with the mixed moduli is **parked** as a new model build.
3. **N=2-sector toy:** with a position-dependent threshold and a condensing group, the supersymmetric brane positions are:
   - the half-periods, on every torus shape;
   - the Z₃ (third-of-period) points, **but only if the relevant torus is hexagonal**. On a rectangular torus like the one DGKT's vacuum fixes, they are not critical.
   This is **found within an assumption-heavy toy**, not in any consistent model. It is the kind of mechanism that could pin a fourth point, so that door gets a concrete lead, but **not significant** as it stands.

## Q1. Periodic K on other DGKT flux branches [D]
- **The shift.** Doc 144: keeping K invariant under Φ → Φ + Lt₁ (or the half-period mirror Φ → −Φ + Lt₁) forces N → N + k(±2ΦL + t₁L²). So ΔW = −2pk(±2ΦL + t₁L²).
- **The test.** Is ΔW a shift of DGKT flux quanta? The basis is {1, t_a, t_bt_c, t₁t₂t₃, N}.
  - Way 1 (sympy coefficient matching): **no** for both maps.
  - Way 2 (least-squares fit at 200 random complex points): residuals 4.7 and 4.4, not zero.
- **Control C1:** ΔW = 5t₁ (a pure e₁ shift) is absorbed both ways.
- **Why it fails:** the term −4pkLΦ is linear in Φ with a constant coefficient, and no flux multiplies Φ alone. So the half period is a symmetric point on **no** DGKT flux branch.

## Q2. The orbifold without the second Z₃ [D, with R]
- **Which forms survive.** Z₃-invariant real 2-forms number 9 in BGK's T⁶/Z₃ (6 of them mixed dz_i∧dz̄_j) but only 3 in DGKT's T⁶/Z₃². Control C2 reproduces doc 129 C3: the second Z₃ kills the mixed forms.
- **The orientifold-odd ones.** Six forms are ΩR-odd in BGK. These are the complexified Kähler moduli: the three diagonal forms and three mixed combinations.
- **The MRZ coupling.** Marchesano–Regalado–Zoccarato (arXiv:1410.0209, eq. 3.7, read this run) give m^a_j = ∫_Π ω_a ∧ ζ_j. For our brane π₀ it is **0 for all six forms and all three ζ_j**. Way 1 (antisymmetrised 3-form) and way 2 (complex-coordinate formula) agree.
- **Why it vanishes (third check, by reasoning).** Our brane is parallel to an O6 plane, so ΩR acts trivially on its tangent space. An ΩR-odd form must therefore restrict to zero on it.
  - MRZ couplings need branes that are not parallel to the O6. Some of doc 152's 24 alternative B classes are like that, but our brane is not.
- **With MRZ-type terms added anyway** (Φ·T_a for the mixed moduli, plus the mixed F₂ terms), ΔW is still not absorbed (residuals 3.8 and 3.8). In MRZ's own analysis the bilinear fixes Φ = 0 (eqs. 3.8–3.9) [R], which is the endpoint again.
- **Parked:** a full vacuum search with the mixed moduli needs a new 4D model (mixed-moduli Kähler potential, fluxes, tadpole). That is a model build for a later round, not heavy compute.

## Q3. N=2-sector threshold toy [D within assumptions]
**Assumptions [A]:**
- the orbifold has an N=2 sector, where our brane is parallel to another in one torus;
- there is a condensing non-abelian group whose one-loop threshold depends on the separation Y through ||θ₁(Y|τ)|| = |θ₁| e^{−π(Im Y)²/Im τ};
- W ∝ e^{−f/b} ∝ θ₁^{−c}.

Then D_Y W = 0 holds exactly at the critical points of ||θ₁||. **No consistent orbifold with these features was built.**

| torus τ | critical points (Y = a + bτ) | type | way 1 (root-find from 400 starts) vs way 2 (symmetric points) |
|---|---|---|---|
| hexagonal e^{iπ/3} | (½,0), (0,½), (½,½) | saddles | agree |
| hexagonal e^{iπ/3} | **(⅓,⅓), (⅔,⅔)**: Z₃ points | maxima | agree |
| square i | (½,0), (0,½) | saddles | agree |
| square i | (½,½) | maximum | agree |
| rectangular i√5 (supplementary, not pre-registered) | half-periods critical; (⅓,⅓) gradient 1.0, **not critical** | n/a | n/a |

- **Control C3:** double periodicity holds to 2e-16, and the function vanishes at Y = 0.
- **What it means.** In such a sector, the half-periods are always supersymmetric positions. The Z₃ points are too, if the torus the position lives on is hexagonal.
- **The catch.** In IIA the relevant torus is set by a Kähler modulus, which DGKT fixes at b = 0, giving a rectangular torus. There the Z₃ points are not critical. A hexagonal open-modulus torus would need that modulus at its Z₃-symmetric value [A/U].
- **Known math.** That the critical points of ||θ₁|| sit at the lattice's symmetric points is standard. What is new here is only its use as a fourth-point lead.

## Disclosures
- The rectangular case was added after seeing the results. It is labelled supplementary and was not pre-registered.
- Q2's coupling uses lattice-unit normalisation of the forms; only zero versus nonzero is used [A].
- An N=2 sector does not exist in the Z₃ orbifolds of docs 128–129, which have none. Q3 is a toy for orbifolds that do have one.

## Verdict
- **Q1: NOT_FOUND_WITHIN_F153.** The half period is not a symmetric point on any DGKT flux branch.
- **Q2:** mixed moduli exist without the second Z₃, but **do not couple to our brane** (m = 0 by parity, two ways). The full vacuum search is **PARKED** (a new model build).
- **Q3: FOUND_WITHIN_TOY.** Half-periods always, and Z₃ points on a hexagonal torus, are supersymmetric positions. This rests on unbuilt assumptions.
- **Not significant.**

**What stays open (parked, not closed):**
- a consistent orbifold with an N=2 sector, a condensing group and a hexagonal open-modulus torus. This is the concrete next test for the fourth point;
- the BGK mixed-moduli vacuum search;
- branes not parallel to the O6, where MRZ couplings are nonzero (doc 152's classes);
- the doc 125 fourth point stays **parked, not closed**.
