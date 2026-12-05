# Doc 108: Does the geometry supply doc 107's spin 1 and quarter-turn phase?

**Originator:** Shawn Dykes.
**Script:** `experiments/doc108/struct108.py`, with outputs `results_struct108.json` and `log_struct108.txt`.
**Tests:** `tests/test_doc108.py` (5 tests).

**Labels:**
- [D] derived or computed here
- [R] literature, checked
- [I] measured input
- [A] assumption
- [AN] analogy
- [C] conjecture
- [E] failure
- [U] unknown

**Caveat:** doc 107's mechanism was found after the target (Koide) was known. Even if it passes here, it needs an independent prediction to count.

## 1. Spin 1: allowed, not forced

### The Atiyah–Witten sphere's symmetry
- On the round sphere with 0 and ∞ antipodal, the only isometries in the anharmonic S₃ (the maps permuting 0, 1, ∞) are {id, z ↦ 1/z}.
  - The three points are not equidistant: chordal distances d(0,∞) = 2 and d(0,1) = 1.414.
  - So S₃ sits inside SO(3) only after conjugating to an equilateral triple [D].
- There it acts as one of two groups, depending on how the transpositions are realised:
  - **D₃**, if the transpositions are holomorphic;
  - **C₃ᵥ**, if they are antiholomorphic (orientation-reversing).
- How the reps decompose [D]:
  - The permutation of the 3 points is **A₁ + E**.
  - Spin 1 under D₃ is **A₂ + E**, i.e. permutation × sign.
  - Spin 1 under C₃ᵥ is **A₁ + E**, i.e. exactly the permutation rep.
- The sign twist acts as v ↦ −Pv. It permutes the masses and leaves Q unchanged (defect 0), because the overall sign of √m is unobservable.
  - **So spin 1 is consistent with S₃ permuting the generations either way.**

### Z₃ alone
- Spin 1, 2+1 and 1+1+1 all restrict to the same Z₃ eigenvalues {1, ω, ω²}.
- That set is exactly the regular rep that docs 98/103 get from orbit counting, so **Z₃ cannot decide** [D].

### SU(3) route
- Inside SU(3), the subgroup commuting with complex conjugation (an antiunitary mirror) is the real SO(3).
  - On the 3 its Casimir is 2 = s(s+1) with s = 1, i.e. **spin 1**.
  - By contrast, the isospin SU(2)×U(1) gives Casimirs (¾, ¾, 0), i.e. 2+1, and it is not real [D].
- The Weyl S₃ lifts into SU(3) as signed permutations (real, so inside SO(3)), with the same harmless sign twist.
- **But docs 98/103 do not provide a family SU(3)** [E for forcing]:
  - The generations there are three S₃-related conical points, not the 3 of an SU(3).
  - The SU(3) factors of SU(3)³ are colour / L / R, not family.
  - N(T)/T is finite, so no continuous symmetry rotates the generations.
- **Verdict on spin 1:** consistent, and it *would* follow from "family SU(3) + antiunitary mirror". It is **not supplied**.

## 2. The quarter-turn phase: weakened, then accommodated

- For a doublet phase φ relative to the singlet, |B|² = S² + D² + 2SD cos 2φ (defect 7e-14) [D].
  - This is S↔D symmetric for **every** φ.
  - At fixed N it is minimised at S = D whenever cos 2φ < 1.
- **So Koide only needs φ ≠ 0, π.** The exact 90° is only needed for exact coherence (B = 0).
- Random SU(2)×U(1) potentials with g₁ > 0 confirm this:

| φ | max \|x − ½\| | Koide? |
|---|---|---|
| π/2, π/3, π/6, 0.3 | ≤ 4e-8 | yes |
| 0 | 0.4999; x ranges 0–0.96 | no |

- **Doc 102** (AW eq. 6.7) [D, given the identification below]:
  - At the middle point the C-field periods are a₁′ = 0 and a₂′ = a₃′ ∈ {π/2, 3π/2} for **odd N**, but {0, π} for even N.
  - SU(3) has N = 3, which is odd, so it gives the quarter turn. Even N would give no constraint.
- **The identification this needs [AN/A]:** the mirror-end periods are the phases of the *doublet Fourier mode*, and the middle period is the phase of the *singlet*.
  - Reading them instead as phases on the three branches, diag(1, i, i) on √m, **fails**: x ranges 0–0.97 [D/E].

## 3. The other assumptions

- **Finite S₃ is not enough [D/E].** Generic S₃-invariant potentials (invariants S, D, Re c₁³) give x anywhere in 0–1.
  - 0 of 300 land within 1e-4 of ½.
  - So the continuous SU(2)×U(1) is essential, and the geometry does not supply it.
- **Other symmetry choices** [D/E]:
  - SU(3) alone leaves x flat.
  - SO(3) without the U(1) allows a Re B term, which shifts x (doc 107).
- **Sign g₁ > 0:** not fixed by anything in docs 95–105 [U].
- **Mirror-respecting vacuum:** the mirrors exist, but the junction-free vacuum breaks S₃ → Z₂ (doc 103), and whether the antiunitary mirror survives was not computed [U/A].

## 4. δ from symmetry breaking

- **Leading S₃-invariant term [D/E].** On the Koide cone, the lowest δ-dependent S₃ invariant is det√M/(Tr√M)³ = (−½ + (√2/2) cos 3δ)/27 (defect 6e-16).
  - Its extrema are δ = 0 (m_e = m_μ) or π/3 (a negative √m with a degenerate pair).
  - It does **not** give 2/9.
- **Koide's κ = 1/486 relation** [R, arXiv:1809.00425 eq. 2.8]:
  - On the Koide cone it implies δ = 0.222337, 18σ from the measured 0.2222248.
  - Checked directly with pole masses: κ = 0.00206323 ± 7e-8 against 1/486 = 0.00205761, which is **78σ off, so excluded**. I did not check whether Koide intends running masses.
- **Two-harmonic breaking** a cos 3δ + b cos 6δ gives 2/9 only for a/b = −3.14355, a tuned ratio [A].
- Numerology, noted but not used: 3δ = 2/3 = Q [AN].
- **δ:** only a conjecture that some explicit U(1) breaking sets it [C].

## 5. Predictions [C]

- In trinification, the leptons sit in the L–R bridge multiplet (1,3,3̄) with the Higgs (doc 103). That suggests why only leptons would be Koide.
- If the neutrinos in that same multiplet obey the null condition (with doc 105's −√m₁ sign):
  - normal ordering only;
  - m₁ = 0.36 meV and Σ = 0.0591 eV;
  - m_β = 8.81 meV;
  - m_ββ in [1.24, 3.94] meV.
- These come from Koide plus a sign choice, not from this doc's structural analysis. **No new independent prediction.**

## 6. Verdict

- **Forced:** nothing.
- **Weakened:** the 90° assumption becomes "any φ ≠ 0, π".
- **Accommodated:**
  - spin 1, consistent up to an unobservable sign;
  - the quarter turn, from doc 102's odd-N periods under a singlet/doublet identification;
  - a family SU(3) plus an antiunitary mirror would select spin 1.
- **Failed:**
  - no family SU(2)/SU(3) in docs 95–105, and finite S₃ potentials do not give Koide;
  - the branch-phase reading;
  - the leading breaking term for δ;
  - κ = 1/486 with pole masses.
- **Significance: not significant.** Neither assumption is forced, and no independent prediction results.

**Best next lead:** look for a **family SU(3) (or SO(3)) acting on the three conical points**.
- Candidate: a compact G₂ manifold whose isometry permutes the three cone-over-SU(3)/T² points *continuously*, for example a family of fibrations whose moduli form a CP² or an S².
- Alternatively, test whether the three points' normal bundles assemble into the 3 of an SU(3) of the global geometry.
- If such a symmetry exists, then the antiunitary mirror gives SO(3) = spin 1, and doc 102's N = 3 gives a nonzero phase. Koide would then follow, apart from the sign of g₁ and the mirror-respecting vacuum.
