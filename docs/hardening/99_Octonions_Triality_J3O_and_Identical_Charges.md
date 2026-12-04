# Doc 99: Octonions, triality and J₃(O): can they give three identical generations?

**Question and framing: Shawn Dykes** ("check the eight-dimensional thread next").
- Script: `experiments/doc99/oct99.py`, with output in `results_oct99.json` and `log_oct99.txt`.
- Tests: `tests/test_doc99.py` (5 tests).
- Every structure below is built numerically from the octonion product (Cayley–Dickson); nothing is taken from tables.
- Labels: [D] derived or computed here; [R] literature; [I] measured input; [A] assumption; [U] unknown; [AN] analogy; [C] conjecture; [E] failure.

## 1. What was built

| Object | Result |
|---|---|
| Local triality A(xy) = B(x)y + xC(y) | [D] Solved for all 28 generators of so(8). The solution is unique (rank 56), residual 2e-14, and B and C are homomorphisms. The Cartan weights show three inequivalent 8-dimensional reps, 8v, 8s and 8c (the product of the four weights is 0, −1 and +1 respectively). |
| G₂ = the part of so(8) fixed by triality | [D] dim 14, and every element is an octonion derivation. |
| su(3) = elements of G₂ fixing e₇ | [D] dim 8. This is colour (Günaydin–Gürsey, Furey). |
| Commutant of su(3) in so(8) | [D] dim **2**, of which **0** lies in G₂. |
| f₄ = Der(J₃(O)) | [D] dim 52. |
| Stabiliser of E₁₁ | [D] dim 36 (spin(9)). |
| Subalgebra preserving J₃(C) | [D] dim 16 (su3⊕su3). |
| Intersection of the last two | [D] dim **12**, derived algebra 11, centre 1, i.e. **su(3)⊕su(2)⊕u(1)**. This reproduces Dubois-Violette–Todorov's "SM group from F₄". |
| Der(sedenions) | [D] dim 14, which is still only G₂. The extra sedenion symmetry is the finite S₃ [R]. |

## 2. The identical-charges problem: an obstruction, computed

- **Three identical copies need a triality-invariant charge.** For triality to make three generations with identical charges, the hypercharge-type U(1) that commutes with colour must act the same way on 8v, 8s and 8c.
  - That would put it inside G₂.
  - But no such U(1) lies in G₂: the commutant inside G₂ has dim 0 [D].
  - A full scan over every colour-commuting U(1) confirms this. The smallest mismatch between the charge sets on 8v, 8s and 8c is **50% of the largest charge** [D].
  - **So so(8) triality alone cannot give three identical-charge generations** [D/E].
- **At most two copies can match.** Take the B−L charge of 8v (|lepton| = 1, |quark| = 1/3). On 8s it gives the **same** charges, but on 8c it gives singlets 0 and triplets 2/3 [D].
  - Triality can therefore give at most **two** identical copies plus one different one.
- **J₃(O)'s three off-diagonal octonions are not three generations.** I measured the u(1) centre of the 12-dimensional SM algebra on each slot, normalising the smallest charge to 1/6 [A: normalisation].
  - (x₂, x₃) = ±1/2 (one state) and ±1/6 (three states). That is the left-handed lepton doublet L plus the quark doublet Q.
  - x₁ = ±1/3 (three states) and 0 (one state). That is d^c plus a neutral ν^c-like state.
  - So the "3" in 3×3 is the electroweak **2+1** split of **one** generation (u^c and e^c are missing) [D].
  - Boyle and Dubois-Violette–Todorov likewise need complexification or extra copies to reach 3 generations [R].
- **Gresnigt's sedenion route** (identical SU(3)c×U(1)em charges by S₃ automorphism) is consistent with the above: the copies are made identical by a finite symmetry imposed from outside so(8) [R]. Hypercharge and SU(2) for all three copies are not shown there [U].

## 3. Does anything force the masses?

- [D] The Jordan cubic (Freudenthal determinant) passes Cayley–Hamilton to 7e-14. Its roots are always real (Dray–Manogue). **Any** real triple occurs, e.g. from a diagonal matrix, so J₃(O) by itself does not fix masses.
- [D] An exact S₃ / triality symmetry gives mass eigenvalues {a+2b, a−b, a−b}: a **degenerate pair**.
  - Breaking it to Z₃ (circulant) gives exactly the Brannen form a + 2|b| cos(δ + 2πk/3).
  - Koide Q = 1/3 + 2|b|²/(3a²), so Q = 2/3 only if |b|/a = 1/√2. That is an **extra input**, not forced.
- **Singh's J₃(O) numbers, recomputed** (δ = √(3/8)):
  - [D] The roots q and q ± δ arise because δ² = Σ|x_i|² is **chosen** (checked by construction).
  - Comparison of √(mass ratios) with PDG-based running masses at M_Z [R: Huang–Zhou 2021] and lepton pole masses [I]:

| √ratio | Singh | Data | Pull |
|---|---|---|---|
| m_u/m_e | 2 | 1.60 ± 0.14 | +3.0 |
| m_d/m_e | 3 | 2.35 ± 0.08 | +7.8 |
| m_s/m_d | 4.160 | 4.46 ± 0.25 | −1.2 |
| m_b/m_s | 6.707 | 7.31 ± 0.32 | −1.9 |
| m_c/m_u | 23.56 | 22.5 ± 1.9 | +0.6 |
| m_t/m_c | 12.28 | 16.47 ± 0.23 | **−18** |
| m_τ/m_μ | 4.1596 | 4.12142 (M_Z) / 4.10094 (pole) | **+275 / +565** |
| m_μ/m_e | 14.0975 | 14.5143 (M_Z) / 14.37944 (pole) | **−2350 / −1.8e6** |

  - [E] **The lepton ratios, the best-measured, are excluded** at hundreds to millions of σ. Four of eight are off by more than 3σ.
  - [D] **α** = exp[(1/3 − √(3/8))·2/3]·9/1024 = 1/137.04006. CODATA 2022 is 1/137.035999177, so the relative miss is 3.0e-5, about 2e5 times the experimental error.
    - The factors 2/3 and 9/1024 are chosen, not derived [A].
    - In a family of 2,304 similar expressions, about 0.01 hits would be expected by chance (a ~1% coincidence within this family alone). The family itself was picked after the fact.
  - [D] The Koide value of Singh's lepton roots is 0.7083, against 2/3.

## 4. Does the +0 / −0 / junction picture map on naturally?

The same **1 + 2 pattern** turns up four times [D]:
1. Triality's Z₂ (8s ↔ 8c) fixes 8v.
2. B−L is identical on two reps and different on the third.
3. Picking E₁₁ in J₃(O) splits the slots into singlet x₁ and doublet (x₂, x₃).
4. S₃-symmetric masses give one plus a degenerate pair.

The natural map is two mirror partners (±0) plus one distinguished element (the junction) [AN]. **But generations need 3 identical copies, and the 1+2 pattern is exactly what prevents that** [E].

## 5. Significance

**Not significant.**
- The octonion route gives a correct, fully recomputed SM gauge algebra inside F₄ [D, reproducing R].
- It gives one generation's charges, not three.
- I computed a clean obstruction: no colour-commuting U(1) is triality-invariant, so triality yields at most 2 identical copies.
- Nothing in J₃(O) forces masses.
- The published octonionic mass-ratio and α claims fail against data.
