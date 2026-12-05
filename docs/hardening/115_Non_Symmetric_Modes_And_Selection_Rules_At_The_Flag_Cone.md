# Doc 115: Leaving the symmetric sector: non-symmetric modes, obstructions and selection rules at the SU(3)/T² cone

**Originator:** Shawn Dykes, who approved doc 114's best next lead ("Run it"). Neutrino hardening moves to doc 116.

- **Scripts:** `experiments/doc115/harm115.py` (harmonic analysis on SU(3)/T² via Frobenius reciprocity) and `experiments/doc115/obstr115.py`, which writes `results_obstr115.json` and `log_obstr115.txt`. Runtime is about 15 s.
- **Tests:** `tests/test_doc115.py` (6 tests).
- **Labels:** [D] computed · [R] literature · [A] assumption · [AN] analogy · [C] conjecture · [E] failure · [U] unknown.

**Bottom line.**
- **The doc 114 gluing error never touches the non-symmetric obstructions [D, exact].** That error is SU(3)-invariant, and the obstructions sit in the adjoint (ν = 12) component, so by Schur its projection onto them is exactly 0, to all orders inside the invariant model. This is proven but trivial.
- **The S₃/Weyl symmetry of the three-cone configuration does *not* block the obstructions [D].**
  - The 8-dimensional rate-0 obstruction space (Foscolo's nearly-Kähler deformations) transforms as su(3) ⊗ sign under the right Weyl group. Complex conjugation σ acts on it as conjugation on su(3).
  - Every φ-preserving stabiliser of a cone of type k, τ = L_h R_{s_k} σ, kills exactly **3 of the 8** directions (the τ-odd ones) and leaves **5**. This holds to all orders.
  - So under the Z₃ × ⟨τ⟩ symmetry, the three-cone configuration has a 5-dimensional invariant obstruction space. Without symmetry the KL-type bound is 26.
- **Symmetry kills all 8 only with extra left symmetry [D/C].** The stabiliser would have to contain L_H for a finite H ⊂ SU(3) with su(3)^H = 0, such as the order-27 Heisenberg group. No known compact conically singular G₂ space has such a symmetry (KL Remark 1.1), so this is conditional [C].
- **ν = 24 modes do not participate [D].** Their rates are all ≥ 1, outside the window (−3, 0]. Doc 111's root 1.772 is the rate of a gauge (diffeomorphism) mode, not an obstruction.
- **Not significant.** Nothing here goes beyond the Karigiannis–Lotay framework plus standard equivariance.

## 1. Method [D]

- An equivariant k-form in the V-isotypic part is A ∈ Hom_T(V, Λᵏm*) ⊗ V. Its left-invariant derivative is X·A = −Aρ(X), plus the bracket terms of d on G/T.
- `harm115.py` builds the irreps V_(p,q) as top Casimir eigenspaces of Sym^p ⊗ Sym^q-bar in a Fischer-unitary basis. It then builds the Hom_T spaces and the exact matrix of d.
- **Checks:**
  - −Casimir = Δ₀ eigenvalue ν = 12, 24, 32, 48, 60 for (1,1), (3,0), (2,2), (4,1), (3,3), which matches doc 111;
  - d preserves the Hom spaces and d² = 0;
  - all symmetries commute with d to 2e-15.
- **Rates:** on coexact 2-forms with Δ = d*d eigenvalue μ, homogeneous closed and coclosed 3-forms have rates λ with (λ+3)(λ+4) = μ (KL eq. 198 normalisation, Ric = 5g) [R: arXiv 1212.6457].

## 2. Spectrum and rates [D]

| V | ν | lowest μ (rate λ₊) | notable |
|---|---|---|---|
| (0,0) | 0 | 0 (−3/−4), 12 (0) | μ = 0 gives H²(L), dim 2 (flux modes). μ = 12 is ω, i.e. scaling Kφ_C |
| (1,1) | 12 | 10.456 (**−0.228**), 12 (**0**) | μ = 12 is pure primitive (1,1), mult 1: the **8 NK deformations**. μ = 27.544 gives λ = **1.772** |
| (3,0)+(0,3) | 24 | 20 (1.000) | μ = 42 gives λ = **3** |
| (2,2) | 32 | 26.63 (1.685) | — |
| (4,1)+(1,4) | 48 | 40.27 (2.866) | — |
| (3,3) | 60 | 50.72 (3.639) | — |

- **Window (−3, 0]:**
  - scaling (1);
  - two copies of su(3) at −0.228 (16 directions);
  - NK at 0 (8 directions).
- **Gluing window [−4, −3]:** only the V-trivial harmonic 2-forms (the doc 114 flux). For μ > 0, λ₋ < −4 < −3 < λ₊ always, so no non-symmetric mode ever enters (−4, −3).
- **Validation against the literature [R ✓]:**
  - The rate −0.228 equals KL's f-mode rate, (λ+2)(λ+7) = 12 ⇒ λ = (−9+√73)/2, to 1e-6. It is compensated by harmonic functions r^{1.772}, which is doc 111's root. KL (209) shows this rate adds nothing to the obstruction bound.
  - The 8-dimensional pure (1,1)₀ eigenspace at μ = 12 matches KL Prop 6.3 (eigenvalue 12, su(3), the NK deformations; Foscolo, not integrable).

## 3. Symmetry characters [D]

| map | sign on φ_C | scalar on NK line | on V = su(3) |
|---|---|---|---|
| R_{s} (any transposition) | −1 | −1 | trivial |
| R_c (3-cycle) | +1 | +1 | trivial |
| σ (conjugation) | −1 | +1 | K (eigenvalues +1³, −1⁵) |
| L_h | +1 | 1 | Ad(h) |

- **Rate −0.228 gauge pair:** the right Weyl group acts on it as the 2-dimensional standard rep (trace −1 under R_c, 0 under R_s).
- **H² flux modes:** H² = {Σcᵢωᵢ : Σcᵢ = 0}, which R_c cycles. This is the S₃ standard rep, consistent with doc 114's flux orbit (0,−C), (−C,0), (C,C).

## 4. Selection-rule table: surviving NK directions per cone [D]

| stabiliser at a flag point | preserves φ_C | surviving |
|---|---|---|
| ⟨R_s σ⟩ (doc 114 S₃-twisted) | yes | **5** |
| any L_h R_s σ involution (20 random h) | yes | 5 |
| ⟨R_s σ, L_diag(1,−1,−1)⟩ | yes | 3 |
| ⟨L_T3⟩ or ⟨R_s σ, L_T3⟩, T3 = diag(1,ω,ω²) | yes | 2 |
| ⟨L_T3, L_Pc⟩ (Heisenberg 27), ± R_s σ | yes | **0** |
| ⟨R_s⟩ alone | **no** (anti-G₂) | 0 |

- **Plain words.** A pure Weyl reflection would kill every obstruction, but it flips φ, so it is not a symmetry. Repairing it with σ restores φ but lets 5 directions back in.
- **Projection test.** Over 1000 random τ-invariant backgrounds, the projection onto the 3 τ-odd obstructions is at most 9e-16, while the τ-even part is order 1.
- **Schur check.** A Monte-Carlo inner product (20 000 Haar points) of an invariant error with an NK mode gives −0.0013 ± 0.0035 (exact value 0).

## 5. What is proven at which order

- **All orders, exact [D + standard equivariance]:**
  - the doc 114 invariant error has zero NK projection;
  - for τ-invariant data, every order of the nonlinear gluing error is τ-invariant, so the 3 τ-odd directions are never hit.
- **First order [D]:** a background non-symmetric mode with vector v couples to the invariant BS correction only through V ⊗ trivial = V, so its NK projection is proportional to ⟨u, v⟩. The 5 τ-even directions are generically hit.
- **Not computed [U]:** whether the 5 surviving directions are actually hit at second order (Foscolo's quadratic obstruction), and whether the equivariant version of KL Thm 6.13 applies to "Γ-good" flag points [C].
- **Framing [R]:** Karigiannis (0807.3346) puts the gluing obstructions in H³/H⁴ of the link. Here H³ = 0, and H⁴ is the V-trivial flux of doc 114. The rate-0 NK modes obstruct *deformations of the CS space* (KL), not the BS resolution itself.

## Significance and next lead

- **Not significant.** The symmetry suggested by doc 114 leaves 5 of 8 obstructions per cone. Blocking all of them needs a large left stabiliser that no known example has.
- **Best next lead:** compute Foscolo's second-order obstruction restricted to the 5 τ-even directions (the so(3)^⊥ part of su(3)). If the quadratic map vanishes there, the S₃-twisted three-cone configuration would be unobstructed to second order. That would be the first statement here beyond the literature.
