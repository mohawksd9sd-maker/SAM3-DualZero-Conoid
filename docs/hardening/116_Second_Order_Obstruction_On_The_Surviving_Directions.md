# Doc 116: Foscolo's second-order obstruction, restricted to the 5 directions that survive the S₃ symmetry

**Originator:** Shawn Dykes, who approved doc 115's best next lead ("Run it"). Neutrino hardening moves to doc 117.

- **Script:** `experiments/doc116/quad116.py`. It reuses `experiments/doc115/harm115.py` and writes `results_quad116.json` and `log_quad116.txt`. Runtime is about 14 s.
- **Tests:** `tests/test_doc116.py` (6 tests).
- **Labels:** [D] computed · [P] proven · [R] literature (verified this session) · [A] assumption · [I] heuristic · [U] unknown.

**Bottom line.**
- **The 5 survivors do not cancel at second order.** Every nonzero direction in the 5-dimensional space W₅ left by doc 115's symmetry τ = R_s∘σ is obstructed at second order. The obstruction has the **same size in every direction**: |Ob(ξ)| = 44.3405·|ξ|². No subspace survives, and nothing survives on the full 8-dimensional space either.
- **The quadratic obstruction map is Ob(ξ) = κ·i(ξ²)₀** (the traceless part of ξ², with κ ≠ 0). For traceless 3×3 matrices, |(ξ²)₀| is proportional to |ξ|², so it vanishes only at ξ = 0 [P, given κ ≠ 0].
- **Foscolo's theorem is reproduced from first principles** (arXiv:1601.04400, Thm 5.10), including an exact Peter–Weyl average. One printed normalisation in his paper differs from what the stated conventions give (factor 4 in dvᵢ). His conclusion is unaffected.
- **For the three-cone gluing:** the links must stay homogeneous to second order. The cones cannot absorb doc 115's 5-dimensional invariant obstruction space by deforming their links.
- **Not significant.** The restriction is a corollary of Foscolo's theorem plus SU(3)-equivariance.

## 0–1. Validation of the set-up [D]

- **Foscolo's frame and structure.** With Foscolo's frame (e¹…e⁶ dual to E₁₂−E₂₁, …, metric −B/12), θ₁ = e²−ie¹, θ₂ = e⁴+ie³, θ₃ = e⁶−ie⁵, ω₀ = (i/2)Σθⱼθ̄ⱼ and Ω₀ = θ₁θ₂θ₃, my exact d gives:
  - dω₀ = 3ReΩ₀ and dImΩ₀ = −2ω₀², both with error 0;
  - ReΩ₀∧ImΩ₀ = 4 vol.
- **The Moroianu–Semmelmann form** σ̂_ξ = (i/2)(v₃θ₁θ̄₁ + v₂θ₂θ̄₂ + v₁θ₃θ̄₃) [R: Foscolo §5.2, citing Moroianu–Semmelmann CMP 294 (2010), Cor. 6.1] satisfies:
  - T-equivariant, error 0;
  - coclosed, error 1e-15;
  - primitive, of type (1,1), error 0;
  - **Δσ̂ = 12σ̂**, residual 5e-15.
  
  It is exactly doc 115's 8-dimensional rate-0 mode.

## 2. The quadratic terms [D]

- **Q₄ (algebraic).** From Foscolo eq. (5.8): ω₀∧Q₄(σ) = σ̂∧σ̂, inverted with the Lefschetz map.
- **Q₃ (numerical).** An independent Hitchin dual of stable 3-forms. It uses K_ρ(v) = A(ι_vρ∧ρ) with J = K/√(−λ), and checks:
  - it returns ImΩ₀ from ReΩ₀;
  - it is exact on rotated and on randomly perturbed decomposable forms (error 1e-15);
  - its linear term is −∗ρ, error 1e-9, as Foscolo states.
  
  Q₃ is the Richardson-extrapolated second derivative, polarised to a bilinear form.

## 3. Pointwise integrand [D]

- **Result:** f_ξ([e]) = 12⟨Q₄(σ_ξ), σ̂_ξ⟩ − 3⟨Q₃(ρ_ξ), ∗dσ̂_ξ⟩ = **−72 v₁v₂v₃ − 256 Re(z₁z₃z̄₂)**, with fit residual 2e-13.
  - The Q₄ coefficient, −72, **matches Foscolo exactly**.
  - He prints −4 for the second term. With his stated definitions, the true derivatives of vᵢ are **exactly 4×** his printed dvᵢ. The Q₃ term is cubic in ρ, and 4³ = 64 = 256/4.
  - So the difference is a printed normalisation in the paper, not in the geometry [D].
- **Why his proof still holds.** It only needs both monomials to have the same sign as in i·det(ξ) = v₁v₂v₃/8 − … + 2Re(z₁z₃z̄₂). That holds with either coefficient.

## 4. Exact SU(3) average (Peter–Weyl) [D]

- **Invariant forms.** The Ad-invariant trilinear forms on su(3) form a 2-dimensional space, spanned by the d-tensor and the f-tensor.
- **The average.** ⟨f_ξ⟩ = κ·d(ξ,ξ,ξ′) with **κ = 19.2**, made of 9.6 from Q₄ plus 9.6 from Q₃. The f-component is 2e-16 and the residual 1e-13.
- **Checks:**
  - a Monte-Carlo run over 40 000 Haar points gives 1023.3 ± 7.2, against the exact 1023.63;
  - Φ(ξ,ξ) = −115.2·i·det ξ, so it is a nonzero multiple of the cubic invariant, as in Foscolo §5.4.
- **On all of su(3):** |Ob(ξ)| = 44.34050067 for every unit ξ (2000 samples, spread 1e-8). Every infinitesimal deformation is obstructed, which **reproduces Thm 5.10**.

## 5. Restriction to the 5 survivors [D + P]

- **The survivor space.** W₅ = {ξ : Kξ = −ξ} = i·(real symmetric traceless matrices). It is where doc 115's τ acts as +1.
- **Results:**
  - On the unit sphere of W₅, |Ob| has min = max = **44.34050067**. A Nelder–Mead minimum over 30 starts gives the same value.
  - The component of Ob(ξ) on the τ-odd so(3) part is at most 1e-14.
  - Ob(ξ) is aligned with i(ξ²)₀ to 1e-12.
- **Proof [P].**
  - SU(3)-equivariance makes Ob = κ·i(ξ²)₀: Hom_SU(3)(Sym²su₃, su₃) is 1-dimensional (Foscolo §5.4; my check: 2 invariant trilinear forms, one symmetric).
  - For traceless Hermitian H with eigenvalues λᵢ, Σλᵢ⁴ = (Σλᵢ²)²/2. Hence |(H²)₀|² = |H|⁴/6 for **every** H.
  - So the norm is constant on spheres and Ob vanishes only at 0, on W₅ and on any other subspace.
- **Representation content (explicit) [D].**
  - Under SO(3), the centraliser of K (which preserves W₅), W₅ is spin 2 (Casimir 6).
  - Sym²W₅ = spin 0 ⊕ 2 ⊕ 4 (multiplicities 1, 5, 9).
  - dim Hom_SO(3)(Sym²W₅, W₅) = **1** and dim Hom_SO(3)(Sym²W₅, so(3)) = **0**.
  - τ alone gives no constraint (all 75 maps are τ-equivariant). The rigidity comes from SU(3)-equivariance of the link problem, not from the S₃ configuration.

## What this means for the three-cone gluing

- **Nothing survives to second order [P/D].** A conically singular G₂ space whose three flag cones are tied by the Weyl-twisted S₃ pattern cannot deform the nearly-Kähler structure of any link, even within the τ-symmetric directions. To second order the links stay the homogeneous flag.
- **Consequence [I, in the KL framework, arXiv 1212.6457].** The rate-0 part of the cokernel stays a genuine cokernel:
  - 5 τ-invariant directions per cone, shared by the Z₃ orbit (doc 115);
  - it cannot be cancelled by moving the cone.
  
  Whether the global obstruction actually vanishes depends on the compact background (KL Prop 6.11, Thm 6.13 analogues). No such background is known (KL Remark 1.1) [U].
- **No third-order question arises.** The map vanishes nowhere except 0, so there is no second-order-unobstructed subspace to push to third order.

## Proven vs numerical vs heuristic

- **Proven [P]:**
  - Ob = κ·i(ξ²)₀ by equivariance;
  - its norm is constant on spheres, so the zero set is {0}, given κ ≠ 0;
  - κ ≠ 0 is Foscolo's theorem.
- **Numerical [D], to 1e-8–1e-13:**
  - κ = 19.2 in these units;
  - the pointwise polynomial;
  - the factor-4 normalisation;
  - all checks above.
- **Heuristic [I]:** the KL-level reading for the gluing.

## Significance and next lead

- **Not significant.** The 5 survivors are obstructed as a direct corollary of Foscolo plus equivariance. The only new detail is that the obstruction size is the same in every direction, and that a printed normalisation is off by 4. Neither changes anything known.
- **Best next lead:** the rate-0 route is closed. The remaining open item for the S₃ three-cone picture is global: build or rule out a compact background carrying the doc 114 flux and the Z₃ symmetry. Alternatively, return to doc 117 (neutrino hardening).
