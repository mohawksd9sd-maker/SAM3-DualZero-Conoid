# 168 — Counting Argument For Hypothesis H (Part H_i) On Any Nearly Kähler Cone

*Shawn Dykes — December 8, 2026. Drafted with outside help (ChatGPT), every step checked here. Status: proof sketch, needs expert review.*

## Plain words
Doc 146's all-orders argument rested on Hypothesis H, an assumption checked only in 21 sectors on the CP³ cone. This doc gives a counting argument showing that part H_i holds in **every** sector at generic weight, on **any** cone over a 6-dimensional nearly Kähler link, so on both C(CP³) and the flag cone C(SU(3)/T²). The remaining part, H_ii, comes down to whether the target rate hits an indicial root. That is exactly the non-resonance (collision) question scheduled for Friday Dec 11.

## Setup
Link L (6-dim nearly Kähler), cone C(L), W a finite-dimensional isotypic block, weight λ. Write d_m = dim of W-equivariant m-forms on the link at a point (so d_m = d_{6−m}). Weight-λ cone m-forms in W have dimension d_m + d_{m−1}. M(λ) = [D₃(λ); D₄(λ)Θ′] maps Ω³_W → Ω⁴_W ⊕ Ω⁵_W.

## Step 1: exactness (PROVEN)
By Cartan's formula, L_{r∂r} = d ι_{r∂r} + ι_{r∂r} d acts on weight-λ m-forms as a nonzero scalar for generic λ. So the cone de Rham complex on W is exact. This gives rank D_m = d_m, left-null of D₃ of dimension d₄, and left-null of D₄ of dimension d₅. The d² = 0 rows, families (a) and (b), contribute d₄ + d₅.

## Step 2: total left-null dimension (PROVEN, given one cited fact)
**Cited fact (K):** at generic λ, ker M(λ) is exactly pure gauge, L_Xφ_C for W-equivariant vector fields X. This is standard cone Hodge theory (Karigiannis–Lotay, deformation theory of G₂ conifolds), and is not re-proved here. Then dim ker M = d₁ + d₀, and

dim ker M(λ)ᵀ = (d₅ + 2d₄ + d₃) − (d₃ + d₂ − d₁ − d₀) = d₅ + d₄ + d₁ + d₀, using d₄ = d₂.

So the G₂ rows must supply exactly d₁ + d₀ = dim Ω⁶_W.

## Step 3: the G₂ rows have full count (PROVEN)
Family (c): y_ξ(u,v) = ⟨ξ, G(u,v)⟩ with G(u,v) = [X ↦ (ι_Xψ_C)∧u + (ι_Xφ_C)∧v] ∈ Ω⁶_W. These are left-null rows by the linearized Bryant identity (doc 146, Lemma B). Pointwise, v ↦ [X ↦ (ι_Xφ_C)∧v] maps Λ⁵₇ isomorphically onto Λ⁶ and kills Λ⁵₁₄. As an equivariant bundle map, it is onto Ω⁶_W, so family (c) has dimension d₁ + d₀.

## Step 4: (c) is independent of (a) and (b) (PROVEN at generic λ)
Suppose ⟨ξ, G(u,v)⟩ = w(du) + w′(dv) for all (u,v).
- Take u = 0 and v = dβ (exactness: every closed v is exact). Then ⟨ξ, G(0, dβ)⟩ = 0 for all β.
- Represent ξ by η_ξ ∈ Λ⁵₇, and write *η_ξ = ι_Yφ_C for a vector field Y. The condition becomes "the transpose of d annihilates η_ξ", which means d(ι_Yφ_C) = L_Yφ_C = 0 at some weight determined by λ.
- For generic λ, no nonzero homogeneous Y preserves φ_C. Symmetries occur only at isolated integer weights: the link isometries, and in flat cases the translations. So Y = 0, which gives ξ = 0.
- **Bookkeeping caveat (checked here, not in the outside draft):** at fixed weight, the transpose of D(λ) is the coderivative at a reflected weight, not at λ itself. So the exceptional set is a finite set of integer weights that may be shifted from the draft's {−5, −1}. This does not affect generic λ.

## Result
- **H_i holds in every sector W at generic λ**, on any 6-dim nearly Kähler link, given fact (K).
- **H_ii** (no rank drop at the target rate kλ₁) can fail only if kλ₁ lies in the finite integer exceptional set, which is impossible because kλ₁ is irrational, or if kλ₁ is an indicial root of M in some sector W. The second case is the non-resonance question.
- **So, for the flag-cone main mode, all-orders continuation reduces to: (K) plus non-resonance of kλ₁, k ≥ 2.** Doc 167 already handles the (0,0) sector. Friday's check (Dec 11) addresses non-resonance.
- Not claimed: a complete global G₂ metric. Still not constructed, not disproven.

## Needs expert check
1. Fact (K) for these links, with exact citation.
2. The reflected-weight bookkeeping in Step 4.
3. That the equivariant bundle-map surjectivity in Step 3 survives the radial weight split (Ω^m = Λ^m ⊕ dr∧Λ^{m−1}).

## Addendum (December 8, 2026): checking the Step 4 weight bookkeeping
An outside check (ChatGPT, verified here) worked out the weights:
- At fixed weight, the transpose of d: Ω⁴_W(λ) → Ω⁵_W(λ) is the codifferential plus an algebraic radial term proportional to (2λ+9)ι_{∂r}. So "transpose = 0 ⇒ d*η = 0" holds exactly only at λ = −9/2. The outside draft skipped over this term.
- **Repair (added here):** the rank of family (c) together with (a),(b) is the rank of a matrix whose entries are polynomial in λ. So independence either fails for every λ or only at finitely many λ, namely the roots of a nonzero minor. At λ = −9/2 the boundary term vanishes. Cartan exactness holds there (λ+4 and λ+5 are nonzero). Y would have vector weight −7/2, which is not the weight of any φ_C-preserving field: link automorphisms sit at λ = −1, and translations exist only for S⁶. So independence holds at λ = −9/2, and therefore at generic λ. **Step 4 stands for generic λ. [PROVEN, with this repair]**
- **Correction to "Result":** the exceptional set is the finite set of roots of that minor. Those roots are algebraic numbers that are not known to be integers. So the claim that irrational kλ₁ automatically avoids them is **not proven** and is withdrawn. Whether rank drops at λ = kλ₁ is a direct numeric check in each built sector. It is added to Friday's (Dec 11) run alongside the collision check.
- Updated reduction: all-orders continuation of the flag-cone main mode ⇐ (K) + non-resonance of kλ₁ + no rank drop of family (c) at kλ₁. The last two are both finite checks per sector.

## Addendum 2 (December 8, 2026): radial split in Step 3 checked
An outside check (ChatGPT, verified here) settled expert-check item 3:
- Pointwise, Λ⁵ = Λ⁵₇ ⊕ Λ⁵₁₄. By Schur, P vanishes on Λ⁵₁₄ and is an isomorphism Λ⁵₇ → Λ⁶. A test vector confirms P ≠ 0.
- In an orthonormal coframe, φ_C has r⁰ components and a weight-λ 5-form has r^λ components. So P(v) is a single 6-form of the same weight, λ′ = λ, with no mixing of powers of r. P involves no derivatives.
- P is G-equivariant because g*φ_C = φ_C. Taking W-intertwiners of a compact group preserves surjectivity.
- **So P: Ω⁵_W(λ) → Ω⁶_W(λ) is onto for every λ, and family (c) has dimension exactly d₀ + d₁. Step 3 [PROVEN] for all λ.**

Remaining open items for H on the flag cone: fact (K) (exact citation/check), plus Friday's finite checks at λ = kλ₁ (non-resonance, and no rank drop of family (c)).

## Addendum 3 (December 8, 2026): fact (K)
An outside check (ChatGPT, verified here) worked through fact (K):
1. **Gauge injectivity.** L_Xφ_C = 0 forces X to be Killing for g_C. For CP³ and SU(3)/T² (not round S⁶), the only such fields are link automorphisms of (ω, Ω), at one integer weight. The outside answers used different weight conventions, which gave −1 or +1, but either way it is a single integer. So X ↦ L_Xφ_C is injective away from a finite set. [PROVEN]
2. **Gauge fixing.** Solve d*d(ι_Xφ_C) = d*η on W at weight λ. This is a square matrix polynomial in λ, so it is invertible except at finitely many λ provided it is invertible at one λ. The outside answer's positivity claim at λ = −7/2 was only sketched. [PLAUSIBLE; standard]
3. **Discreteness.** Gauge-fixed solutions are harmonic on the cone and reduce to (λ+3)(λ+4) = eigenvalue of a link operator on W. This is the same root form already used in doc 146. So indicial roots are finite on each W. [PLAUSIBLE; standard]
4. **Reference.** Karigiannis–Lotay, "Deformation theory of G₂ conifolds," Comm. Anal. Geom. 28(5) (2020), arXiv:1212.6457, §4. Docs 145/146 already rely on its Lemma 4.38. The exact proposition number for the full indicial-root statement is not confirmed here.

**Status of H (flag cone), after addenda 1–3:** H_i is proven at generic λ in every sector, given standard cone deformation theory (K, as in Karigiannis–Lotay §4). What remains is finite and computable: at λ = kλ₁, confirm non-resonance and that family (c) keeps full rank. Both are on Friday's (Dec 11) run. This is still not a construction of a complete G₂ metric.

## Addendum 4 (December 8, 2026): the gauge-fixing step, completed
An outside answer (ChatGPT) worked the gauge-fixing step. It was checked here, and one gap was closed with an argument added here.
- **Gauge.** π₇(d*η̃) = 0. This gives d₁ + d₀ equations for d₁ + d₀ unknowns in X, so the counts match. [PROVEN]
- **Operator.** X ↦ π₇ d* d(ι_Xφ_C) on weight-λ W-forms is a square matrix with entries polynomial in λ. The outside answer claimed it equals (2/3)ι_{ΔX}φ. That claim is not relied on here: in general a ∇(div X) term may also appear, and its cited Karigiannis–Lotay proposition numbers are unverified.
- **Invertibility (argument added here).** As λ → ∞, the λ² coefficient of the matrix is the principal symbol of the operator at the radial covector ξ = dr. That symbol is σ(ξ)X = π₇ ι_ξ^♯(ξ ∧ ι_Xφ), up to sign. Then ⟨σ(ξ)X, ι_Xφ⟩ = |ξ ∧ ι_Xφ|². For X ≠ 0, ι_Xφ is a rank-6 2-form, so ξ ∧ ι_Xφ ≠ 0 for every ξ ≠ 0. So σ(dr) is injective, hence invertible, and the determinant is a nonzero polynomial in λ. **The gauge-fixing equation has a unique solution except at finitely many λ in each W. [PROVEN]**
- **Exceptional roots.** They are roots of 1-form-Laplacian-type equations on L, for example (λ+1)(λ+5) = μ. Such roots can lie in quadratic fields, so whether kλ₁ avoids them is part of Friday's finite check, not automatic. The outside answer's "never hits" remark is not adopted.

**Status of H (flag cone) after addenda 1–4:** H_i is proven at generic λ in every sector. Its only outside input is the discreteness of indicial roots (Karigiannis–Lotay §4, standard). What remains is Friday's (Dec 11) finite check at λ = kλ₁: non-resonance, no rank drop of family (c), and no gauge-operator root.
