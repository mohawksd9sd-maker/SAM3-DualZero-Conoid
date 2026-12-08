# 167 — Proof That The (0,0) Source Is Exactly Closed (Closes Doc 145 Open Door 4)

*Shawn Dykes — December 8, 2026*

## Plain words
In doc 145 the computer showed that, at every order checked (2 through 5), the fully symmetric (0,0) part of the source was zero up to round-off. Doc 145 could not say why, so it added a rule after the fact (disclosure 1) and listed the question as Open Door 4. This doc proves that this part must vanish at every order. It follows from an identity we already proved in doc 146 (Lemma B), plus a two-line calculation. So the observed zero was forced by the structure, not an accident of the numbers.

## Setup
- Cone C(F) = (0,∞) × F, with F = SU(3)/T² carrying its homogeneous nearly Kähler structure (ω, Ω).
- G₂ form φ_C = r³ ReΩ − r² dr∧ω.
- Nearly Kähler equations (the normalization used here): dω = 3 ReΩ, d ReΩ = 0, d ImΩ = −2 ω², and ω∧ReΩ = ω∧ImΩ = 0.
- Main rate λ₁ = (−7+√129)/2.
- Partial solution φ_{<k} = φ_C + Σ_{m<k} tᵐ ηₘ, with every ηₘ closed and levels 1…k−1 solved. Then dΘ(φ_{<k}) = tᵏ dS_k + O(t^{k+1}), where S_k is the order-k source 4-form.

**Assumption A (symmetry).** The source keeps the U(2)×S₃ symmetry of the seed mode, as docs 145–146 already use. Then the SU(3)-invariant (0,0) part of S_k has the form

  s_k = c_k r^a ω² + c̃_k r^{a−1} dr∧ImΩ (+ e_k r^{a−1} dr∧ReΩ), with a = kλ₁ + 4.

A dr∧ReΩ term, if present, is closed, because d(dr∧ReΩ) = −dr∧d ReΩ = 0. So it plays no role below.

## Step 1: d(s_k)
- d(r^a ω²) = a r^{a−1} dr∧ω² + r^a · 2 ω∧dω = a r^{a−1} dr∧ω² + 6 r^a ω∧ReΩ = a r^{a−1} dr∧ω².
- d(r^{a−1} dr∧ImΩ) = −r^{a−1} dr∧d ImΩ = 2 r^{a−1} dr∧ω².

So **d(s_k) = (a c_k + 2 c̃_k) r^{a−1} dr∧ω²**, and d(s_k) = 0 exactly when a c_k + 2 c̃_k = 0.

## Step 2: Lemma B at order k
Doc 146, Lemma B (proven from Bryant's torsion decomposition): for any G₂ 3-form φ with 4-form ψ = Θ(φ) and any vector field X,

  (ι_X φ)∧dψ = −(ι_X ψ)∧dφ.

Apply it to φ_{<k}. The right side is zero, since dφ_{<k} = 0. On the left, dΘ(φ_{<k}) starts at order tᵏ, so only φ_C contributes at that order:

  (ι_X φ_C)∧dS_k = 0 for every vector field X.

## Step 3: the radial vector field
Take X = r∂_r. It is SU(3)-invariant, so β ↦ (ι_X φ_C)∧β commutes with projection to the (0,0) sector. Hence (ι_X φ_C)∧d(s_k) = 0.

ι_{r∂_r} φ_C = −r² ω, so

  (−r² ω)∧d(s_k) = −(a c_k + 2 c̃_k) r^{a+1} dr∧ω³.

Since ω³ = 6 vol_F, dr∧ω³ is a nonzero multiple of the volume form of C(F). Therefore

  **a c_k + 2 c̃_k = 0, so d(s_k) = 0 at every order k ≥ 2.**

## Correction note
An earlier attempt (outside the repo, Dec 8) tested the condition "β∧φ_C = 0" on 5-forms β. In 7 dimensions that is a degree-8 form, so it is always zero and proves nothing. That attempt concluded Lemma B gives no information in the (0,0) sector, and that conclusion was wrong. The correct test wedges with the 2-form ι_X φ_C, as above. In fact dr∧ω² = 2 r⁻⁴ dr∧ψ_C lies in Λ⁵₇, which is exactly the part Lemma B controls.

## Consistency with doc 145
Doc 145 measured the (0,0) closure as |D₄s|/(‖D₄‖|s|) ≤ 5e-12 at levels 2–4, and 3.7e-12 at level 5, against 0.035–0.58 in the other sectors. That matches this proof.

## Status
- **PROVEN**, given Assumption A: the (0,0) source is exactly closed at every order.
- Disclosure 1 of doc 145 (the "source already closed" rule) is now justified by proof rather than added after the fact.
- Limit: without the S₃ symmetry, the invariant 4-forms include separate ω_i∧ω_j terms, and the single test with X = r∂_r would not settle them alone. That case is not covered here.
- This does not prove that a complete global G₂ metric exists. That is still not constructed and not disproven.

## Addendum (same day): the non-symmetric case
Checked by hand (calculation first drafted with outside help, then verified here). Without S₃, write S = r^a(x₁ω₂∧ω₃ + x₂ω₃∧ω₁ + x₃ω₁∧ω₂) + r^{a−1}dr∧(y ReΩ + z ImΩ).
- On the homogeneous flag, dω_i = ReΩ for each i, so d(ω_i∧ω_j) = 0.
- dS = r^{a−1} dr∧[c₁ω₂∧ω₃ + c₂ω₃∧ω₁ + c₃ω₁∧ω₂], with c_i = a x_i + 4z.
- Lemma B with X = r∂_r gives c₁+c₂+c₃ = 0. With X tangent to F it gives nothing, because a (2,0)+(0,2) form wedged with a (2,2) form vanishes in complex dimension 3.
- So Lemma B alone leaves the two trace-free combinations free. **Assumption A is genuinely needed** for this argument, not just convenient. With x₁ = x₂ = x₃ (S₃ symmetry) the single condition is exactly a c_k + 2c̃_k = 0 from Step 3, so the two computations agree.
- Open: a proof that the source stays S₃-even at every order. This would follow if the S₃ action preserves φ_C and the seed mode, so that the whole expansion is S₃-equivariant. Not checked in this doc.

## Addendum 2 (same day): Assumption A reduced to a stated fact
Checked by hand (first drafted with outside help).
- The 3-cycle R_c in the Weyl group S₃ = N(T²)/T² acts on F from the right, commuting with the left SU(3) action. It permutes the root spaces cyclically and preserves J, so R_c*ω = ω and R_c*Ω = Ω. Extended by r ↦ r, it is an orientation-preserving diffeomorphism of C(F) with R_c*φ_C = φ_C.
- Θ(φ) = *_φ φ is natural under orientation-preserving diffeomorphisms, and d commutes with pullback. By induction, if the seed η₁ is R_c-invariant, then every ηₘ can be chosen R_c-invariant (average a solution over Z₃), and every source S_k is R_c-invariant.
- R_c commutes with projection to the (0,0) sector and cycles (ω₂∧ω₃, ω₃∧ω₁, ω₁∧ω₂). So R_c-invariance alone forces x₁ = x₂ = x₃. The transposition is **not needed**.
- Doc 145's table lists the main mode as S₃-even, hence Z₃-even.
- **Result:** with the seed mode Z₃-invariant (doc 145) and each order solved Z₃-invariantly, the (0,0) source is exactly closed at every order k ≥ 2, with no further assumption.
- Not used: the outside draft's treatment of the transposition via r ↦ −r. It is not a map of the cone (r > 0), and r^a with irrational a is undefined for r < 0.
