# Doc 122: Next-order (order ε) adiabatic correction and the CP³ cone-point obstructions

**Originator:** Shawn Dykes. Under t1409u (keep going until a real breakthrough, chaining the free steps), this is the free next step doc 121 recommended. No paid or cloud compute was used.

- **Files** (in `experiments/doc122/`):
  - `criteria122.json`: the pre-registered criteria, committed at 85cfbb9 before any doc 122 script was written or run;
  - `corr122.py`: the computation, which writes `results122.json` and `log122.txt` (runtime under 1 s).
- **Tests:** `tests/test_doc122.py` (5 tests).
- **Labels:** [P] proven · [D] computed · [R] literature, read this session · [A] assumption or extension · [AN] analogy · [I] heuristic · [U] unknown · [E] correction.
- **Literature:**
  - FHN17 = arXiv 1709.04904;
  - FHN26 = arXiv 2604.14704;
  - KL = arXiv 1212.6457.

## Verdict

**The +1 margin survives through order ε: SURVIVES-CONDITIONAL.** All four tests pass.

| test | result |
|---|---|
| Q1: the leading order is exact | superposed h₁ = Σ 1/(2ρ_k) and F = Σ F_k solve the Calabi–Yau monopole equations: max \|dF\| 5·10⁻⁹, primitivity exactly 0, relative residual of dh₁ = *(F∧ReΩ₀) 2·10⁻¹⁰ (the wrong sign gives 2.0) [D] |
| Q2: the order-ε brane condition is solvable | every plane must bend; the bending is in closed form, bounded, and decays like 1/r in the displaced configuration; the 9 translations stay free [D] |
| Q3: the symmetric point | at the undisplaced triple point the net source on every plane cancels (≤ 2·10⁻¹⁰, numerical-derivative level) [D] |
| Q4: the cone-point obstructions | the KL ineffectiveness argument carries over. In the ALC setting there are **n = 3** obstructions (not n − 1 = 2), and all are ineffective; the only extra input is the doc 121 ALC-end extension [P-sketch under A] |

- **Strict reading (proven inputs only): INCONCLUSIVE**, as before.
- **Not significant.** No obstruction appeared and the sign is unchanged.
- **One genuinely new finding:** two branes at the hexagonal angle **push on each other** at order ε (details below).

## 1. Set-up [R + D]

- **The equations.** We use FHN17's circle-invariant form φ = ε θ∧ω + h^{3/4} ReΩ with ω = ω₀ fixed. At leading order the base is flat C³ and (h, θ) solve the abelian Calabi–Yau monopole equations dh = *(dθ∧ReΩ₀), dθ∧ω₀² = 0.
- **Brane sources.** These have Dirac sources along special Lagrangian planes. FHN17 says this case "will be treated in a future paper" [R].
- **Exact one-brane solution [D].** It is R³ × Taub-NUT. Its base SU(3)-structure is ω₀ = Σ dy_i∧dx_i with coframe e_a = V^{-1/4}dy_a + i V^{1/4}dx_a, where V = 1 + ε h₁. Checked: ω₀ = (i/2) Σ e_a ∧ ē_a.
- **Order ε.** Superposing the exact one-brane structures solves the linear order-ε equations, because each is linear in its own source.

## 2. The order-ε brane condition: a new pair effect [D]

**Why the planes must stay special Lagrangian.** The fixed set of a circle action that preserves φ is **associative** [P]. A nontrivial pointwise stabilizer inside G₂ exists only for associative 3-planes, since the stabilizer of a pair e₁, e₂ is the SU(2) that also fixes e₁×e₂. Because ω|_L = 0, φ restricted to the fixed set equals h^{3/4} ReΩ|_L. So each brane plane must remain special Lagrangian for the corrected (ω₀, Ω_ε).

**How much the plane tilts.** Write I_jk = d/dV Im Ω_V^{(brane j)} evaluated on the oriented plane L_k. Then:
- **SU(2)-angle pair** (α, −α, 0): I = **0** exactly. This is the control: that pair's lift is a flat-brane hyperkähler space.
- **Parallel planes:** I = 0.
- **Hexagonal pair** (Kähler angles π/3, π/3, π/3): I = **±3√3/8 = ±0.649519**, matching the hand prediction in the criteria file. The sign is opposite for the two partners of each plane.

**The bending equation.** On L_k the order-ε source is s_k = Σ_j I_jk h₁^{(j)}. The distance from a point of L_k to L_j is exactly (√3/2)|t − t_jk| (checked). McLean's linearization, Ω₀ on the graph of dψ = 1 + iΔψ, then gives

  Δψ_k = −s_k, with solution ψ_k = −Σ_j (q I_jk/√3) |t − t_jk| + (any linear function = the translation moduli).

- The closed form is checked against the numerical source to 2·10⁻¹⁴ and against a finite-difference Laplacian to 3·10⁻⁶.
- **Symmetric triple point:** all t_jk = 0 and the two partner contributions cancel exactly. The undisplaced planes stay flat, as the S₃ symmetry of C(F3) requires.
- **Displaced configuration:** each plane gets a kink of height ε q |I|/√3 = 3ε/16 (for q = 1/2) from each of its two intersection points, in opposite senses. The bending is bounded (maximum 0.35 ε) and decays like **r⁻¹** at infinity (fitted exponent −1.000). That is faster than a translation, so the asymptotic planes and the doc 121 count are unchanged.
- **No cokernel.** On R³ the solution exists explicitly. The homogeneous solutions are the translations, so the 9 → 3 count stands.

**What it means [I].**
- Two D6-branes at the hexagonal angle do *not* stay flat at finite coupling. They kink at their meeting point by an amount set by the circle size. An SU(2)-angle pair does stay flat.
- This is the far field of the "two branes at finite coupling" core around each CP³ point.
- In the full triangle the kinks cancel at infinity, so the bending decays.
- This is a definite, checkable prediction for the CS-ALC core, but not an obstruction.

**Normalization correction to doc 121 [E].** Doc 121's triangle-side check used n_k = N_k a. That equals the relative displacement a/3 plus an overall translation. With the relative displacement n_k = i e^{iφ_k} a as defined in doc 121's text, the side is **2√3|a|**, not 2|a|/√3. No count changes.

## 3. Bulk equations at order ε [P]

- On flat R⁶ the homogeneous harmonic functions on R⁶ minus a point have degrees l ≥ 0 or −4−l, none in (−4, 0). The same holds componentwise for forms.
- So the Laplace/Dirac-type operators in FHN17's iteration are isomorphisms for weights in the FHN window (−3, −1), and the bulk part of each order has no cokernel.
- **Where obstructions could sit:** only at the branes, which is the special Lagrangian condition in §2 and is solvable, and at the cone cores (§4).

## 4. Do the two CP³ obstructions decouple? Yes, and there are three [P-sketch under A]

**Where they come from.** KL's cone-point obstructions (KL Theorem 6.13 and its proof) come from the order-0 modes rdr ↔ φ_{C_i} at each cone point.
- **Compact CS case:** the all-equal combination is φ_M itself, which removes it from the kernel, leaving n − 1 obstructions.
- **With an ALC end:** φ_M is O(1) at infinity, outside FHN's rate window ν∞ < −1.
  - Bounded harmonic functions on a CS-ALC space are constant: FHN26 Lemma 10.12(i) gives orders only 0 and −5 in (−6, 1) at the cone points, and FHN26 Lemma 10.13(i) gives no harmonic functions in L²_ν.
  - So no global kernel element absorbs a combination, and the obstruction space N has **dimension n = 3**.
  - Doc 121 said n − 1 = 2. This is corrected here [E]; the count there did not use the number.

**Why they are ineffective.** Follow KL's argument step by step.
- An element ξ ∈ N has *ξ = dh∧ψ, with h tending to constants c_i at the cone points and c_∞ at infinity, not all equal.
- KL Lemma 4.75 then gives (7/3) df + dh = 0, so (7/3) f + h = c.
- f lies in the weighted space, so it tends to 0 at *every* end, the ALC end included. Therefore every c_i = c_∞ = c, so h = c and ξ = 0.

**The one new analytic input.** Lemma 4.75 must hold on the ALC end: the integrations by parts need L² decay there.
- The torsion of an actual deformation is quadratic, of order r⁻⁵ against a volume growth of r⁶, which is fine.
- FHN26 proves the needed harmonic-function and 1-form facts (Lemma 10.13, Remark 10.14), but for principal or Seifert ALC ends. Our end has its circle collapsing along the branes, which is exactly the doc 121 extension [A].
- **No assumption is added beyond doc 121.**

**Consistency check [AN].** In the IIA picture these three modes are *relative rescalings of exact cones*, which have no IIA counterpart. That fits their being ineffective obstructions rather than moduli or constraints.

## 5. What is still open

1. **The CS-ALC two-brane core.** This is the finite-coupling solution around each CP³ point, with the kink of §2 as its far field. It has SO(3)×U(1) symmetry, so it is a **3D** problem (C³/SO(3) is 3-dimensional). Its existence is open [U]. It is the best remaining free target.
2. **Higher orders (ε²).** The bulk is unobstructed by §3. The local terms at the cores tie back to item 1.
3. **The doc 121 ALC-end extension** is still unproven.

---

## Addendum (doc 148, add-only)

Doc 148 checked the order-ε step inside the brane tubes. There the other branes' field decays at rate −1 and its gradient at rate −2, so the gluing error in each tube decays at rate −2 (checked two ways). The §4 integration-by-parts boundary terms on the brane tubes were **not** checked. The doc 121 extension is still unproven, and SURVIVES-CONDITIONAL is unchanged. See doc 148.

## Addendum (doc 151, add-only)

The §4 boundary terms on the brane tubes were checked in doc 151 on the exact face model R³ × Taub-NUT, for the representative term f·∂f of a decaying harmonic function. The tube part fades at rate −7.1 against −4.0 for the rest, and the Gauss law holds to 0.1 %. So no extra boundary contribution arises from the tubes in that model. SURVIVES-CONDITIONAL is unchanged, because no G₂ theorem exists yet.

## Addendum (doc 156, add-only)

Doc 156 checked **both** integrations by parts of KL Lemma 4.75 (eq. 145 and eq. 147) term by term on R³ × Taub-NUT. On the brane tubes every term fades (slopes −1 and −3 in the form sector built on Taub-NUT's one square-integrable harmonic 2-form F, and an exponent ≤ −9 for the scalar sector), so the tubes add nothing. But in the F-sector the lemma's decay hypothesis fails on the bulk of the end for any deformation whose dX has an F-component: that part fades only like 1/D along the brane, and its boundary term grows or tends to a constant. So §4 needs one extra condition (no F-component, equivalently zero tail charge). Whether the actual deformation satisfies it was not computed. SURVIVES-CONDITIONAL is unchanged. See doc 156.

## Addendum (doc 157, add-only)

Doc 157 checked the extra condition from doc 156 against this doc's actual order-ε deformation. ξ has no F-part, and the F-torsion of the bending form a_i dt^i∧F is exactly (div a) dt₁₂₃∧F, which the §2 bending equation cancels (the zero is by construction). The bending's tail has zero monopole charge and is a dipole 1/r tail in Λ³₂₇. So the condition holds at order ε; order ε² is open (it needs the second-order fields). SURVIVES-CONDITIONAL is unchanged. See doc 157.
