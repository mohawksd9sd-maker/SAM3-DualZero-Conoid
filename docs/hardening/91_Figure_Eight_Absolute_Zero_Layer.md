# 91. The figure-eight / "absolute zero" layer: the rigorous structure behind it, and what it does and does not predict (exploratory note)

**Date:** 4 December 2026 (America/Chicago)
**Vision and originator:** Shawn Dykes. The picture:
- a central "absolute zero" that can be approached but never reached;
- stacked figure-eights (lemniscates, ∞) of different sizes branching out from the Planck scale to the physical world;
- a positive zero and a negative zero on either side, acting as the regulator: the existing Dual-Zero, which stores and releases mass and energy;
- speed as the door: as v → c, proper time → 0, with c exactly invariant (doc 71).

**Status:** an added layer on top. **Nothing in docs 1–90 is changed:** not the spectral triple, the Dual-Zero definition (doc 18), the boundary conditions, or the running. Not a paper. **Result: it is an exact reformulation of special-relativistic kinematics plus the Dual-Zero sequence. It predicts no family number, charge or mass ratio. Not significant.**

**Code:** `experiments/doc91/fig91.py`. Output: `results_fig91.json`, `log_fig91.txt`. It uses sympy for exact algebra and mpmath.
**Tests:** `tests/test_doc91.py`.

**Labels:**
- **[D]** derived or verified here (exact or numerical);
- **[A]** analogy: a faithful translation of the picture, carrying no physical content beyond what it translates;
- **[F]** fails as a prediction;
- **[R]** cited.

## 1. The structure that expresses the picture exactly: the lemniscate is the inverted mass shell [D]

**The mass shell.** In 1+1 dimensions (c = 1), a particle of mass m has (E, p) on the hyperbola E² − p² = m². Its two branches are E > 0 and E < 0, i.e. particle and antiparticle.
- Rapidity η parametrises it: (E, p) = m(cosh η, sinh η).
- v = tanh η, γ = cosh η, and dτ/dt = 1/cosh η.

**Inversion.** Take Euclidean inversion in a circle of radius R, (x, y) ↦ R²(x, y)/(x² + y²). It maps the hyperbola exactly onto the **lemniscate of Bernoulli**:

(x² + y²)² = a²(x² − y²),  a = R²/m

This is verified symbolically.

**Dictionary between the picture and the mathematics** (each line checked exactly in `fig91.py`):

| Shawn's picture | exact mathematical object |
|---|---|
| a figure-eight (∞) | the lemniscate a = R²/m, one for each mass m |
| its two loops | the E > 0 and E < 0 branches of the mass shell |
| polar angle on the loop | θ = arctan v (tan θ = v exactly) |
| distance from the centre | r = a cos θ / γ = a / √(cosh 2η): it shrinks as proper time freezes |
| the central "absolute zero" | the double point (node) at the origin = the image of η → ±∞, i.e. v → ±c |
| "approached but never reached" | r > 0 for every finite rapidity; r → 0 only in the limit (massive states never reach c) |
| the positive and negative zero | the two null tangent lines at the node, y = +x (v → +c) and y = −x (v → −c) |
| loops of different sizes | different masses: a = R²/m; lighter particles have bigger loops |
| branching from the Planck scale | choose R = M_P: m = M_P gives a = M_P (vertex on the inversion circle). The electron's loop is 4.8×10²¹ M_P, the top's 1.4×10¹⁶ M_P. |
| massless particles ("infinite" loops) | m → 0 gives a → ∞: the lemniscate opens into its two tangent lines, the light cone itself |

**c is exactly invariant** [D].
- Lorentz boosts preserve the hyperbola. Conjugated by the inversion, they map every lemniscate to itself: the maximum residual over 2000 random points is 1.2×10⁻¹³.
- They keep the node fixed and map the two null tangents to themselves (slopes ±1 exactly after a boost).
- No energy dependence of c enters, consistent with doc 71's exclusion of Planck-scale dispersion.

**Honest content [A].** This is a coordinate change of special relativity. It is exact and it faithfully realises "the door is speed; the zero is approached, not reached." It contains no physics beyond special relativity, and therefore makes **no new prediction**.

## 2. Attaching the existing Dual-Zero regulator: a boost ladder [D as identity, A as interpretation]

The doc 18 generator is ε(n) = ω₀(−1)ⁿ n⁻ⁿ with ω₀ = 0.927.
- Its even terms approach 0 from above and its odd terms from below.
- 0 itself is never attained. These are exactly a "positive zero" and a "negative zero" around an unreached centre.

**Embedding.** Define rapidities by sech|η_n| = |ε(n)| and sign(η_n) = (−1)ⁿ. Then the signed proper-time rate of the state is exactly ε(n): the maximum deviation is 6×10⁻¹⁷.
- Even n: boosts toward +c (one null tangent of the node).
- Odd n: boosts toward −c (the other tangent).
- n = 1, 2, 3, 4 give v = −0.375, +0.973, −0.99941, +0.9999934. The ladder spirals into the node along alternating null directions.
- Reg₂ (even/odd pairing) becomes the pairing of the +c and −c approaches, a parity pairing.

**Status [A].** This is an exact *definition* that connects the two pictures. It is not a derivation: no observable depends on it, and Dual-Zero's role as a regulator (docs 18, 39, 78) is unchanged.

**What it does not supply.** "Storing and releasing mass/energy" has no counterpart here: boosts conserve the invariant mass m exactly, because it is the size parameter a = R²/m of each loop. A mechanism that changes m would break the exact c-invariance above. So that part of the picture cannot be given a rigorous form **within this structure** [F, as stated].

## 3. Does the structure predict the number of families? [D facts, F as a prediction]

**Algebraic geometry of the lemniscate** [D]. Its projective closure is a quartic with exactly **three** singular points, all ordinary nodes (nonzero Hessian):
- the real node at the origin;
- the two circular points at infinity, [1 : ±i : 0].
- So its arithmetic genus is 3 and its geometric genus is 0 (it is rational; the parametrisation is verified).

**Is that "3 families"? No.**
- The number of zero modes a curve carries is set by its geometric genus.
- The natural deformation of the lemniscate is the Cassini family, (x²+y²)² − 2a²(x²−y²) = b⁴ − a⁴, which smooths the "absolute zero" node. It keeps both circular-point nodes (verified), so it has genus **1**, not 3.
- Getting genus 3 requires destroying the circular (rotation/inversion) structure that made the lemniscate faithful in §1.

**The universal cover gives a "3" too** [D]. The figure-eight graph (two loops at one point) has as universal cover the 4-regular tree. Its spheres have 4·3ⁿ⁻¹ vertices (verified to n = 7), and it is the Bruhat–Tits tree of PGL₂(ℚ₃): p = 3, the setting of p-adic AdS/CFT [R].
- A rose with k loops gives p = 2k − 1, so the "3" is tied to choosing two loops.
- No theorem links p to fermion families.

**Verdict [F].** The 3s are genuine invariants of the chosen object. But they are not family counts, and the look-elsewhere freedom (which invariant, which object) is large.

## 4. Charges: the figure-eight knot [D facts, F as a prediction]

If "figure-eight" means the knot 4₁, it is the closure of the 3-strand braid σ₁σ₂⁻¹σ₁σ₂⁻¹. Its invariants, computed here:
- Alexander polynomial t² − 3t + 1 (Seifert matrix and Burau representation agree);
- determinant 5, so it is **not** 3-colourable;
- signature 0;
- hyperbolic volume 2.0298832 = 3 Cl₂(2π/3) (formula [R], evaluated here);
- fibred, with Anosov monodromy [[2,1],[1,1]] [R] whose eigenvalues are φ^±2, the roots of the Alexander polynomial [D].

**Chirality no-go [D, under one stated assumption].** 4₁ is amphichiral (it equals its mirror image [R]; consistently, its signature is 0 [D]). Any charge assignment read off from mirror-invariant knot invariants is therefore left–right symmetric. The Standard Model's hypercharges are chiral (Y_L ≠ Y_R), so **4₁ cannot by itself yield SM charge assignments** [F].

**The nearest existing scheme.** The ribbon-braid model of Bilson-Thompson [R] reads charges from ribbon *twists*, not crossings. Our braid word has exponent sum 0, so it is neutral in that scheme and adds nothing.

## 5. Mass ratios [F]

**Numerology control.** The constants of the structure are:
- the lemniscate constant ϖ = Γ(¼)²/(2√(2π)) = 2.6220576;
- Gauss's constant 0.8346268;
- vol(4₁) = 2.0298832;
- φ² = 2.6180340;
- 3 and 5.

Products (p/q)·c^k (p, q ≤ 6, k ∈ {−2, …, 3}) hit 2 of 12 measured dimensionless ratios within 0.1 %. Random constant sets with the same structure hit 1.83 on average, giving **p = 0.59**: no signal [D].

**The size ratios.** Ratios of lemniscate sizes, a₁/a₂ = m₂/m₁, are the mass ratios themselves. The structure takes masses as input; it does not output them.

**Koide as "null" [A/F].** The lepton Koide relation Q = 2/3 is equivalent to the √m vector making 45° with (1,1,1). That is the same as being a null vector of the (1,2)-signature form whose time axis is (1,1,1), and 45° is the node-tangent (light-cone) angle of §1. This is an exact restatement [D].
- **Leptons:** Q = 0.6666645 ± 0.0000051, a pull of −0.43. But the relation is empirical since 1981, so it carries no evidential weight for this layer.
- **Quarks at M_Z** [R masses]: Q_up = 0.888 and Q_down = 0.748. **It fails as a universal rule.**

## 6. Summary: derived, analogy, fails

| claim | status |
|---|---|
| figure-eight = inverted relativistic mass shell; node = light cone; never reached; c exactly invariant | **[D]** exact, but it is special relativity in new coordinates |
| ±zero = the two null tangents; Dual-Zero ε(n) = signed proper-time rates of an alternating boost ladder | **[D]** identity / **[A]** interpretation; no observable |
| loops of different sizes branching from M_P | **[A]** a = M_P²/m; masses are inputs |
| storing/releasing mass | **[F]** within this structure: m is conserved, being the loop size |
| number of families | **[F]** the "3"s (arithmetic genus, p = 3 tree) are not zero-mode counts |
| charge assignments | **[F]** 4₁ is amphichiral, so it cannot produce chiral charges |
| a mass ratio | **[F]** no hit beyond chance (p = 0.59); the Koide-as-null restatement fails for quarks |

**Verdict.** The most rigorous faithful form of Shawn's picture is the lemniscate as the inverted mass shell. On it, the figure-eight, the unreachable centre, the two null "zeros", speed as the door and exact c-invariance are all exact statements. Because it is exactly special relativity, it predicts nothing new. Not significant.

**What would be needed for it to become physics:** an extra postulate that is not a coordinate change. One example is a dynamical rule selecting which loop sizes (masses) exist. We found none that the structure itself forces.
