# Doc 150: Doc 113's lower-symmetry classes, "which have not been computed"

**Originator:** Shawn Dykes. This is one of the small leftover tests from the wording audit (row "Doc 113: no space with more than one cone"; untested: "lower-symmetry classes, which have not been computed").

- **Pre-registration:** `experiments/doc150/criteria150.json`, committed before any code.
- **Script:** `experiments/doc150/bochner150.py` → `results150.json`, `log150.txt`. Runtime about 4 s.
- **Tests:** `tests/test_doc150.py` (4 tests, including independent symbolic checks).
- **Labels:** [D] computed or proved here · [R] literature · [A] assumption · [U] unknown.

**Bottom line.**
- **Continuous-symmetry classes.** Every lower-symmetry class that a symmetry reduction could compute is empty. This covers U(2)-, T²-, U(1)- or any other continuous-group-invariant class, at any cohomogeneity and any number of cone points.
  - The reason: a compact torsion-free G₂ space with even one isolated cone point has no continuous symmetry at all.
  - This is a short Bochner argument, proven here under one stated assumption (A1) about how symmetries behave at a cone tip.
  - It upgrades doc 113's §5(2) from an assumption [C] to a result [D] conditional on A1.
- **Discrete classes** (S₃- or Z₃-invariant only) are genuinely 7-dimensional. They need about 75 GB per copy of the 3-form at the smallest useful grid, so they are **parked as heavy**.
- **Not significant.** It is a standard technique applied to cone points, and it removes classes rather than finding a space.

## 1. Way 1: the proof [D, conditional on A1, A2]

**Setting.** M̄ is compact, with isolated singular points x₁, …, x_n (n ≥ 1), each modelled on a G₂ cone with a link that is not the round S⁶.
- **A2:** the smooth part M is connected and torsion-free, hence Ricci-flat.
- **A1:** near each apex, a Killing field X of M satisfies |X| = O(r) and |∇X| = O(1). This is exactly true on G₂ cones: by Karigiannis–Lotay (arXiv:1212.6457, Prop. 3.3), their Killing fields come from Killing fields of the link [R]. It is assumed for metrics that approach the cone at a rate ν > 0.

**Claim.** M carries no nonzero Killing field. So its isometry group is finite, and no nontrivial connected group acts.

**Proof.**
1. A connected isometry group maps the finite singular set to itself, so it fixes each x_i.
2. Bochner on the Ricci-flat part: ½Δ|X|² = |∇X|² − Ric(X, X) = |∇X|².
3. Integrate over M minus r-balls around the apexes. Then ∫|∇X|² equals a sum of boundary fluxes ½∫_{S_r}∂_r|X|².
4. By A1 the integrand is O(r) and the sphere area is O(r⁶). So each flux is O(r⁷) → 0, and ∫_M|∇X|² = 0.
5. So ∇X = 0 and |X| is constant on the connected M. But |X| = O(r) → 0 at an apex, so X ≡ 0. ∎

**Remarks.**
- Full holonomy is not assumed; reduced holonomy is excluded too.
- One cone point is enough.
- A1 can be weakened to |X||∇X| = o(r⁻⁶).
- Literature [R]: the smooth compact statement is standard (a Killing field on a compact Ricci-flat manifold is parallel). The one source checked for cone points, Karigiannis–Lotay, uses Killing fields of the links in deformation theory but does not state this corollary. Not claimed as new; it is very likely known.

## 2. Way 2: numerical checks of each ingredient on the doc 113 engine [D]

These confirm the scalings the proof uses on explicit SU(3)-invariant metrics. They check the ingredients, not the theorem itself.

| check | result | rule |
|---|---|---|
| N1: Haar-average over SU(3) of a Killing field's square on each root space (200,000 samples) | 0.2504, 0.2498, 0.2500 ± 0.0004 vs 1/4 | within 3σ: pass |
| N2: boundary flux exponent, flag cone apex (Monte Carlo / analytic) | 7.0000 / 7.0000 | within 0.05 of 7: pass |
| N2: doc 113 sine-cone, both apexes | 7.0000, 7.0000 | pass |
| N3: \|X\|/r at the sine-cone apex | 0.866142, constant | nonzero constant: pass |

**Controls.**
- **C1, Bryant–Salamon.** This space is non-compact and has SU(3) symmetry. Its flux grows like b⁷ at infinity (B = 7.5e20 at b = 1000), so the boundary term never vanishes there. This is why its symmetry survives, and it shows compactness is used.
- **C2, flat T⁷.** This space is compact and Ricci-flat, with no apex. ∂/∂x₁ is a parallel Killing field. Bochner gives only ∇X = 0, so the apex step is essential.
- **C3.** The Cartan part averages to 0.2498 ± 0.0004, against 2/8.
- **Side note.** The sine-cone has two apexes but Ric = 6g > 0. Bochner then gives ∫|∇X|² = 6∫|X|² > 0, so its SU(3) symmetry is allowed. This is consistent with doc 113 §3 (it is not torsion-free).

## 3. Discrete classes [D, costing]

One 3-form on an N⁷ grid takes 35 components in float64:
- 0.59 GB at N = 8;
- 75 GB at N = 16;
- 9.6 TB at N = 32.

A solver needs several copies. This box has about 7 GB free today, and doc 113 found that N = 8 cannot resolve three cones. **Parked (heavy).**

## Disclosures
- The numerical checks are confirmations of simple scalings (exponent 7 is forced by a six-dimensional sphere times a linearly vanishing field). They guard against an error in the engine or the setup, but they are not an independent proof of the claim.
- A1 is an assumption for asymptotically conical metrics with ν > 0. It is a theorem only on exact cones.

## Verdict
- **CONTINUOUS_CLASSES_EMPTY_PROVEN_CONDITIONAL_ON_A1.** Within compact torsion-free G₂ spaces with isolated cone points, no continuous lower-symmetry class contains an example.
- **DISCRETE_CLASSES_PARKED_HEAVY.**
- **Not significant.** It removes computable classes; it neither finds nor rules out a three-cone space.

**What stays open (parked, not closed):**
- the finite-group classes (S₃, Z₃), which need a 7-dimensional computation (rented memory, needs approval);
- non-compact multi-cone spaces, where control C1 shows the argument does not apply;
- a proof of A1 for rate ν > 0.
