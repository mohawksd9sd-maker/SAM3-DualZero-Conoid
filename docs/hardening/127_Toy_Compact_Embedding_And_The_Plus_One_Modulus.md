# Doc 127: Toy compact embedding: can flux plus an instanton fix the +1 ratio?

**Originator:** Shawn Dykes (t1409u; "don't close doors prematurely").

- **Files** (in `experiments/doc127/`):
  - `criteria127.json`: the pre-registered criteria, committed at 5bffca3 before any code;
  - `compact127.py`: the computation, which writes `results127.json` and `log127.txt` (runtime under 1 s).
- **Tests:** `tests/test_doc127.py` (6 tests).
- **Rules:** every result checked two ways; negatives are "not found by method X".
- **Labels:** [P] proven · [D] computed · [A] assumption (A1–A6 below) · [R] literature.

## Plain verdict

- **In the toy, an interior minimum exists, but only under stated assumptions** (INTERIOR_FOUND_CONDITIONAL).
- **The ratio |a|/ε is not pinned to a pure number.**
- **A harmonic cross-ratio (½, j = 1728) appears** when the circle size is also dynamical. It holds only in the simplest (global-SUSY) treatment. **It was not found** in a toy supergravity treatment (two methods).
- **Not significant**, by the pre-registered rule.
- **The doc 125 fourth point is reopened conditionally, then stays parked.**

## The toy and its assumptions
- **A1. The compact space.** IIA on T⁶ = (T²)³ with hexagonal lattices, carrying the doc 119 stacks u, R₆₀u, R₁₂₀u with u = ((1,1),(1,0),(1,0)), lifted to M-theory on a circle of size ε. **No tadpole or orientifold consistency is imposed.** It is a toy, not a model.
- **A2. The displacement** a lies in the first T², and locally the three stacks bound the doc 126 triangle.
- **A3. A hidden stack H.** It is parallel to L₀ at distance D in the first T² and coincides with L₀ in the other two. The strip between L₀ and H lifts to a 3-cycle S¹×S². Each boundary lies on a single stack, so no chiral matter is inserted.
- **A4. Holomorphic periods.**
  - Triangle: Φ_T = c S a², with c = 2π·3√3.
  - Strip: Φ_S = l S (a − D), with l = 2π√3.
  - Here Re S = ε.
- **A5. The superpotential** is W = N Φ_T + A e^{−βΦ_S}: a flux N dual to the triangle S³ (Gukov form), plus a non-perturbative term on the strip cycle. **That the strip term really contributes is assumed, not shown.** The cycle has b₁ = 1, so it may carry extra zero modes; the alternative is a hidden gaugino condensate whose coupling depends on Φ_S.
- **A6. Global SUSY** with a constant Kähler metric for the main result. A toy supergravity Kähler potential is used as a robustness check.

## Results
| test | method 1 | method 2 | result |
|---|---|---|---|
| C0: a genuine modulus | lattice lengths √3, 1, 1 | Eisenstein norms √3, 1, 1 | brane volume √3, so the kinetic term T_D6·√3 is **finite**: in the compact toy the ratio is a true, normalizable modulus (in the local model it was not, doc 126) |
| C1: periods | triangle from 2D line intersections: area/a² = 5.1961524227 | 3√3 | agree; the strip area is l\|a − D\| |
| C2: ε held fixed | Lambert-W formula a* = W₀(z)/(βlS) = 1.062505588852 | root finding 1.062505588852; grid 1.06250 | **interior SUSY minimum**. Its position moves continuously with N, A, β, D and S. |
| C3: ε dynamical | analytic a* = 2D, ε* = ln(Aβl/(4NcD))/(βlD) = 0.3486456886 (requires Aβl > 4NcD) | 2D root finding gives (1.0, 0.348645689); Hessian eigenvalues 442 and 1.5·10⁵ | **isolated interior minimum** at a* = 2D. r* = a*/ε* = 2.87, and it changes with A (4.52, 2.87, 2.10, 1.66 for A = 20, 40, 80, 160). |
| C4: supergravity check (K = −3 log(2S − k a²)) | analytic (k = 0): the conditions give a* = (2D − 3/(βlS))/2.5 < 0.8D, which contradicts a > D | root scan, k = 0, 0.1, 1: no SUSY point with a > D | **the a* = 2D point was not found in toy supergravity.** S is a closed-string modulus with a logarithmic Kähler potential, so the gravity correction K_S W is not suppressed. (The equations are invariant under W → λW, so no choice of scale makes it decouple.) |
| C5: the fourth point | cross-ratio (0, ∞; D, a*) = **½, j = 1728** in global SUSY | control: a period of degree 3 would give a* = 1.5D and cross-ratio ⅔ (j = 2439), checked numerically | the ½ comes from degree 2 (area) over degree 1 (strip): the hidden brane sits exactly **midway** between the triple point and the displaced brane |

## What this means for the doc 125 fourth point
- **What emerged.** A physically selected point does appear in the toy: the displaced brane at a* = 2D. Together with the triple point (0), the hidden brane (D) and infinity, its cross-ratio is the classical harmonic value ½ (j = 1728). Unlike doc 125's harmonic point, this one comes from dynamics, not from a built-in symmetry.
- **Why it stays parked.** The value depends on three things:
  1. the assumed superpotential (A5), in particular a strip instanton that is not shown to contribute;
  2. the input point D (the hidden brane);
  3. the global-SUSY treatment of a closed-string modulus. It **does not survive** the toy supergravity check, which found no such point by two methods.
- **Neither r = |a|/ε nor any canonical value is fixed** (r* varies with A).
- **Status: reopened conditionally, then parked again.** It would become significant only if the a* = 2D relation (or another special value) survived a consistent supergravity treatment in a model whose instanton terms are justified.

## Open doors
1. **A consistent supergravity treatment** (Kähler potential from the actual compact G₂/T⁶ toy, with tadpoles imposed), to see whether any interior point with a special cross-ratio survives.
2. **Justifying A5**: zero modes of the strip S¹×S² instanton, or a hidden gaugino condensate with Φ_S-dependent coupling.
3. **Unchanged from before:** the fully backreacted crossing (doc 124 E1), the doc 121 far-region assumption, O(ε³) interactions, matter vevs, and a richer three-zero structure.
