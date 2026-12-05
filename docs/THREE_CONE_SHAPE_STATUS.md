# The three-cone shape: where it stands (docs 113–120)

*Plain-language status, December 2026. Originator of the line: Shawn Dykes. Nothing here is a solution, and no claim of one is made.*

## What the shape is

The target is a seven-dimensional space with **G₂ holonomy**, the kind of space M-theory uses to turn eleven dimensions into four. It should have three special points.

- **Each point is a cone.** Near it the space looks like a cone whose cross-section is the "flag manifold" SU(3)/T². That is the six-dimensional space of all ways to pick a line inside a plane inside ordinary 3-dimensional complex space.
- **The three cones are related by a three-fold symmetry** (a Weyl-twisted S₃ pattern).
- **Fluxes balance.** Each cone has three ways to be smoothed out, and the "fluxes" through the cones add up to zero (doc 114).

**Why anyone wants it [AN, physics motivation].** Acharya and Witten showed that a cone over the flag manifold carries chiral matter, the kind of matter the Standard Model is made of. Three such cones in one space is a natural geometric home for "three of something".

## Why it is hard

- **There are no examples.** Nobody has ever written down a compact G₂ space with isolated conical singularities of any kind. This is noted in the literature (Lotay; Sá Earp–Stein 2025). Doc 111 also showed that the standard orbifold constructions cannot produce such points.
- **The flag cone is rigid.** A cone can only be glued into a larger space if it can bend a little. Docs 115–116 showed that the flag cone's 8 bending directions are all blocked at second order, reproducing Foscolo's theorem. So the cones cannot adjust to fit.
- **The computations get big fast.** The only cases small enough to compute directly are very symmetric ones (doc 113), and those turned out to be too symmetric to show three cones.

## What was proven or computed (docs 113–120)

| doc | result | status |
|---|---|---|
| 113 | Computer search in the only computable symmetry class: no nearly torsion-free space with more than one cone. Code validated on the exact cone and on Bryant–Salamon. | computed |
| 114 | Shrinking a smoothed piece back into the flag cone: the error behaves exactly as predicted. Each cone point carries one flux condition. In a symmetric toy, the three-fold balance forces equal sizes. | computed |
| 115 | The 8 bending modes of the flag cone; the three-fold symmetry leaves 5 of them. | computed |
| 116 | All 5 are blocked at second order, with the same strength in every direction (Foscolo's theorem reproduced; a factor-4 typo in his paper corrected). | proven, given his framework |
| 117 | (Neutrinos; a separate line.) | — |
| 118 | Six routes scouted. No single homogeneous cross-section is chiral, unobstructed and three-fold symmetric at once. No free "Heisenberg" quotient of the flag exists. A three-generation brane toy has exactly three triple points. | proven / computed |
| 119 | The tuned collision point is exactly three D6-branes through a point. Its split pieces are CP³ cones (two D6-branes each). The chiral count is 9 before and after. Moving a brane makes the problem **5-dimensional** (proven), so a 3D cloud run cannot answer the question. A hexagonal toy has exactly symmetric triple points. | proven / computed |
| 120 | Analytic count for the moved-brane family asymptotic to the flag cone: constraints outnumber parameters by at least 9 (circle-symmetric count). This rests on an unproven mixed version of the Karigiannis–Lotay theory, so strictly it is inconclusive. | computed under stated assumptions |

## What was ruled out

- **Orbifold shortcuts** (doc 111) and **free quotients of the flag**: no free Heisenberg action exists, and the free Z₃ quotients kill the chiral structure (doc 118).
- **Absorbing the obstructions by bending the cones:** blocked at second order (docs 115–116).
- **A 3D cloud computation of the brane collision:** the problem is genuinely 5D (doc 119).
- **The moved-brane family as an asymptotically conical space with the displacement at rate −7:** negative within the only available framework, though not proven (doc 120).

## Honest current status

- **Not constructed. Not disproven.** No compact or complete G₂ space with three flag cones is known, and none has been built here.
- **The picture that survives** [AN/I]: in brane language, the three-cone shape is a special collision point of three D6-branes. The geometry near the collision is understood exactly (doc 119). The way the branes come apart probably needs a *finite* M-theory circle at infinity (asymptotically locally conical, ALC), rather than the purely conical setting tested in doc 120.
- **No paid compute is justified yet.** The pre-registered go/no-go in doc 119 came out no-go. Doc 120 gave no positive count, so no cost estimate was produced.

## Next step

A free analytic count in the **ALC** setting: a circle-symmetric G₂ space with a finite circle at infinity and three CP³ cone points, starting from the hexagonal (3, 3, −3) brane toy. A positive count there would be the first real evidence that the family exists, and only then would paid computation be worth pricing.

## Labels used

- **Proven:** a mathematical argument given in the doc.
- **Computed:** a numerical or symbolic result from the scripts, with tests.
- **[AN]:** an analogy, for example the brane picture.
- **[I]:** a heuristic.

Every doc lists its own assumptions and failures. Tests for docs 88–120 run with `pytest tests/test_doc*.py` (scripts under `experiments/docNNN/`).
