# Doc 159: Does matter localise at the Z₂-fixed (mirror-fixed) branch? Doc 102's next step

**Originator:** Shawn Dykes ("Gonna do all the smaller tests first").

- **Files** (in `experiments/doc159/`):
  - `criteria159.json`: pre-registered questions, methods, controls, prediction and rules, committed and pushed (6fd93e5) before any code;
  - `branch159.py`: the computation, writing `results159.json` and `log159.txt` (free, local, under 1 s).
- **Tests:** `tests/test_doc159.py` (5 tests).
- **Labels:** [P] proven · [D] computed · [R] literature (doc 103, not re-read) · [A] assumption · [U] unknown.

## First: did docs 103–111 already answer doc 102's open step?

Doc 102 asked for a family with both a Z₂-fixed middle point and codim-7 singularities, via quotients of the cones over CP³ or SU(3)/U(1)², and whether matter localises at the Z₂-fixed branch.
- **Doc 103 already answered most of the structure:**
  - the SU(3)/T² cone has three branches meeting at one junction, with W = λΦ₁Φ₂Φ₃, and each mirror τᵢ fixes branch i;
  - the Zₙ quotient is an anomaly-free U(n)³ ring quiver with one chiral generation;
  - a bridge vev makes the quark–antiquark pairs massive (for n = 3).
- **Docs 104–111 do not revisit it:** 104 is masses, 105–108 Koide and spin, 109–110 the family symmetry and the junction ratio, 111 the compact construction (nothing built).
- **Not done in doc 103:** an explicit massless chiral spectrum on the mirror-fixed branch for general n, checked two ways with controls, and whether the mirror is a symmetry of the quotient quiver. This doc does those.

## Verdict: MATTER_AT_JUNCTION_ONLY, within the doc 103 quiver model. Not significant.

| question | way 1 | way 2 | result |
|---|---|---|---|
| Q1: ring quiver U(n)³, W = λ Tr X₁₂X₂₃X₃₁, vev on the bridge fixed by the mirror (X₂₃), n = 1 to 5 | mass matrix of W at the vev has rank 2n² (X₁₂, X₃₁ pair up), the gauge orbit has dimension n² (eaten), and the two are independent: 3n² − n² − 2n² = **0 massless chiral multiplets** | recombining the two stacks joined by the vev gives chiral index I(D₁, D₂+D₃) = I₁₂ + I₁₃ = 1 − 1 = **0** | **no chiral matter on the mirror-fixed branch** for every n tested. At the junction the quiver has 3n² massless fields, anomaly 0 at every node, and one chiral generation per pair. So the chirality sits at the junction only [D] |
| Q2: is the mirror a symmetry of the quotient quiver? | the node reflection fixing node 1 gives P I Pᵀ = −I, so it needs conjugation, and then preserves the intersection form | on the fields X₁₂ → X₃₁†, X₂₃ → X₂₃†, X₃₁ → X₁₂†: W(σX) = conj W(X) to 3·10⁻¹⁵ on random matrices. σ fixes the X₂₃ branch and swaps the X₁₂ and X₃₁ branches | **the mirror is an antiholomorphic symmetry of the quotient quiver**, so the Z₂ survives the quotient [D] |
| Q3: CP³ quotient, 2 stacks, one bifundamental | SU(n) cubic anomaly ±n ≠ 0 (n = 1 to 5) | recombination leaves no node, index 0 | **no chiral matter remains** at the branch point; the quiver is anomalous and survives only through non-compact stacks, as doc 103 said. **Single-method in effect:** the recombination count is 0 by definition here [D] |

**Controls (all pass).**
- **C1:** the junction has anomaly 0 at every node and index 1 per pair, for every n.
- **C2:** with λ = 0 the same vev leaves 2n² massless fields (a vector-like pair), so the mass-matrix finder does see the superpotential.
- **C3:** a deliberately chiral two-node quiver is reported anomalous.

## What this says about doc 102's question
- In the doc 103 effective model, the Z₂-fixed branch is **not** where chiral matter lives. Giving the mirror-fixed bridge a vev recombines two stacks, and the cubic coupling then pairs every remaining field.
- Chirality lives at the S₃-fixed **junction**, where every U(1) is restored. That is also where the cone's apex is singular in M-theory; on a branch it is resolved.
- So **doc 102's two hopes do not coincide in this family:** the mirror-fixed branch has the gauge-group/Z₂ structure, and the junction has the codim-7 chiral matter. No point carries both.

## Disclosed and assumed
- This **formalises** doc 103's statements; it is not a new physical finding.
- Q3's second way and the junction field count are definitional, so they check the bookkeeping, not an independent computation.
- Only F-terms are modelled: the vev is placed by hand on the branch doc 103 identifies. D-terms, the FI parameters set by the CP² size, and the M-theory resolution are **not** modelled. So the branch parameter v is not counted as a modulus here (the complexified gauge orbit contains it).
- The intersection numbers I₁₂ = I₂₃ = I₃₁ = 1 and the IIA D6-stack dual of the Zₙ quotient are taken from doc 103 [R, not re-read this session].
- The same-orbit statement is for the exact identity vev. Non-identity vevs of X₂₃ (n ≥ 2) were not scanned [U].

## Open doors after doc 159
1. **D-terms and FI:** a model with the geometry's FI parameters, to see whether the branch is a true modulus and whether any massless chiral remnant appears at n ≥ 2.
2. **Other singularity families** with a Z₂-fixed point and codim-7 sites at the same point (none found here).
3. **The compact version** (doc 111 stays unbuilt). The doc 125 fourth point stays **parked, not closed**.

Negatives here mean **not found within the doc 103 quiver model (F-terms only)**, not "impossible".
