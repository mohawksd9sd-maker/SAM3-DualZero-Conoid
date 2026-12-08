# Doc 164 — Is the squashing mode new, or a known deformation of the Atiyah–Witten cone?

**Originator: Shawn Dykes.** Desk comparison of definitions already in the repo against published families. No new computation, no paid compute. Numbers 162 and 163 were already in use by running jobs, so this note takes 164.

## Question
Is the symmetric bending (squashing) mode a genuinely new tri-junction G₂ geometry, or a re-parameterization of known deformations of the Atiyah–Witten cone over S³×S³ (the three Bryant–Salamon-type smoothings related by triality, the Brandhuber–Gomis–Gubser–Gukov family, and the Foscolo–Haskins–Nordström (FHN) cohomogeneity-one families)? Which link does the mode live on?

## Verdict: UNDETERMINED within what was tested. Not found to match any known family, but no global geometry has been built either.

## 1. Which link? Not S³×S³.
| Mode | Link | Symmetry kept | Rate | Docs |
|---|---|---|---|---|
| Two-brane squashing mode | CP³ (cone C(CP³), the Atiyah–Witten cone from the Λ²₋S⁴ smoothing) | U(2), the centraliser of the AW circle; swap-even. Sits in the 14 of Sp(2), Casimir 20 | 1 | 137b–137f, 142, 143, 146 |
| Three-brane analogue (the actual three-cone case) | SU(3)/U(1)² (flag cone) | U(2) and all brane permutations; SU(3) irrep (2,2) | (−7+√129)/2 = 2.178908 | 145 |

- Neither mode is on S³×S³.
- The three "Bryant–Salamon" metrics sit on three different cones: Λ²₋S⁴ over the CP³ cone, Λ²₋CP² over the flag cone, and the spinor bundle of S³ over the S³×S³ cone. They are not related by triality.
- The triality-related smoothings belong only to the S³×S³ cone. FHN Example 3.14 (arXiv 1805.02612, fetched this session) gives them as (p,q) = (r₀³,−r₀³), (−r₀³,0), (0,r₀³), with SU(2)³ symmetry.

## 2. Comparison with the known families
| Feature | Known S³×S³ smoothings, BGGG, FHN B₇ | Bryant–Salamon on CP³ cone | Shawn's modes |
|---|---|---|---|
| Link | S³×S³ | CP³ | CP³ (rate 1); flag (rate 2.18) |
| Symmetry | SU(2)³ (cohomogeneity one) | Sp(2) (cohomogeneity one) | U(2) only: cohomogeneity 2 on CP³, **3 on the cone** (doc 142) |
| Parameters | 1 scale (+ circle length in ALC) | 1 scale | one free coefficient per mode |
| Deformation type | rate −4 at infinity (AC) or circle-length family (ALC) | rate −4 at infinity | **growing rate +1 at the tip**, a local mode |
| Triality | acts, permutes smoothings | none | none on CP³; the flag case uses Z₃/S₃ brane permutations |

Why this does not look like a re-parameterization (all inside the framework tested):
1. **Wrong link.** The S³×S³ families cannot be a re-writing of a CP³-link mode, since the cross-sections differ.
2. **Not in any cohomogeneity-one family on this cone.** Doc 142: the only group acting transitively on CP³ and preserving the cone is Sp(2), and the mode is not Sp(2)-invariant (the Sp(2) sector has rates −4 and −1 only; rate 1 is absent). So BS, and every FHN-type cohomogeneity-one ansatz, cannot contain it. FHN's families are all cohomogeneity one by their abstract.
3. **Different kind of deformation.** BS and the FHN smoothings change the cone's far end (rate −4, or circle length). The rate-1 mode is a tip-side mode. Doc 137b shows the finite-circle (ALC) rate-2 part is pure gauge, so it is not the circle either.
4. **Literature (doc 141).** The rate-1 AW tip mode, unobstructed through third order and used as a brane-crossing boundary condition, was not found in the sources searched. Doc 141 also lists FHN 2018 and 2026, Acharya–Foscolo–Najjar–Svanes, and Karigiannis–Lotay as covering other things.

## 3. Why the verdict is not "new"
- **No geometry exists.** The mode only survives a local formal series: levels 2–5 on CP³ (137c–137f, 146 conditional on H), levels 2–5 on the flag cone (145, with addendum 4). The cheap cohomogeneity-three continuation was UNDETERMINED and resolution-limited (doc 143). Nothing complete, and no compact example, has been built.
- **Rate-1 is a critical rate.** Eigenvalue (λ+3)(λ+4) = 20 matches the 14. A closed-and-coclosed rate-1 3-form on the cone could in principle be a known object in a different gauge or description. Doc 137b says it is genuine (not L_Xφ), but I did not compare it to a list of known ALC tip expansions beyond FHN's cohomogeneity-one statement. The B₇/D₇/C₇ asymptotics and the 2026 FHN ALC paper were not checked family by family.
- **The question's S³×S³ framing** may come from a mix-up of which cone each smoothing belongs to. That is why a direct S³×S³ comparison was not the main route.

## 4. Next check (free, local, light)
Run the doc 137b/145 mode scan on the **S³×S³ cone** itself. List its genuine, non-gauge, positive-rate modes under SU(2)³ and under U(2)-type subgroups. Then compare them against the FHN (p,q) and circle-length parameters. That is the one place where a re-parameterization could still turn up. Then, if still open, test the rate-1 mode against FHN's D₇/C₇ tip data.

*Not constructed, not ruled out: not found to match a known family within the framework tested.*
