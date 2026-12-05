# Doc 138 — Does anything dynamical select the T0 = T1 slice and the x = −1-on-Higgs identification?

**Originator: Shawn Dykes.** Pre-registered criteria: `experiments/doc138/criteria138.json` (commit 16484e7, pushed before any code, scratch included).
Scripts: `experiments/doc138/model138.py`, `select138.py` → `results138.json`, `log138.txt` (commit ab2bd7c; free, about 40 min on the box). Exploratory addendum: `extra138.py` → `extra138.json`. Tests: `tests/test_doc138.py` (4).

## Question
- Doc 135 found **no selection mechanism within its framework** (orbifold normaliser symmetries plus the doc 134 runaway) for:
  - the slice T0 = γ(T₁L/w);
  - the 2-of-6 identifications that send the brane half period (x_knob = −1) to Dorey's Higgs point.
- Shawn pointed out that doc 135's "coincidence" wording overstated this. This doc tests whether anything dynamical does the selecting.

## Verdict: SELECTION_NOT_FOUND_WITHIN_TESTED_FRAMEWORKS (FA–FE). Not significant. Nothing is closed.
**What this does not show.** It does not show that the slice is a coincidence. It shows that, within the five frameworks below, no symmetry, potential gradient or vacuum census singles out the slice or the identification.

| Framework | What it is |
|---|---|
| FA | doc 130 flux superpotential |
| FB | + doc 134 gluino condensate (h ∈ {1, η⁻¹²}, all three vacua) |
| FC | + KKLT/racetrack terms in T0 and T1 [A, illustrative] |
| FD | FB/FC with corrected K: a volume shift ξ, or a loop-like ε Σ1/s [A, illustrative] |
| FE | + non-supersymmetric uplift D/X^p [A, illustrative] |

## Results (each checked two ways)
| Check | Result | Way 1 | Way 2 |
|---|---|---|---|
| S1 symmetry | **No Kähler isometry fixes the slice.** The T0 and T1 directions have holomorphic sectional curvature −1/2 vs −2 (Kähler weights 4 vs 1). The ξ and loop corrections change the values but never equalise them (differences 1.4 to 7.6). | Symbolic curvature at slice points | ∂∂̄(K∘σ − K) ≠ 0 (≥ 0.13) for both candidate swaps (γ = I and γ = S) |
| S2 normal gradient | **The potential pushes off the slice.** R = \|∂ₙV\|/\|∇V\| has median 0.53–0.82 in all 8 framework variants, so V does not prefer the slice (selection would need R < 1e-6). | numpy Richardson finite differences | mpmath derivatives (agree to ≤ 1.5e-9) |
| S4 half period x = −1 | **Critical only with doc 130's tuning N_D = −k N₀.** For generic fluxes, gluino, racetrack, corrected K and uplift, the derivative is nonzero (relative 1e-4 to 0.39). One FA draw happened to hit the tuning (N₀ = 2, N_D = −0.5) and gave zero, as expected. | finite differences | mpmath |
| S3 vacuum census | **No interior critical point in 240 pre-registered starts.** Every search ran away to the boundary of the moduli box (Im T up to 12). So the slice-distribution and identification tests **had no data**: this check is not informative, and it is not a negative. | numpy gradient | (no vacua to verify) |
| S5 fourth point | No vacua, so no fixed x. Not found within the tested frameworks. | — | — |

**Exploratory addendum (disclosed; not part of the pre-registered ensemble).** A scratch run after the criteria were committed found one interior AdS critical point in FB: h = η⁻¹², the dyonic vacuum w1+w2, V = −0.27, rel. gradient 3.0e-9 (numpy) and 3.3e-9 (mpmath).
- It sits **off the slice**: fundamental-domain distance 0.095, above the 0.05 threshold.
- It sits at Φ = 0, i.e. x = +1, which is the automatic mirror fixed point, not the half period.
- It is in a confining class, not the Higgs class.
- So vacua do exist in at least one framework. A dedicated census is what is missing.

**Controls (the test has teeth):**
- A T0 ↔ T1-symmetric control model has R ≤ 5e-12 and ∂∂̄(K∘σ − K) = 0.
- The tuned flux makes the half-period derivative vanish to 1e-40.

**Disclosures:**
- The first quick S2 run used finite-difference steps that left the control at 7e-8, above its 1e-8 threshold. The steps were enlarged (inner 1e-3, outer 2e-3 with Richardson); the control is then 5e-12. Only the numerics changed, not the criteria.
- A leftover unused line in `rel_crit` crashed one scratch call. It was removed before the recorded run.
- The criteria file wrote the curvature as −2/n. That matches the holomorphic sectional curvature computed here.

## Translation and assumptions
**(1) Mapping:** "selected" means one of the following:
- the slice is a symmetry fixed set (S1);
- the potential is stationary across it (S2);
- vacua cluster on it (S3);
- x = −1 is critical without tuning (S4).

**(2) Assumptions this framework adds that Shawn's idea does not require:**
- [A] L = w = 1.
- [A] The doc 130/131 diagonal slice and N=1 supergravity.
- [A] The FC–FE terms are illustrative, not derived for T⁷/S3.
- [A] S-duality on T0 when h = η⁻¹².
- [A] A Euclidean coordinate normal in S2.

**(3) What depends on what:**
- S1 depends only on the Kähler potential, and it holds for every K variant tested.
- S2 and S4 depend on the superpotential classes listed.
- S3 is limited by the box (Im T ≤ 12), by the start count, and by the runaway.

## Open doors (none closed)
1. **U-dualities** or non-geometric dualities that exchange the T0 and T1 cycles (these could supply the missing symmetry). Not searched.
2. **A dedicated vacuum census** in FB-type models, larger and with AdS seeds, to give S3 data. Free but slow, roughly hours of box time.
3. Derived (not illustrative) quantum corrections and non-geometric fluxes for T⁷/S3.
4. Landscape measures.
5. Door one (E1): the third order at rate 3 (doc 137c).
6. The doc 125 fourth point stays **parked, not closed**.

Negatives here mean **"selection mechanism not found within frameworks FA–FE"**, never "coincidence proven".
