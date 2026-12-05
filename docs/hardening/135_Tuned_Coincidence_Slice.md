# Doc 135 — The tuned-coincidence slice: where the gauge-coupling torus and the brane torus have the same shape

**Originator: Shawn Dykes.** Pre-registered criteria: `experiments/doc135/criteria135.json` (commit 372cc49, pushed before any code).
Script: `experiments/doc135/slice135.py` → `results135.json`, `log135.txt` (commit ca680c5; free, about 17 s). Tests: `tests/test_doc135.py` (4).

## Question
- Doc 133 found that Dorey's x = −1 (the Higgs vacuum) lives on the gauge-coupling torus E_D, with τ_D = T0, not on the brane torus E_K, with τ_K = T₁L/w.
- On the slice where the two tori have the same shape, does the Higgs point land on the brane-circle half period, and is the slice selected by anything?

## Verdict: SHAPE_COINCIDENCE_ONLY (as predicted). Not significant as new physics.
- **The slice exists.** It is the locus T0 = γ(T₁L/w) for γ in SL(2,Z), which has complex codimension 1.
- **On the slice, the Higgs point reaches the brane-circle half period only for some identifications.** There are 6 ways to identify the two tori, the classes of SL(2,Z)/Γ(2) ≅ S3. Exactly **2 of the 6** send the brane-circle half period (x_knob = −1) to Dorey's Higgs point (x = −1). The others send it to one of the two confining vacua.
- **Nothing picks the slice or the identification.**
  - No orbifold symmetry exchanges the T0 cycle with the T1 cycle. All 48 normaliser elements fix Re Ω and J₁∧dx₇; 24 of them only swap tori 2 and 3.
  - The T1 F-term is nonzero on the slice (0.038 at a sample point), so the volumes run away through the slice, as in docs 133–134.
  - The two tori are also different physical objects: Dorey's X is a spacetime-circle Wilson line, while the knob is a 4d field (doc 133).

## Results (each checked two ways)
| Test | Result | Way 1 | Way 2 |
|---|---|---|---|
| D1 slice | isomorphism holds at 4 random slice points | j(T0) = j(τ_K) (relative difference ≤ 4e-15) | explicit lattice map λΛ_K = Λ_D (integral, det 1) |
| D2 where the brane half period goes | Higgs point for the S and TS classes only (2/6) | numeric lattice map | algebra: lands on the Higgs point iff b is odd and d is even |
| D3 selected? | no | normaliser search (48 elements fix Re Ω and J₁dx₇ to 1e-15) | T1 F-term ≠ 0 on the slice (doc 134 model) |
| D5 three-zero record | the 6 classes give 6 distinct permutations of the 3 half periods (S3) | coset enumeration | mod-2 action |

**Disclosures.**
- The first run had two errors, both fixed before commit and both disclosed here:
  1. A wrong closed-form F2 action. Its count matched (2) but the per-class assignment did not; it was replaced by the derived rule (b odd, d even), which agrees with the numerics class by class.
  2. A D3 check that asked every slice form to be preserved individually. 24 elements swap J₂dx₇ ↔ J₃dx₇ (tori 2 and 3), which is irrelevant to the T0 ↔ T1 question. The check was narrowed to the two relevant cycles. This is a refinement of the pre-registered check, not of the outcome criteria.
- The Wilson-line period w = 1 is an assumption. The slice's location depends on w; the 2-of-6 count and the "not selected" result do not.

## Three-zero readout (our own test)
- The three half periods (one Higgs, two confining) are permuted by S3 = SL(2,Z)/Γ(2). This is the same abstract group as the orbifold Γ and as the permutations of Shawn's three zeros.
- **This is recorded as a parallel only.** No map between these three S3 actions was found or claimed.
- x = −1 on the brane circle coincides with Dorey's x = −1 only by choice of identification, on a slice that nothing selects. **It is not found as a physical selection within the framework.**

## Translation and assumptions
**(1) Mapping, checked two ways:** τ_D = T0 (doc 133 N3) and τ_K = T₁L/w (doc 130 period plus the Wilson-line period).

**(2) Assumptions this framework adds that Shawn's idea does not require:**
- [A] w = 1, in the axion normalisation.
- [A] The doc 130/131 diagonal slice and N=1 supergravity.
- [A] Dorey's torus as derived.

**(3) What depends on what:**
- "Not selected" depends on the normaliser search (orbifold symmetries only; U-dualities not searched) and on the runaway (docs 133–134).

## Open doors
1. **U-duality:** non-geometric dualities (beyond orbifold symmetries) that could exchange the T0 and T1 cycles. Not searched.
2. Moduli stabilisation that might land on the slice (e.g. other fluxes or non-supersymmetric effects).
3. **Queued next, in order:**
   - the fully backreacted two-brane crossing (doc 124, E1);
   - a dynamically fixed fourth point;
   - a resolved, smooth compact G2 version;
   - the richer three-zero structure (metric or doc 96 twistor norm).
4. The doc 125 fourth point stays parked, not closed.

Negatives here mean **not found within the T⁷/S3 orbifold-symmetry + N=1 supergravity framework**, not "impossible".
