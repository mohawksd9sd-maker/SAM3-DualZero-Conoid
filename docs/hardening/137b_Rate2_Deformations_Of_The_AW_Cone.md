# Doc 137b — Does the Atiyah–Witten cone have a rate-2 deformation with the circle symmetry?

**Originator: Shawn Dykes.** Criteria: `experiments/doc137b/criteria137b.json` (commit aa09284).
**Not blind:** exploratory scratch runs were done before registration, and that is disclosed in the criteria file itself.
Code: `experiments/doc137b/nk_cp3.py`, `rate2_137b.py` → `results137b.json`, `log137b.txt` (commit 17aa5ae; free, about 6 min). Tests: `tests/test_doc137b.py` (5).

## Question
- Doc 137 said matching the finite circle onto the crossing needs a rate-2 G2 deformation of the cone C(CP³). That deformation must be symmetric under the circle's centraliser U(2), but not under the full Sp(2).
- Does one exist? If not, which rates do carry allowed modes, and what boundary condition at the crossing follows?

## Verdict: NO_GENUINE_RATE2. Not significant as new physics, but it corrects doc 137.
- **There is no genuine rate-2 deformation in any symmetry sector, so none with the U(2) symmetry either.**
  - Rate-2 closed and coclosed 3-forms exist in exactly three Sp(2) irreps: (2,1), (2,2) and (3,0), one copy each.
  - All three are pure gauge (L_Xφ, an infinitesimal coordinate change).
  - The scan is provably complete for rate 2 (bound below).
- **So doc 137's condition (R4), as stated, fails.** It does **not** rule E1 out. Doc 137 assumed, from the 4-d Taub-NUT analogy, that the finite circle must enter at rate 2. On the G2 cone, the r² piece is a pure coordinate change at linear order.
- **The real allowed tip modes** must be invariant under U(2) and even under the swap w that exchanges the two branes. The complete list below rate 3.40 is:
  - rate **1** (irrep (2,0), the 14);
  - rate 2.1789 (irrep (2,2));
  - rate 2.6235 (irrep (2,0));
  - rate 3 (irrep (2,2)).
  - Each has one free coefficient. The lowest, rate 1, is a U(2)-symmetric squashing-type mode in the 14.

## Results (each checked two ways)
| Check | Result | Way 1 | Way 2 |
|---|---|---|---|
| B1 normalisation | Laplacian on functions = 8, 12, 20 on the 5, 10, 14 (Karigiannis–Lotay's 2(a(a+3)+b(b+1))) | Casimir | nearly-Kähler equations hold: \|ReΩ\|² = 4.000, dImΩ = 2ω² to 2e-15 |
| B2 machinery | d² = 0 to 6e-14 on every space; a Weitzenböck-type formula Δ = Cas + ΣT_cρ_c + P₀ matches the direct Laplacian to 2e-14 | — | reproduces Karigiannis–Lotay §6: every mode at rates in (−3, 0] is pure gauge, and at rate 0 only the scaling appears |
| B3 rate 2 | modes in (2,1), (2,2), (3,0) only, all pure gauge; **0 genuine** | dimension of S from eigenvalue 30 of coclosed 2-forms = from the null space of the first-order system | gauge part from a subspace intersection = from the kernel of d*∘L |
| B3 completeness | the proven bound μ ≥ Cas − 4√Cas + min P₀ (min P₀ = 0) means only irreps with Casimir ≤ 61.3 can reach μ = 30, and all 12 of them were scanned | bound constants t = 4, min P₀ = 0 | the Weitzenböck formula itself is checked against the direct Laplacian |
| B4 allowed modes | list above; complete below rate 3.40 (the next unscanned irrep has Casimir 84) | U(2) invariants (null space of the centraliser) | w-parity (w = exp(π/2·Ω), with w·GEN·w⁻¹ = −GEN checked) |

The modes with U(2) symmetry that are **odd** under w are rate 1 and 1.772 in (1,1) and rate 2.844 in (3,1). They are excluded only if the configuration is w-symmetric, i.e. the two branes have equal charges.

## Boundary condition this enables (for any later solve)
- **Near the crossing:**
  φ = φ_C + Σ_j a_j ε^{−λ_j} r^{λ_j} η_j + L_Xφ_C + …, with λ_j ∈ {1, 2.1789, 2.6235, 3, …}.
- **Rate-2 pieces are gauge.** They are fixed by the DeTurck or harmonic gauge, not by physics.
- **In weighted-space language** (Karigiannis–Lotay, FHN), the crossing is a conical point. A weight ν ∈ (0, 1) allows no tip modes. A weight just above 1 frees exactly one coefficient, a₁, which the global (ALC) solution must fix.
- **This replaces doc 137's "rate-2 matching" requirement.**

## Literature (verified)
Karigiannis–Lotay, arXiv 1212.6457:
- Definition 3.1: the cone φ_C = r³ReΩ − r²dr∧ω, with Ric_Σ = 5g.
- Lemma 4.38: closed and coclosed k-forms on the cone ↔ a first-order system on the link.
- §6.1, Propositions 6.1 and 6.3: closed and coclosed 3-forms ↔ coclosed 2-forms with eigenvalue (λ+3)(λ+4); on CP³ the Hermitian Laplacian on these bundles has eigenvalues 2(a(a+3)+b(b+1)).

## Disclosures
- **Not blind.** Scratch runs preceded the criteria; the criteria file says so.
- **A rounding slip in the scratch run.** It caused spurious mismatches between the two ways at some non-integer rates. I fixed it by using exact rates, after which the two ways agree everywhere below rate 3.40.
- **A tried third check that does not apply.** I tried Karigiannis–Lotay's subtraction of harmonic 1-forms as a third way to count gauge modes. It does not match outside their range (−3, 0), which is expected because a coclosed L_Xφ does not require X to be harmonic. It is not used.
- **Linear level only.** Whether the allowed modes integrate (obstructions) is not addressed.

## Three-zero readout (our own test)
- The swap w (the two-brane mirror) decides which modes are allowed. That is a structural role for the mirror, but no special cross-ratio appears. **No fourth point is found within this framework.**

## Translation and assumptions
**(1) Mapping, checked two ways.**
- The E1 circle ↔ the Atiyah–Witten U(1) ↔ GEN; its centraliser U(2) and the swap w were checked numerically (w·GEN·w⁻¹ = −GEN).
- The nearly-Kähler CP³ ↔ Sp(2)/U(1)Sp(1) with the normal metric (both normalisation checks in B1).

**(2) Assumptions this framework adds:**
- [D] The Karigiannis–Lotay harmonic-gauge description of homogeneous deformations.
- [A] Gauge means homogeneous vector fields of rate λ+1 (no log terms).
- [A] The E1 configuration is w-symmetric (equal brane charges).
- [AN] Numerical linear algebra with tolerance 1e-8.

**(3) What depends on what:**
- "No genuine rate 2" needs only [D] and [A]-gauge.
- "Lowest allowed rate 1" also needs [A]-w.

## Open doors
1. **E1:** the global ALC solution with the tip condition above. That is a formulation for a cohomogeneity-3 solve; doc 137's cost estimate stands, and any paid run needs approval first.
2. Whether the allowed modes are obstructed at second order.
3. The three-brane analogue (the cone on SU(3)/U(1)²) with the same method.
4. Queued: docs 138, 139, 140. The doc 125 fourth point stays parked, not closed.

Negatives here mean **not found within the Karigiannis–Lotay linear deformation framework on the Atiyah–Witten cone**, not "impossible".
