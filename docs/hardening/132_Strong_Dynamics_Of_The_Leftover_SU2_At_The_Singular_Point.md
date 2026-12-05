# Doc 132 — Strong dynamics of the leftover SU(2) at a = 0: does a = 0 survive fully?

**Originator: Shawn Dykes.** Pre-registered criteria: `experiments/doc132/criteria132.json` (commit 839a784, pushed before any code).
Script: `experiments/doc132/strong132.py` → `results132.json`, `log132.txt` (commit dc0f114; free, about 6 s). Tests: `tests/test_doc132.py` (4).

## Question
- Doc 131 left one issue. At a = 0 a light SU(2)×SU(2) appears, each factor with 3 adjoint fields, like N=4.
- The triangle flux gives a mass to one of those adjoints: the knob a itself, called Φ₃. The leftover SU(2), with the 2 adjoints Φ₁ and Φ₂, is asymptotically free (b = +2).
- Can its strong dynamics generate a superpotential that moves a off zero or lifts the vacuum?

## Verdict: A0_SURVIVES_FULLY (as predicted). Not significant as new physics.
- **Main result:** within the rigid N=1 gauge-theory framework, **no superpotential can be generated** on the leftover branch. The knob vev is exactly zero in the full quantum theory: ⟨Tr Φ₃²⟩ = 0, where Tr Φ₃² = 2a².
- **Why, in one line:**
  - The theory has an exact (anomaly-free) R-symmetry and an exact flavour SU(2) that rotates Φ₁ and Φ₂.
  - No holomorphic function of the leftover moduli has the right charges.
  - So W_eff ≡ 0, and holomorphy then gives ⟨Tr Φ₃²⟩ = 2∂W_eff/∂m = 0.
- **What a = 0 is, and isn't:**
  - The other two brane moduli (Φ₁, Φ₂) stay flat, as they were before. a = 0 is kept, but nothing new is selected among them.
  - The origin of that branch is the interacting Leigh–Strassler fixed point (hep-th/9503121, verified, sec. VII, eq. 50; for SU(2) only the f·f operator survives because d^{abc} = 0).
  - It is not a gapped vacuum and not a runaway. So the strong coupling at a = 0 is conformal and harmless; it does not destabilise the point.
- **Both SU(2) factors behave the same:** the flux mass term Tr Φ₃² masses the knob adjoint in each factor of SO(4) = SU(2)×SU(2) with equal weight.

## Results (each checked two ways)
| Test | Result | Way 1 | Way 2 |
|---|---|---|---|
| S1 matching | b₀ = 0 (3 adjoints) and 2 (2 adjoints); leftover adjoints have R = ½; the induced quartic Tr[Φ₁,Φ₂]² = −2(uv − w²) has R = 2 and dimension 3 (marginal); d^{abc} = 0 | anomaly-free R condition | NSVZ zero at the fixed point; numeric tensor fit (−2.000, error 4e-15) against the Lagrange identity |
| S2 classical vacua | all 40/40 zero-energy minima have Φ₃ = 0 (< 7e-7) and [Φ₁,Φ₂] = 0 (< 4e-7); moduli space has complex dimension 2 | numeric minimisation plus Hessian null space (6 = 2 gauge + 4) | F-term algebra: Φ₃ = −κ[Φ₁,Φ₂]/m, and D = 0 forces commuting Φ₁, Φ₂ |
| S3 no dynamical W | none possible | symmetry/holomorphy: 0 flavour-invariant functions of the leftover doublet at any degree; the only invariant quadratic, det M, vanishes on the branch, and its quantum deformation is forbidden by R | Dorey's exact elliptic superpotential W = m₁m₂m₃ ℘(X) (hep-th/9906011, verified eq. 1) is ≡ 0 at masses (0, 0, m). The implementation was validated with all masses on: exactly 3 vacua at the half periods, matching the Donagi–Witten count; ℘ matches the lattice sum to 9e-8 |
| S4 a stays 0 | ⟨Tr Φ₃²⟩ = 0 exactly | ∂W_eff/∂m with W_eff ≡ 0; gaugino condensate ⟨S⟩ ∝ ∂W_eff/∂log Λ = 0, so there is no anomaly correction | Dorey condensate ∂W/∂m₃ = m₁m₂℘(X) = 0 |
| S5 both factors | so(4) splits into two commuting su(2); the trace form has zero cross term and equal diagonal blocks | numeric commutators and closure | dimension and β count (3 + 3, b = 2 each) |
| S6 three-zero (our own test) | Weyl reflection X → −X is x ↔ 1/x; fixed points x = 1, −1, ±q^{1/2}; **with one mass nothing is selected** | exact map check (2e-16) | W ≡ 0 on the branch |

**Disclosures.**
- The first run flagged S6 as failing because of a sign bug in the record-only Higgs ansatz. It was fixed to Φ_i = −√(m_j m_k) J_i; no criterion was changed.
- The pre-registered outcome and prediction were met as written.

## Three-zero readout (our own test)
- On the leftover branch (one mass, as the doc 131 flux gives) **no point is selected**: W is identically zero. The a = 0 point (x = +1 for the knob) holds, and x = −1 is not singled out.
- **For the record, not a claim:** if all three adjoints were massive (the "N=1*" case), Dorey's exact result puts one of SU(2)'s three vacua (the Higgs vacuum) exactly at the half period X = ω₁, which in the multiplicative coordinate is **x = −1**. The other two (confining) vacua sit at ±q^{1/2}.
  - In that Higgs vacuum the adjoints take vevs Φ_i ∝ J_i, so a ≠ 0 (classically Tr Φ₃² = 1.54 in test units).
  - Whether the T⁷/S3 fluxes can mass all three adjoints, and whether Dorey's X-torus maps onto our brane circle, is **not established**. That is an open door, not a result.

## Translation and assumptions
**(1) Mapping, checked two ways.**
- The knob a ↔ the Cartan vev of Φ₃ (the adjoint massed by the triangle flux), with Tr Φ₃² = 2a².
- The other two brane moduli ↔ Φ₁ and Φ₂.
- The light gauge group at a = 0 ↔ SO(4) = SU(2)×SU(2) (doc 131 J3: M-theory count and IIA count).
- Dorey's torus coordinate X ↔ the Coulomb branch of the theory on R³×S¹. This X is **not** identified with our brane circle (see S6).

**(2) Assumptions this framework adds that Shawn's idea does not require:**
- [A] Rigid-limit N=1 gauge theory: gravity-suppressed corrections are ignored. In the compact setting the R- and flavour symmetries are only approximate. Breaking them in the Kähler potential does not matter; holomorphic breaking (e.g. extra fluxes giving Φ₁, Φ₂ masses) would change the answer, which is exactly the open door below.
- [D] The N=4-like cubic Tr Φ₃[Φ₁,Φ₂] from 7d super-Yang–Mills on the flat T³.
- [A] Only the knob adjoint gets a flux mass, as in doc 131.
- [A] Dorey's result is used as derived (R³×S¹, then decompactified). The two-way agreement with the symmetry argument is the check.

**(3) What depends on what:**
- "a = 0 survives fully" depends on the exact R × SU(2)_F symmetry of the holomorphic data.
- "Origin is the Leigh–Strassler fixed point" depends on the Leigh–Strassler marginality argument.
- "x = −1 in the N=1* Higgs vacuum" depends on the extra masses, and on a coordinate identification that was not established.

## Open doors (kept open on purpose)
1. **N=1* door:** can T⁷/S3 fluxes (or others) give masses to all three adjoints? If so, does Dorey's Higgs vacuum at x = −1 map onto our brane circle, and what does Φ_i ∝ J_i (a ≠ 0) mean for the branes?
2. Stabilising the leftover flat moduli Φ₁, Φ₂ (other fluxes, supersymmetry breaking).
3. Gravity-suppressed and symmetry-breaking corrections in the compact model.
4. A smooth, resolved holonomy-G2 version; periods off the diagonal slice; instanton zero modes (carried over from doc 131).
5. Earlier doors (docs 121–131) stay open. The doc 125 fourth point stays parked, not closed.

Negatives here mean **not found within rigid N=1 gauge theory with the stated symmetries (holomorphy plus Dorey's exact superpotential)**, not "impossible".
