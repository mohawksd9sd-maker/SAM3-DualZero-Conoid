# Doc 126: What fixes the +1 knob (displacement over circle size)?

**Originator:** Shawn Dykes (t1409u; "I don't want to close off any doors prematurely. I want to make sure we have this correct").

- **Files** (in `experiments/doc126/`):
  - `criteria126.json`: the pre-registered criteria, committed at cd35536 before any code;
  - `knob126.py`: the computation, which writes `results126.json` and `log126.txt` (runtime about 8 s).
- **Tests:** `tests/test_doc126.py` (5 tests).
- **Rules followed:**
  - every result is checked two ways (analytic and numerical) where possible;
  - a negative result means "not found by method X", never "impossible", unless proven.
- **Labels:** [P] proven · [D] computed · [R] literature · [A] assumption · [I] heuristic · [U] unknown.

## Verdict: ENDPOINT_ONLY. No interior value of r found. Not significant.

- **Locally, nothing fixes r = |a|/ε, and nothing can.** In the local model r is *boundary data*, not a dynamical field (K0). This much is proven for the local model.
- **Within the local family, none of the tested quantities depends on r** at the orders computed: the torsion potential, the volume and the charges are all flat.
- **The one quantity that does depend on the displacement** is the volume of an associative 3-sphere built on the brane triangle: 6√3 π ε |a|². This is the first *geometric* handle on the displacement.
- **The one selection mechanism found is conditional and selects only the endpoint a = 0.** It needs a flux dual to that 3-sphere in a compact embedding.
- **So the doc 125 fourth point stays parked, not closed.** Every door is listed below.

| test | first method | second method | result |
|---|---|---|---|
| K0: is r dynamical? | exact transverse integral (0.008748; linearized value 0.008727) × brane volume | Monte Carlo over the three tubes, R = 8 to 64 | **the L² norm grows like R^3.007**, so r is non-normalizable: boundary data of the local model, fixed by whatever it is embedded in, not by a local potential [P/D]. Monte Carlo/analytic levels off at 0.95–0.96, because the analytic sum ignores overlaps of the tubes near the origin (disclosed). |
| K1: torsion potential at O(ε) | superposition is exact, since the equations are linear [P] | monopole residuals 4·10⁻¹¹ to 2·10⁻¹⁰ at a = 0, 0.3, 1 | **flat**: the torsion potential is 0 for every r [D] |
| K2: volume functional through O(ε²) (vol₇ = εh vol₆∧θ) | Newton's shell theorem for each slice: ΔV = −(2π/3) q Σ\|n_k\|² Vol(L_k∩B_R). This is additive (no brane–brane term), a pure cutoff artefact, and zero for a regulator that moves with the branes [P]. | Monte Carlo −31.9 ± 1.7 vs analytic −33.6 (z = 0.94); shell theorem checked by quadrature to 10⁻¹⁰ | **flat** through O(ε²). The first possible interaction is at O(ε³), via h₂ and the bending [U]. |
| K3: ALC charge (BPS mass density) | Gauss law gives 4πq per brane | quadrature gives −6.28319 at a = 0, 0.5, 2 | **flat** [D] |
| K4: the associative triangle | holomorphic triangle of side 2√3\|a\| lifts to S³ with Vol = 2πε·Area (calibration; h cancels) | numerics: area/\|a\|² = 3√3 = 5.1961524227 in 6 random directions; the triangle plane is a complex line (rank 2); ∫ω₀ equals the area to 10⁻¹² | **Vol(S³) = 6√3 π ε \|a\|²**. This is the only r-dependent quantity found. In dimensionless form, T_M2·Vol depends on ε\|a\|²/ℓ_p³, not on r alone. |
| K5: flux superpotential [A] | Gukov W = ¼∫(C + iφ)∧G with flux N dual to the S³ gives W = N c a_C²; dW/da = 2Nc a; the only critical point is **a = 0** | the potential V(\|a\|) built from the numerical triangle area has its minimum at a = 0.000 (agreement 6·10⁻¹³) | flux, if allowed, gives the displacement a **mass** and pins **r = 0**: the endpoint, i.e. the undisplaced triple point. Not an interior value. |
| K6: stability | calibrated, so volume-minimizing in homology [R: Harvey–Lawson 1982] | **single-method** | stable for every r; no instability selects a value |

## Assumptions and why they matter

- **[A] Flux must be allowed.** K5 needs a compactly supported flux dual to the triangle S³ in a compact embedding, and needs the holomorphic coordinate to be a_C, the complexified displacement (displacement plus Wilson line).
- **[A] Kinetic term.** K5 takes K_aa to be constant near a = 0. This is meaningful only once the embedding makes the modulus normalizable. In the local model K_aa is infinite (K0).
- **[R] The triangle instanton gives a Yukawa, not a moduli term.** Its corners sit at the chiral intersections, so it generates the Yukawa coupling Y ∼ e^{−Area/2πα′} Φ₁Φ₂Φ₃ (Cremades–Ibáñez–Marchesano, hep-th/0302105, read this session). With zero matter vevs it does not lift a. So the KKLT-type balance W = NΦ + A e^{−bΦ}, whose critical point is Φ* = ln(Ab/N)/b (1.151293 in a numerical illustration, matching the analytic value), is **not available from this instanton**.
  - It would need a different rigid associative, or a gaugino condensate, with the same period and no extra zero modes.
  - Even then it fixes ε|a|² in Planck units, not r alone.
  - Not found here; this is an open door, not a closed one.

## Open doors after doc 126 (nothing is closed)

1. **Compact embedding.** There r is a true modulus, and flux plus non-perturbative effects (a membrane instanton on a pure-moduli 3-cycle, or gaugino condensation) could give an interior r*. That would reopen doc 125's fourth point.
2. **Interactions at O(ε³)** in the volume and energy, through h₂ and the doc 122/124 bending. Not computed [U].
3. **Matter vevs.** With ⟨Φ₁Φ₂Φ₃⟩ ≠ 0, the triangle Yukawa e^{−6√3π ε|a|²/((2π)²ℓ_p³)} depends on a and could act as a potential. That needs a matter sector with a potential of its own.
4. **Unchanged from before:** the fully backreacted crossing (doc 124 E1), the far-region assumption (doc 121), and a richer three-zero structure (doc 123).
