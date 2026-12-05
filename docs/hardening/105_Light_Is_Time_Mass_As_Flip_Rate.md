# Doc 105: "Light is time": mass as the flip rate of light-like components

**Idea: Shawn Dykes.** Light has zero proper time; a massive particle's clock comes from light-like pieces flipping.
- Script: `experiments/doc105/time105.py`, with output in `results_time105.json` and `log_time105.txt`.
- Tests: `tests/test_doc105.py` (5 tests).
- Labels: [D] derived or computed here; [R] literature; [I] measured input; [A] assumption; [U] unknown; [AN] analogy; [C] conjecture; [E] failure.

## 1. The idea made precise, and it holds [D]

- **Zig-zag.** In the chiral basis, a massive Dirac fermion is two components that each move at ±c.
  - The velocity eigenvalues of each chiral block are ±1.
  - At rest, P(L→R) = sin²(mt), so the components flip at rate m: **the Compton clock**.
  - Moving: P(L→R) = (m/E)² sin²(Et). Both checked to 1e-15.
- **Feynman checkerboard.** Let every step go at c, with mass entering only as the flip amplitude −imε. The lattice dispersion converges to √(p²+m²): the error is 3.4e-3, 3.4e-5 and 3.4e-7 for ε = 0.1, 0.01 and 0.001.
  - **So the relativistic clock (proper time) is built entirely from light-like steps.**
  - This matches Penrose's zig-zag picture and doc 103's L–R bridge, where the Higgs vev sets the flip amplitude.
- **Twistors.** Two null momenta (Z₁, Z₂) give det p = m² = |⟨12⟩|² = |I(Z₁,Z₂)|² (defect 2e-15). Mass is the infinity-twistor contraction of the zig and zag twistors.
- **Limit [E]:** this fixes *what* mass is (a flip rate across the L–R bridge), not *its value*. Each m is a free contraction.

## 2. Principles that might fix the ratios

| Principle | Computation | Result |
|---|---|---|
| (a) Harmonic / quantised rates | m_μ/m_e = 206.7682830(45). The smallest denominator of a rational within 1σ is **889**. For m_τ/m_μ = 16.8177(9) it is 11. | No small-integer clock ratios [E] |
| (b) Brannen / Koide phase | √m_k = μ(1 + r√2 cos(δ + 2πk/3)), solved exactly per sector (3 parameters, 3 masses) | Leptons (pole): **r = 1.00000, δ = 0.222225**, so δ − 2/9 = (2.5 ± 6.3)e-6, and **2/9 holds at 0.4σ**. Up quarks: r = 1.290, δ = 0.052. Down quarks: r = 1.115, δ = 0.100. At M_Z: leptons r = 1.0017, δ = 0.2211 (Koide is a pole-mass relation) [D] |
| (b′) Is δ = 2/9 a geometric phase? | Candidates from the three-zero / S₃ structure: 2π/3, π/9, 2π/27 (off by 0.010), π/14 (off by 0.002), the degenerate (0,1,∞) triangle (0), half a hemisphere (π) | **None equals 2/9.** No pπ/q with q ≤ 60 lies within 3σ. 2/9 is not a rational multiple of π, so it is not the holonomy of a finite symmetry. The relation δ = Q/3 = 2/9 is only Brannen's numerical observation, which ties two unexplained numbers together; it is not a phase [E] |
| (c) Planck-time clock / maximal acceleration | Compton period = n t_P gives n_e = 1.5e23, n_μ = 7.3e20, n_τ = 4.3e19 | The mass spacing 1/n ≈ 2e-20 to 7e-24 is far below every mass error, so any ratio is allowed. Maximal acceleration only gives m ≤ m_P [E] |
| (d) Only the infinity twistor (Λ) and Planck | m = m_P(Λl_P²)^k needs k = 0.184 (e), 0.165 (μ), 0.155 (τ), 0.253 (ρ_Λ^{1/4}) | Each lepton needs its own exponent, so there is no rule. ρ_Λ^{1/4} = 2.24 meV versus √Δm²_sol = 8.6 meV and √Δm²_atm = 50 meV is only a factor-4–20 coincidence [E] |

**Quark post-hoc check.**
- With a negative √m for the lightest quark, r(down) = 1.2248 ± 0.0097 ≈ √(3/2) (Q ≈ 5/6), and r(up) = 1.2999 ± 0.0016 ≈ 13/10.
- About one "simple number" per 1σ window is expected by chance, and these were found after trying 4 sign/sector variants.
- **Not significant** [D].

## 3. Neutrinos (Koide extended) [D/C]

- Using NuFIT 5.3 splittings (normal ordering): with all √m positive, Q ≤ 0.586 < 2/3 always, so there is **no solution**.
- With −√m₁ (Brannen's sign choice [A]): **m₁ = 0.36 meV and Σm_ν = 0.0591 eV**.
  - This is consistent with DESI DR2 (Σ < 0.0642 eV) [I].
  - It is only 0.3 meV above the m₁ = 0 minimum (0.0588 eV), so foreseeable cosmology cannot distinguish it from m₁ = 0.
  - It also agrees with doc 97 (m₁ = 0, Σ = 0.0588 eV) within reach.

## 4. Fit, tuning or forced?

- **Forced [D]:** mass = L↔R flip rate of light-like components (the zig-zag), proper time built from light-speed steps, and m² = |I(Z₁,Z₂)|².
- **Fit:** every Brannen (μ, r, δ) triple (3 parameters per 3 masses), and the quark "simple numbers".
- **Non-trivial but unexplained:** lepton r = 1 (Koide, to 1e-5) and δ = 2/9 (0.4σ). **No principle tested here produces either.**
- **Failed:** harmonic ratios, geometric phases for δ, Planck-time quantisation, and Λ-only scaling.

## 5. Significance

**Not significant.**
- "Light is time" has an exact form: the zig-zag / checkerboard / twistor-pair picture, in which mass is the flip rate across the L–R bridge. It is a correct reformulation, not a mass predictor.
- None of the four principles fixes the ratios.
- The Koide/Brannen lepton pattern (r = 1, δ = 2/9) remains the one striking regularity, and it is unexplained by everything in docs 96–105.
