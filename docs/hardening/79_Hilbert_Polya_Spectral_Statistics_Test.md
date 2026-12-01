# 79. Hilbert–Pólya test: SAM-3 conoid Dirac spectrum vs Riemann zeta zeros

**Originator of SAM-3 / Dual-Zero: Shawn Dykes.** Test run by Grok Bot for Shawn Dykes, Tuesday Dec 1, 2026 (America/Chicago).
Status: numerical experiment, **negative result**. This does not touch the faith layer; it is measurable math only.

## Question
Hilbert–Pólya asks for a self-adjoint operator whose eigenvalues are the zeta-zero heights γ_n. Does the SAM-3 Dirac operator on the locked right conoid behave like that, with only natural rescaling and no fitting? A match would not be a proof of RH. A mismatch is the expected result.

## Inputs (nothing tuned toward the zeros)
- **Operator:** the repo's Hermitian Dirac operator `code/aps_hermitian.py::build_hermitian_dirac` on the locked metric f = √(u² + 4ℓ₀² cos²(2v)), ℓ₀ = 1, u ∈ [−6, 6], v periodic, APS-style penalty 8 (the module default). Grids 48×64, 64×96, 80×128 and 96×192. (`code/dirac_conoid_aps.py` is not used, because its own header says that matrix is not a Dirac operator.)
- **Zeros:** the first 5000 nontrivial zeros (γ up to 5447.86) from Odlyzko's table `zeros1`. Spot checks against `mpmath.zetazero` (n = 1, 2, 10, 100, 1000) agree to 3.3×10⁻¹⁰.
- **Symmetries removed exactly before computing statistics.** These are the Z4 shift v → v + π/2 and P: ψ(u,v) → σ² ψ(−u,v). Their commutators with D are about 10⁻¹² and the sector bases are orthonormal to 10⁻¹⁶. The sectors (0,−), (1,−), (2,−), (3,±) turn out to be exact copies of (0,+), (1,+), (2,+), so only those three independent sectors are used. Positive and negative branches are treated separately.
- **Window:** 0 < λ < 0.6/Δu. This keeps the levels below the central-difference band top and below the APS-penalty modes.
- **Unfolding:** the zeros use the exact smooth term N(T) = θ(T)/π + 1, with no fit. The Dirac levels use the usual smooth cubic fit to each sector's staircase. Spacing ratios ⟨r⟩ need no unfolding. The reference values are Poisson 0.386, GOE 0.531, GUE 0.600 and GSE 0.674 (Atas et al., PRL 110, 084101, 2013).

## Results

### Spacing statistics (KS distance D to each Wigner surmise; smaller D = closer)

| Sequence | spacings | ⟨r⟩ | frac s<0.1 | Poisson | GOE | GUE | GSE |
|---|---|---|---|---|---|---|---|
| Zeta zeros 1–5000 | 4999 | **0.616** | — | 0.311 | 0.099 | **0.031** | 0.052 |
| Control: GUE matrices | 1196 | 0.602 | — | 0.284 | 0.082 | 0.021 | 0.074 |
| Control: Poisson | 2999 | 0.385 | — | 0.011 | 0.215 | 0.277 | 0.350 |
| Conoid Dirac 80×128, raw | 1164 | 0.035 | 0.64 | 0.578 | 0.635 | 0.657 | 0.673 |
| Conoid Dirac 96×192, raw | 1556 | 0.019 | 0.64 | 0.590 | 0.635 | 0.652 | 0.668 |
| Conoid Dirac 96×192, Dual-Zero Reg₂ pairs | 775 | 0.173 | 0.32 | 0.232 | 0.347 | 0.393 | 0.441 |
| Wilson-term sensitivity 80×128 (not the repo operator) | 465 | 0.212 | 0.27 | 0.193 | 0.336 | 0.387 | 0.437 |

The 48×64 and 64×96 grids give the same picture (`results.json`).

- **The zeros sit closest to GUE**, as expected (Montgomery–Odlyzko). The KS test still rejects the bare Wigner surmise (p ≈ 10⁻⁴ with 5000 spacings). The surmise is only the 2×2 approximation, and low zeros carry known finite-height corrections (Bogomolny et al., J. Phys. A 39 (2006) 10743). The GUE-matrix control shows how small D is in the ideal case.
- **The conoid Dirac spectrum is nothing like GUE.**
  - In every sector, 42–66% of the gaps are under 1% of the mean gap, so the levels come in near-degenerate doublets/clusters.
  - ⟨r⟩ falls *below* Poisson and keeps falling as the grid is refined (0.09 → 0.05 → 0.035 → 0.019).
  - Pairing the levels with the Dual-Zero Reg₂ rule, (a₂ₙ + a₂ₙ₊₁)/2, does not rescue it (⟨r⟩ ≈ 0.17–0.20, still below Poisson).
  - Neither does removing fermion doublers with a Wilson term (⟨r⟩ ≈ 0.21).
- **Structural reason (checked exactly):**
  - The operator has the antiunitary symmetry T = K∘(u → −u), with ‖P_u D̄ P_u − D‖/‖D‖ = 1.8×10⁻¹⁶ (`antiunitary_check.py`) and T² = +1. It is therefore time-reversal invariant: the best a generic sector could reach is GOE.
  - Zeta zeros are GUE, which requires broken time-reversal symmetry. This is the Berry–Keating requirement on any Hilbert–Pólya operator.
  - On top of that, the two mirror halves of the conoid give near-degenerate pairs.

### Level counting (Weyl law)
The fitted exponent of N(λ) ∝ λ^a is 2.10–2.19, the 2-D Weyl law. The zeros instead grow as N(T) ≈ (T/2π) log(T/2πe), i.e. roughly linear times a log. The two counting functions have different shapes, so no single rescaling can line up more than a narrow stretch of the two sequences.

### Direct value comparison (natural rescalings only)
Two rescalings were tried for the 96×192 grid, N = 2108 positive levels:
- **λ₁ → γ₁** (scale 117.39): median relative error **72.6%**.
- **λ_N → γ_N** (scale 554.5): median relative error **29.2%**. Only 57 of 2108 levels land within 1%, which is what the density mismatch alone produces.
- **Nearest-zero distance with a fair control.** The same scaled levels were shifted by 400 random global offsets in [−3, 3].
  - 96×192: unshifted 0.319 vs shifted 0.323 ± 0.012. In 38.5% of the shifts the levels sit closer to zeros than the unshifted set does.
  - 80×128: unshifted 0.380 vs 0.337 ± 0.017, i.e. *farther* from the zeros than 99% of the shifts.
  - So there is **no alignment** with the zeros (`shift_control.json`).

## Conclusion
- **No Hilbert–Pólya signal.** The SAM-3 conoid Dirac spectrum fails all three checks: spacing statistics, symmetry class and counting law. This is the expected outcome. It agrees with doc 27 and `RESULTS_zeta_identification.md`, which keep the RH link as an open gap and not a claim.
- A match would not have proved anything either.
- **What a future candidate would need:** an operator that breaks time reversal (for example a magnetic flux/twist through the conoid) and has a T log T counting law. That is a research direction, not a result, and building it in on purpose would be design, not derivation.

## Limits
- This is a finite-difference discretisation with an APS *penalty*, not a full APS projection.
- At most about 2100 levels fall in the trusted window on the grids this machine can handle (and fewer distinct levels after doublets).
- Only the 2-D conoid Dirac operator was tested. The finite spectral-triple factor has only a few eigenvalues and cannot be compared with thousands of zeros.

## Re-run
`OPENBLAS_NUM_THREADS=2 python experiments/hilbert_polya/hp_test.py` writes `results.json` in about 4 minutes. `shift_control.py` and `antiunitary_check.py` are the two extra checks. The zero table downloads automatically and is not committed.
