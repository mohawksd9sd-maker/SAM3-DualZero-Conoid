# Doc 106 — Can the geometry derive Koide (r) and Brannen's δ = 2/9?

**Originator: Shawn Dykes.** Script `experiments/doc106/koide106.py` (outputs `results_koide106.json`, `log_koide106.txt`); tests `tests/test_doc106.py` (5).
Labels: [D] derived/computed here · [R] literature · [I] measured input · [A] assumption · [AN] analogy · [C] conjecture · [E] failure.
*Motivation only (not math):* the three-zero picture (+0 / −0 / central infinite zero) and the 0↔∞ mirror of docs 95–105.

## 0. Convention and the measured numbers [D/I]
Form: √m_k = A(1 + r cos(δ + 2πk/3)), k = 0 τ, 1 e, 2 μ. Exactly Q = 1/3 + r²/6, so **Koide ⇔ r = √2** (doc 105's "r = 1" was r√2).
PDG 2024 pole masses: **r = 1.414209 ± 0.000011** (√2 at −0.44σ), **δ = 0.2222248 ± 0.0000062** (2/9 at +0.41σ). δ is defined mod 2π/3 and up to sign, so the fundamental domain is [0, π/3].

## 1. Mechanisms for r = √2

| Candidate | Result | Status |
|---|---|---|
| Z3-circulant √M = aI + bC + b*C² | fits leptons (defect 2e-13) for any \|b\|/a; Koide ⇔ ‖singlet‖ = ‖doublet‖ (30.6847 vs 30.6846) ⇔ √m vector at 45.000° to (1,1,1) | restatement — accommodates [D] |
| Flip amplitude √M = a(I + c(U+U†)), U unitary Z3 shift | r = 2c; Q = 0.5, **0.6667**, 1.0, 0.556, 0.407 for c = 1/2, **1/√2**, 1, 1/√3, 1/3 | Koide for one of ≥5 natural normalisations — a choice [A] |
| "Two fair L/R flips": weights (¼, ½, ¼) → (−0, central zero, +0) | Q = 2/3 exactly; n = 4, 6 flips give 0.889, 1.067; equal characters give 1.0 | the nicest candidate, but n = 2 and "middle = central zero" are assumptions [AN/A] |
| "No true zero" (all √m ≥ 0 for every δ) | forces r ≤ 1 ⇒ Q ≤ ½ — **excludes** Koide; massless-junction at δ = 2/9 needs r = 1.474 (Q = 0.695) | [E] |
| SU(3)³ trinification bridge Yukawa (generic) | Q ranges 0.34–0.72 (median 0.44); 0 of 20000 within 1e-5 of 2/3 | gauge structure leaves r free [E] |

## 2. Mechanisms for δ = 2/9
Deviation from the measured δ in σ (all reduced to [0, π/3]):

| Candidate | δ | pull |
|---|---|---|
| Z3 quotient phase 2πk/3 (absorbed by relabelling k) | 0 | −3.6e4 |
| Z9 phases 2π/9, 4π/9 | 0.698 | +7.7e4 |
| doc 102 C-field π/2; half of it π/4 | 0.524; 0.785 | ≫1e4 |
| junction (electron massless) π/12 | 0.2618 | +6.4e3 |
| Riemann-sphere angles / Berry phases of (0,1,ω) triangle, hemisphere | π/4, π/3 | ≫1e4 |
| magic / tetrahedral angles and their spin-½ Berry phases | 0.955, 0.863, 0.767, 0 | ≫1e4 |
| SU(3)/T² Weyl angle π/3; Fano 2π/7; 2π/168 | 1.047, 0.898, 0.037 | ≫1e4 |
| numerology Q/3 = (2/3)(1/3), 2/N², (N−1)/N² | 0.222222 | −0.41 |

- **No-go [D/E]:** phases from finite groups, quantised fluxes or rational Chern–Simons levels are (p/q)π. The smallest q with pπ/q within 3σ of δ is **q = 311**. So no holonomy of the Z3/Z9/S3/GL(3,2) structures can give δ; 2/9 (in radians) is not an angle of that kind.
- **Look-elsewhere [D]:** 657 distinct "simple" values (p/q, pπ/q, p/(qπ), √(p/q), (p/q)², π/(pq), p/q²; p, q ≤ 12; pπ/q to q = 60) in [0, π/3], density ≈ 690 per unit near 0.22. Only 2/9 lies within 3σ. Chance that some simple value lands as close: **p ≈ 0.003 (≈ 2.9σ)** — a mild coincidence, not evidence of a mechanism.

## 3. Consequences [D]
- Koide alone from e, μ: **m_τ = 1776.969 MeV** (PDG 1776.93 ± 0.09, +0.43σ) [R: Koide 1981].
- r = √2 and δ = 2/9 with scale from m_e: m_τ = 1776.985 MeV (+0.61σ), but **m_μ = 105.65941 MeV, off by 9.8e-6 relative (~450σ of its error)**.
- With r = √2 imposed, e and μ alone fix **δ_K = 0.222222047 ± 4e-10**; δ_K − 2/9 = −1.75e-7 (448σ). **r = √2 and δ = 2/9 cannot both be exact laws** for PDG pole masses; they coexist only at the 1e-5 level set by m_τ. An m_τ error below ~0.005 MeV would discriminate Koide (1776.969) from Brannen-with-e-scale (1776.985). (Exactness for pole masses is itself an assumption [A]; radiative corrections would spoil any exact relation at some level.)
- Quarks (M_Z): up r = 1.83, δ = 0.051; down r = 1.58, δ = 0.100 — neither √2 nor 2/9 [E].
- Neutrinos (normal ordering, −√m₁): Koide gives m₁ = 0.36 meV, Σ = 0.0591 eV (doc 105) and δ_ν = 0.478. A shift δ_ν = 2/9 + π/12 = 0.484 with r = √2 predicts Δm²₂₁/Δm²₃₁ = 0.169 vs measured 0.0296 ± 0.0009 — **excluded (156σ)** [E]. Only the Koide-fixed Σ = 0.0591 eV remains, and it is indistinguishable from m₁ = 0 for foreseeable cosmology.

## 4. Forced / accommodated / failed
- **Forced:** nothing.
- **Accommodated:** r = √2 (circulant equal-norm condition, c = 1/√2, two-fair-flips split — all one chosen number); δ = 2/9 only by numerology (Q/3, 2/N²).
- **Failed:** "no true zero" (gives Q ≤ ½), trinification Yukawas, every geometric/holonomy phase (Z3, Z9, C-field, Riemann sphere, Berry, junction, Fano), the δ_ν = 2/9 + π/12 extension, and transfer to quarks.
- **New negative fact:** r = √2 and δ = 2/9 are mutually inconsistent as exact laws at e/μ precision.

## 5. Significance
**Not significant.** The bar (r = √2 and δ = 2/9 both forced with no tuned choice, surviving look-elsewhere) is not met: neither is forced, and the two are not even jointly exact. Best lead: the **"equal singlet/doublet power" (45°) condition** — look for a principle that makes the Z3-singlet (central zero) carry exactly half of the flip amplitude norm, e.g. a unitarity or maximal-mixing condition between the 0/∞ pair and the middle; then treat δ separately as a dynamical (non-quantised) quantity whose value only needs to be ≈ 2/9 at the 1e-5 level.
