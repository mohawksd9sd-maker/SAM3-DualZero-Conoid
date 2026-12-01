# 78. Can Dual-Zero alone give Sen's black-hole log coefficient? (No.)

**Date:** 1 December 2026 (America/Chicago)
**Question and framework:** Shawn Dykes.
**Status:** a negative result, stated plainly.
**Code:** `experiments/doc77/bh_log/bh_log_dz.py`, with results in `results_bh_log.json`. Run time is about 1 s.
**Ground rule:** nothing is taken from Chandrasekaran's null-cone paper (arXiv:2611.34924). The 26 Nov null-cone test showed the earlier agreement was inherited from it. The only inputs here are:
- Dual-Zero: ε(n) = ω₀(−1)ⁿ n⁻ⁿ, ω₀ = 0.927, and Reg2;
- standard heat-kernel facts;
- Sen's published formula, as the *target*.

## The target

A. Sen, JHEP 04 (2013) 156 (arXiv:1205.0971), eq. (1.2), for D = 4:

C_local = (2n_S − 26n_V + 7n_F − 233/2 n_{3/2} + 424)/90.

The ensemble terms are −N_C and −N_R (eqs. 1.1, 1.4, 1.5). For pure gravity, per ln A:
- S_mixed = **106/45**
- S_mc = **167/90**
- S_singlet = **77/90**

The inputs are therefore:
- **the light field content** (n_S, n_V, n_F, n_{3/2}, and the graviton's own 424);
- **the conserved charges and rotations** (N_C, N_R).

## What was tried

**1. Dual-Zero as the regulator (the only place it naturally acts).**

For any regulated one-loop determinant, −½ ln det_g = −½ ∫dt/t Tr e^{−tD} g(tΛ²). The ln Λ coefficient is **ζ_D(0)·[g(∞) − g(0)]**. That is a standard result, and it holds for every smooth UV regulator. Checked numerically on the exact S⁴ scalar spectrum, where ζ(0) = 29/90:

| regulator | scale-free coefficient / (29/90) |
|---|---|
| e^{−x} | 0.9999996 |
| e^{−x} + Dual-Zero Reg2 pairing | 0.9999995 |
| e^{−x²} | 1.0000007 |
| e^{−x²} + Reg2 | 1.0000009 |
| (1+x)⁻⁶ | 0.99995 |
| (1+x)⁻⁶ + Reg2 | 0.99994 |
| e^{−x} with the IR end shifted, F(0) = 1 + \|ε(2)\| ("no absolute zero" at the IR end) | **1.23175** = 1 + \|ε(2)\| |

**Result [D]:**
- As a UV regulator, Dual-Zero leaves the log coefficient exactly where the field content puts it.
- The only lever it has is the IR normalisation. Moving that rescales *every* one-loop log, including all coupling running, by the same factor, which the measured running excludes.
- Even if allowed, it would turn 106/45 into 2.90, not Sen's value.

So the regulator route cannot *produce* Sen's number. It can only preserve it. This is the earlier "consistent, not predictive" verdict, now with the reason spelled out.

**2. Dual-Zero acting on zero modes ("nothing is exactly zero").**

The ensemble terms −N_C and −N_R come from the exact symmetries: time translation and rotations, and the Laplace transforms between ensembles.

Lifting the corresponding zero modes to ±ε would have two effects:
- it replaces Sen's symmetry-fixed zero-mode measure with a regulator-dependent number;
- it breaks the isometries the zero modes represent.

That would move the coefficient by an integer multiple of the zero-mode count *away* from Sen. It would not derive Sen's value. This route was not pursued numerically, because it is inconsistent with the symmetries Sen's result relies on (qualitative [D]).

**3. Numerology control.**

Every rational p/q · c (with p, q ≤ 12) was checked, for c among 9 Dual-Zero constants: ω₀, |ε(2)|, |ε(3)|, Σε, Σ|ε|, ε₂/ε₁, Σε/n, −ln ω₀, and Σε². The targets were 212/45, 106/45, 167/90 and 77/90, at a tolerance of 0.2 %.
- **There were 3 hits.** One is 2ω₀ = 1.8540 versus 167/90 = 1.8556, which differ by 0.08 %.
- **9 random constants in (0, 1) give 1.9 hits on average**, with P(≥ 3) = 0.30.

The hits are at chance level and carry no evidence. The legacy script's typed-in factor 1.85 (`code/visualization/black_hole_spectral_triple.py`) is close to the same numbers by coincidence only.

## Verdict

**It does not succeed.** Sen's log coefficient is fixed by two things:
- the low-energy massless field content (through the regulator-independent ζ(0)/trace anomaly);
- the black hole's exact symmetries.

Neither is a Dual-Zero output. No regulator, Dual-Zero or any other, can derive it, because the coefficient is regulator-independent by construction.

Within SAM-3, the most one can say is:
- if the spectral action fixes the light content (graviton + photon, plus massless neutrinos if any), then Sen's formula gives 199/90 ln A (or 803/360 ln A with one massless Weyl neutrino);
- that is SAM-3's content fed into Sen's formula, not a Dual-Zero derivation.

*Credit: Shawn Dykes (originator). Computations: Grok Bot. Shawn's faith layer is not used in, and not affected by, this mathematical result.*
