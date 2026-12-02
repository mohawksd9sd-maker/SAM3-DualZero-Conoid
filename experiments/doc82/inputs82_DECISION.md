# Doc 82 electroweak input decision — fixed BEFORE any M_h from this loop was computed

Written 1 Dec 2026, 18:26 CT, before running any doc 82 unification. Framework and questions: Shawn Dykes.

**Baseline scheme: (G_F, M_Z, α(0), Δα_had^(5)(M_Z), α_s(M_Z)) are the inputs, and M_W is an output.**

Values are those packaged with SMDR v1.3 (`ReferenceModel.dat`) [I]:
- G_F = 1.1663782e-5 GeV⁻²
- M_Z (PDG convention) = 91.1876 GeV
- α = 1/137.035999178
- Δα_had = 0.02783
- α_s(M_Z) = 0.1180
- mb(mb) = 4.183, mc(mc) = 1.273, M_τ = 1.77693
- light-quark and lepton masses as in the file

**Reasons**, none of which refer to M_h:
1. G_F (≈ 0.5 ppm) and M_Z (≈ 23 ppm) are measured far more precisely than M_W (≈ 165 ppm). The standard SM-parameter determination uses the three best-measured EW observables.
2. It is SMDR's native fitting scheme. So one code (SMDR calc_fit, full 2-loop plus leading 3-loop) supplies every MS-bar coupling at Q = M_t, and it inverts λ → M_h with the same inputs.
3. M_W is then a prediction (80.3498 GeV PDG convention at M_t = 172.5, M_h = 125.1). This keeps the CDF/ATLAS/CMS M_W tension out of the inputs.

**Input variations** (shown as sensitivity, NOT used to choose a result): M_W used as an input instead of G_F. This is implemented by re-solving G_F′ at each grid point so that SMDR's M_W (PDG convention) equals:
- 80.3692 (PDG 2024 average),
- 80.3559 and 80.3825 (±1σ),
- 80.384 (the old Buttazzo-v4 reference used in docs 75–80).
