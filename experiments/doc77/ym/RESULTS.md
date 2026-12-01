# SU(2) Yang–Mills mass-gap check (Dual-Zero vs Wilson)

**Date:** 1 December 2026 (America/Chicago)
**Idea:** Shawn Dykes — Dual-Zero's "no absolute zero" might force a nonzero gap that survives the continuum limit.
**Computations:** Grok Bot.
**Status:** finished analysis of the planned SU(2) runs. **No further lattice jobs.** This is not a Clay-millennium proof, in either direction.

## What was tested

Pure-gauge SU(2) (a cheaper stand-in for SU(3)), two ways:

1. **Euclidean lattice**, Wilson action vs a Dual-Zero plaquette deformation. The deformation is
   \(S_p=\beta(1-\mathrm{tr}_F U_p/2)-\beta\,c_A(\mathrm{tr}_A U_p/3-1)\),
   with \(c_A=\varepsilon(3)/\varepsilon(2)=-4/27\approx-0.148\) **[C]** (a chosen way to put the Dual-Zero weights on the fundamental and adjoint plaquettes; see `su2lat.py`). Three spacings each, volumes \(10^3\times12\), \(12^3\times16\), \(16^4\). Targets: 2000, 2000 and 1500 measurements after 300 thermalisation sweeps. All six ensembles reached their targets (`done=True`).
2. **Kogut–Susskind Hamiltonian on one plaquette**, Dual-Zero weights added to the Casimir ladder, vs a hand-made spectral floor. Tracked as \(g^2\to0\) (the asymptotic-freedom / continuum direction). The single plaquette has no continuum limit of its own.

Masses: GEVP effective masses of the smeared \(A_1^{++}\) (\(0^{++}\)) and \(E^{++}\) (\(2^{++}\)) operators, at \(t=1\to2\). String tension: Cornell fit to \(V(R)\) at \(T=2\to3\) (T0=2, the primary choice). Jackknife errors, 20 bins. Code: `analyze.py`. Raw measurements stay in `runs/*.npz` (not uploaded; they are binary).

Published comparison, looked up, not invented: Lucini and Teper, JHEP 06 (2001) 050 (arXiv:hep-lat/0103027), Table 5, continuum SU(2):
**\(m_{0^{++}}/\sqrt{\sigma}=3.844(61)\), \(m_{2^{++}}/\sqrt{\sigma}=5.59(15)\)**.

## Lattice ratios (T0=2, \(t=1\to2\))

| run | β | c_A | N | a√σ | L√σ | \(m_{0}/\sqrt{\sigma}\) | \(m_{2}/\sqrt{\sigma}\) |
|---|---|---|---|---|---|---|---|
| W1 | 2.30 | 0 | 2000 | 0.3777(76) | 3.78 | 3.29(31) | 4.05(69) |
| W2 | 2.40 | 0 | 2000 | 0.2699(24) | 3.24 | 3.29(15) | 5.32(32) |
| W3 | 2.50 | 0 | 1500 | 0.2048(12) | 3.28 | 3.68(17) | 6.09(51) |
| D1 | 2.42 | −0.148 | 2000 | 0.3519(62) | 3.52 | 3.76(28) | 4.71(64) |
| D2 | 2.55 | −0.148 | 2000 | 0.2458(24) | 2.95 | 3.86(21) | 5.68(35) |
| D3 | 2.65 | −0.148 | 1500 | 0.1972(14) | 3.16 | 4.40(28) | 5.67(42) |

T0=3 (later potential; a systematic): Wilson \(m_0/\sqrt{\sigma}=4.25(63),\ 3.38(16),\ 3.82(17)\); Dual-Zero \(3.54(31),\ 4.03(20),\ 4.48(28)\). At the finest spacing, Wilson 3.82(17) is consistent with Lucini–Teper 3.844(61); Dual-Zero 4.48(28) is still high.

## Hamiltonian (one plaquette)

Relative change of the gap when Dual-Zero weights are added to the Casimir, \((E_\text{ladder}-E_0)/E_0\):

| \(g^2\) | 4 | 1 | 0.5 | 0.1 | 0.01 |
|---|---|---|---|---|---|
| rel. ladder | +1.521 | +0.245 | −0.027 | −3.1×10⁻⁴ | −5.6×10⁻⁷ |

The correction is O(1) at strong coupling and shrinks to zero as \(g^2\to0\). A hand-made floor \(+\varepsilon_0/a\) **[C]** would stay finite in lattice units and diverge in physical units as \(a\to0\); that is a control, not a derived Dual-Zero rule.

## Verdict

**No Dual-Zero-only gap is shown to survive the continuum limit.** That is the expected result.

- Both actions have a mass gap at every finite spacing. That is the ordinary confined SU(2) glueball gap, not a Dual-Zero derivation, and it is not a Clay proof.
- A cutoff-scale spectral floor would make \(m/\sqrt{\sigma}\) grow like \(1/(a\sqrt{\sigma})\) as \(a\to0\). The data do not show that.
- Dual-Zero \(m_0/\sqrt{\sigma}\) sits about 0.5–0.7 above Wilson at similar \(a\sqrt{\sigma}\). At the finest spacing the difference is \(4.40(28)-3.68(17)=0.72(33)\), about 2.2σ. That is not a detection: the masses are early-time effective masses (\(am_0\sim0.75\)–1.3, so excited states remain), D2 is a slightly small volume (\(L\sqrt{\sigma}=2.95\)), there are only three spacings, and a three-point continuum fit would not be stable. The \(2^{++}\) ratios at the two finer spacings agree with Lucini–Teper 5.59(15) for both actions, within their larger errors.
- The Hamiltonian test is clearer, in the direction \(g^2\to0\): the derived-weight (ladder) correction vanishes.

**The YM line stops here.** No further lattice jobs.

*Credit: the mass-gap idea is Shawn Dykes (S-h-a-w-n). Dual-Zero is used only as a regulator deformation. Shawn's faith layer is not used in these numbers.*
