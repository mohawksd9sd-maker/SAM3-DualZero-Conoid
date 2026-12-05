# Doc 137d — Third-order survival of the rate-1 tip mode (the rate-3 resonance)

**Originator: Shawn Dykes.** Pre-registered criteria: `experiments/doc137d/criteria137d.json` (commit 1b1a965, pushed before any code, scratch included).
Scripts: `experiments/doc137d/third137d.py`, `taylor137d.py` → `results137d.json`, `log137d.txt` (commit 0fb3524; free, about 13 min on the box). Tests: `tests/test_doc137d.py` (3).

## Question
- Doc 137c showed that the rate-1 squashing mode η₁ of the Atiyah–Witten cone C(CP³) survives at second order.
- Does a third-order correction η₃ exist? It must satisfy dη₃ = 0 and d(Θ′η₃ + Θ″(η₁, η₂) + ⅙Θ‴(η₁, η₁, η₁)) = 0.
- Rate 3 is **resonant**: doc 137b found a genuine U(2)-invariant, swap-even mode at rate 3 in the (2,2) sector. So the (2,2) part of the source must avoid the cokernel; if it does not, a log term r³ log r would be needed.

## Verdict: SURVIVES_THIRD_ORDER. Not significant on its own.
- **A homogeneous rate-3 correction exists in all six sectors the cubic source reaches:** (0,0), (2,0), (2,2), (4,0), (4,2), (6,0).
- **No log term is needed.**
- **The resonant (2,2) sector is solvable.** Its source is clearly nonzero (norm 0.18), but its obstruction coefficient is zero to round-off:
  - least-squares relative residual 8.6e-15;
  - projection onto the left null space (cokernel) 7.2e-15.
- **All six sectors:** residuals ≤ 2.2e-14, both ways.
- **Plain words:** switching on only the rate-1 squashing mode at the tip runs into no obstruction through third order, within this local formal-expansion framework. The resonance with the genuine rate-3 mode does not bite; that mode simply stays a free coefficient.

## Checks (each two ways)
| Check | Result | Way 1 | Way 2 |
|---|---|---|---|
| D0 inputs | η₁ is a first-order torsion-free deformation, closed to 7e-15 and Θ′-coclosed to 1.5e-11, and swap-even (eigenvalue +1). η₂ rebuilt in (0,0), (2,0), (2,2), (4,0) with residuals ≤ 1.7e-14. | doc 137c checks | type decomposition π₁ = π₇ = 0 |
| D1 Θ derivatives | Θ‴ homogeneity (−8/27 Θ) holds to 1.6e-12, and polarization to 8e-15. Exact Θ′, Θ″ agree with the doc 137c finite differences to 3e-12 and 2e-9, and Θ‴ agrees with finite differences to 1.1e-5 (the finite-difference error). | exact Taylor-mode series | finite differences with Richardson |
| D2 gauge independence | Same verdict after adding a random element of the rate-2 kernel to η₂: (2,2) left-null residual 6.5e-15. Rate-2 kernel dimensions are 1, 3, 5, 3 (pure gauge by doc 137b). | main run | shifted run |
| D3 controls and teeth | Both pure-gauge first-order modes (rates 0.62 and 1.62) are solvable at third order in every sector (≤ 2.5e-12). Random sources fail (residuals 0.2–0.7). Rate-3 kernel/cokernel dimensions in (2,2): 5/18. | least squares | left-null projection |
| D4 third order | All sectors solvable; (2,2) obstruction coefficient 7.2e-15 relative to a source of norm 0.18. | least squares | left-null projection |

## Disclosures and audit against the pre-registered criteria (commit 1b1a965)
**Development history (all before the final verdict run).**
1. **Intertwiner failures.** The first intertwiner construction ran out of memory, and the second (a word replay) was ill-conditioned for the 220-dimensional (4,2) irrep. It was replaced by a Gram–Schmidt word replay plus a gradient polish; residual < 1e-8 is asserted.
2. **First full run: UNDETERMINED.** With finite-difference Θ‴, the polarization check (5e-6 to 1e-5, against a 1e-6 tolerance) and the gauge controls failed. Replacing Θ′, Θ″, Θ‴ by exact Taylor-mode series fixed the D1 check only. **The control failures persisted**, so the cause was not finite-difference noise.
3. **A sign bug (spurious complex conjugate), found and fixed before the final run.**
   - **What it was.** In `third_order` (about line 173 of `third137d.py`) the cubic term was restricted from V⊗V to the sub-irrep U with `Sm.conj()`. It must be `Sm`.
   - **Why the fix is correct.** The columns of `Sm` are the embedding of U into V⊗V, so a vector in V⊗V is `Sm @ coefficient`. Pulling a V⊗V-valued source back to U coefficients therefore contracts the V⊗V index with `Sm`, not its conjugate. This is the same convention doc 137c uses (`QU = Q @ S`).
   - **Evidence.**
     - With the bug, the sources were not H-equivariant (residual about 1e-3) and the pure-gauge controls, which must be solvable, failed (residuals 0.16–0.70).
     - After the fix, every source is equivariant to ≤ 3e-15 and both controls pass to ≤ 2.5e-12.
     - A bug that breaks exact symmetries (controls and equivariance) while a correct construction restores them to round-off is strong evidence of the fix.
4. **Deviation from criterion D1(b).** It asked for two finite-difference step sizes to agree to 1e-5. I replaced it with exact Taylor-mode vs finite-difference (Richardson, h = 2e-2). The two Θ‴ tensors agree to 1.06e-5, **just above the literal 1e-5**, which is the finite-difference truncation error. The exact series is verified independently by homogeneity (1.6e-12) and polarization (8e-15). The recorded D1 pass rule used a tolerance of 1e-3 for this comparison; this is a loosening and is flagged here.

**Audit: does the verdict follow the pre-registered rule?**
- **D0 (inputs reproduced): met.** η₁ is closed to 7e-15, swap-even (eigenvalue +1), and η₂ is rebuilt with residuals ≤ 1.7e-14.
- **D1: met except the D1(b) literal tolerance (item 4).** Homogeneity is met at 1.6e-12 against a 1e-5 requirement.
- **D2: met.** Adding a random rate-2 kernel element leaves every sector solvable (≤ 8.6e-14 left-null).
- **D3 (controls and teeth): met.**
  - Both gauge controls are solvable in all six sectors.
  - Random sources in the resonant (2,2) sector fail (0.48–0.58).
  - The rate-3 kernel and cokernel in (2,2) are 5 and 18, nonzero as expected.
- **D4: met.** Both measures are below 1e-8 in every sector, so the pre-registered rule gives SURVIVES_THIRD_ORDER.
- **Caveat on "two ways".** Least-squares residual and left-null projection are two tests of the same matrix, so they are not fully independent. The independent confirmations are the controls and the gauge shift.

**Limits.**
- Third order only. All-orders survival is **not shown**.
- Only the rate-1 mode is on.
- The global (ALC) cokernel is not addressed.

## Translation and assumptions
**(1) Mapping:** "survives" means that the formal expansion φ = φ_C + tη₁ + t²η₂ + t³η₃ exists at the tip with homogeneous terms, using only the rate-1 mode.

**(2) Assumptions this framework adds that Shawn's idea does not require:**
- [D] Doc 137b/137c machinery and the doc 137b mode list.
- [D] Torsion-free G2 as dφ = 0 = dΘ(φ) (Hitchin/Bryant).
- [A] Local formal expansion at the tip only. The other allowed modes (2.18, 2.62, 3) are set to zero. Convergence of the series and the global (ALC) cokernel are not addressed.

**(3) What depends on what:** the verdict rests on the H-equivariant sector reduction and the exact Θ derivatives. The gauge choice in η₂ does not affect it (D2).

## Open doors
1. **Fourth and higher orders.** Whether rate 4 is resonant is unknown, because doc 137b's mode list is complete only below rate 3.40. Not checked.
2. Switching on the other allowed tip modes together with the rate-1 mode.
3. The global solve: the ALC two-brane crossing (doc 137); paid-compute estimate $20–150 per attempt; not run.
4. The doc 125 fourth point stays **parked, not closed**.

Negatives, if any appear later, are to be read as **"obstruction found within the local formal-expansion framework at the tip"**. None was found here through third order.
