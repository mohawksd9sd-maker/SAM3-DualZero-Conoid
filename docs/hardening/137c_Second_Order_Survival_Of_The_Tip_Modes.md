# Doc 137c — Does the rate-1 tip mode survive at second order?

**Originator: Shawn Dykes.** Criteria: `experiments/doc137c/criteria137c.json` (commit 6fa3b32), committed **before any code, including scratch**, per Shawn's rule after doc 137b.
Code: `experiments/doc137c/g2alg.py`, `second137c.py` → `results137c.json`, `log137c.txt` (commit 8858ecf; free, about 20 s). Tests: `tests/test_doc137c.py` (3).

## Question
- Doc 137b found that the lowest deformation of the crossing allowed by the circle symmetry and the brane swap is a rate-1 squashing mode in the 14-dimensional irrep (2,0).
- Any finite-circle solution that turns this mode on needs it to survive beyond linear order. Concretely: with φ = φ_C + tη₁ + t²η₂, is there a rate-2 η₂ such that dη₂ = 0 and d(Θ′η₂ + ½Θ″(η₁, η₁)) = 0, where Θ(φ) = *_φφ?

## Verdict: SURVIVES_SECOND_ORDER (no prediction was registered). Not significant by itself, but it keeps door one open.
- **A homogeneous rate-2 correction exists.** No logarithms are needed, so there is no second-order obstruction near the crossing.
- **Every sector the source reaches is solvable.** The quadratic source lands in four Sp(2) sectors (0,0), (2,0), (2,2) and (4,0); these account for 100% of the source.
  - In each sector the source lies in the image of the rate-2 operator, with relative residual about 1e-12 (least squares) and at most 3e-9 (left null space).
  - This includes the (2,2) sector, where rate 2 is a critical rate (the pure-gauge mode of doc 137b).
- **The test has teeth.** Random sources in the same sectors are **not** solvable (residuals 2e-4 to 5e-3), so passing is not automatic.

## Results (each checked two ways)
| Check | Result | Way 1 | Way 2 |
|---|---|---|---|
| C0 first order | η₁ is a true infinitesimal torsion-free deformation: closed to 7e-15, d(Θ′η₁) = 0 to 1.5e-11 | finite-difference Θ′ | type decomposition: the π₁ and π₇ parts vanish (3e-15), so Θ′η₁ = −*η₁ and coclosure is enough |
| C1 Hitchin map | Θ′ (after *) has eigenvalues 4/3 (×1), 1 (×7), −1 (×27); Θ″ is symmetric; Θ(φ_C) = −ψ_KL | step sizes h and h/2 agree to 3e-6 (Richardson-combined) | the textbook type structure of Θ′ |
| C2 controls | two pure-gauge first-order modes of the same irrep (rates 0.623 and 1.623): second order solvable in every sector (residuals ≤ 7e-9) | least squares | left null space |
| C3 main | solvable in (0,0), (2,0), (2,2), (4,0); random sources fail | least squares | left null space |

**Disclosures.**
- Θ(φ_C) comes out as −ψ in Karigiannis–Lotay's orientation. That is an overall orientation sign; dΘ = 0 is unaffected. The criteria file had expected +ψ.
- The first run crashed on control rates that I had typed in rounded. I changed the code to take the exact eigenvalues. The main result printed before the crash was the same.
- The second control mode has a π₇ part. That is expected for a pure-gauge mode, and C0 is required only for the main mode.
- Θ′ and Θ″ come from finite differences (error about 1e-9 after Richardson). The solvability margin is about 6 orders of magnitude (1e-9 vs 1e-3).

## What this means for door one
- The rate-1 squashing mode can be turned on at least through second order, with no logarithms.
- **The next possible obstruction is third order, at rate 3.** There, doc 137b found a genuine swap-even mode in (2,2), so a real resonance is possible. That check was not run: it needs Θ‴ and a triple-product decomposition with repeated irreps, which this code doesn't handle yet (criteria C4). It is still free; I just haven't built it.
- This is a local statement at the crossing. Whether the global ALC solution exists (global cokernel) is untouched.

## Three-zero readout (our own test)
- Nothing here selects a special cross-ratio. **No fourth point is found within this framework.**

## Translation and assumptions
**(1) Mapping, checked two ways.**
- The cone frame (dr, rθ) ↔ Karigiannis–Lotay's homogeneous forms (Lemma 4.38 conventions; doc 137b machinery).
- The Hitchin-map derivatives ↔ the G2 type decomposition (C1).

**(2) Assumptions:**
- [D] The doc 137b mode and machinery.
- [D] Torsion-free G2 ⇔ dφ = 0 = dΘ(φ).
- [A] A local formal expansion at the tip only.
- [AN] Finite-difference Θ′ and Θ″.

**(3) What depends on what:**
- "Survives second order" needs all four assumptions.
- It says nothing about third order or about the global solution.

## Open doors
1. **Third order (rate 3)**, which is resonant with the genuine (2,2) mode. Free, and the next door-one step.
2. The other allowed modes (2.18, 2.62, 3) at second order.
3. The global ALC solve (cost estimate in doc 137; ask before any paid run).
4. Queued: docs 138, 139, 140. The doc 125 fourth point stays parked, not closed.

Negatives here mean **not found within the local formal-expansion framework at the Atiyah–Witten tip**.
