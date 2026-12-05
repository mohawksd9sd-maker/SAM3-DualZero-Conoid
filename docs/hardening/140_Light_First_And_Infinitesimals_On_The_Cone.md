# Doc 140 — Door four: Shawn's light-first picture and an "infinitely small numbers" reading, tested on the new cone results

**Originator: Shawn Dykes** (light first; the three zeros +0, −0 and the central 0∼∞; zero meets infinity). Pre-registered criteria: `experiments/doc140/criteria140.json` (commit be5fa72, pushed before any doc-140 code, scratch included).
Code: `experiments/doc140/light140.py`, `run140A.py` (parts A and B2), `hyper140.py` (parts C and B1), `followup140.py` (one disclosed follow-up), `make140.py` → `results140.json`, `log140.txt`. Free, local (about 7 minutes). Tests: `tests/test_doc140.py` (6).
Inputs: docs 96, 105, 136–137e; the doc 137e level-4 data (η₁–η₄, level-4 source, Hom_H bases, exact Θ derivatives), copied read-only. Doc 140 is the slot the status page queued for "a metric or the doc 96 twistor norm on the three zeros".

## Why this doc
Docs 96 and 105 (4 December) tested light-first on its own: the three zeros fit twistor space exactly, but no number was forced. Since then, docs 136–137e found that the two-brane crossing **is** the Atiyah–Witten G2 cone on CP³, and CP³ is the twistor space of S⁴. So light-first geometry now sits inside the actual cone. This doc tests whether that connection does any work.

## Verdicts in plain words
| Question | Verdict | Plain words |
|---|---|---|
| (a) Does the light-first (twistor) structure single out the rate-1 squashing mode? | **NOT_FOUND_WITHIN_FRAMEWORK** | The three zeros really do sit on the cone, exactly (A1). But the rate-1 mode is only 2/7 "squash the light-ray spheres against the base". Most of it tilts the spheres (10/21) or reshapes the base (5/21). The rate-4 mode squashes more (0.336). So light-first does not pick out the rate-1 mode. |
| (a′) Does the mode tell the three zeros apart? | **Yes, but forced by the circle symmetry, not by light-first** | The mode's strength is +2 on the spheres over the branes, −3 on the spheres lying inside the junction, and zero in between, at s² = 3/5. Any mode with this symmetry would have exactly this pattern, so it says nothing extra about light. |
| (b) Does the twistor norm fix a number that is free elsewhere? | **NOT_FOUND_WITHIN_FRAMEWORK** | Size of the rate-1 coefficient: it can't be fixed, because zooming the cone keeps everything light-first and just rescales it. Sign: the two signs really are different shapes (no symmetry swaps them), but nothing light-first picks one. Fourth point: no match. |
| (c) Hyperreal / infinitesimal reading | **CLEAN_RESTATEMENT** (predicts nothing new) | "Zero meets infinity" has an exact meaning at the resonance: the infinitely large piece is purely the free part, and the finite leftover gives exactly the forced log coefficient (three ways, agreement to 1e-15). Standard math already gives the same number, and a theorem (transfer) says it always will. |

**Not significant.** Nothing here is called a discovery. Door four is **parked, not closed**.

## A1. The three zeros on the cone, exactly [D, checked two ways]
Take Σ(Z) = Z†(−i·GEN)Z/|Z|², where GEN is the Atiyah–Witten circle of docs 136/137b. This is a twistor norm of signature (2,2). **[A-Sigma]** Identifying doc 96's twistor norm with this form is an assumption: doc 96 used the Lorentzian twistor space of flat spacetime, and here it is the Riemannian twistor space of S⁴.
- Σ is unchanged by the U(2) symmetry. Both the brane swap w and the twistor real structure j (which sends each light-ray sphere to its antipode) flip its sign. So +0 ↔ −0 is exactly the brane swap.
- **The two brane links are exactly Σ = +1 and Σ = −1.** They are not twistor fibers. They are horizontal, and both lie over the same great 2-sphere S²_b ⊂ S⁴. On every fiber over S²_b the two branes sit at **antipodal poles**, and PN = {Σ = 0} cuts that fiber in its **equator**. That is doc 96's +0 / 0∼∞ / −0 picture, realized literally on the light-ray spheres of the crossing.
- On the fiber over a general point x ∈ S⁴, Σ runs over [−s, s] with **s(x) = |x∥|**, the length of x's part along the 3 directions the circle fixes. Fibers over the circle s = 0 lie **entirely inside PN**. This parallels doc 96, where real spacetime points are spheres lying entirely in PN.
- Way 1 is algebraic (eigenspaces, plus a closed-form trace identity for s). Way 2 samples 300 random points and fibers. All errors are ≤ 2e-14.

## A2. Is the rate-1 mode "squash the light-ray spheres against the base"? [D, two ways]
For each mode η, the metric change is δg = 2h with η = i_φ(h). We split h into blocks: radial, fiber (V), base (H) and mixed, then average over CP³. Q is the "fiber-vs-base squash" share (the trace blocks).

| Mode | Q way 1 (exact, Schur) | Q way 2 (Monte Carlo, 400) | VV-trace | VH (tilt) | HH-trace | HH traceless (base reshaping) |
|---|---|---|---|---|---|---|
| **rate 1 (η₁)** | **0.285714 = 2/7** | 0.304 ± 0.013 | 4/21 | **10/21** | 2/21 | 5/21 |
| rate 2.17891 | 0.0316 | 0.033 ± 0.003 | 0.021 | 0.453 | 0.011 | 0.440 |
| rate 4 (the log-term partner) | **0.336** | 0.321 ± 0.015 | 0.224 | 0.512 | 0.112 | 0.152 |
| gauge control 0.6235 | 0.151 | 0.156 ± 0.008 | | | | |
| gauge control 1.6235 | 0 | 0 | | | | |
| random 14-modes (200, baseline) | mean 0.22 ± 0.13 (range 0.005–0.61) | | | | | |

- **Positive control:** a pure Sp(2)-invariant fiber/base/radial squash gives Q = 1 and recovers its three amplitudes to 3e-12.
- **The two ways for h agree:** linear inversion against the derivative of Bryant's metric formula, ≤ 2.1e-10.
- **Profile of η₁ (exact):**
  - The fiber-squash amplitude is c·F with F = 5s² − 3, the U(2)-invariant degree-2 harmonic on S⁴. The fit residual is 4.8e-15.
  - It is constant along each fiber (2e-12).
  - The base amplitude is exactly −½ of it (6e-16), so the trace part is a volume-preserving squash.
  - There is no radial part.
- **Symmetry forcing:** the U(2)-invariant functions in the 14 form a 1-dimensional space. So this profile is forced by the circle symmetry alone (pre-registered rule).
- **Gauge (disclosed, not in the registered rule):** Q depends on the coordinate gauge. Adding rate-1 coordinate changes L_Xφ_C moves Q over [0, 0.634]. It never reaches the 0.9 threshold, so the negative does not depend on the gauge. The registered value uses the harmonic gauge of docs 137b–137e.
- **Decision (pre-registered):**
  - SINGLES_OUT needed Q ≥ 0.9 and a lead of at least 0.2. Neither holds.
  - PARTIAL needed η₁ to have the largest Q, and the rate-4 mode is larger.
  - So the result is NOT_FOUND_WITHIN_FRAMEWORK. η₁'s Q also sits inside the random baseline.

## B. Does the twistor norm fix a free number?
- **B1, size of t: not fixable [D, two ways].**
  - Way 1: zooming the cone (r → cr, φ → c⁻³ dil*φ) keeps φ_C and all of Σ (Σ lives on the link), and maps t → c·t. The level-4 log term only shifts the free rate-4 coefficient: A → A + log(c)·B.
  - Way 2: with the doc 137e resonant-sector matrices, M(4)B = 0 to 1e-14, and A + log(c)·B still solves the level-4 system for c = 0.1, 0.5, 2, 10 (residuals ≤ 1.6e-14).
  - So any condition built from Σ and the cone alone cannot set the size. A real scale, such as the finite circle (E1 proper), is needed.
- **B2, sign of t: meaningful, not fixed [D, two ways].**
  - Complex conjugation fixes the base point and keeps Σ. It maps φ_C → −φ_C and η₁ → −η₁ (sampled at 40 points, 3e-14), so t → +t.
  - w acts as +1 on the invariant vector, and U(2) acts trivially. Hence j = w∘conj also gives t → +t.
  - So no symmetry in the searched set swaps the two signs: t > 0 and t < 0 are different shapes.
  - For t > 0 (real form chosen so that the fiber amplitude is positive on the brane locus): the light-ray spheres over the branes grow, the base shrinks there, and the spheres inside the junction shrink.
  - **Σ gives no equation that picks a sign.** A principle like "junction spheres must not shrink" would pick one, but that is an extra assumption, reported here and not adopted.
- **B3, fourth point: no match.**
  - The one dimensionless number this structure produces is the zero set of the profile, s₀ = √(3/5) = 0.774597.
  - The cross-ratios of (Σ = +1, −1, 0, s₀) are 7.873, 0.873, −6.873, 0.127, 1.145, −0.145. None equals the doc 125/127 candidates (−1, ½, 2, e^{±iπ/3}).
  - The doc 125 ratio itself involves the circle size, which the cone does not contain. The doc 125 fourth point stays parked, not closed.

## C. The hyperreal (infinitely small numbers) reading
- **C1, resonance as an infinitesimal detuning.** Put the rate at 4 + ε with ε infinitely small.
  - The detuned solution is x_ε = x₋₁/ε + x₀ + …, so the infinitely large piece x₋₁/ε is a pure kernel element: the free coefficient. Then r^{4+ε}x_ε = r⁴(x₋₁/ε + x₀ + log r·x₋₁ + …). The infinite part is absorbed into the free A, and **B = x₋₁**.
  - The forced genuine log coefficient (convention: the genuine kernel direction κ is unit, with its largest component real) is **β = 0.0357406660 − 0.0473674351 i, |β| = 0.0593**. It was computed three ways:
    - way 1: doc 137e log system, residual 1.1e-14;
    - way 2: residue (Lyapunov–Schmidt) formula, agreement 1.3e-15;
    - an exact calculation in the field of Laurent series in a genuine infinitesimal ε: 9.9e-16. Its ε⁻¹ and ε⁰ equations *are* the doc 137e log equations.
  - Real detuned solves (ε = 1e-2 … 1e-5), extrapolated, also agree (4.8e-10).
  - **Disclosure (pre-registered contingency):** the detuned system is not exactly solvable. Its residual is about 0.33·ε, and the Laurent ε¹ equation fails (residual 0.26). So way 2 is the residue formula, as the criteria require. A consequence: the infinitesimal reading carries no information that could fix the free A.
  - The value of β depends on how η₁ and κ are normalized. Only "β ≠ 0" is convention-free, and doc 137e already found that.
- **C2, the tip as an infinitesimal radius δ.** At δ infinitesimal, the rate-4 piece points along −B whatever the free A is (error 2e-11 at log δ = −1e8): the forced log piece beats the free piece at the tip. This is the standard fact that r⁴ log r dominates r⁴.
- **C3, why it can't predict more.** Nonstandard analysis is a conservative extension of ordinary analysis (the transfer principle; Nelson's IST over ZFC). Any statement about ordinary numbers proved with infinitesimals can also be proved without them. The pre-registered expectation was RESTATEMENT, and that is the outcome.

## Disclosures and audit against the criteria (commit be5fa72)
- **Two ways, literal check, part A.**
  - In the registered 400-sample Monte Carlo, one block of one comparison mode (HH traceless, rate 2.17891) sat at −3.17 standard errors, just outside the 3-SE band. Every Q value and every rate-1 block passed.
  - A disclosed follow-up with an independent seed and 3000 samples (`followup140.py`) puts every block of that mode within 1.32 standard errors (HH traceless: +0.02). It is reported in `results140.json` under `followup_mc` and in the log line "A2 two ways".
  - The decision does not depend on that block.
- **One crash, fixed before results.** The first part-A run crashed on the pure-gauge control modes, because "genuine direction" is empty for a pure-gauge mode. The code now uses the solution itself for those modes. The whole part A was rerun. The earlier run's numbers for the genuine modes were identical.
- **Part C restructured once.** The first version also compared "finite parts" under two detuning prescriptions. Once the ε¹ order proved inconsistent, that comparison had no meaning and was replaced by the two-order/three-order report. No registered quantity changed.
- **B2's symmetry search covers only** U(2), w, complex conjugation, j, and their products, as registered. Other symmetries were not searched.
- **Not blind on one point.** Before registration I derived on paper the structure tested in A1 (branes at Σ = ±1, fiber spread s = |x∥|). The criteria list these as claims to check, and both ways confirmed them.

## Translation and assumptions
**(1) Mapping, checked two ways.**
- Doc 96's three zeros ↔ the regions Σ > 0, Σ < 0 and Σ = 0 of CP³ (A1).
- Doc 96's light-ray spheres ↔ the twistor fibers of CP³ → S⁴.
- "Zero meets infinity" ↔ the ε and 1/ε parts of the detuned resonance (C1).

**(2) Extra assumptions each question adds:**
- A: [A-Sigma]; Riemannian in place of Lorentzian twistor space; "squash" measured by the trace blocks; harmonic gauge.
- B: [A-Sigma]; local cone framework only; only the listed symmetries.
- C: Robinson hyperreals or IST; consistent detuning of source and operator.

**(3) What depends on what:**
- A1 needs only [A-Sigma] for its *interpretation*. The geometry itself is exact.
- A2 and B use doc 137b–137e machinery and modes.
- C uses the doc 137e level-4 data.

## Limits
- Everything is local at the tip of the cone: the same framework as docs 137b–137e.
- Q depends on the gauge (range above).
- B searched a finite set of symmetries.
- C cannot, as a matter of logic, add predictions about ordinary numbers.

## Open doors (nothing closed)
1. Door four stays **parked, not closed**. It would reopen if a light-first principle that adds a real scale or a sign rule (for example, tied to the finite circle in E1 proper) were stated and tested.
2. The sign of t is geometrically meaningful. A global (ALC) solution might prefer one sign. That would be tested by the global solve (paid, only with approval).
3. The rate-4 mode, the partner of the log term, has the largest squash share found here (0.336). It is noted, not interpreted.
4. Docs 137f (level 5), 139 (a smooth resolved G2) and 144 (the fourth point) are separate. The doc 125 fourth point stays **parked, not closed**.

Negatives here mean **not found within the tested framework** (local cone expansion plus the Σ = −i·GEN twistor norm plus the listed symmetries), not "impossible".
