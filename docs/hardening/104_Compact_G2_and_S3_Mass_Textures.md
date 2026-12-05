# Doc 104: A compact G₂ home for three S₃-related chiral points? And the masses it would give

**Question: Shawn Dykes** (follow-up to doc 103).
- Script: `experiments/doc104/compact104.py`, with output in `results_compact104.json` and `log_compact104.txt`.
- Tests: `tests/test_doc104.py` (5 tests).
- Labels: [D] derived or computed here; [R] literature; [I] measured input; [A] assumption; [U] unknown; [AN] analogy; [C] conjecture; [E] failure.

## 1. Does a known compact G₂ space contain such points? No (existence is open)

- [D] **Orbifolds can never give them.** Every element of SO(7), and so of G₂, has an eigenvalue +1. I checked 2,000 random elements: the minimum number of +1 eigenvalues was 1. So **no finite quotient has an isolated fixed point in R⁷**, and Joyce-type orbifolds can never produce codim-7 (chiral) points.
- [D] **Joyce's T⁷/Z₂³ example.** α, β and γ each fix 16 copies of T³ (codim 4, giving ADE gauge fields). Their products act freely. There is no chiral matter.
- [R] **Twisted connected sums** (Kovalev; Corti–Haskins–Nordström–Pacini) are smooth. The 2025 orbifold twisted connected sums have codim-4 singular sets.
- [R] **State of the field.** Foscolo–Haskins–Nordström give the only complete example with an isolated conical singularity. It is **non-compact** and its cone is over S³×S³, not SU(3)/T².
  - Sá Earp–Stein (2025/26) and a 2025 Cambridge thesis state that **no compact G₂ space with isolated conical singularities is known**.
  - Karigiannis's resolution theory assumes such spaces exist but does not construct one.
- **Verdict:** the configuration doc 103 needs (three S₃-related cones over SU(3)/T² in a compact G₂ space) **cannot currently be realised or ruled out** [U/E]. Everything below is conditional on it existing [A].

## 2. Masses if it existed: instanton Yukawas

- [D] **Symmetric masses.** An S₃-symmetric mass matrix (diagonal A, off-diagonal B) has eigenvalues (A−B, A−B, A+2B): **one plus a degenerate pair**.
- [D] **Fine-tuning.** M2-instanton couplings go as B/A = e^{−TΔVol}. Reproducing the observed m₂/m₃ requires:

| Sector | TΔVol needed |
|---|---|
| Leptons | 0.17 |
| Up quarks | 0.011 |
| Down quarks | 0.056 |

  - In words: the "diagonal" and "off-diagonal" 3-cycles must have equal volumes to about 1–17%.
  - The hierarchy needs the near-**democratic** limit A ≈ B, which is a tuning, not a prediction.

## 3. The democratic limit and its breaking

- [D] **Leading order looks right.** The democratic matrix J has eigenvalues (0, 0, 3): one heavy and two massless. That matches the observed "third generation heavy" pattern.
  - Quarks: if both sectors are democratic, CKM = 1 at leading order, which is a good first approximation.
- [D/E] **Leptons fail.** With democratic charged leptons and diagonal neutrinos, PMNS gives sin²θ₁₂ = 0.500, sin²θ₂₃ = 0.667 and sin²θ₁₃ = 0, against NuFIT ≈ 0.307, 0.57 and 0.022 [I]. This is **excluded**.
- [D/E] **Breaking only to the mirror Z₂** (diag(e,e,d)): the antisymmetric light state (1,−1,0)/√2 stays an exact eigenvector in every sector. So V_us = V_ub = 0 exactly, with only 2–3 mixing. **The mirror breaking alone cannot produce Cabibbo mixing.**
- [D] **Full breaking** (diag(−e, e, d), i.e. Z₂-odd plus Z₂-even):
  - The three masses of each sector are fitted exactly by three parameters (c, e, d), so **nothing is forced**.
  - CKM without a phase: |V_us| = 0.171, |V_cb| = 0.0101, |V_ub| = 0.0059.
  - Best over a sign and a phase: |V_us| = 0.258, |V_cb| = 0.0386, |V_ub| = 0.0058 (χ² = 28 with 10% theory errors).
  - PDG: 0.2243, 0.0410, 0.0038.
  - V_us lands in the right range, consistent with the known Gatto–Sartori–Tonin estimate √(m_d/m_s) = 0.224. But **all three mixings cannot be fitted together** [E].

## 4. Koide

- [D] I sampled 20,000 Z₂-symmetric √m textures. Koide's Q ranges from 0.333 to 0.994, and only 0.27% fall within 10⁻³ of 2/3.
- **So S₃ → Z₂ breaking does not predict Koide.** Koide remains one extra condition: |b|/a = 1/√2 in the Z₃-circulant form (doc 99). Data: Q = 0.666664.

## 5. Significance

**Not significant.**
- The compact G₂ space doc 103 needs is not known to exist, and orbifolds provably cannot supply it [D/R].
- Conditional on it existing:
  - S₃ symmetry gives a near-democratic texture: one heavy and two light, qualitatively right;
  - but it needs 3-cycle volumes tuned to about 1–17%;
  - mirror (Z₂) breaking alone gives no Cabibbo mixing;
  - full breaking fits the masses with as many parameters as masses;
  - the mixing fails (V_cb with V_ub, and PMNS);
  - Koide is not predicted.
- **No forced mass ratio or mixing pattern was found.**
- The geometric chain of docs 101–103 stands as a consistent picture. **The flavour sector is not determined by it.**
