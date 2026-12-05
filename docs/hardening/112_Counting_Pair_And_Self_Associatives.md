# Doc 112: Counting "pair" versus "self" associatives for the three flag cones

**Originator:** Shawn Dykes, who approved doc 111's best next lead ("Run it").

- **Script:** `experiments/doc112/count112.py`. It writes `results_count112.json` and `log_count112.txt`.
- **Tests:** `tests/test_doc112.py` (6 tests).
- **Labels:** [D] derived/computed here · [R] literature, verified this run · [I] measured input · [A] assumption · [AN] analogy · [C] conjecture/heuristic · [E] failure · [U] unknown.

**Question.** Doc 111 set the target. With relative phase π and equal volumes, Koide's b/a = −6 needs a count of n_pair/n_self = 4. Here n_pair counts cycles joining two cone points and n_self counts cycles returning to one. Does any computable, S₃-symmetric model *force* that count?

**Answer.** No.
- The local model has no compact associatives at all.
- Every topological count we can actually compute gives a ratio of 1, which means Q = 1/3 (all masses equal).
- A ratio of 4 appears only in a toy model built on three choices that nothing forces.
- Even then, the volumes and the phase still have to be chosen.
- **The Koide thread is parked.**

## 0. Dictionary [D]

- Write B = a e₁² + b e₂ = a p₂ + (2a+b) e₂. The self coefficient is a and the pair coefficient is 2a+b, so r = pair/self = 2 + b/a.
- The vacuum condition B = 0 gives e₂/e₁² = −a/b, so **Q = 1 + 2/(r−2)**.
- With relative phase π, r = −k, where k = (n_pair/n_self)·e^{−(V_pair−V_self)}. Then **Q = k/(k+2)**:
  - k = 4 gives b/a = −6 and Q = 2/3;
  - k = 1 gives Q = 1/3;
  - a physical vacuum needs k ≥ 1.
- With phase 0, Q falls outside [1/3, 1], so there is no positive-mass vacuum. **The π is required**, as doc 111 found.

## 1. Local Bryant–Salamon model on Λ²₋(CP²)

- **Asymptotics [D].** The base coefficient is (1+t²)^{1/2} = t(1 + 8/ρ⁴), with ρ² = 4t. So the metric approaches the cone at rate −4, as in Karigiannis (arXiv:0807.3346) [R].
- **No compact associatives [D].** X retracts onto CP², so H³(X) = 0 and φ is exact. For any compact associative N, vol N = ∫_N φ = 0 by Stokes.
  - So **there are no compact associatives**: n_pair = n_self = 0, and the ratio is 0/0 [E].
  - The local model cannot hold the instantons. They are global objects.
- **Fibres are associative [D].** Karigiannis–Min-Oo (math/0412312, §4) [R] write φ = v³ vol_V + u²v dθ, and the fibre metric is v² g_V. So φ restricted to a fibre is its volume form, and every R³ fibre is associative.
  - Each fibre's sphere at infinity is a twistor fibre, so it is asymptotic to one of doc 111's associative cones.
  - **Resolution i caps family i**, whose parameter space is the base CP². The other two families are not capped.
- **No finite count of non-compact associatives either [R→E].** Karigiannis–Min-Oo also show:
  - line subbundles over *any* minimal surface in CP² are associative, giving infinitely many families;
  - the zero section is coassociative and rigid.

## 2. The Atiyah–Witten 0/1/∞ sphere (doc 103/110 junction picture) [D]

- The mapping class group of S² minus 3 points is finite (S₃).
- The essential simple arcs are:
  - **1 per pair** of punctures;
  - **1 per puncture**: a loop from p back to p must separate the other two punctures.
- So the ratio is 1, giving b/a = −3 and Q = 1/3: all masses equal [E].

## 3. "Ends" model: S₃-equivariant bonding of cone ends

**Setup.**
- Each cone point carries labelled ends of associative cones.
- An end either *caps*, making a self cycle through that point only, or *bonds* to an end at another point, making a pair cycle (an S³ through two points).
- The global S₃ permutes the points. The stabiliser (bc) of point a acts on a's labels, and the rules are enumerated orbit by orbit.

**Results [D]:**

| labelling of ends at a point | equivariant rules | ratios possible | maximal bonding | Q |
|---|---|---|---|---|
| one per family (k = 3) | 3 | 0, 1 | 1 self, 1 pair → **1** | 1/3 |
| χ(S²) = 2 per family (k = 6) | 9 | 0, ¼, 1 | 2, 2 → **1** | 1/3 |
| χ(CP²) = 3 per family, Weyl-labelled (k = 9) | 81 | 0, 1/7, 2/5, 1, 4 | 1, 4 → **4** | **2/3** |

**Pattern inside the toy [D].** Take N points, N families and N Weyl-labelled survivors per family.
- Only the doubly-own label (a,a) is fixed, so n_self = 1.
- Maximal bonding then gives n_pair = (N²−1)/(N−1) = N+1. For N = 3 this is **4**.
- It is a cute coincidence, but it rests on three unforced steps:
  - (i) the Euler-characteristic weighting with Weyl labels [C]. χ(CP²) = 3 is the usual signed count of an obstructed CP² family when the obstruction bundle is T*. But a compact G₂ space has only a finite isometry group (doc 109), so torus-fixed labels are not distinguished there.
  - (ii) maximal bonding [A].
  - (iii) that cone ends close up into compact associatives at all. Section 1 shows the local model cannot decide this [U].
- **Look-elsewhere:** 16 of the 93 (scheme, rule) combinations give 4, about 17%.
- **More freedom not counted above:**
  - the four bond orbits are generally *different* homology classes, each with its own volume;
  - a self cycle could use two ends at the same point.

## 4. Volumes and phase

- **Volumes [A/E].** V = ∫φ over the cycle's class, which is one of the b³ moduli.
  - S₃ equates the three pair volumes with each other and the three self volumes with each other. It does not relate pair to self.
  - **So equal volumes is a choice**, a tuned continuous modulus.
  - The one natural relation, [pair_ab] = [cap_a] + [cap_b], gives V_pair = 2V_self and k = 4e^{−V_self}. That is 0.20 at V_self = 3, so Koide is lost inside the instanton regime.
- **Phase [A/U].** The amplitude goes as e^{−V + i∫C}.
  - The C-periods on the pair and self classes are independent axions. A CP-like reflection restricts each to {0, π}.
  - **So the relative π is one chosen bit.**
  - The sign of the M2 one-loop determinant (Harvey–Moore, hep-th/9907026 [R]: rigid supersymmetric 3-cycles contribute to W) cannot be computed without the compact M.
  - Counting theory for associatives is itself unsettled. Joyce's arXiv:1610.09836 conjectures what invariant counts might look like, and Doan–Walpuski's arXiv:1712.08383 explains why naive counts change in families [R].

## 5. What the models give

| model | k | b/a | Q | m_τ |
|---|---|---|---|---|
| local BS | 0/0 | — | — | — |
| AW arcs; ends k = 3, 6 | 1 | −3 | 1/3 | none (needs m_e = m_μ) |
| toy k = 9, maximal bonding, equal V, phase π | 4 | −6 | 2/3 | 1776.969 MeV vs PDG 1776.93 ± 0.09 (**+0.43σ**) |

The last row is **accommodated, not predicted**. It is the standard Koide value with a toy count chosen to match.

## 6. Verdict

- **Forced:** nothing new.
  - The phase-π requirement and the Q = k/(k+2) dictionary are derived.
  - The absence of local compact associatives is proved.
- **Accommodated:** n_pair/n_self = 4, in one toy labelling under maximal bonding (16 of 93 rules), plus equal volumes (a modulus) and phase π (a bit).
- **Failed:** every count we can compute (AW arcs, unweighted or χ(S²) ends) gives a ratio of 1, i.e. Q = 1/3.
- **Significance: not significant.**
- **The Koide thread is parked** until a compact conically singular G₂ space exists in which associatives can actually be counted.

## 7. Next doc: hardening the neutrino predictions

The numbers below are computed in the script with NuFIT 6.0 normal ordering with SK-atm (arXiv:2410.05380 [I]): sin²θ₁₂ = 0.308, sin²θ₁₃ = 0.02215, Δm²₂₁ = 7.49e-5 eV², Δm²₃₁ = 2.513e-3 eV².

- **Predictions from the Koide null condition with −√m₁ (doc 107):**
  - m₁ = 0.364 meV, m₂ = 8.66 meV, m₃ = 50.13 meV;
  - **Σ = 0.0592 eV** (0.0591 with NuFIT 5.3);
  - **m_β = 8.85 meV**;
  - **m_ββ between 1.25 and 3.97 meV** across the Majorana phases.
- **Where each piece comes from:**
  - From Koide (parked, so these inherit its status): the null condition, which fixes m₁, and hence Σ, m_β and m_ββ.
  - From data: the splittings and angles.
  - From the cosmology bound: the choice of normal ordering plus the −√m₁ sign. Inverted ordering exceeds DESI's Σ bound (doc 107).
  - From the geometry: only the three-point structure. No neutrino number follows from the cones alone.
- **Plan for that doc:**
  1. Propagate the NuFIT 6.0 uncertainties into Σ, m_β and m_ββ as bands.
  2. Compare with current bounds (cosmology on Σ, KATRIN on m_β, KamLAND-Zen/LEGEND on m_ββ), each verified at the time.
  3. State the falsifiers:
     - inverted ordering confirmed;
     - Σ measured outside the band;
     - m_ββ > 4 meV.
  4. Count the free choices (sign, ordering).

*Scripture, labelled motivation only:* none was needed here.
