# Doc 98: Why three generations? A search for a rule that forces the number

**Question and motivation: Shawn Dykes.** Is there a rule in the twistor / three-zero picture (docs 96–97) that *forces* N_gen = 3? Owner's motivation: nature's building blocks come in a +/−/0 triple (proton, electron, neutron).
Script: `experiments/doc98/gen98.py` (results in `results_gen98.json`, log in `log_gen98.txt`). Tests: `tests/test_doc98.py` (6 tests).
Labels: [D] derived or computed here; [R] taken from the literature; [I] measured input; [A] assumption; [U] unknown; [AN] analogy only; [C] conjecture; [E] failure or negative result.

## 1. Which threes are linked, and which are numerology

| Three | Status |
|---|---|
| p (+1), e (−1), n (0) charges | [D] **Linked to colour.** p and n are composites (uud, udd). If anomalies cancel, then Q_u = (N_c+1)/(2N_c) and Q_d = (1−N_c)/(2N_c). That gives Q_p = +1, Q_n = 0, Q_e = −1 for **every** odd N_c (checked for 3, 5, 7). So the +/−/0 pattern is forced, but it does not count anything: it would look the same with 5 colours. |
| 3 quarks per baryon ↔ 3 colours | [D/R] Linked by definition: a baryon is the colour singlet ε_abc q^a q^b q^c, so it holds N_c quarks. |
| 3 colours ↔ 3 generations | [R] **Not linked in the Standard Model.** Each generation cancels its own anomalies (checked). They become linked only in extended models such as 3-3-1 (section 3). |
| 3 space dimensions | [U] No mechanism found that ties this to the other threes. Only a weak link exists: the celestial sphere is CP¹ only in 4D, which matters for doc 96. |
| +0 / junction / −0 (CP¹: 0, junction, ∞) | [AN] So far a picture, not a rule (doc 96). |

## 2. Routes considered (one line each)

| Route | Result |
|---|---|
| Gauge + gravitational anomalies | [D] Cancel per generation → any N_gen. |
| Witten SU(2) global anomaly | [D] 4 doublets per generation (even) → any N_gen. |
| Asymptotic freedom | [D] QCD: N ≤ 8. SU(2): N ≤ 5. Upper bounds only. |
| CP violation (CKM phase count (N−1)(N−2)/2) | [D] N ≥ 3. Lower bound only, plus a requirement that a CP-violating universe exists [A]. |
| LEP Z width | [I] N_ν = 2.9963 ± 0.0074 (light ν). A measurement, not a reason. |
| Calabi–Yau: N = \|χ\|/2 | [R] Gives 3 only if a manifold with χ = ±6 is chosen. Input, not output. |
| Dirac / holomorphic index on twistor space CP³ | [D/E] χ(O(m)) = (m+1)(m+2)(m+3)/6 and Dirac⊗O(k) = (k−1)k(k+1)/6. **Neither ever equals 3.** Twistor space line bundles do not count 3. |
| Index on CP² | [D] χ(O(1)) = 3 = the SU(3) fundamental (H⁰ = ℂ³). This counts colours or a triplet, not generations [AN]. |
| Index on CP¹ | [D] χ(O(2)) = 3 = sl(2) (the Möbius maps of the 0/junction/∞ sphere). The 3 is the dimension of the symmetry fixing three points, not a family count [AN]. |
| Octonions J₃(O) | [D] Jordan identity: violation ~1e-13 for n = 2 and 3, and 426 for n = 4. **J_n(O) exists only for n ≤ 3**, a genuine mathematical "3" (exceptional, 27-dim). Turning it into generations (Dubois-Violette–Todorov, Boyle) needs extra assumptions [R/C]. |
| SO(8) triality | [D] Of the simple algebras checked, only D4 has the S3 Dynkin symmetry. It permutes (8_v, 8_s, 8_c). Chirality swap 8_s ↔ 8_c fixing 8_v **does** match the +0 / −0 / junction picture structurally [AN]. Obstacle [E]: the three generations carry identical charges, but 8_v, 8_s, 8_c are different representations. |
| Furey / Dixon C⊗O | [R] Gets one generation's charges cleanly. Three generations are still debated [U]. |
| Connes NCG (KO-dimension 6) | [R] N_gen is an input (the size of the Yukawa matrices). Any N is allowed. |
| **3-3-1 models** | [D] Anomaly freedom forces N_gen to be a multiple of N_c, and asymptotic freedom then forces N_gen = 3. **Forces 3.** See section 3. |

## 3. Best route: 3-3-1 (SU(3)_c × SU(3)_L × U(1)_X) [R: Frampton 1992; Pisano–Pleitez 1992], recomputed

- [D] I checked all five anomalies (SU(3)_L³, SU(3)_L²X, SU(3)_c²X, X³, grav–X) for every N_gen ≤ 9 and every choice of which quark generations are triplets. Anomaly-free solutions exist only for **N_gen = 3, 6, 9**, with one, two and three quark-triplet generations respectively.
  - General rule: N_gen (N_c − 1) = 2 N_c n_t. With N_c = 3 this means N_gen is a multiple of 3. With N_c = 5 it would mean a multiple of 5.
  - So **generations = colours**: the one place the colour–generation link becomes real.
- [D] QCD asymptotic freedom with 3 quark flavours per generation: b₃ = 11 − 2N_gen > 0, so N_gen ≤ 5. Together with the anomaly rule this gives **N_gen = 3, uniquely.**
- [D] **The lepton triplet is literally your +/−/0 triple.** The three lepton states have charges Q = T₃ − √3 T₈ = (0, −1, +1), i.e. (ν, e⁻, e⁺) in one multiplet. In this model the third generation is the odd one out: its quarks sit in a triplet while the first two sit in antitriplets.
- [D] **Built-in failure point.** The U(1)_X coupling hits a Landau pole where sin²θ_W(μ) = 1/4. SM one-loop running puts this at **3.68 TeV**, against [R] 3.6–3.9 TeV with 3-3-1 thresholds.
- [R] **Status against data.** Searches for bileptons (doubly charged gauge bosons) give m_Y > 1.3 TeV, which requires μ ≳ 3.85 TeV.
  - The minimal one-Higgs version is excluded. The two-Higgs version survives in a sliver (3.85–3.91 TeV).
  - A matched EFT treatment moves the pole up to 8.5 TeV [R: arXiv:2305.05066].
  - Non-minimal versions (β = 1/√3) avoid the pole but lose the sharp predictions.
- [D/C] **Testable.** In the minimal model, HL-LHC same-sign dilepton resonances near 1–1.5 TeV either appear or the model dies.
- [E] **Link to twistors / three zeros: none derived.** The 3-3-1 mechanism is ordinary model building; it does not follow from PT⁺/PN/PT⁻. The only overlaps are:
  - [AN] SU(3) acts on CP² and H⁰(CP², O(1)) = ℂ³;
  - [AN] the (0, −, +) charge pattern of the lepton triplet.

## 4. Does the "3" force anything else?

- [D] **Koide relation**, with PDG 2024 lepton masses [I]:
  - Q = 0.6666645 ± 0.0000051, which is −0.43σ from 2/3.
  - The Koide-predicted m_τ is 1776.969 MeV, against 1776.93 ± 0.09 MeV.
  - Brannen phase δ = 0.222239 against 2/9 = 0.222222.
  - The quark triples fail (0.89, 0.75).
  - [U] **Status: an unexplained coincidence.** It holds for pole masses, is not stable under running, and no mechanism here produces it. 3-3-1 does not predict it.
- [U] **Mixing.** Tribimaximal mixing is excluded by θ₁₃ ≈ 8.5° [I]. Neither the 3-3-1 route nor triality fixes the mixing angles.
- [D] **Mass hierarchy.** 3-3-1 singles out the third generation (different SU(3)_L representation), consistent with a heavy top [R]. This is qualitative only.
- **Colours** [D]: 3-3-1 ties N_gen = N_c but does not fix N_c itself. **Space dimensions** [U]: nothing.

## 5. Significance call

**Not significant as new physics; one solid negative result for the framework.**
- The only known route that *forces* N_gen = 3 (3-3-1) is published physics [R]. Its minimal form is nearly excluded and will be decided by the LHC.
- The twistor-space index route fails outright: no line bundle on CP³ gives 3 [D/E].
- The genuine "threes" in this geometry belong to CP² / sl(2) / J₃(O) / triality: [D] mathematics with [AN] physics links. None of them counts generations without extra assumptions.
- The p/e/n +/−/0 pattern is real and forced by anomaly cancellation [D], but it is tied to colour (any odd N_c), not to generations.
- **Most promising thread** for a later doc [C]: triality's 8_s ↔ 8_c swap fixing 8_v as the +0 / −0 / junction structure, combined with J₃(O). The identical-charges obstacle has to be solved first.
