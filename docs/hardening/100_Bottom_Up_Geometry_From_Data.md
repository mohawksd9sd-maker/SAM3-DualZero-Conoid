# Doc 100: What geometry does the data force? (bottom-up)

**Question and framing: Shawn Dykes** ("the universe is going to tell us what the geometry is").
- Script: `experiments/doc100/geo100.py`, with output in `results_geo100.json` and `log_geo100.txt`.
- Tests: `tests/test_doc100.py` (5 tests).
- Labels as in doc 99.

## 1. The data used as constraints [I]

- Gauge group SU(3)×SU(2)×U(1).
- 16 Weyl fermions per generation, assuming ν_R [A], with hypercharges 1/6, 2/3, −1/3, −1/2, −1, 0.
- Chiral (V−A) weak interaction.
- A massless photon.
- 3+1 large dimensions.
- Three generations with measured masses and mixings.
- Λ > 0.

## 2. Worked reverse-engineering: Connes–Chamseddine noncommutative geometry (NCG)

The assumption: spacetime × a finite noncommutative space (an "almost-commutative spectral triple") [A].
- [D] **The algebra size is fixed by the fermion count.** With A_F = M_a(H) ⊕ M_2a(C), the Hilbert space per generation has dimension 2(2a)² = 8, 32, 72, 128 for a = 1–4.
  - The data (16 × 2 = 32) **selects a = 2**, i.e. H⊕H⊕M₄(C), the Pati–Salam algebra.
  - The order-one condition then reduces it to **C⊕H⊕M₃(C)** [R].
- [D] **KO-dimension.** For no fermion doubling plus Majorana masses, 4 + k ≡ 2 (mod 8) requires **KO-dimension 6**, with signs (+, +, −).
- [D] **Hypercharges are derived, not put in.** Let C⊕H⊕M₃(C) act on the bimodule and impose unimodularity (det = 1). This gives φ = −θ/3 and the hypercharges **1/6, 2/3, −1/3, −1/2, 0, −1**: exactly the observed values. All four anomalies vanish.
- [D] **The Higgs** is the connection along the finite space. Its vev has Q = T₃ + Y = 0, so **the photon is massless**.
- [D] **Global form of the group.** (e^{2πi/3}, −1, e^{2πiY}) acts trivially on every field, so the group is (SU3×SU2×U1)/Z₆. Data cannot yet tell Z₆ from a smaller quotient [U].

## 3. Minimal extra-dimensional geometries

- [D] **Kaluza–Klein minimum.** The minimal homogeneous spaces are CP² (4 dims), S² (2) and S¹ (1). That gives **7 extra dimensions, D = 11**, Witten's minimum.
- [D] **CP² is not spin** (its intersection form [1] is odd). Fermions on it **require** a spin^c U(1) gauge field, so a U(1) is forced.
- [D] **Zero modes on CP²×S²:** chiral zero modes number (q+1)(q+2)/2 × n.
  - 3 appears at (q, n) = (1, 1).
  - But it is an SU(3) triplet (colour-like), not three identical families [E].
- [R] **Chirality and family number.** Smooth 11D compactifications give no chirality (Witten 1983). The modern fixes (singular G₂ spaces, F-theory local models) make N_gen a **flux or intersection integer chosen per model**.

## 4. Forced vs free

| Structure | Status |
|---|---|
| A finite internal algebra C⊕H⊕M₃(C) (given NCG [A]) | **Forced** by the gauge group and the 16-fermion content [D/R]. |
| KO-dimension 6 | **Forced** by chirality, no doubling and Majorana ν [D/R]. |
| Hypercharges, anomaly freedom, massless photon | **Forced** (derived) [D]. |
| 3+1 large dimensions | Input from observation [I]. NCG takes it as given. |
| Number of generations | **Free** in NCG, in Kaluza–Klein and in F-theory (an integer chosen per model) [D/R]. |
| All masses and mixings (Yukawa matrices = the "shape" of D_F) | **Free moduli** [R]. |
| Λ > 0 | **Free** (a spectral-action coefficient, tuned) [R]. |
| The NCG framework itself, or extra dimensions | A choice, not forced by data [A]. |

## 5. What the data says the internal geometry must look like, and is there a three-region / junction structure?

- [D] **The forced finite space has exactly three components**, one per summand of C⊕H⊕M₃(C):
  - a C-point (right-handed sheet);
  - an H-point (left-handed sheet);
  - CP² = the pure states of M₃(C) (colour).
- [D] **Spectral distances.**
  - C ↔ H: **d = 1/(largest Yukawa mass)**. Numerically, 214 GeV⁻¹ = 1/m_u with first-generation masses, and **1/m_t = 0.0058 GeV⁻¹** with third-generation quark masses.
  - The colour component has ||[D_F, a_colour]|| = 0, so it sits at **infinite distance**: disconnected.
- **Verdict.**
  - A three-part structure **is** forced by data. It is two chiral sheets joined by the Higgs, plus one disconnected colour space.
  - The closest honest map to the three-zero picture is: the left and right sheets are the mirror pair (±0), and the Higgs link is the junction [AN].
  - But in the forced geometry the junction is a **link of length 1/m_t (a field)**, not a central point. The third component (colour) is not between the other two.
  - The picture is therefore not reproduced as drawn [E]. A modified version, "two mirror sheets + Higgs bridge", is what the data actually supports [D/R].
- **Generations are not geometric here:** N_gen = 3 is an input (the size of the Yukawa matrices) [D].

## 6. Significance

**Not significant as new physics.** The bottom-up route nonetheless gives the clearest result of this series:
- the data force the internal geometry's **algebra, KO-dimension and charges**;
- they do **not** force the number of generations, the masses, Λ, or the framework.

Where to look next [C]: a geometric reason for the size of D_F (N_gen), e.g. the Pati–Salam a = 2 space with a 3-fold covering. No candidate exists yet [U].
