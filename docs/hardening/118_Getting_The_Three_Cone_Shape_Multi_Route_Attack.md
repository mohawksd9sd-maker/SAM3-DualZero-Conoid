# Doc 118: Getting the three-cone shape — a multi-route attack

**Originator:** Shawn Dykes: "check the shape and try to get it" (doc 117, neutrinos, is being written in parallel).

- **Scripts** (in `experiments/doc118/`):
  - `harmG.py`: a generic Frobenius-reciprocity engine for any 6-dimensional homogeneous nearly-Kähler G/K;
  - `links118.py`: the three links CP³, SU(3)/T² and S³×S³;
  - `quot118.py`: free quotients of the flag;
  - `routes118.py`: assembles everything and writes `results_routes118.json` and `log_routes118.txt`. Runtime is about 25 s.
- **Tests:** `tests/test_doc118.py` (6 tests).
- **Labels:** [D] computed · [P] proven · [R] literature (verified this session) · [A] assumption · [AN] analogy · [I] heuristic · [E] failure · [U] unknown.

**Bottom line.**
- **The rigid flag-cone shape is a special collision point, not the generic geometry.** In type IIA language, three D6-brane stacks meet at three triple points. Each triple point is (by Acharya–Witten) a cone over SU(3)/T².
  - I built an explicit supersymmetric toy configuration on T⁶ with exactly this structure: three U(1) stacks, intersection numbers (−3, 3, 3), so three generations of each bifundamental. **All 9 intersections sit at 3 triple points, and a Z₃ translation cycles them** [D].
  - Making the triple points requires tuning: codimension 3 in brane moduli. Generic brane positions split each triple point into three pairwise points, giving **9 cones over CP³** carrying the same 9 chiral multiplets [D/I].
  - This matches docs 115–116: the flag cones are rigid and obstructed because they are a non-generic collision.
- **The generic neighbour uses CP³ cones, which are locally unobstructed.** One engine shows CP³ cones are "good" in the Karigiannis–Lotay sense: no rate-0 or rate-(−3,0) γ-modes [D, matches KL Prop 6.3] — and they are chiral (b₂ = 1).
  - This is exactly the cone type in the literature's most concrete route to compact conically singular G₂ spaces: Joyce–Karigiannis §8(vi) with zeros of λ, cited in KL Remark 1.1 [R].
- **No homogeneous link has all three wanted properties (the "triangle") [D + R]:**

| link | chiral (b₂ > 0, C-field U(1)s) | good cone (KL m_Σ = 0 on (−3, 0]) | three-type flux pattern (S₃ standard rep) |
|---|---|---|---|
| SU(3)/T² | **yes**, b₂ = 2 | **no** (8 NK modes at rate 0) | **yes** (H⁴, doc 114) |
| CP³ | **yes**, b₂ = 1 | **yes** | no (H⁴ is 1-dimensional) |
| S³×S³ | no, b₂ = 0 | **yes** | **yes** (H³, character (2, 0, −1)) |
| F3/Z₃ (free) | no, b₂ = 0 | no (8 or 4 left) | no |

- **The Heisenberg trick fails, and so does every free quotient [P + D].**
  - There is no free Heisenberg (or any left-translation) quotient. The only free φ-preserving quotients are Z₃ = ⟨L_h R_c⟩.
  - Those kill chirality (b₂ → 0), kill the flux and the Bryant–Salamon smoothings, and leave at least 4 obstructions.
- **Not significant** in the strict sense: no new proven existence statement. But the target is now reformulated into one that is attainable (see "Best next lead").

## Route scouting and ranking

| rank | route | verdict |
|---|---|---|
| 1 | **3+6 hybrid:** IIA triple-intersection picture plus CP³-cone geometry | Strongest. The shape is a codim-3 collision locus whose generic neighbour (CP³ cones) is locally unobstructed and chiral [D/I] |
| 2 | **6: Joyce–Karigiannis with zeros of λ** | Most concrete math route to compact CS G₂ (JK §8(vi), KL Remark 1.1). It gives CP³ cones in ± pairs, so net chirality is 0 in the abelian picture [R/P/I] |
| 3 | **2: ALC / circle-invariant (FHN 1709.04904)** | The natural home of the IIA lift (finite M-circle). Known theorems are smooth only, and Sá Earp–Stein (2506.15482) rule out bounded torsion when circles collapse at isolated points of a contact CY [R/I] |
| 4 | **1: other links / quotients** | Closed for the flag: proven no free Heisenberg quotient. Free Z₃ quotients kill chirality. S³×S³ is good and three-type but not chiral [P/D] |
| 5 | **4/5: flows, neural numerics** | Need cloud for anything 3D or higher (estimates below). A 2D pilot fits this box but needs a symmetry ansatz that does not yet exist [E/U] |
| 6 | **Donaldson adiabatic K3 fibrations** | No singular-fibre model producing flag or CP³ cones is known to me [U] |

## A. One engine, three links [D]

- **How each structure is built.** It is the canonical 3-symmetric structure: J = (2θ+1)/√3, with θ = Ad(diag(1,ω,ω²)) for the flag, Ad(exp(2πH/3)) (H in the centre of u(1)⊕sp(1)) for CP³, and the cyclic factor permutation for S³×S³.
- **Normalisation.** It is fixed by dω = 3ReΩ:
  - scale 1 for the flag and CP³, and √(2/3) for S³×S³;
  - dImΩ = −2ω² to 3e-14;
  - |ReΩ|² = 4 and ReΩ∧ImΩ = 4 vol.
- **Betti numbers** (invariant harmonic forms): (b₂, b₃) = (2, 0), (1, 0), (0, 2).
- **KL window.** All irreps with Hom_K(V, Λ²) ≠ 0 up to Casimir 24–32 were scanned. For γ-modes Δ = Δ̄ = Casimir [R: KL §6.1], so Casimir ≤ 12 suffices.
  - **Flag:** γ at μ = 12 with dimension **8** (doc 115 reproduced). The window (−3, 0] also contains gauge modes at −0.228.
  - **CP³:** **no** γ-modes in (0, 12]. The window has only gauge modes at −0.725 (Casimir 8) and −0.228 (Casimir 12), both of f-type, fitting (λ+2)(λ+7) = Casimir. The first γ-mode is at μ = 20 = Casimir (rate 1).
  - **S³×S³:** **no** γ in (0, 12]. It has only gauge modes at −0.595 (Casimir 9).
  - So CP³ and S³×S³ cones are **good** (KL Def 6.12). This independently confirms KL Prop 6.3 with my own engine.

## B. Route 1: quotients of the flag [P + D]

- **The relevant symmetry group [A: standard structure of the isometry group].** The φ-preserving NK automorphisms are L_h R_{c^k} and L_h R_s σ.
- **Left translations are never free [P].** Every element of SU(3) lies in a maximal torus, so it fixes a flag. This agrees with Cortés–Vásquez (arXiv:1410.6912) Prop 0.1. So **no free Heisenberg quotient** exists: L_T3 and L_Pc have fixed points numerically (distance 2e-15).
- **σ-type involutions L_h R_s σ are never free [P].** Here hh̄ = 1 makes h∘conj a real structure. Taking ℓ₃ real and ℓ₁ = (1, i)-isotropic gives a fixed flag (checked numerically).
- **L_h R_c is free iff h is not conjugate to diag(1,ω,ω²) [P].** The reason: every n_c t has eigenvalues exactly {1, ω, ω²} (spread 0 over 200 samples). So the free φ-preserving groups are **Z₃ only**:
  - **Γ₀ = ⟨R_c⟩:** the minimum displacement is 3, so it is free. It is outside CV's Aut₀ scope. As far as I know, F3/Γ₀ = SU(3)/(T²⋊Z₃) is a homogeneous NK manifold with π₁ = Z₃ [literature status U].
  - **Γ₁ = ⟨L_{h₁} R_c⟩, h₁ = e^{−2πi/9} diag(1,1,ω):** free, with minimum displacement 2.
- **What survives on the quotients:**

| quotient | NK obstructions | gauge modes | H² flux | b₂ |
|---|---|---|---|---|
| Γ₀ | 8/8 | 0/16 | 0/2 | 0 |
| Γ₁ | 4/8 | 4/16 | 0/2 | 0 |

  - R_c acts on H² as the S₃ standard rep (trace −1), so no invariant classes survive.
  - **The quotient kills Acharya–Witten's U(1)² and with it the chiral charges [I]**, together with the Bryant–Salamon smoothings (R_c permutes the three types).

## C. Flux lattices [D]

- **S³×S³.** The factor-permuting S₃ acts on H³ with character (2, 0, −1), the standard rep. So a doc-114-style Y-junction balance with three positive types is possible.
- **Flag.** H⁴ ≅ H²* is the standard rep (R_c trace −1), as in doc 114.
- **CP³.** H⁴ is 1-dimensional with a single smoothing class, so a positive three-type balance is impossible. Balance needs ± pairs, which matches route 6's parity.

## D. Route 3: toy IIA configuration [D for the toy; I for the lift]

- **The configuration.** Stacks (wrapping numbers per T²):
  - a = ((1,0), (0,1), (0,−1));
  - b = ((1,3), (1,−1), (1,0));
  - c = ((2,3), (1,0), (1,−1));
  - on rectangular tori with χ = (χ₁, 3χ₁, 1.5χ₁) and χ₁ free.
- **Results:**
  - Every stack satisfies θ₁ + θ₂ + θ₃ = 0 exactly (supersymmetric).
  - I_ab, I_bc, I_ca = −3, 3, 3.
  - There are 3 triple points, and every intersection is one of them.
  - The translation (1/3, 0) on T²₁ maps every stack to itself and cycles the triple points.
- **The lift [R/I].** Acharya–Witten (hep-th/0109152, text verified):
  - "the cone on SU(3)/U(1)² … gives three gauge multiplets of chiral fermions";
  - the weighted-projective cones relate to "three sets of intersecting D6-branes (each filling out a copy of R³ passing through the origin)";
  - the cone on WCP³_{N,N,1,1} (N = 1: CP³) carries one chiral multiplet.
  
  So the M-theory lift should have **exactly three flag cones related by Z₃**: the doc 114 shape.
- **Consistency checks [D/AN]:**
  - The rank count matches: b₂(F3) = 2 = (3 stacks − 1) and b₂(CP³) = 1 = (2 stacks − 1).
  - The three relative charges (a−b), (b−c), (c−a) sum to zero, like doc 114's three resolution fluxes.
- **Caveats [A]:**
  - The toy does not impose orientifold tadpoles.
  - The M-theory lift of a compact IIA configuration is not a theorem.
  - The lift lives at finite circle size (ALC). The KL count above shows C(F3) has **no** conical deformations with rate in (−3, 0) other than the rate-0 NK modes, so the brane-splitting deformation cannot be a conical (AC/CS) deformation of the flag cone. It needs the M-circle, i.e. route 2 [D + I].

## E. Route 6 parity, and compute estimates

- **Parity [P].** On a closed 3-manifold, the zeros of a harmonic 1-form λ have indices summing to χ(L) = 0. So nondegenerate zeros come in ± pairs.
  - Joyce–Karigiannis zeros, each topologically a cone over CP³ (JK §8(vi), verified), therefore come in **even numbers**. Three alone is impossible; six (three Z₃-symmetric pairs) is allowed.
  - In the abelian Higgs-bundle/Morse picture (Braun–Cizel–Hübner–Schäfer-Nameki 1812.06072, abstract verified), the paired zeros give vector-like matter. Net chirality needs multi-stack (non-abelian) structure, as in route 3 [I].
- **Compute estimates [E-st]:**
  - **Cohomogeneity-two PDE** (512², about 35 fields): about 9e6 unknowns and 4 GB. Fits this box.
  - **Cohomogeneity-three** (128³): about 7e7 unknowns and 35 GB. Needs the cloud: one A100-80GB or a 256 GB node, roughly 20–60 GPU-hours (about $40–200).
  - **Neural 3-form ansatz**: 1e6–1e7 parameters and about 40 GB, roughly 100–1000 A100-hours (about $250–3000).
  - **Full 7D grid:** about 1e12 unknowns. Infeasible.

## What is proven, numerical, heuristic

- **Proven [P]:**
  - no free left-translation or σ-type quotient of the flag;
  - free φ-preserving quotients are Z₃ only, killing b₂;
  - the parity of Joyce–Karigiannis zeros.
- **Numerical [D]:**
  - the NK structures, Betti numbers and KL windows of all three links;
  - the characters;
  - the toy brane configuration (exact arithmetic).
- **Heuristic [I]:**
  - the M-theory lift and its cone types;
  - the codimension-3 collision picture;
  - chirality statements.

## Significance and best next lead

- **Not significant yet.** Nothing here proves that a compact or complete G₂ space with three flag cones exists.
- **What changed: the reformulation.**
  - The three-cone flag shape is the codimension-3 collision limit of a family whose generic member carries CP³ cones.
  - CP³ cones are good (locally unobstructed) and chiral.
  - Constructing compact CS G₂ spaces with CP³ cones is an active, literature-endorsed program (Joyce–Karigiannis §8(vi); KL Remark 1.1).
- **Best next lead:** a local, symmetric G₂ model of the collision. Take a circle-invariant (Apostolov–Salamon type) G₂ structure on a neighbourhood in R⁶ × S¹ with three D6 loci (three special Lagrangian R³ through a point), and follow the family as one locus is translated.
  - This is a cohomogeneity-two or -three PDE: the 2D version fits this box; the 3D version is about $40–200 on the cloud.
  - It would test numerically whether the triple point really lifts to the flag cone and splits into three CP³ cones. That would be the first concrete geometric evidence for the shape.
