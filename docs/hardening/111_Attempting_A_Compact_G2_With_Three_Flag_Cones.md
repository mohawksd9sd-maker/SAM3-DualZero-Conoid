# Doc 111: Attempting a compact G₂ space with three cones over SU(3)/T²

**Originator:** Shawn Dykes. He asked us to attempt the construction anyway, knowing it is an open problem.

- **Script:** `experiments/doc111/compact111.py`. It writes `results_compact111.json` and `log_compact111.txt`.
- **Tests:** `tests/test_doc111.py` (5 tests).
- **Labels:** [D] derived/computed here · [R] literature, checked during this run · [C] conjecture/heuristic · [AN] analogy · [E] failure · [U] unknown.

**Bottom line:** nothing was built, and no existence proof was found. Lotay's 2015 Oberwolfach report says: "We know of no examples of CS G₂ manifolds" [R].

## 0. The link L = SU(3)/T²

- Its Poincaré polynomial is (1+t²)(1+t²+t⁴), so the Betti numbers are (1,0,2,0,2,0,1).
- χ = 6, it is simply connected, and **b₃(L) = 0** [D].

## 1. Joyce orbifolds: ruled out

- **No isolated singular points [D].**
  - An isolated point of R⁷/G needs G to act freely on S⁶.
  - The Lefschetz number of g on S⁶ is 1 + deg g, so a fixed-point-free g has degree −1, i.e. it reverses orientation.
  - Also χ(S⁶) = 2 forces |G| ≤ 2.
  - So G = {±1} ⊄ SO(7), and T⁷/Γ with Γ ⊂ G₂ has **no** isolated singular points.
- **Wrong link anyway [D].** The link of such a point would be S⁶/G, whose Betti numbers are (1,0,0,0,0,0,1), not those of SU(3)/T².
- **Partial resolutions don't help [D].** Joyce's strata are T³×C²/G and S¹×C³/G. Stopping a resolution partway leaves codimension-4 or codimension-6 strata, never isolated irreducible G₂ cones.

## 2. Twisted connected sums: ruled out as such [D, structural]

- Each half is an ACyl Calabi–Yau 3-fold × S¹, with holonomy inside SU(3). Any singularity there is (CY cone) × S¹, so it is not isolated.
- The cone over SU(3)/T² has holonomy exactly G₂ away from the apex and does not split.
- The neck is smooth.

## 3. Conical-singularity theory: what is known and what we computed

- **Nearly-Kähler normalisation [D].**
  - The normal metric g = −B/12 on su(3)/t has |root|²_B = 1/3.
  - That gives Ric = (¼ + ½·⅓)·12·g = **5g**, i.e. scalar curvature 30.
- **Function spectrum [D].**
  - The eigenvalues are ν(p,q) = (4/3)(p²+q²+pq+3p+3q) on V_{p,q} with p ≡ q (mod 3), with multiplicity dim·(min(p,q)+1).
  - The lowest are ν = 0 (1), **12 (16)**, 24 (20), 32 (81), 48 (140), 60 (256).
  - The 12 with multiplicity 16 matches Moroianu–Semmelmann, CMP 294 (2009), §5.6 [R].
- **Indicial roots [D].** For the cone Laplacian on functions, λ(λ+5) = ν:
  - ν = 12 gives λ = 1.7720 and −6.7720;
  - ν = 24 gives exactly λ = 3 and −8;
  - (−5, 0) contains no root other than 0 and −5.
- **Obstruction theory [R].**
  - *Karigiannis–Lotay* (arXiv:1212.6457, CAG 28 (2020)): compact conically singular G₂ deformation theory is in general **obstructed for every positive rate**, with obstruction spaces given by the Laplacian spectrum on the links.
  - *Moroianu–Semmelmann:* for SU(3)/T², the eigenvalue-12 space of coclosed primitive (1,1)-forms gives 8 infinitesimal nearly-Kähler deformations, isomorphic to su(3).
  - *Foscolo* (arXiv:1601.04400, Thm 5.10): all 8 are obstructed, so the link is locally rigid.
  - *Karigiannis* (Geom. Topol. 13 (2009), arXiv:0807.3346): a conically singular manifold can be **desingularised** by gluing in Bryant–Salamon Λ²₋(CP²), which is asymptotic to our cone at rate −4. The obstructions come from H³ and H⁴, and here H³(L) = 0.
  - **The open problem is the converse:** producing the singular compact space in the first place.

## 4. What is available

- **No coarse topological obstruction [D/R standard].**
  - Ω₆^SO = Ω₆^Spin = 0, and L is spin.
  - So spin 7-manifolds with boundary 3L, carrying G₂-structures, exist.
  - The open problem is analytic: getting a torsion-free structure with full holonomy.
- **Heuristic candidate (degeneration picture) [C].**
  - Take a smooth compact G₂ manifold with three disjoint coassociative CP²'s, each with a Bryant–Salamon Λ²₋ neighbourhood, permuted by a finite S₃ isometry.
  - Each volume is a period ∫_{[CP²]}ψ, so the classes [CP²_k] ≠ 0 in H₄.
  - With the S₃, shrinking all three is **one** real condition on the b³-dimensional moduli space; without it, three [D, given the candidate].
- **What is missing [U]:**
  - such a manifold;
  - a degeneration theorem (the converse of Karigiannis's gluing).

## 5. Toward the doc 110 ratio as period integrals

- **Nothing local links a point [D].**
  - Because b₃(L) = 0, there are no 3-cycles near a single cone point.
  - Through-point 3-cycles are cones over curves in L.
  - The cone over a J-holomorphic curve is associative: φ(∂_r, u, Ju) = 1 = vol for u in each root space.
  - The three twistor-fibration fibres CP¹ are J-holomorphic, so each cone point carries **three CP²-families of associative R³'s**, permuted by the Weyl S₃.
- **Koide in self/cross language [D].**
  - Write B = a e₁² + b e₂ = a·p₂ + (2a+b)·e₂.
  - Then b/a = −6 means **pair/self = −4**: each pair of points must couple four times as strongly as each point couples to itself, with opposite sign.
- **Instanton heuristic [C/AN].** With amplitudes n·e^{−V}·e^{iθ}, getting pair/self = −4 needs two things:
  - a relative phase π (two doc 102 quarter turns give i·i = −1 [AN]);
  - n_pair/n_self · e^{−(V_pair−V_self)} = 4.
- **Consequences of the heuristic:**
  - Well-separated points give a ratio far below 1.
  - With equal counts, the condition becomes V_pair − V_self = −ln 4 = −1.386. The pair cycles would have to be *smaller* than the self cycles, and V is a modulus, so this is a tuning.
  - Only an exact count n_pair = 4·n_self, at equal volumes, would make it untuned.
  - Computing n and V needs the compact space [U].

## 6. Verdict

- **Built:** nothing.
- **Proved here:** two elementary, not new, results:
  - flat G₂ orbifolds have no isolated points, and none could have link SU(3)/T²;
  - TCS halves cannot host isolated irreducible G₂ cones.
- **Computed:**
  - the nearly-Kähler normalisation and spectrum, which match the literature;
  - the indicial roots;
  - the associative cones through the apex;
  - Koide restated as pair/self = −4.
- **Heuristic:** the S₃ coassociative-CP² degeneration candidate.
- **Significance: not significant.**

**Best next lead:**
- **Combinatorial check:** in the local model Λ²₋(CP²), count associatives connecting two cone points versus one. Do this via the doc 103 three-branch picture, or via known associatives in Bryant–Salamon spaces. The question is whether an S₃-symmetric count can give n_pair/n_self = 4.
- **Otherwise park the Koide thread** until a compact conically singular example appears in the literature, and turn to the testable neutrino predictions (normal ordering, Σ = 0.0591 eV).
