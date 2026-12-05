# Doc 113: Searching for a three-cone G₂ space by computer

**Originator:** Shawn Dykes: "AIs are supposed to be smarter than people. Why don't we figure out how to make it do that?"

- **Code:**
  - `experiments/doc113/g2lib113.py` builds the exterior algebra on su(3)/t from the Lie bracket.
  - `experiments/doc113/numeric113.py` runs the experiments and writes `results_numeric113.json` and `log_numeric113.txt`. Runtime is about 17 s on 8 cores.
- **Tests:** `tests/test_doc113.py` (6 tests).
- **Labels:** [D] derived/computed · [R] literature, verified this run · [A] assumption · [AN] analogy · [C] conjecture · [E] failure · [U] unknown.
- **What this is:** numerics give evidence, not proof. A truncated or symmetric approximation is not a compact G₂ manifold.

**Bottom line.**
- The code is validated on the exact cone and Bryant–Salamon metrics.
- In the only symmetry class small enough to compute, the computer finds **no** nearly torsion-free space with more than one cone. The best it reaches is the nearly-parallel "sine-cone", whose torsion is spread uniformly. It is not localized at the cones or at a neck.
- Three cones need a genuinely 7-dimensional computation on an unknown topology. That is out of reach here, so **the ratio k could not be estimated**.
- **Not significant.**

## 0. Machinery, from first principles [D]

- **Basis.** Take su(3) with ⟨A,B⟩ = −½ tr AB. The space m is spanned by the six off-diagonal generators. The m-bracket structure constants are computed numerically.
- **Invariant forms.** Searching for T²-invariant forms gives:
  - the three root-space area forms ω₁, ω₂, ω₃;
  - Re Ω and Im Ω;
  - no invariant 1-forms.
- **Their derivatives:** dω_i = Im Ω for each i; d Im Ω = 0; d Re Ω = 4 Σ_{j<k} ω_j∧ω_k.
- **General ansatz.** The general SU(3)-invariant G₂ structure on an interval × SU(3)/T² is
  φ = dt∧Σ a_i² ω_i + a₁a₂a₃ Re(e^{iθ}Ω),
  i.e. four functions (a₁, a₂, a₃, θ). We checked φ∧*φ = 7 vol.

## 1. Torsion in closed form and validation [D]

- **Torsion-free system.** φ is torsion-free exactly when θ = π/2 and a_i′ = (a_j² + a_k² − a_i²)/(a_j a_k).
  - This is derived from the brackets, not looked up; it agrees with the formula to 4e-10.
  - It is the form Cvetič–Gibbons–Lü–Pope (hep-th/0108245, §5.1) describe, with Bianchi IX-type equations [R].
- **Closed-form torsion**, with V = a₁a₂a₃ and S = Σa_i². These agree with the general machinery to 1e-10:
  - |dφ|² = 4[((V cos θ)′)² + ((V sin θ)′ − S)²]/V² + 16 cos²θ Σa_i⁴/V²
  - |dψ|² = Σ_{j<k} [((a_j a_k)²)′ − 4V sin θ]²/(a_j a_k)⁴
- **Validation:**
  - The cone a_i = t gives torsion exactly 0.
  - The ODE gives Bryant–Salamon in closed form: **a₁² = b² − 1/b², a₂ = a₃ = b**. The bolt is CP² at b = 1, and a₁²/b² = 1 − b⁻⁴ gives rate −4.
  - With exact derivatives the BS torsion is 9e-19.
  - Integrating the ODE out from the bolt reproduces the closed form to 4e-8.
  - Sampled on a grid with 2nd-order differences, the maximum |torsion| falls as 0.69, 0.23, 0.065, 0.017, 0.0046 at N = 50, 100, 200, 400, 800. That is **order 1.88**, as expected.

## 2. Apex modes in the invariant sector [D]

- Perturb the cone as a_i = t(1+δ_i). Then tδ′ = (DF − 1)δ, with exponents **−4, −4, −1**:
  - −1 is just a shift of t;
  - −4, −4 is the S₃-breaking Bryant–Salamon resolution mode (rate −4);
  - θ is pinned at π/2.
- **There are no positive exponents.** Inside SU(3) symmetry the cone point has no deformations.
- Doc 111's indicial roots 1.772 (ν = 12, the su(3) octet) and 3 (ν = 24) belong to non-invariant modes. Foscolo's obstructed deformations are in that same octet [R, doc 111]. So **no SU(3)-invariant ansatz can even see the modes that matter.**

## 3. Two cones is the most SU(3) symmetry allows, and it is obstructed [D]

- Cohomogeneity one has at most two singular orbits. Making both ends conical gives a "suspension" t ∈ (0, L).
- Torsion-free needs V′ = S > 0 throughout, with V(0) = V(L) = 0. **That is impossible.**
- Closedness alone already fails.
- Coclosedness alone is possible: a_i = sin t, θ = π/2 − t gives dψ = 0 and dφ = 4ψ. This is the nearly-parallel sine-cone, which is Einstein with positive Ricci curvature.

## 4. What the computer finds on the two-cone suspension [D]

**Setup:**
- Minimize the scale-free torsion F = ∫(|dφ|² + |dψ|²) vol / Vol^{5/7}.
- Profiles: a_i = sin t · e^{u_i(t)} and θ = π/2 + Fourier series, with M modes. Quadrature: 400-point Gauss–Legendre.
- Optimizer: L-BFGS-B with 3 random starts, both S₃-symmetric (u₁ = u₂ = u₃) and free.

**Results:**

| run | M = 1 | M = 2 | M = 3 | M = 4 |
|---|---|---|---|---|
| S₃-symmetric, F/F_sine − 1 | +4.2e-4 | +5.9e-6 | +2.1e-6 | +4.6e-5 (optimizer stalled) |
| free, F/F_sine − 1 | +4.2e-4 | +6.8e-6 | +2.1e-6 | +1.4e-5 |

- Here F_sine = 112(5π/16)^{2/7} = 111.412079, in units where the unit flag has volume 1.
- **Every run converges to the sine-cone value from above** as the resolution increases. Its θ = π/2 − t is not a finite Fourier sum, which explains the slow approach.
- Essentially all the torsion is in dφ, i.e. a uniform τ₀ = 4 in units of the size.
- **Where the torsion sits:** its distribution follows the volume, sin⁶t, which puts 83% in the middle third and 0.2–0.3% in the end sixths near the cones.
- **The failure is global, not localized.** It is the impossibility of turning a Ricci-flat volume function around, the same thing §3 proves. The cones themselves are exact solutions.
- **Conjecture [C]:** F ≥ F_sine on this class.

## 5. Why the three-cone computation stops [D/C]

1. **Cohomogeneity one can't hold three cones** (at most two singular orbits).
2. **Any continuous-symmetry ansatz converges, if at all, to something else.** A compact full-holonomy G₂ metric has a finite isometry group (doc 109; Joyce Prop 1.1.1 [R]). We assume the Bochner argument survives isolated cone points [C]. So SU(3)-, T²- or U(1)-invariant ansätze can't converge to the target. Combined with §2, the problem is genuinely 7-dimensional.
3. **The core's topology is unknown.** Doc 111 shows a spin 7-manifold with boundary three copies of SU(3)/T² exists, but nothing singles one out. You can't put a grid on a manifold you haven't chosen.
4. **Memory.** One copy of φ on an N⁷ grid needs 0.6 GB at N = 8, 75 GB at N = 16 and 9.6 TB at N = 32. This box has 16 GB, and N = 8 cannot resolve three cones.
5. **Learned approaches don't remove the obstruction.** Learned or sampled representations avoid the grid: Donaldson's balanced-metric algorithm for Calabi–Yau (math/0512625) and neural G₂ 3-forms on contact Calabi–Yau 7-manifolds (arXiv:2602.12438, which targets coclosed structures on a known algebraic manifold) [R]. But they still need a manifold to sample, and here (3) is the obstruction.

**So no three-cone configuration exists to measure, and k (Koide needs 4) cannot be estimated [E].**

## 6. Verdict

- **Found:**
  - a first-principles SU(3)-invariant G₂ engine, validated to 1e-18 on Bryant–Salamon with 2nd-order grid convergence;
  - the Bryant–Salamon closed form re-derived;
  - the invariant apex exponents (−4, −4, −1: rigid);
  - a proof that two-cone SU(3)-invariant torsion-free structures can't exist;
  - numerical evidence that the best two-cone structure is the nearly-parallel sine-cone, with torsion uniform rather than localized.
- **Not found:**
  - any nearly torsion-free multi-cone structure;
  - any three-cone configuration;
  - any estimate of k.
- **Known versus new:** the ingredients (Bryant–Salamon, the nearly-parallel sine-cone over a nearly-Kähler 6-manifold, finite isometry groups) are known. The specific numerical statement in §4 is new to this repo, but small.
- **Significance: not significant.**

**Best next lead:**
- **Better path:** stop looking for symmetry and choose a concrete core. Use the doc 111 candidate: a smooth compact G₂ manifold containing three S₃-permuted coassociative CP²'s with Bryant–Salamon neighbourhoods. Then run a *degeneration* numerically: shrink the three CP² volumes in a 1-parameter Bryant–Salamon family (§1's closed form generalises to a₁² = b² − C/b²; let C → 0) glued into a fixed background. Watch whether the gluing error scales like the rate −4 tail (∝ C/r⁴) or stalls. That is a 1-parameter numerical test of the Karigiannis gluing in reverse, and it needs only the local model plus a background with known periods.
- **Otherwise:** move to doc 114 (neutrino hardening).

*Scripture, labelled motivation only:* none was needed.
