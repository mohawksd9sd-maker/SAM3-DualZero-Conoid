# Doc 109: Is there a continuous family symmetry on the three conical points?

**Originator:** Shawn Dykes.

**Files:**
- Script: `experiments/doc109/family109.py`. It writes `results_family109.json` and `log_family109.txt`.
- Tests: `tests/test_doc109.py` (5 tests).

**Labels:**
- [D] derived or computed here
- [R] literature, checked during this run
- [I] measured input
- [A] assumption
- [AN] analogy
- [C] conjecture
- [E] failure
- [U] unknown

## 1. Isometry route: impossible

- **(a) No continuous motion of isolated points [D].**
  - A connected group acting continuously on a finite set fixes every point, because the orbit map from a connected space to a discrete set is constant.
  - Check: three marked points have a finite symmetry group (D₃h, order 12). A one-parameter rotation maps the set to itself only at isolated times t = 0, 2π/3, 4π/3, 2π.
  - **So no isometry, compact or noncompact, can move three isolated conical points continuously into each other.**
- **(b) Compact G₂ has finite isometry group.**
  - Computed: building G₂ from the associative 3-form gives dim g₂ = 14. It fixes no vector of R⁷ (common kernel 0), and the stabiliser of a vector is su(3) (dim 8) [D].
  - Combined with Bochner's theorem, a compact manifold with holonomy exactly G₂ has a **finite** isometry group. [R, verified: arXiv:2503.15829, Lemma 2.1. Also Joyce, JDG 43 (1996), Prop. 1.1.1: Hol = G₂ ⇔ π₁ finite, so b₁ = 0.]
- **(c) Local models.**
  - The cone over SU(3)/T² has the SU(3) isometry of its link. But SU(3) fixes the apex: it acts *inside* one cone, not between cones.
  - In a compact embedding it is broken to a finite group, so at best it is an approximate symmetry [D/A].
  - I found nothing in the literature on colliding conical points [U].

## 2. Gauge / emergent route

- **(a) Anomalies [D].**
  - Gauge SU(3)_F with each trinification block's three generations as a 3 or 3̄: the SU(3)_F³ anomaly is 9(s₁+s₂+s₃) ∈ {±9, ±27}. It is **never zero**, so this needs extra spectator fermions [E].
  - SO(3)_F is anomaly-free: the triplet is real, and there are no half-integer reps.
- **(b) A family group acting on the generation index cannot be doc 107's symmetry [D/E].**
  - Such a group conjugates √M, which leaves the eigenvalues unchanged (defect 7e-15).
  - Doc 107's spin 1 rotates the eigenvalue vector itself.
  - U(3)_F-invariant potentials leave Q = −2c/b free (0.33–1.0).
  - **So doc 108's "family SU(3)" lead was aimed at the wrong object.** The needed symmetry acts on the three point *moduli* φ_k (with √m_k = φ_k), not on the fermion index.
- **(c) The group actually needed [D].**
  - It is G* = {g ∈ U(3) : gᵀηg = e^{iα}η}, with η = 2P_singlet − 1.
  - η is the **half-turn about the democratic axis** (orthogonal, det +1, η² = 1, eigenvalues 1, −1, −1).
  - It gives B = φᵀηφ = ⅔(Σφ)² − Σφ².
  - dim Lie(G*) = 4: an so(3) twisted by the quarter-turn map P_s + iP_d, plus an overall U(1).
  - G* contains every permutation of the three points, so it **contains the geometry's S₃**.
- **(d) Tuning count [D].**
  - S₃×U(1) allows 8 independent real quartic couplings. G* allows 2 (N² and |B|²).
  - So an accidental enhancement S₃ → G* needs **6 coupling relations**.
- **(e) Inter-point coupling [D].**
  - For a generic S₃ quadratic form B = φᵀ(αI + βJ)φ with real φ, the minimum sits at x = −α/(3β), i.e. **Q = −β/α**.
  - Numerically (exact to 1e-6), β/α = −0.2, −0.5, −⅔, −0.8, −1 give Q = ⅓ (capped), 0.5, **0.6667**, 0.8, 1.0.
  - **Koide ⇔ β/α = −⅔ exactly.** That is G* restated: one tuned ratio, the same content as Koide's c/b = −⅓.
  - Decoupled points (β = 0) give no constraint.
  - Well-separated points have |β/α| ~ e^{−md} ≪ 1. An O(1) cross-coupling of exactly −⅔ would need strongly coupled points, e.g. near the doc 103 junction [C].

## 3. If G* held: consequences and predictions

- **Re-check of docs 107/108 [D].**
  - Koide follows, though the sign g₁ > 0 and a real vacuum are still assumed.
  - The 3 is spin 1 of the twisted SO(3).
  - Doc 108's phase condition is built in, because the twist is a quarter turn.
- **Familon.** δ is the azimuth of U(1)_z (rotation about the democratic axis). That rotation mixes generations, so its Goldstone is a **leptonic familon** with O(1) μ–e coupling.
  - Bounds from μ → e a: f > 2.45e9 GeV (Jodidio 1986 + TWIST, quoted in arXiv:2311.17915), and F > 9.9e9 GeV for the parity-conserving coupling (PDG). Mu3e is projected to reach about 6.4e9 GeV [R].
  - If U(1)_z is explicitly broken (which is needed to fix δ) and m_a > m_μ − m_e, these searches see nothing.
- **Gauged version.** Family bosons with O(1) μ→3e couplings. SINDRUM's BR < 1.0e-12 [I] implies M/g ≳ **174 TeV** (order-of-magnitude estimate).
- **Not a sharp prediction:** both f and M are free [E].

## 4. Verdict

- **Forced:** nothing.
- **Impossible:**
  - a geometric (isometry) family symmetry moving the conical points;
  - continuous isometries of compact G₂.
- **Failed:**
  - gauged SU(3)_F (anomalous with trinification);
  - SO(3)_F / U(3)_F acting on the generation index (conjugation cannot do doc 107's job).
- **Accommodated:** an accidental G* acting on the point moduli. It contains S₃ and reproduces docs 107/108, but needs 6 quartic relations, i.e. the inter-point ratio β/α = −⅔ (Q = −β/α).
- **Predictions:** familon or family bosons, with free scales.
- **Significance: not significant.**
- **Looking back over docs 106–109:** every route reduces Koide to one tuned number (c/b = −⅓ ⇔ β/α = −⅔ ⇔ 45°). This doc shows that number is an **inter-point coupling** of the three conical points.

**Best next lead:** compute the actual moduli-space metric and potential coupling between three S₃-related conical points.
- Do this in a model where they are close, e.g. near the doc 103 junction, where the three branches meet and the couplings are O(1).
- Then check whether the ratio β/α of cross-point to self coupling is fixed there by S₃-symmetric junction geometry, for example by the superpotential W = λΦ₁Φ₂Φ₃ of doc 103, and whether it equals −⅔.
- That is a single, falsifiable number.
