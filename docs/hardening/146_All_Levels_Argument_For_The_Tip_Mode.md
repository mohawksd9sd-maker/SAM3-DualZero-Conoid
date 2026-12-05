# Doc 146 — The all-levels argument for the rate-1 tip mode (log-polynomial ansatz)

**Originator: Shawn Dykes.** Pre-registered criteria: `experiments/doc146/criteria146.json` (commit 2dbd1c7, committed before any doc-146 code).
- Code: `experiments/doc146/alllevels146.py` and `check137b_modes.py`.
- Results: `results146.json`, `sectors.json`, `eigs.json`, `n1.json`, `log146_check137b.txt`, `progress146.txt`.
- Tests: `tests/test_doc146.py` (5).
- Compute: free, local and light. The whole numerical part took under a minute on one process, run alongside doc 145's job.

## Question
Docs 137c–137f checked levels 2 to 5 one at a time. Can we show that the local formal expansion of the rate-1 squashing mode at the tip of C(CP³) continues to **every** order, inside the ansatz η_k = r^k Σⱼ (log r)ʲ η_k,ⱼ?

## Verdict: PROVEN_CONDITIONAL_ON_H (every pre-registered check passes). The all-orders claim is not proven within the tested approach. One hypothesis (H) is verified numerically wherever we can test it, but it is not proven in general.

**In plain words.**
- **The core argument is proven.** At every order, the equations can be solved with log terms, as long as one checkable condition H holds in the symmetry sectors that order reaches.
  - H says that the only consistency conditions on the equations are the two known identities, d∘d = 0 and a G₂ identity.
- **H holds everywhere we tested it.** That covers all 21 symmetry sectors we have built and every integer rate from 1 to 12, with no borderline numerical calls.
  - This covers every sector reached up to fifth order, so levels 2–5 are re-derived by this route. It agrees with docs 137c–137f.
- **H is not proven for the larger sectors that sixth and higher orders reach.** So the every-order claim is **proven conditional on H**, not unconditionally.
- **Side finding.** Doc 137b listed a "genuine" rate-5 mode in code irrep (6,0). It is closed and coclosed, but it is not a solution of the exact linearised torsion-free equations: the relative size of d(Θ′x) is 8.0. This is a second case of the pattern doc 143 found for doc 137b's rates 2.62 and 3.
  - In the 21 sectors, the true resonant rates all obey one formula: (λ+3)(λ+4) = Casimir of the sector.
  - It gives positive integer resonances only at rate 1 (the mode itself) and rate 4 (doc 137e's log). Both are simple.

## The argument
Write δ = r d/dr. On E_k = span{r^k (log r)ʲ a}, the operator δ − k lowers the log degree, and the cone operators are D(δ) with D(λ) affine in λ. Level k is the finite system M(δ)u = f, with the matrix pencil M(λ) = [D3(λ); D4(λ)Θ′] in each sector and f = [0; −D4(δ)S_k].

**Lemma A (Kronecker log lemma, proven).** Take any matrix pencil P(λ) = P₀ + λP₁ and any f ∈ E_k of log degree d.
- P(δ)u = f is solvable in E_k if and only if y(δ)f = 0 for every polynomial left-null vector y of P.
- The solution can then be taken with log degree ≤ d + m(k), where m(k) is the largest Jordan block at eigenvalue k in the regular part of P.
- *Proof.* Bring P to Kronecker canonical form by constant invertible matrices. Then solve block by block on E_k:
  - L_ε blocks have a polynomial right inverse, so the log degree stays at most d.
  - L_ηᵀ blocks are solvable exactly when their left-null vector annihilates f, again with no increase in log degree.
  - Infinite blocks I − δN are inverted by a finite Neumann series.
  - A Jordan block λ − μ − N is invertible on E_k when μ ≠ k. When μ = k, δ − k is nilpotent, and solving raises the log degree by at most the block size.
- Control C1 checks this on a synthetic pencil with a size-2 Jordan block at the rate. The minimal J is exactly d + 2 for d = 0, 1, 2, and an incompatible source fails for every J ≤ 6.

**Lemma B (the sources are compatible, proven; identity verified numerically).** Three identity rows annihilate the source:
- (i) Left-null rows of D3, which come from d∘d = 0 on the dη rows. These meet a zero right-hand side.
- (ii) Left-null rows of D4, which annihilate D4(δ)S automatically.
- (iii) The G₂ row. For **every** G₂ structure φ with ψ = Θ(φ), and every vector X, (ι_Xφ)∧dψ = −(ι_Xψ)∧dφ pointwise. This is the τ₁ part of Bryant's torsion decomposition, and it extends holomorphically to complex φ.
  - Check N1 fitted the constant as −1.0000000000000 with residual 1.1e-15, over 24 random first-order jets at random non-torsion-free base points, real and complex.
  - Teeth: the left side alone is not zero when dφ ≠ 0.
- Now take φ_{<k} = φ_C + Σ_{m<k} tᵐη_m. It is closed, and the levels below k are solved. The t^k coefficient of the identity then gives (ι_Xφ_C)∧dS_k = 0. In sector terms, the G₂ row [a, T] annihilates f.
- Check N2 found the constant matrix a in every sector, with a·D3(λ) + T·D4(λ)Θ′ = 0 to ≤ 3.0e-15 at four rates. The T-projection residual is ≤ 2.8e-15.

**Assembly.** Suppose that, in a sector W at rate k:
- (H_i) at generic λ, the identity rows span the whole left null space of M(λ), and
- (H_ii) their rank does not drop at λ = k.

Then every polynomial left-null vector is a combination of identity rows whose coefficients are rational in λ and regular at k. Such coefficients act invertibly on E_k, so Lemma B gives every compatibility condition. Lemma A then solves level k with D_k ≤ d_S(k) + m(k).

**Theorem (proven here).** If H holds at rate k in every sector the level-k source reaches, then level k is solvable in the log-polynomial ansatz with D_k ≤ d_S(k) + m(k). If H holds in every sector at every integer rate ≥ 2, the expansion continues to every order.

## What is proven, and what is not
| Item | Status |
|---|---|
| Lemma A (any pencil; log degree ≤ d + m) | proven (Kronecker form); control C1 passes |
| Lemma B identity (ι_Xφ)∧dψ = −(ι_Xψ)∧dφ | proven from Bryant's torsion decomposition [D]; N1 residual 1.1e-15 |
| Sources at every order satisfy the identity rows | proven (induction on order) |
| H in the 21 saved irreps (p + q ≤ 10, p even), rates 1–12 and k + 0.37 | verified numerically; no grey rank decision; dimension of the left null space equals the rank of the identity rows at every rate |
| H's teeth | control C2: an unexplained left-singular block is flagged |
| Levels 2–5 by this route | follow from the theorem with the tested sectors (all reached sectors at levels ≤ 5). Agrees with docs 137c–137f |
| Log degree D_k ≤ floor(k/4) | holds for k ≤ 5 (bound 0, 0, 1, 1 = observed 0, 0, 1, 1) |
| H for irreps with p + q ≥ 12 (reached from level 6 on) | **not proven within the tested approach** (not built, see Limits) |
| H in the tested irreps at rates > 12 | not checked as pre-registered. The extra eigenvalue diagnostic (below) shows these irreps have no further integer roots, but H_ii there is not checked |
| H in general by ellipticity | **not proven within the tested approach**. Exactness of the indicial complex at generic λ would follow from ellipticity of the linearised G₂ complex together with analytic Fredholm theory, but the mixed-order ellipticity was not established here |
| floor(k/4) for k ≥ 6 | **not proven within the tested approach**. For 6 ≤ k ≤ 12 it would follow from H plus the root formula below. From k = 13 the predicted resonances could allow one extra log power per resonance, so floor(k/4) is not expected to be a theorem in that form |

**Route 1 (cokernel unreachable).** Its strong form cannot carry the argument: at rate 4 the cokernel *is* reached (doc 137e needed a log there). It holds at rate 5. The swap-odd mode doc 137f relied on turns out not to be a mode of the exact linearisation at all (side finding). The argument above uses logs instead.

## Extra diagnostic (not pre-registered): the roots of each sector's pencil
- In all 21 tested sectors, the regular part of M(λ) has exactly one pair of finite roots, with λ₊ + λ₋ = −7 and λ₊λ₋ = 12 − Cas(W). That is, (λ+3)(λ+4) = Cas(W), where Cas(p,q) = p² + 4p + 2q² + 6q + 2pq matches the recorded Casimir in all 21 sectors.
  - (0,0) shows only λ = −4. Its other root, −3, sits where the cone operators themselves degenerate.
- Positive integer roots: only λ = 1 in (0,2), the mode itself, and λ = 4 in (0,4). Both are simple (m = 1).
- If this root formula held in every sector, and the sectors reached at level k were always those with p ≡ 0 mod 4 and q even (true for every level-5 sector found in doc 137f), the next integer resonances would be:
  - k = 13 in (4,8),
  - k = 24 in (0,18),
  - k = 41 in (0,30) and (36,6),
  - and further ones beyond.
  
  These are predictions from a pattern seen in 21 sectors, not results.

## Disclosures and audit against the pre-registered criteria (commit 2dbd1c7)
- **Outcome.** All checks pass (N1, N2, H, C1, C2). The rule gives PROVEN_CONDITIONAL_ON_H, as predicted in the criteria. ALL_LEVELS_PROVEN would need an analytic proof of H for every sector, and that was not achieved.
- **N5 data consistency: one deviation, explained.** The criteria expected the resonance excess to sit "exactly at the genuine modes" of the doc 137b/137e/137f scans. It matches at rate 4, code (0,4), with m = 1 as in doc 137e. It does not match at rate 5, code (6,0).
  - The reason: doc 137b's test is the closed-and-coclosed system, which agrees with the exact linearisation only on the Λ³₂₇ part.
  - The doc 137b vector is closed (6e-15), but d(Θ′x) has relative size 8.0 (`log146_check137b.txt`). M(5) has no kernel beyond the gauge kernel in that sector.
  - So doc 137b's (6,0) rate-5 "genuine" label is not a torsion-free mode. Nothing in docs 137e/137f depended on it, because the sector is swap-odd and unreached. Doc 137b's text is left unchanged (add-only); the correction is recorded here and on the status page.
- **The (2,4) rate-5 mode** of doc 137b lies in the kernel of M(5). It falls inside the gauge kernel, which is present at every rate, so this agrees with doc 137b's gauge label.
- **Extra diagnostic.** The root-structure scan and the resonance predictions were added after seeing the H results and were not pre-registered. They are labelled as such and do not enter the outcome.
- **Way of checking.** The identity rows come from the left null spaces of D3 and D4, using the exactness of the cone de Rham complex at nonzero weight (Cartan's formula), plus the G₂ row. The ranks are numerical, decided by the pre-registered singular-value gap rule. No rank decision was grey.
- **A small code oddity.** The synthetic C1 control holds one unused field (`nonresonant_k4_d1`, always null). It does not affect any check.

## Translation and assumptions
- [D] Docs 137b–137f machinery: cone operators (KL Lemma 4.38 conventions) and the saved irrep operator files.
- [D] Bryant's torsion decomposition of G₂ structures, used through the identity (ι_Xφ)∧dψ = −(ι_Xψ)∧dφ, verified numerically.
- [D] Kronecker canonical form of matrix pencils (standard linear algebra).
- [A] Local formal expansion at the tip. Only the rate-1 mode is switched on. U(2)-invariant sections.
- [AN] Numerical rank decisions with a gap rule. The completeness of the sector list at each level comes from docs 137e/137f.
- [I] "Continues to every order" is a formal statement. It says nothing about convergence or about a global ALC solution.
- [U] H for sectors with p + q ≥ 12 is unverified. So are the root formula beyond the 21 sectors and the general ellipticity argument.

## Limits
- The every-order statement is conditional on H.
- H was verified only in the 21 saved irreps, at rates 1–12. Building the p + q = 12 irreps (thousands of dimensions) was not attempted, because doc 145 is running a heavy job on the same box.
- Only the rate-1 mode is switched on. This is a local formal expansion, with no statement about convergence.

## Open doors
1. Prove H in general: either through ellipticity of the linearised G₂ complex (mixed-order) together with analytic Fredholm theory, or through a representation-theoretic proof of the root formula (λ+3)(λ+4) = Cas(W) for all sectors.
2. Cheaper partial step: build the p + q = 12 irreps when the box is free, and test H and the predicted rate-13 resonance in (4,8). Free compute.
3. The other doors as on the status page (door one's global ALC solve is paid and not run; docs 139, 140, 144, 145).
4. The doc 125 fourth point stays **parked, not closed**.

*Still: not constructed, not disproven.*
