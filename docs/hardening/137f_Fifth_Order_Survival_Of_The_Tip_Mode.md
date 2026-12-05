# Doc 137f — Fifth-order survival of the rate-1 tip mode, with a log-carrying (polyhomogeneous) ansatz

**Originator: Shawn Dykes.** Pre-registered criteria: `experiments/doc137f/criteria137f.json` (commit cad8660, pushed before any doc-137f code, scratch included).
Code: `experiments/doc137f/level137f.py` (reuses the doc 137e machinery). Results: `results137f_level5.json`, `log137f_level5.txt`, `progress137f.txt` (the timestamped stage log). Tests: `tests/test_doc137f.py` (4). Free, local compute only. Intermediate stage files lived in `/workspace/sam3-137f-work` (outside the repo); the assembled results are in the repo.

## Question
- Doc 137e found that fourth order needs an r⁴ log r term, in the resonant sector (doc-137e code label (0,4); doc-137b label (4,0)).
- From level 5 on, the sources carry powers of log r. Writing L = log r, level 5 asks: does η₅ = r⁵ Σⱼ Lʲ η₅,ⱼ exist with dη₅ = 0 and d(Θ′η₅ + S₅) = 0?
- The pre-registered test allowed J = d_S (no new log power) first, then J = d_S + 1 (one new log power, the generic effect of a resonance meeting log-carrying sources). J = d_S + 2 was computed only as a diagnostic.
- d_S, the highest log power in the level-5 source, was measured and not assumed.

## Verdict: SURVIVES_ORDER_5 (all 9 pre-registered checks pass). Not significant on its own.
- **Plain words.** Within this local formal-expansion framework, switching on only the rate-1 mode still meets no obstruction at fifth order. The level-5 source carries one power of log r (d_S = 1). It can be absorbed with no additional log power: every sector is solvable with J = d_S = 1. An obstruction was not found within the tested log-polynomial framework.
- **No new resonance appears at rate 5.** Among the 21 irreps reached at level 5, the only genuine rate-5 mode is in code irrep (6,0). It is U(2)-invariant but swap-odd. That matches the pre-registered doc 137b (3,3) mode. Swap-even sources cannot reach it. Nothing else resonates, so the level-4 log structure carries through without a log power beyond what the source brings.
- **Where the log lives.** 4 of the 12 reached sectors have a nonzero L¹ source piece: code (0,2), (4,2), (0,4) and (0,6). The other 8 have an L¹ source below 5e-16. J = 1 is still the registered J = d_S for all of them, because J is a global level degree.
- **Numbers.**
  - d_S = 1, measured at four L nodes. The top two L-polynomial coefficients are ≤ 1.2e-15 relative.
  - Projection fit residual 2.7e-14.
  - All 12 sectors have both residuals ≤ 4.3e-12 with J = 1. The largest is in code (0,10).
  - Random L⁰ sources fail in every sector (minimum residual 0.35).

## Checks (each two ways)
| Check | Result | Way 1 | Way 2 |
|---|---|---|---|
| Level-5 source degree | d_S = 1 in both ways. | exact float64 power series in t at L = {−1, 0, 1, 2}, sample set A | mpmath dps 100 central differences in t at L = {−2, −0.5, 0.5, 1.5}, independent sample set B |
| Source agreement | max relative difference of projected L-coefficients 4.4e-12 (threshold max(1e-8, 100·ε_FD) = 1e-8). | | |
| Finite-difference error | ε_FD from the step-h vs step-2h comparison = 0.0, i.e. below float64 resolution (about 1e-30 at dps 100). Below the 1e-9 limit, so no step change was needed. | | |
| Solvability, every sector | J = 1: residual ≤ 4.3e-12 (both residuals agree). J = 0 is not tested separately for sectors without L¹ source. | least squares and left null space | mpmath SVD (dps 30) range residual; same solvable/unsolvable status and the same minimal J in all 12 sectors |
| Validation (i): level 4 vs doc 137e | Source norms agree to ≤ 4.9e-13 in all 9 level-4 sectors. The only sector needing J = 1 is code (0,4), as in doc 137e. | generic log solver | doc 137e saved results |
| Validation (ii): levels 2, 3 | Level 2 vs doc 137c rerun with exact derivatives: ≤ 1.0e-14. Level 3 vs doc 137d: ≤ 1.0e-13. Every level 2–3 sector has J = 0. | | |
| Validation (iii): B₄ | The level-4 log part lies in the kernel of the rate-4 operator (6e-15). | | |
| R0 resonance scan | 21 irreps scanned at rate 5 (all with p + q ≤ 10, p even). Genuine rate-5: code (6,0) only (swap-odd). | doc 137b analyse w1 | w2 (agree on every irrep) |
| Control: gauge modes | Gauge modes at rates 0.6235 and 1.6235 carried through levels 2–5: every sector solvable with J = d_S (= 0 at all levels), both modes. | | |
| Control: random sources | Random L⁰ sources fail with J = 0 in all 12 sectors (minimum residual 0.35). | | |
| Control: log teeth | (a) the level-4 sector code (0,4): J = 0 residual 0.57, J = 1 residual 2.8e-14. (b) A synthetic random L¹ source, built from a known (x₀, x₁) pair, in a non-resonant level-5 sector (code (0,0)): J = 0 residual 0.99, J = 1 residual 7e-16. | | |
| Control: gauge shift | η₄ shifted by a random element of the kernel of its stacked level-4 system: d_S = 1 still. All 12 sectors have J_min = 1 with residuals ≤ 1.1e-13. | main run | shifted run |
| Degree consistency | d_S agrees between the ways. | | |

## Disclosures and audit against the pre-registered criteria (commit cad8660)
- **Verdict and pass rule.** All nine registered checks pass (validation, way 2, gauge modes, random, log teeth, gauge shift, degree, no grey sector, two residuals agree). Every sector is solvable with J = d_S, giving SURVIVES_ORDER_5. No grey sector arose. No J = d_S + 1 or d_S + 2 solution was needed. The diagnostic J = 2 and J = 3 residuals are also small, as expected since larger J contains J = 1.
- **A phase bug was found and fixed before any recorded result.**
  - η₁ had been recomputed in every stage process. Its null-vector phase depends on BLAS threading, so a stage could pair a differently phased η₁ with a stored η₂ or η₃, producing spurious d_S values.
  - Fix: η₁ is computed once per run tag and stored (`eta1_ls`). All earlier `main_*` outputs were discarded (kept in a `discarded_phase_bug/` directory outside the repo) and levels 2–5 were rerun. No recorded number comes from the discarded runs.
- **Level 4 was rebuilt** with the generic log solver, as the criteria said. Doc 137e's saved η₄ file was not reused.
- **Duplicate-run note.** The progress log has one line `FAIL solve ctrlB 5` at 16:51 CST. It came from a redundant second ctrlB level-5 solve inside `run3.sh`, started while the identical solve in `run4_ctrl.sh` was still running. I killed the duplicate. The `run4_ctrl.sh` output had already been saved (16:31:45 CST) and is the one used. No result comes from the killed process.
- **Limited log teeth (b).** The synthetic L¹ control ran in only one non-resonant sector (code (0,0)), because the pre-registered selection rule (minimal cokernel among sectors with J = d_S) picked only that one. Control (a), the real level-4 resonant sector, adds a second, independent demonstration.
- **J = d_S in sectors with no L¹ source.** The J_min = 1 shown for the 8 sectors with no L¹ source is the registered J = d_S rule. Those sectors would also solve with J = 0.
- **ε_FD = 0.0.** The step-h vs step-2h comparison agreed exactly in float64, so the estimate is only an upper bound at float64 resolution. The pre-registered threshold rule was applied as written.
- **Way 2 is not fully independent.** It recomputes the source (different arithmetic, different discretisation in t, different L nodes, independent sample set) and the solvability test (mpmath), but it uses η₁–η₄ from way 1 as inputs and the same rate-5 operator matrices. Least squares and the left null space in way 1 are not independent of each other.
- **Kernel choice.** Free kernel components at each level are minimum-norm, as in docs 137c–137e. The gauge-shift control tests this choice for η₄.
- **Compute and process.** The run took about 3.5 hours, restructured into short stages after interruptions, with the main level 5 run as detached processes. Compute was free and local.
- **Label convention.** Code irreps are (p, q) in Sym^p C⁴ ⊗ Sym^q V₅. Doc-137e's mapping to doc-137b labels applies (code (0,4) ↔ doc-137b (4,0), and so on).

## Translation and assumptions
- [D] Docs 137b–137e machinery: cone operators (KL Lemma 4.38 conventions) and their derivative in the rate, the rate-1 mode, sampled-section expansion, exact power series of Hitchin's map.
- [D] Torsion-free G₂ is encoded as dφ = 0 = dΘ(φ). Θ is extended holomorphically to complex sections.
- [A] Local formal polyhomogeneous expansion at the tip. Only the rate-1 mode is switched on. Free kernel coefficients are minimum-norm.
- [A] U(2)-invariant sections only.
- [AN] Sections are sampled at random group elements and projected by least squares. Completeness is checked by the fit residual (≤ 2.7e-14).
- [I] "Survives" means the formal expansion continues to order 5 with log r terms up to the first power. It says nothing about convergence or about a global ALC solution.
- [U] Level 6 and beyond, several tip modes together, and the global solve are untested here.

## Limits
Fifth order only; the rate-1 mode only; a local formal expansion at the tip; U(2)-invariant sections; minimum-norm free coefficients. The rate-5 resonance scan covers irreps with p + q ≤ 10 (p even) reached by the level-5 source; a swap-odd resonance is excluded by symmetry of the source, not by an absence of the mode.

## Open doors
1. Door one (E1): level 6 and beyond (the pattern suggests higher log powers; each level needs its own check), several tip modes together, and the global ALC solve (paid, $20–150 per attempt, not run).
2. The other doors as listed on the status page after docs 140, 144 and 145; doc 139 stays reserved.
3. The doc 125 fourth point stays **parked, not closed**.

*Still: not constructed, not disproven.*
