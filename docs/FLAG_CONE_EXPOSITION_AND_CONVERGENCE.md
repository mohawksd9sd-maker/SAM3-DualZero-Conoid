# G₂ Flag-Cone Deformations: Exposition, Methodology, and Convergence Status

*Shawn Lee Dykes (independent researcher, Booneville, Arkansas, USA). License: CC-BY-4.0.*

---

## Standalone Pure-Mathematics Repositories (Recommended Entry Point)

Since December 11, 2026, the $G_2$ cone deformation work originally developed in this repository (docs 120–168) has been separated into three self-contained, pure-mathematics repositories with independent test suites and Zenodo archives:

1. **Flag cone $C(\mathrm{SU}(3)/T^2)$** — [`mohawksd9sd-maker/sam3-g2-flagcone`](https://github.com/mohawksd9sd-maker/sam3-g2-flagcone) (v1.1.0, Zenodo concept DOI [`10.5281/zenodo.25094186`](https://doi.org/10.5281/zenodo.25094186)):
   - Full self-contained exposition of motivation, significance, and methodology: [`docs/00_exposition_motivation_methodology.md`](https://github.com/mohawksd9sd-maker/sam3-g2-flagcone/blob/main/docs/00_exposition_motivation_methodology.md)
   - Convergence programme and flag-cone small-divisor scan ($j \le 10^7$): [`docs/13_convergence_and_small_divisors.md`](https://github.com/mohawksd9sd-maker/sam3-g2-flagcone/blob/main/docs/13_convergence_and_small_divisors.md)
2. **Companion cone $C(\mathbb{CP}^3)$** — [`mohawksd9sd-maker/sam3-g2-cp3cone`](https://github.com/mohawksd9sd-maker/sam3-g2-cp3cone) (v1.0.0, Zenodo DOI [`10.5281/zenodo.25108131`](https://doi.org/10.5281/zenodo.25108131)):
   - Formal expansion of the rate-1 mode to all orders with logarithmic terms at resonant orders, including the predicted-in-advance order-13 resonance in sector $(4,8)$.
3. **Companion cone $C(S^3 \times S^3)$ and Phase 4 Convergence Study** — [`mohawksd9sd-maker/sam3-g2-s3s3cone`](https://github.com/mohawksd9sd-maker/sam3-g2-s3s3cone) (v1.1.0, Zenodo DOI [`10.5281/zenodo.25254812`](https://doi.org/10.5281/zenodo.25254812)):
   - First genuine mode $\lambda_1 = (-7 + \sqrt{97})/2$ in $(2,2,0)$, formal expansion to all orders, and the archived **Phase 4 convergence & Route B study** ([`docs/11_phase4_convergence_route_b.md`](https://github.com/mohawksd9sd-maker/sam3-g2-s3s3cone/blob/main/docs/11_phase4_convergence_route_b.md) and PDF).

---

**Full exposition in this repository:** [`docs/FLAG_CONE_FULL_EXPOSITION.md`](FLAG_CONE_FULL_EXPOSITION.md) gives the motivation, main result, significance, and methodology in detail (five steps), matching `docs/00_exposition_motivation_methodology.md` of the standalone flag-cone repository.

---

## Summary of the Flag-Cone Result and Convergence Status

Status labels: **[P]** proven, **[C]** computed numerically, **[O]** open.

### 1. Motivation and Main Result on $C(\mathrm{SU}(3)/T^2)$
In the deformation theory of conically singular (CS) $G_2$ manifolds (Karigiannis–Lotay, *Comm. Anal. Geom.* 2020), perturbations near an isolated conical singularity $C(L)$ are governed by the indicial roots $\lambda$ of the linearized torsion-free $G_2$ system $d\varphi = 0$, $d\Theta(\varphi) = 0$. Among the four homogeneous 6-dimensional strict nearly Kähler links (Butruille 2005), $F = \mathrm{SU}(3)/T^2$ is one of the three nontrivial links (with $\mathbb{CP}^3$ and $S^3 \times S^3$).

- **Unique symmetry-selected mode [P / C]:** Imposing $\mathrm{U}(2) = S(\mathrm{U}(1)\times\mathrm{U}(2)) \subset \mathrm{SU}(3)$ invariance and $S_3 = \langle R_c, \tau \rangle$ evenness selects a unique lowest positive-rate genuine mode $\eta_1$ in the $\mathrm{SU}(3)$ sector $(2,2)$ at irrational rate $\lambda_1 = (-7 + \sqrt{129})/2 \approx 2.178908$ (root of $(\lambda+3)(\lambda+4) = 32$).
- **Not nearly Kähler, not cohomogeneity-one [P]:** $\eta_1$ is distinct from the rate-0 nearly Kähler deformations of Moroianu–Nagy–Semmelmann and Foscolo (whose quadratic obstruction is reproduced) and is not tangent to any cohomogeneity-one $G_2$ family.
- **Formal expansion and all-orders non-resonance [P / C]:** Solved directly with pure powers of $r$ through order 5 **[C]**. Using $\mathrm{U}(2)$ sector selection (only diagonal sectors $(j,j)$ are reached), the Diophantine obstruction $16n^2 + 9 = 129m^2$, closed-form link spectra, and an exact symbolic normal-ordering proof of Identity (Y), $(S+2)^2 = \mathrm{Cas} + 4 - dd^* - Jdd^*J^{-1}$ on 1-forms, **non-resonance (check 1) is proven [P] for every $k \ge 2$**. The two remaining finite checks (family-(c) rank and gauge-operator invertibility) pass numerically **[C]** through order 8 (tightest gauge sectors additionally verified with validated interval-arithmetic bounds on the computed floating-point matrices).

### 2. Convergence Status (Phases 1–4)
- **Flag-cone small divisors ($j \le 10^7$) [C]:** Scanning $\mathrm{dist}(j\lambda_1, \text{nearest root})$ across $(m,m)$ for $j = 2, \dots, 10^7$ gives $\min \mathrm{dist} = 4.8429 \times 10^{-8}$ (at $j = 1{,}786{,}683$), $\min(j\cdot\mathrm{dist}) = 0.0865$, and running-minimum slope $-0.917$, showing $O(1/j)$ small divisors for naive term-by-term bounds (Route A).
- **Companion $C(S^3 \times S^3)$ nonlinear recursion & Route B [C / O]** (`sam3-g2-s3s3cone` v1.1.0, DOI `10.5281/zenodo.25254812`):
  - Worst-case linear operator norms $\|T_j\|$ through $j = 60$ confirm Route A does not close in the model tested ($\|T_j\|_{\max}\cdot\mathrm{dist}_j / j \in [1.474, 2.849]$, peak $969.65$ at $j = 45$).
  - However, the **actual nonlinear recursion through order $N = 23$** shows that worst-case small-divisor amplification never materializes: at all six near-resonant levels ($\mathrm{dist} < 0.45$), actual gain is only $0.011\%$–$0.34\%$ of $\|T_N\|$ ($9300\times$ suppression at $N = 23$: $\|T\| = 494.62$ vs. actual gain $0.053$). Growth ratios $\|\eta_N\|/\|\eta_{N-1}\|$ increase from $1.6188$ ($N=10$) to $1.7581$ ($N=23$) with shrinking increments, which neither proves nor refutes convergence.
  - **Route B** (weighted Mellin resolvent / Lockhart–McOwen fixed point on a non-indicial line $\mathrm{Re}\,\lambda = \mu$, avoiding small divisors altogether) yields $\sup_{\tau, a=2..60} \|T(2\lambda_1 + i\tau)\| = 4.0008$ on $C(S^3 \times S^3)$ and reduces local existence to three explicit open lemmas: **Lemma A** (uniform large-Casimir resolvent bound), **Lemma NB** (nonlinear admissibility with a cutoff), and **Lemma K** (explicit algebra constant in $H^k_\mu$).
- **What remains open [O]:** Convergence of the formal series on both $C(\mathrm{SU}(3)/T^2)$ and $C(S^3 \times S^3)$; analytic proof of checks 2–3 for $k \ge 9$ on $C(\mathrm{SU}(3)/T^2)$; executing Route B on $C(\mathrm{SU}(3)/T^2)$; and existence of any local or global conically singular $G_2$ manifold. No complete $G_2$ metric is constructed or claimed.
