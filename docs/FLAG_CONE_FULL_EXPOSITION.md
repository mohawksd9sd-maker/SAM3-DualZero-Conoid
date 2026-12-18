# G₂ Flag-Cone Deformations: Full Exposition — Motivation, Main Result, Significance, and Methodology in Detail

*Shawn Lee Dykes (independent researcher, Booneville, Arkansas, USA). License: CC-BY-4.0.*

Status labels used throughout this repository: **[P]** proven here (argument written out), **[C]** computed numerically (with stated accuracy and controls), **[R]** cited from the literature, **[A]** working assumption of the framework, **[O]** open. A negative or unfinished check means only "not found within the framework tested."


*Where this document sits.* This is the full exposition of the flag-cone result, placed in this repository because the December 8, 2026 correspondence about this work linked to this repository. Its text matches [`docs/00_exposition_motivation_methodology.md`](https://github.com/mohawksd9sd-maker/sam3-g2-flagcone/blob/main/docs/00_exposition_motivation_methodology.md) in the standalone flag-cone repository [`mohawksd9sd-maker/sam3-g2-flagcone`](https://github.com/mohawksd9sd-maker/sam3-g2-flagcone) (v1.1.0, Zenodo concept DOI `10.5281/zenodo.25094186`). References such as "doc 02", "docs 06–09" and "note 171", and file paths such as [`checks/identity171.py`](https://github.com/mohawksd9sd-maker/sam3-g2-flagcone/blob/main/checks/identity171.py) and [`docs/13_convergence_and_small_divisors.md`](https://github.com/mohawksd9sd-maker/sam3-g2-flagcone/blob/main/docs/13_convergence_and_small_divisors.md), refer to the documents and files of that flag-cone repository ([document list](https://github.com/mohawksd9sd-maker/sam3-g2-flagcone/blob/main/docs)), not to the differently numbered documents of this repository. The shorter guide in this repository, [`docs/FLAG_CONE_EXPOSITION_AND_CONVERGENCE.md`](FLAG_CONE_EXPOSITION_AND_CONVERGENCE.md), links to the three standalone cone repositories. **Convergence of the formal series remains open** (sections 4 and 5); no complete $G_2$ metric is claimed.*

---

## 1. Motivation: Conically Singular G₂ Manifolds and Homogeneous Nearly Kähler Cones

A Riemannian 7-manifold with holonomy contained in the exceptional Lie group $G_2$ is encoded by a *torsion-free $G_2$-structure*: a positive 3-form $\varphi \in \Omega^3_+(M)$ satisfying the coupled nonlinear first-order system

$$
d\varphi = 0, \qquad d\Theta(\varphi) = 0,
$$

where $\Theta(\varphi) = *_{\varphi}\varphi$ is the dual 4-form determined nonlinearly (and algebraically) by $\varphi$ [R: Bryant 1987; Hitchin 2000].

Compact $G_2$ manifolds can degenerate by developing isolated conical singularities, modelled locally on a Riemannian cone $C(L) = (\mathbb{R}_+ \times L,\, dr^2 + r^2 g_L)$ whose link $(L, g_L)$ is a compact 6-dimensional *strict nearly Kähler* manifold [R: Bryant–Salamon 1989; Karigiannis 2009; Karigiannis–Lotay 2020]. In the deformation theory of conically singular (CS) $G_2$ manifolds developed by Karigiannis and Lotay [R: Karigiannis–Lotay 2020], the local geometry near a conical singularity is governed by the *indicial roots* $\lambda$ of the linearized torsion-free operator on the cone $C(L)$, corresponding to homogeneous infinitesimal deformations scaling as $r^{\lambda}$ (with $\lambda > 0$ for perturbations decaying toward the vertex $r \to 0$ relative to the conical metric $\varphi_C \sim r^3$).

By Butruille's classification [R: Butruille 2005], there are exactly four homogeneous 6-dimensional strict nearly Kähler manifolds: the round sphere $S^6$ (whose cone is flat $\mathbb{R}^7$), and three nontrivial links:

1. the flag manifold $F = \mathrm{SU}(3)/T^2$,
2. complex projective space $\mathbb{CP}^3 = \mathrm{Sp}(2)/(\mathrm{Sp}(1)\times \mathrm{U}(1))$,
3. the product $S^3 \times S^3 = \mathrm{SU}(2)^3/\Delta\mathrm{SU}(2)$.

Each of these three cones arises as the asymptotic cone of one of the three classical complete asymptotically conical (AC) $G_2$ metrics of Bryant–Salamon [R: Bryant–Salamon 1989], and later served as the setting for the cohomogeneity-one $G_2$ families of Foscolo–Haskins–Nordström [R: Foscolo–Haskins–Nordström 2021a, 2021b]. On the link itself, the rate-0 (scale-invariant) nearly Kähler deformations were analyzed by Moroianu–Nagy–Semmelmann [R: MNS 2008] and Foscolo [R: Foscolo 2017], who showed that the infinitesimal nearly Kähler deformations of $F = \mathrm{SU}(3)/T^2$ are obstructed at second order.

This raises a natural local geometric question for $C(F) = C(\mathrm{SU}(3)/T^2)$:

> *Beyond the known rate-0 nearly Kähler deformations and cohomogeneity-one families, what positive-rate ($\lambda > 0$) infinitesimal $G_2$ deformations exist on the flag cone $C(\mathrm{SU}(3)/T^2)$, and can they be integrated to formal (and ultimately convergent) torsion-free $G_2$-structures near the vertex?*

---

## 2. Main Result and Significance

### Main Result
We identify a canonical positive-rate deformation mode $\eta_1$ of the flag cone $C(\mathrm{SU}(3)/T^2)$ and analyze its formal power-series integration at the tip $r \to 0$:

1. **Unique symmetry-selected mode [P / C] (docs 02–03):** Among all positive-rate homogeneous closed and coclosed deformations of $\varphi_C$ that are invariant under the centraliser $\mathrm{U}(2) = S(\mathrm{U}(1)\times \mathrm{U}(2)) \subset \mathrm{SU}(3)$ and even under the $G_2$-automorphism group $S_3 = \langle R_c, \tau \rangle$, there is a unique lowest-rate genuine mode $\eta_1$. It lies in the $\mathrm{SU}(3)$-isotypic sector $(2,2)$ with irrational indicial root

   $$
   \lambda_1 = \frac{-7 + \sqrt{129}}{2} \approx 2.178908,
   $$

   the positive root of $(\lambda + 3)(\lambda + 4) = 32$ (the Casimir eigenvalue of $(2,2)$).
2. **Non-cohomogeneity-one and non-nearly-Kähler [P] (docs 04, 10):** The mode $\eta_1$ is neither a rate-0 nearly Kähler deformation (Moroianu–Nagy–Semmelmann / Foscolo; we also reproduce Foscolo's quadratic obstruction in doc 04) nor tangent to any cohomogeneity-one $G_2$ family.
3. **Direct formal expansion through order 5 [C] (doc 05):** The formal power series $\varphi = \varphi_C + \sum_{k \ge 1} t^k \eta_k$ with $\eta_k = O(r^{k\lambda_1})$ is solved directly with *pure powers of $r$* (no logarithmic terms) through order $k = 5$, verified in extended precision.
4. **All-orders non-resonance [P] (docs 06–09; notes 170–171):** A general reduction framework (doc 06, doc 08) reduces unobstructedness at each order $k \ge 2$ to three finite linear-algebra checks in the reached $\mathrm{SU}(3)$ sectors $(j,j)$ ($j \le 2k$):
   - *Check 1 (non-resonance):* proven **[P]** for **every** $k \ge 2$ and every sector $(j,j)$, using (i) $\mathrm{U}(2)$-selection showing $(p,q)$ with $p \ne q$ is never reached, (ii) the Diophantine non-solvability of $16n^2 + 9 = 129m^2$ in integers, (iii) closed-form link spectra in every sector (note 170), and (iv) an exact symbolic normal-ordering proof of Identity (Y), $(S+2)^2 = \mathrm{Cas} + 4 - dd^* - Jdd^*J^{-1}$ on 1-forms of $\mathrm{SU}(3)/T^2$ (note 171, [`checks/identity171.py`](https://github.com/mohawksd9sd-maker/sam3-g2-flagcone/blob/main/checks/identity171.py)), together with cited Karigiannis–Lotay cone-theory steps.
   - *Checks 2 and 3 (family-(c) rank and gauge-operator invertibility):* pass numerically **[C]** for all orders $k = 2, \dots, 8$ in every reached sector (up to $(15,15)$ at $k = 8$; smallest relative singular values $0.845$ for family (c) and $0.0031$ for gauge at $k = 8$, sector $(10,10)$). The three tightest gauge sectors ($k = 7$ in $(8,8)$; $k = 8$ in $(9,9)$ and $(10,10)$) are further checked with validated interval-arithmetic bounds on the computed floating-point matrices ($\sigma_{\min} \ge 0.627, 0.289, 0.297$; [`checks/certify_gauge.py`](https://github.com/mohawksd9sd-maker/sam3-g2-flagcone/blob/main/checks/certify_gauge.py)).

### Significance
- **A concrete non-cohomogeneity-one candidate on $C(\mathrm{SU}(3)/T^2)$:** Most explicit constructions of local or global $G_2$ metrics near homogeneous cones rely on cohomogeneity-one symmetry, which reduces the torsion-free PDE to ODEs. By contrast, $\mathrm{U}(2)$-invariance leaves cohomogeneity strictly greater than one, yet still restricts the harmonic expansion to diagonal sectors $(j,j)$ so that exact representation-theoretic control is possible.
- **Exact algebraic mechanism preventing logarithms at all formal orders:** Because $\lambda_1 = (-7 + \sqrt{129})/2$ is quadratic irrational and the link spectrum in every sector $(j,j)$ satisfies the closed-form identity (Y), no integer multiple $k\lambda_1$ ($k \ge 2$) ever collides with an indicial root of $C(F)$. Consequently, the formal expansion carries no logarithmic obstructions from resonances at any order (unlike the rational rate-1 mode on $C(\mathbb{CP}^3)$, where our companion study predicted and confirmed a genuine resonance at order 13 in sector $(4,8)$; doc 11 and [`sam3-g2-cp3cone`](https://github.com/mohawksd9sd-maker/sam3-g2-cp3cone)).
- **Unified machinery across all three nontrivial homogeneous $G_2$ cones:** The same representation-theoretic pencil and finite-check framework has now been carried out across all three nontrivial homogeneous nearly Kähler cones:
  - $C(\mathrm{SU}(3)/T^2)$ (this repository, DOI `10.5281/zenodo.25094186`),
  - $C(\mathbb{CP}^3)$ ([`sam3-g2-cp3cone`](https://github.com/mohawksd9sd-maker/sam3-g2-cp3cone), DOI `10.5281/zenodo.25108130`),
  - $C(S^3 \times S^3)$ ([`sam3-g2-s3s3cone`](https://github.com/mohawksd9sd-maker/sam3-g2-s3s3cone), v1.1.0, DOI `10.5281/zenodo.25254812`).

---

## 3. Methodology in Detail

The work combines exact Lie-theoretic harmonic analysis, symbolic operator algebra, and verified numerical linear algebra, with explicit controls at every computational step.

### Step 1: Homogeneous harmonic analysis on $F = \mathrm{SU}(3)/T^2$ (docs 01–02)
Write $\mathfrak{su}(3) = \mathfrak{t} \oplus \mathfrak{m}$ with $\mathfrak{m} = \mathfrak{m}_1 \oplus \mathfrak{m}_2 \oplus \mathfrak{m}_3$ the three 2-dimensional root spaces and normal homogeneous metric $g = -B/12$. By Frobenius reciprocity, the $V_{(p,q)}$-isotypic component of $k$-forms on $F$ is identified with $\mathrm{Hom}_{T^2}(V_{(p,q)}, \Lambda^k \mathfrak{m}^*) \otimes V_{(p,q)}$. The exterior derivative $d$ and the algebraic $G_2$ linearization $\Theta'(\varphi_C)$ become explicit finite-dimensional matrices on each irreducible representation $V_{(p,q)}$ of $\mathrm{SU}(3)$.

### Step 2: Indicial pencil and gauge fixing (doc 02, doc 08)
Writing $\delta = r\partial_r$, a homogeneous 3-form $\eta = r^\lambda(\alpha + \frac{dr}{r}\wedge\beta)$ satisfies the linearized torsion-free equations $d\eta = 0$, $d(\Theta'\eta) = 0$ if and only if it lies in the kernel of the affine matrix pencil

$$
M(\lambda) = \begin{pmatrix} D_3(\lambda) \\ D_4(\lambda)\Theta' \end{pmatrix} : \Omega^3_W \longrightarrow \Omega^4_W \oplus \Omega^5_W.
$$

Pure-gauge deformations $\mathcal{L}_X \varphi_C$ generated by $W$-equivariant vector fields $X$ contribute a known generic kernel of dimension $d_1 + d_0$. Genuine indicial roots are precisely the values of $\lambda$ where $\dim \ker M(\lambda)$ jumps above the generic pure-gauge dimension. A Weitzenböck bound makes the complete mode list below $\lambda = 4.33$ finite and exhaustive (doc 02).

### Step 3: Symmetry selection and sector reach (doc 03, doc 07, doc 09)
Imposing invariance under $\mathrm{U}(2) = S(\mathrm{U}(1)\times\mathrm{U}(2)) \subset \mathrm{SU}(3)$ and under the $G_2$-automorphism group $S_3 = \langle R_c, \tau \rangle$ isolates $\eta_1 \in V_{(2,2)}$ at $\lambda_1 = (-7+\sqrt{129})/2$. Because a $\mathrm{U}(2)$-invariant vector exists in $V_{(p,q)}$ if and only if $p = q$, every nonlinear product of $\mathrm{U}(2)$-invariant forms remains inside the diagonal sectors $(j,j)$, with $j \le 2k$ at formal order $k$. In the trivial sector $(0,0)$, $\mathbb{Z}_3$-invariance forces the nonlinear source to be exactly closed at every order (doc 07 **[P]**).

### Step 4: Order-by-order recursion and all-orders reduction (docs 05–08)
At order $k$, expanding $\Theta(\varphi_C + \sum_{m \ge 1} t^m \eta_m)$ produces an inhomogeneous linear system

$$
M(k\lambda_1)\,\eta_k = \begin{pmatrix} 0 \\ -D_4(k\lambda_1)\, S_k \end{pmatrix},
$$

where $S_k$ is a polynomial in $\eta_1, \dots, \eta_{k-1}$. Through order $k = 5$, we form $S_k$ explicitly and solve the linear system directly (doc 05 **[C]**). For general $k$, Lemma A (Kronecker log lemma, doc 06 **[P]**) and Lemma B (the $G_2$ identity rows annihilate every nonlinear source, doc 06 **[P]**), together with the generic-weight counting argument (Hypothesis $H_i$, doc 08 **[P]** given Karigiannis–Lotay's generic-kernel input (K)), reduce solvability at order $k$ to three finite checks at $\lambda = k\lambda_1$: (1) non-resonance, (2) full rank of family-(c) $G_2$ rows, and (3) invertibility of the gauge-fixing operator.

### Step 5: Exact proof of non-resonance for all $k \ge 2$ (doc 09; notes 170–171)
Using the link operator algebra on $\mathrm{SU}(3)/T^2$, note 170 decomposes the link spectrum in every sector into three branches, two of which are obtained in closed form immediately and never hit $k\lambda_1$ ($k \ge 2$). The remaining branch is controlled by Identity (Y), $S_-^2 = c + 4$, which note 171 proves identically for *all* sectors via the universal operator identity $(S+2)^2 = \mathrm{Cas} + 4 - dd^* - Jdd^*J^{-1}$ on 1-forms, verified symbolically by exact normal ordering in the universal enveloping algebra ([`checks/identity171.py`](https://github.com/mohawksd9sd-maker/sam3-g2-flagcone/blob/main/checks/identity171.py) **[P]**), with sector-by-sector matrix realisations confirming agreement in 6 sectors ([`checks/validate171.py`](https://github.com/mohawksd9sd-maker/sam3-g2-flagcone/blob/main/checks/validate171.py) **[C]**) and full link spectra reproduced with multiplicities in 26 sectors ([`checks/closed170.py`](https://github.com/mohawksd9sd-maker/sam3-g2-flagcone/blob/main/checks/closed170.py) **[C]**).

---

## 4. Connection to Convergence (Phases 1–4)

Formal unobstructedness at all orders does *not* by itself prove that the power series $\varphi = \varphi_C + \sum_{k \ge 1} t^k \eta_k$ converges on a neighbourhood $0 < r < r_0$ of the cone vertex. Following the formal all-orders work on the three cones, we carried out a multi-phase convergence investigation (Phases 1–4; detailed in [`docs/13_convergence_and_small_divisors.md`](https://github.com/mohawksd9sd-maker/sam3-g2-flagcone/blob/main/docs/13_convergence_and_small_divisors.md) and archived for $C(S^3 \times S^3)$ in [`sam3-g2-s3s3cone`](https://github.com/mohawksd9sd-maker/sam3-g2-s3s3cone) v1.1.0, DOI `10.5281/zenodo.25254812`):

1. **Flag-cone small-divisor scan to $j \le 10^7$ [C] ([`docs/13_convergence_and_small_divisors.md`](https://github.com/mohawksd9sd-maker/sam3-g2-flagcone/blob/main/docs/13_convergence_and_small_divisors.md) §2):** Even though $k\lambda_1$ never equals an indicial root on $C(F)$, it can approach roots closely as $k$ grows. Scanning $\mathrm{dist}(j\lambda_1, \text{nearest root})$ across reachable diagonal sectors $(m,m)$ for $j = 2, \dots, 10^7$ gives $\min \mathrm{dist} = 4.8429 \times 10^{-8}$ (at $j = 1{,}786{,}683$), $\min(j\cdot\mathrm{dist}) = 0.0865$, and a running-minimum scaling slope of $-0.917$, consistent with $O(1/j)$ equidistribution. Thus a naive term-by-term Cauchy majorant using worst-case operator norms (Route A) faces small divisors.
2. **Companion nonlinear recursion and Route B on $C(S^3 \times S^3)$ [C / O] ([`sam3-g2-s3s3cone`](https://github.com/mohawksd9sd-maker/sam3-g2-s3s3cone) v1.1.0, doc 11; DOI `10.5281/zenodo.25254812`):** On the companion cone $C(S^3 \times S^3)$ (which has an analogous irrational lowest mode $\lambda_1 = (-7+\sqrt{97})/2$ and $K$-invariant reduction), we extended the worst-case operator norm study $\|T_j\|$ to $j \le 60$ (confirming Route A does not close in the model tested: $\|T_j\|_{\max}\cdot\mathrm{dist}_j / j \in [1.474, 2.849]$) and then computed the *actual* nonlinear recursion directly to order $N = 23$:
   - The worst-case small-divisor amplification **never materializes** in the actual coefficients: at all six near-resonant levels ($\mathrm{dist} < 0.45$), the actual gain is only $0.011\%$ to $0.34\%$ of $\|T_N\|$ (at $N = 23$, $\|T\| = 494.62$ vs. actual gain $0.053$, a $9300\times$ suppression).
   - Coefficient ratios $\|\eta_N\|/\|\eta_{N-1}\|$ grow from $1.6188$ ($N=10$) to $1.7581$ ($N=23$) with shrinking increments ($+0.0135$ down to $+0.0082$), which **neither proves nor refutes** convergence.
   - To bypass small divisors altogether, **Route B** replaces term-by-term inversion with a fixed-point problem in weighted $b$-Sobolev spaces $H^k_\mu$ on a single non-indicial Mellin line $\mathrm{Re}\,\lambda = \mu$ (Lockhart–McOwen theory). On $C(S^3 \times S^3)$, the exact-cone Mellin resolvent is bounded on the line ($\sup \|T(2\lambda_1 + i\tau)\| = 4.0008$ over $a = 2, \dots, 60$), reducing local existence to three explicit open lemmas: **Lemma A** (uniform large-Casimir resolvent bound), **Lemma NB** (nonlinear admissibility with a cutoff), and **Lemma K** (explicit algebra constant in $H^k_\mu$).
3. **What this means for $C(\mathrm{SU}(3)/T^2)$:** The structural lesson is directly relevant to the flag cone: Route A (naive term-by-term bounds) faces the same $O(1/j)$ small-divisor phenomenon on $C(F)$ (confirmed to $j \le 10^7$), whereas Route B (fixed-point on a non-indicial Mellin line $\mathrm{Re}\,\lambda = \mu$) avoids small divisors by construction. Running the dedicated Route B Mellin resolvent scan and high-order nonlinear recursion on $C(F)$ itself — and proving Lemmas A, NB, K — remains **[O]**.

---

## 5. Honest Limitations and Open Problems

Nothing in this repository constructs or claims a complete $G_2$ metric, a conically singular $G_2$ manifold, or a proof of convergence. Specifically, the following remain **[O]**:

1. **Checks 2 and 3 for $k \ge 9$ on $C(F)$:** Non-resonance (check 1) is proven **[P]** for all $k \ge 2$, but family-(c) rank and gauge invertibility are verified numerically only through $k = 8$. An analytic proof for all $k$ is open.
2. **Convergence of the formal series on $C(F)$ (and on $C(S^3 \times S^3)$):** Open. On $C(S^3 \times S^3)$, Route B is reduced to Lemmas A, NB, and K; on $C(F)$, the analogous Route B resolvent computation and lemmas have not yet been executed.
3. **Local and global existence of a CS $G_2$ manifold:** Even if local convergence near $r = 0$ is proved via Route B, extending a local torsion-free $G_2$-structure to a complete or compact conically singular $G_2$ manifold (or gluing it into a global manifold) is a separate global problem and is not addressed.
4. **Other modes and mixed-rate seeds:** Other modes in the mode list (doc 02) and multi-mode expansions are open.
5. **External review:** Independent expert verification of the flagged inputs (doc 04 §3, doc 08 §8, doc 10 §3) is welcomed.
