### (a) Ellipticity / indicial roots / window

- **Casimir bound [P].** Window W = (lam1, 2 lam1] = (1.424429, 2.848858].
  - A gamma-root (lam+3)(lam+4) = c lies in W only if c < (2lam1+3)(2lam1+4) = 40.058.
  - A T-singular rate c = 4(lam+1)(lam+3) lies in W only if c < 4(2lam1+1)(2lam1+3) = 90.046.
  - Since sum a(a+2) = sum a^2 + 2s >= s^2/3 + 2s (Cauchy-Schwarz, s = a+b+c), we get c >= 1.5(s^2/3 + 2s). This exceeds 90.046 as soon as s >= 11 (exact minima: s=11 gives 94.5, s=18 gives 216, s=20 gives 261).
  - Any label >= 7 also gives c >= 94.5.
  - Hence **no sector with a+b+c >= 11 (in particular none with a+b+c > 18) can have a gamma-root or a T-singular rate in W.**
  - Both root equations have only real roots for c >= 0, so there are no complex indicial roots of these types.
- **Exact list [V] (Phase 3 pencil scan, all sectors with sum <= 18).** The only genuine roots in W are 2.520797 in (4,0,0) and 2.764982 in (3,2,1). Casimir candidates in W of even sum are (2,2,2) [2.5208], (3,2,1) and (4,0,0). The pencil shows no kernel in (2,2,2). T-singular candidates produce no rank drop of M.
- **K-family [P].** r(a) = (-7 + sqrt(1+12a(a+2)))/2 gives r(2) = lam1 and r(4) = 5 > 2 lam1. So the K-reduced problem has **no** root in W, and the gap at mu = 2 lam1 is min(mu - lam1, 5 - mu) = 1.4244.
- **Needed for full [P]:** Lemma R-completeness. Phase 2 Lemma R proves that genuine roots are gamma-roots. That M(lam) degenerates **only** at gamma-roots or T-singular rates is [V] (sum <= 18, K-family a <= 120), not proved for all sectors.

### Mellin / Plancherel resolvent on the exact cone [V]

- d and Theta' are scale covariant: L(r^lam u) = r^(lam-1) M(lam) u.
- So on the exact cone the min-norm solution operator acts as the Mellin multiplier T(lam) = M(lam)^+ [0; -D4(lam)] on Z = ker T_G2 D4(lam), sector by sector.
- Its norm on r^mu-weighted L2 is N(mu) = sup over tau and sectors of ||T(mu + i tau)|| [P, Plancherel].
- T is order 0 and block-diagonal in (sector, tau). So the same bound holds on b-Sobolev H^k_mu defined by the multiplier (1+tau^2+c)^(k/2) [P]. This norm is equivalent to the usual one up to constants, which are not computed.

Grid: tau in [0,40] (103 points) plus 5 negative tau.

K-family, a = 2..60:

| mu | N(mu) | attained | (mu - lam1) N(mu) | per-a sup at a = 4, 6, 10, 20, 40, 60 |
|---|---|---|---|---|
| 1.6000 | 28.4094 | a=2, tau=0.0 | 4.99 | 2.122, 1.439, 1.156, 1.040, 1.010, 1.005 |
| 1.9726 | 9.4611 | a=2, tau=0.0 | 5.19 | 2.413, 1.523, 1.181, 1.046, 1.012, 1.005 |
| 2.1366 | 7.4106 | a=2, tau=0.0 | 5.28 | 2.566, 1.564, 1.193, 1.049, 1.013, 1.006 |
| 2.4000 | 5.5648 | a=2, tau=0.0 | 5.43 | 2.855, 1.635, 1.214, 1.054, 1.014, 1.006 |
| 2.7000 | 4.3962 | a=2, tau=0.0 | 5.61 | 3.269, 1.726, 1.239, 1.060, 1.015, 1.007 |
| 2.8489 | 4.0008 | a=2, tau=0.0 | 5.70 | 3.518, 1.775, 1.252, 1.063, 1.016, 1.007 |

Observations:
- The supremum is always at a = 2, tau = 0.
- (mu - lam1) N(mu) stays between 4.99 and 5.70, which is consistent with a simple pole at lam1.
- Per-sector sups decrease monotonically toward 1 as a grows.

General even sectors (labels sum <= 18, 97 non-empty sectors):
- mu = 1.9726: N(mu) = 10.4708 at (4, 0, 0), tau = 0. Next largest: (2, 2, 0) 9.461; (3, 2, 1) 7.417; (3, 3, 0) 4.902. The per-sector sup is attained at tau = 0 in 96 of 97 sectors (the exception, (2, 0, 0), has its sup at tau = 7.25 but is not the maximum).
- mu = 2.2: N(mu) = 18.2190 at (4, 0, 0), tau = 0. Next largest: (3, 2, 1) 10.579; (2, 2, 0) 6.851; (3, 3, 0) 6.076. The per-sector sup is attained at tau = 0 in 96 of 97 sectors (the exception, (2, 0, 0), has its sup at tau = 1.65 but is not the maximum).
- These are for the full (non-K) problem between lam1 and the first non-K window root 2.520797. Raising mu from 1.9726 to 2.2 roughly doubles the (4,0,0) contribution (10.47 to 18.22) as mu approaches 2.5208. This is why the full problem has a narrower usable window than the K-reduced one.

### (b) Fredholm property and index

- [P, conditional on the gauge lemma G below] On the exact cone with mu not an indicial root, a Mellin multiplier with uniformly bounded inverse on the line gives an isomorphism in H^k_mu. Lockhart-McOwen then gives Fredholmness on the truncated cone, with the index jumping across a root by the dimension of its kernel.
- K-reduced: the index changes by exactly 1 across lam1 (one K-invariant vector in (2,2,0)) and by 0 across all of (lam1, 5).
- [O] Lemma G (elliptic gauge): the min-norm gauge used sector-wise equals, up to bounded operators, an elliptic gauge-fixed system (e.g. d*-type slice for the diffeomorphism action). Sector-wise it is implemented and bounded (table above). Equivalence with a differential slice is not proved.

### (c) Nonlinear remainder, weights, contraction

- **Pointwise constants [V].** These are at phi_C, in the orthonormal 35-dim basis:
  - |phi_C| = sqrt 7 = 2.645751, and ||Theta'(phi_C)|| = 4/3.
  - sup over |u|=1 of |Theta''(u,u)| = 1.5582 (power iteration from 1500 starts).
  - So |Q(u)| <= 0.779 |u|^2 + O(|u|^3). Sampled max |Q(u)|/|u|^2 = 0.523, 0.529, 0.520, 0.640 at |u| = 0.05, 0.1, 0.2, 0.3.
- **Weights [P].** On r <= 1, Q(t eta1 + psi) = O(r^(2 lam1)), and 2 lam1 >= mu for every mu in W. Also Q(psi) = O(r^(2mu)), which is contained in r^mu. So the remainder lands in the weight space.
- **No derivative loss [P].** Q is pointwise algebraic (Theta is algebraic in phi), and T is order 0 from Theta-sources to eta.
- **Cutoff construction.** Take chi = 1 on r <= 1/2, supported in r <= 1, and chi~ = 1 on supp chi. Define F(psi) = -T( chi Q(t chi~ eta1 + psi) ) on the whole exact cone.
  - If the source is admissible, then on {chi = 1} we get d(eta) = 0 and d Theta(phi_C + t eta1 + psi) = 0. That is torsion-free near the tip.
- **Contraction (conditional).** Let K_k be the algebra constant of H^k_mu (k >= 4 > 7/2) and C_H the bilinear norm of Theta'' near phi_C (>= 1.558).
  - F maps the ball of radius rho = t||eta1|| into itself and contracts there if t ||eta1||_{H^k} < 1 / (4 N(mu) K_k C_H).
  - At mu = 2 lam1, with N = 4.0008 and C_H ~ 1.56, this gives **eps0 ~ 0.040 / K_k**.
  - K_k and C_H (bilinear) are not computed, so eps0 is not explicit [O].
- **Formal Lemma B [P, sketch].** If phi_{<N} is closed and d Theta(phi_{<N}) = O(t^N), then the pi7 identity for closed forms, at leading order, gives pi7_{phi_C}(d S_N) = 0. The numerics confirm this to <= 6e-8 through N = 19 and <= 2.6e-6 (mass-weighted) through N = 23. This is why the formal recursion never hits an obstruction.