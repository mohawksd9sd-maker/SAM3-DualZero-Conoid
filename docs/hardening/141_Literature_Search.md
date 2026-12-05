# Doc 141 — Literature search: has this rate-1 mode of the Atiyah–Witten cone been studied before?

**Originator: Shawn Dykes.** Search date: 5 December 2026 (America/Chicago). This is a literature search, not a new calculation. It follows the third-order result of docs 137c–137d.

## Question

On the Atiyah–Witten G₂ cone (the cone over nearly Kähler CP³, equivalently the SU(2)-twistor / Bryant–Salamon R⁴-bundle-over-S⁴ asymptotic cone, in the M-theory / IIA D6 picture), a rate-1 “squashing” deformation mode survives a formal power-series expansion at second and third order: there is no obstruction, and no logarithm is needed, including in the resonant (2,2) sector (docs 137c and 137d). In Shawn Dykes’s three-cone picture this mode is the boundary condition at the two-brane crossing point E1.

The question asked here is whether **this exact combination** has appeared before:

> a rate-1 squashing mode of the Atiyah–Witten cone, unobstructed through third order in a local formal expansion, used as a brane-crossing boundary condition.

## Sources and method

Searches were run on 5 December 2026 in:

- **arXiv**, via the export API and by fetching abstract pages and full text (ar5iv HTML and PDFs, converted and searched).
- **INSPIRE HEP**, via the public API and web search of inspirehep.net. Many title-string API queries returned empty for query-syntax reasons; hits that were obtained, and papers found by other routes, were then fetched from arXiv or publisher pages.
- **Semantic Scholar**, via web search. The Semantic Scholar API returned HTTP 429 (rate limited) and was not used as a primary source.
- **Google Scholar**, via web search snippets only (the Scholar pages themselves were not scraped).

Query terms included: deformations and squashing of the Atiyah–Witten cone or of G₂ cones over CP³ and the flag F_{1,2} = SU(3)/T²; conically singular G₂ manifolds and their deformation theory (Karigiannis, Lotay, Karigiannis–Lotay); Foscolo–Haskins–Nordström ALC / asymptotically locally conical G₂ metrics (B₇, D₇ families); Bogoyavlenskaya; Atiyah–Witten “M-theory dynamics on a manifold of G₂ holonomy”; Acharya–Witten; Cvetič–Gibbons–Lü–Pope squashed G₂ metrics; higher-order obstruction / nonlinear deformation of G₂ cones; brane crossing / transitions modelled by G₂ cone deformations; “three cones” or triple-cone M-theory constructions; and the more specific phrases “rate-1”, “rate 1”, “squashing mode”, “formal power series”, and “r³ log”.

Full texts of the papers listed below were then searched for those phrases and for related terms (obstruction, logarithm, third order, two-brane, three cone, Hitchin map). **Only papers whose abstracts or texts were actually fetched and checked are listed.** Citations were not invented from memory.

## Verdict (plain language)

Several of the **ingredients** are standard and well documented: the Atiyah–Witten cone itself and its Bryant–Salamon smoothing; the interpretation of that cone as two D6-branes crossing at supersymmetric angles; the three-branch story for the *flag* cone (a different cone); the linear deformation theory of G₂ conifolds; the second-order rigidity of the flag cone as a nearly Kähler manifold; and large families of ALC G₂ metrics, including ones with squashed bolts.

The **specific claim** — that a rate-1 squashing mode of the Atiyah–Witten cone is unobstructed through third order in a local formal expansion, and that this mode is used as a boundary condition at a two-brane crossing in a three-cone picture — **was not found in the sources searched.**

That is not a proof that no such discussion exists anywhere. It is a report on the sources and papers that were actually searched and read.

## Ingredients that are known

These pieces appear clearly in the papers fetched:

1. **The cone and its smoothing.** Bryant–Salamon constructed the complete G₂ metric on the bundle of anti-self-dual 2-forms over S⁴, asymptotic to the cone over nearly Kähler CP³, at rate −4. Atiyah–Witten analysed M-theory on this cone and on the two other homogeneous G₂ cones (over the flag SU(3)/U(1)² and over S³×S³).
2. **The two-brane picture.** Atiyah–Witten, and later Gukov–Tong, identify the CP³ cone (after the natural circle quotient) with two D6-branes in R⁶ meeting at supersymmetric angles. The Bryant–Salamon smoothing corresponds to the branes recombining. This is the conical limit of the crossing that docs 136–137 call E1, *when the M-theory circle is infinitely large*.
3. **The flag cone and three branches, not three cones in one space.** Atiyah–Witten and Acharya–Witten describe the cone over the flag manifold, its three classical smoothing branches related by a triality, and chiral matter at such singularities. That is three ways to smooth *one* flag cone, not a compact G₂ space containing three conical points.
4. **Linear deformation theory of G₂ conifolds.** Karigiannis–Lotay give the framework used in docs 137b–137d: homogeneous modes, rates, obstruction spaces from the spectrum of the link, and the possibility of log terms at critical rates. They prove local rigidity of the Bryant–Salamon manifolds as *asymptotically conical* spaces (deformations that stay asymptotic to a *fixed* cone). They also record that the nearly Kähler structure on CP³ has no infinitesimal deformations, while the flag has a space of infinitesimal nearly Kähler deformations. They set up the nonlinear map Θ, but they do not compute the quadratic or cubic obstruction for a specific positive-rate mode of the Atiyah–Witten cone.
5. **Second-order obstruction on the flag, rigidity of CP³ as a nearly Kähler manifold.** Moroianu–Nagy–Semmelmann identify infinitesimal nearly Kähler deformations with a Laplace eigenspace on the link. Foscolo proves that every infinitesimal nearly Kähler deformation of the flag F₃ = SU(3)/T² is obstructed at second order, and that CP³ (and S³×S³) are rigid as nearly Kähler manifolds. Docs 115–116 already reproduced the flag result. This concerns deformations of the *link’s* nearly Kähler structure, which is not the same object as a rate-1 homogeneous G₂ 3-form mode on the cone.
6. **Squashed cohomogeneity-one G₂ and Spin(7) metrics, and ALC families.** Cvetič–Gibbons–Lü–Pope, Brandhuber–Gomis–Gubser–Gukov, Bogoyavlenskaya, Bazaikin–Bogoyavlenskaya, and Foscolo–Haskins–Nordström construct or prove existence of AC and ALC metrics with squashing parameters (B₇, C₇, D₇ and later families). “Squashing” in that literature is a homogeneous shape parameter of a bolt or of a principal orbit, often for metrics on S³×R⁴ or for Spin(7) metrics with a CP³ bolt. It is not a formal third-order expansion of a rate-1 tip mode of the Atiyah–Witten cone.
7. **The circle quotient of the Atiyah–Witten cone.** Acharya–Bryant–Salamon give closed formulae for the geometry of R⁶ as a singular U(1) quotient of the cone R⁺×CP³. That is the IIA reduction, not a higher-order deformation calculation.
8. **Compact G₂ spaces with isolated conical singularities.** Karigiannis’s desingularization theorem, Schiemanowski’s topological work, and Sá Earp–Stein (2025) all work in a setting where such compact conifolds would be used. The fetched papers do not exhibit an example of a compact G₂-holonomy space with isolated conical singularities.

## Closest prior work

The five closest papers among those fetched, in descending order of closeness to the specific claim, are:

1. [Spiro Karigiannis and Jason Lotay, *Deformation theory of G₂ conifolds*, arXiv:1212.6457, Comm. Anal. Geom. 28 (2020)](https://arxiv.org/abs/1212.6457). This is the linear theory and the spectral analysis on the CP³ link that docs 137b–137d use. It discusses obstruction spaces and log terms in general, and the rigidity of Bryant–Salamon as AC manifolds. It does not compute the second- or third-order obstruction for the rate-1 squashing mode.
2. [Michael Atiyah and Edward Witten, *M-theory dynamics on a manifold of G₂ holonomy*, arXiv:hep-th/0107177, Adv. Theor. Math. Phys. 6 (2002)](https://arxiv.org/abs/hep-th/0107177). This is the source of the cone, of the two-D6 crossing, and of the three-branch flag story. It does not analyse homogeneous tip modes or a formal expansion through third order.
3. [Lorenzo Foscolo, *Deformation theory of nearly Kähler manifolds*, arXiv:1601.04400, J. Lond. Math. Soc. (2017)](https://arxiv.org/abs/1601.04400). This is the closest *nonlinear, second-order* obstruction calculation, but it is for nearly Kähler deformations of the *flag* link, not for a rate-1 G₂ mode of the CP³ cone.
4. [Lorenzo Foscolo, Mark Haskins and Johannes Nordström, *Infinitely many new families of complete cohomogeneity one G₂-manifolds*, arXiv:1805.02612, J. Eur. Math. Soc. 23 (2021)](https://arxiv.org/abs/1805.02612), together with their [2017 construction from AC Calabi–Yau 3-folds (arXiv:1709.04904)](https://arxiv.org/abs/1709.04904) and the [2026 ALC paper (arXiv:2604.14704)](https://arxiv.org/abs/2604.14704). These are the global ALC existence and moduli setting in which a finite-circle version of the crossing would live. They do not treat the local rate-1 tip expansion of the Atiyah–Witten cone.
5. [M. Cvetič, G. W. Gibbons, H. Lü and C. N. Pope, *Cohomogeneity one manifolds of Spin(7) and G(2) holonomy*, arXiv:hep-th/0108245, Phys. Rev. D 65 (2002)](https://arxiv.org/abs/hep-th/0108245). This is the main “squashing” paper in the physics literature, including a squashed-CP³ parameter in related Spin(7) ALC metrics. The expansions there are short-distance Taylor series for cohomogeneity-one ODE metrics, not a Hitchin-map obstruction calculation for a rate-1 mode of the 7-dimensional Atiyah–Witten cone.

A close sixth, geometrically, is [Acharya, Bryant and Salamon, *A circle quotient of a G₂ cone*, arXiv:1910.09518](https://arxiv.org/abs/1910.09518).

## Papers examined

Each entry is a paper whose abstract or text was fetched. The last column is a one-line note on closeness to the specific claim.

| Year | Title | Authors | Link | How close |
|---|---|---|---|---|
| 2001 / 2002 | M-theory dynamics on a manifold of G₂ holonomy | Michael Atiyah, Edward Witten | https://arxiv.org/abs/hep-th/0107177 | Introduces the CP³ cone, the two-D6 crossing, and the three branches of the flag cone. No tip-mode expansion. |
| 2001 | Chiral fermions from manifolds of G₂ holonomy | Bobby Acharya, Edward Witten | https://arxiv.org/abs/hep-th/0109152 | Chiral matter from isolated G₂ singularities, including constructions related to the flag cone. Not a deformation calculation on the Atiyah–Witten cone. |
| 2001 | Gauge theory at large N and new G₂ holonomy metrics | Andreas Brandhuber, Jaume Gomis, Steven S. Gubser, Sergei Gukov | https://arxiv.org/abs/hep-th/0106034 | Constructs an explicit ALC G₂ metric and proposes the B₇ family (M-theory lift of D6-branes on the deformed conifold). Different topology; no AW-cone rate-1 analysis. |
| 2001 / 2002 | Cohomogeneity one manifolds of Spin(7) and G(2) holonomy | M. Cvetič, G. W. Gibbons, H. Lü, C. N. Pope | https://arxiv.org/abs/hep-th/0108245 | Squashed-CP³ and other cohomogeneity-one AC/ALC metrics, including Spin(7) examples. Not the formal third-order G₂-cone mode. |
| 2001 / 2003 | Orientifolds and slumps in G₂ and Spin(7) metrics | M. Cvetič, G. W. Gibbons, H. Lü, C. N. Pope | https://arxiv.org/abs/hep-th/0111096 | Numerical C₇-type ALC metrics with a squashed T^{1,1} bolt. S³×S³ orbits, not the AW cone. |
| 2001 / 2002 | M-theory conifolds | M. Cvetič, G. W. Gibbons, H. Lü, C. N. Pope | https://arxiv.org/abs/hep-th/0112098 | The D₇ family: ALC G₂ metrics with a squashed S³ bolt, related to the resolved conifold. Not the CP³ cone. |
| 2001 / 2002 | A G₂ unification of the deformed and resolved conifolds | M. Cvetič, G. W. Gibbons, H. Lü, C. N. Pope | https://arxiv.org/abs/hep-th/0112138 | First-order system unifying B₇ and D₇, plus a squashed-T^{1,1} family. Again S³×S³ orbits. |
| 2002 | D-brane probes of special holonomy manifolds | Sergei Gukov, David Tong | https://arxiv.org/abs/hep-th/0202126 | Probe confirmation of Atiyah–Witten: two D6-branes for the CP³ cone, three for the flag cone. No higher-order cone deformations. |
| 2006 / 2008 | Deformations of nearly Kähler structures | Andrei Moroianu, Paul-Andi Nagy, Uwe Semmelmann | https://arxiv.org/abs/math/0611223 | Linear identification of infinitesimal nearly Kähler deformations with a Laplace eigenspace (abstract fetched). Input to the rigidity statements, not a G₂-cone rate-1 calculation. |
| 2008 / 2009 | Desingularization of G₂ manifolds with isolated conical singularities | Spiro Karigiannis | https://arxiv.org/abs/0807.3346 | Gluing of AC G₂ manifolds into a compact CS G₂ space, with topological obstructions. Assumes the existence of such CS spaces; does not analyse the AW rate-1 mode. |
| 2012 / 2020 | Deformation theory of G₂ conifolds | Spiro Karigiannis, Jason Lotay | https://arxiv.org/abs/1212.6457 | The linear theory, rates, obstruction spaces, log terms, and AC rigidity of Bryant–Salamon. Closest analytic framework; no cubic calculation for the rate-1 mode. |
| 2013 | Complete Riemannian G₂ holonomy metrics on deformations of cones over S³×S³ | Ya. V. Bazaikin, O. A. Bogoyavlenskaya | https://arxiv.org/abs/1301.6379 | ODE deformations of the S³×S³ cone, producing complete G₂ metrics. Different cone. |
| 2013 | On a new family of complete G₂-holonomy Riemannian metrics on S³×R⁴ | O. A. Bogoyavlenskaya | https://link.springer.com/article/10.1134/S0037446613030075 | Proves existence of the one-parameter B₇ family (abstract fetched from the publisher page). ALC metrics on S³×R⁴, not the AW cone. |
| 2016 / 2017 | Deformation theory of nearly Kähler manifolds | Lorenzo Foscolo | https://arxiv.org/abs/1601.04400 | Second-order obstruction of all infinitesimal nearly Kähler deformations of the flag; rigidity of CP³ as nearly Kähler. Closest nonlinear obstruction result, but for a different object. |
| 2017 / 2021 | Complete non-compact G₂-manifolds from asymptotically conical Calabi–Yau 3-folds | Lorenzo Foscolo, Mark Haskins, Johannes Nordström | https://arxiv.org/abs/1709.04904 | Analytic construction of ALC G₂ metrics as circle bundles over AC Calabi–Yau 3-folds, including a formal power series in the circle size. Global ALC method, not the AW tip mode. |
| 2018 / 2021 | Infinitely many new families of complete cohomogeneity one G₂-manifolds | Lorenzo Foscolo, Mark Haskins, Johannes Nordström | https://arxiv.org/abs/1805.02612 | Existence of B₇, D₇, C₇ and infinitely many further AC/ALC families. The intended global home of a finite-circle crossing, not the local third-order tip calculation. |
| 2019 / 2020 | A circle quotient of a G₂ cone | Bobby Samir Acharya, Robert L. Bryant, Simon Salamon | https://arxiv.org/abs/1910.09518 | Explicit geometry of the U(1) quotient of the cone R⁺×CP³, giving R⁶. The IIA reduction of the AW cone, not a rate-1 expansion. |
| 2020 / 2021 | New G₂-conifolds in M-theory and their field theory interpretation | Bobby Samir Acharya, Lorenzo Foscolo, Marwan Najjar, Eirik Eik Svanes | https://arxiv.org/abs/2011.06998 | Uses the FHN construction to produce new G₂-conifold backgrounds and a field-theory reading. Not the AW rate-1 mode, and not a three-cone compactification. |
| 2022 | Topology of asymptotically conical Calabi–Yau and G₂ manifolds and desingularization of nearly Kähler and nearly G₂ conifolds | Lothar Schiemanowski | https://arxiv.org/abs/2205.15922 | Topology and desingularization in the AC / nearly Kähler and nearly G₂ setting. No AW rate-1 calculation. |
| 2023 | Coulomb and Higgs phases of G₂-manifolds | Bobby Samir Acharya, Daniel Andrew Baldwin | https://arxiv.org/abs/2309.12869 | Physical reading of Joyce–Karigiannis orbifold resolutions as Coulomb and Higgs branches. Orbifold singularities, not the AW cone’s rate-1 mode. |
| 2025 | Isolated singularities in G₂-structures with torsion | Henrique Sá Earp, Jakob Stein | https://arxiv.org/abs/2506.15482 | Isolated conical singularities for G₂-structures *with torsion*. Notes the absence of constructed compact torsion-free G₂-conifolds. Not a deformation of the AW cone. |
| 2026 | Complete noncompact G₂-manifolds with ALC asymptotics | Lorenzo Foscolo, Mark Haskins, Johannes Nordström | https://arxiv.org/abs/2604.14704 | A general existence and moduli theory for ALC G₂-manifolds (preprint 16 April 2026; full text fetched). Relevant to a later global solve of E1; the rate-1 AW tip expansion and brane-crossing boundary condition were not found in the text. |

The original Bryant–Salamon construction, *On the construction of some complete metrics with exceptional holonomy*, Duke Math. J. 58 (1989), 829–850, is described consistently in the papers above (in particular Atiyah–Witten, Karigiannis–Lotay, and Foscolo–Haskins–Nordström). The 1989 paper itself was not fetched.

Abstracts only, not full text, were also fetched for Moroianu–Nagy–Semmelmann (above) and for the Bogoyavlenskaya 2013 publisher page. Related abstracts for nearly G₂ deformation theory (for example Nagy–Semmelmann, arXiv:2007.01657, and Dwivedi–Singhal, arXiv:2007.02497) were seen in arXiv API output; those papers treat nearly G₂ structures, not torsion-free deformations of the Atiyah–Witten cone, and their full texts were not used for the verdict.

## What was not found in the sources searched

The following were **not found in the sources searched**:

- A computation showing that a rate-1 (or “squashing”) homogeneous torsion-free mode of the Atiyah–Witten / C(CP³) cone is unobstructed at second or third order, or that a logarithm is or is not needed at the resonant rate-3 / (2,2) sector.
- Use of that mode as a boundary condition at a two-brane crossing in a three-cone, or triple-cone, G₂ or M-theory construction.
- A compact G₂-holonomy manifold containing three isolated conical singularities (or even one); the fetched papers discuss this as an open existence problem.
- The phrases “three cones”, “triple cone”, “three conical”, “brane cross”, “two-brane”, “swap-even”, or “tip mode” in the fetched full texts, in the sense of Shawn’s three-cone picture. Atiyah–Witten’s “three branches” are three smoothings of one flag cone.

Karigiannis–Lotay do use “rate λ = 1” for homogeneous forms on a general G₂ cone (for example in their analysis of harmonic 1-forms). That is the same rate language, but it is linear spectral theory, not a third-order check of the squashing mode of docs 137b–137d.

## Translation and assumptions

**(1) Mapping.**

- “This exact combination has been done before” means: a published paper among those fetched states, in substance, that a rate-1 homogeneous torsion-free deformation of the Atiyah–Witten cone (cone over nearly Kähler CP³) admits a formal expansion through third order without obstruction or log terms, and that this mode is used as a boundary condition for a two-brane crossing in a three-cone picture.
- “Squashing” in the physics papers usually means a homogeneous metric parameter on a bolt or orbit. “Rate-1 squashing mode” in docs 137b–137d means a specific homogeneous G₂ 3-form deformation of the cone, in the 14-dimensional irrep (2,0), at rate 1, invariant under U(2) and even under the brane swap. These are not automatically the same object.
- A nearly Kähler deformation of the link (Foscolo; Moroianu–Nagy–Semmelmann; Karigiannis–Lotay §6) would change the cone’s cross-section. A rate-1 mode is a different homogeneous degree. Karigiannis–Lotay’s rigidity of Bryant–Salamon is rigidity as an *asymptotically conical* manifold with a *fixed* cone at infinity, which is again a different question.

**(2) Assumptions this search adds.**

- [A] Only the sources listed above, on 5 December 2026, were searched. Books, talks without a fetched paper, and papers that did not appear in these searches were not examined.
- [A] A paper is counted only if its abstract or text was fetched.
- [AN] Keyword search of converted PDF/HTML can miss a claim that uses different language. The closest papers were also read in the relevant sections, not only keyword-matched.

**(3) What depends on what.**

- The verdict “not found in the sources searched” depends on all of the above. It does not say the claim is new in an absolute sense, and it does not say the third-order result of doc 137d is significant by itself.

## Limits of the search, and open doors

- Semantic Scholar’s API was rate-limited. Google Scholar was not scraped. INSPIRE’s API was only partly usable.
- The 1989 Bryant–Salamon paper and some older journal versions were not fetched in full.
- This search does not replace the remaining mathematical doors: fourth and higher orders (doc 137e criteria are already on the branch), other tip modes switched on together, the global ALC solve of E1, and a check of whether the combination has appeared in a source not listed here.

Negatives in this document mean **not found in the sources searched**, never “does not exist”.
