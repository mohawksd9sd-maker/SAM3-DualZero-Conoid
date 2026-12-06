# SAM-3 / three-cone project: complete summary of every test and finding

**Originator: Shawn Lee Dykes.** No company affiliation.
**Final write-up, 6 December 2026 (America/Chicago).** Covers docs 1–163 (including doc 162 and its addendum 1, and doc 163).
**Status of the work: paused (6 December 2026) until compute funding is available.** Everything reported here used free, local computing. The items that need paid or much larger computing are listed in section 9. They have not been run.

This page gathers every test and finding in one place. For each one it says **why the test was run**, **what came out** (with the exact label registered in advance), and **what that means in plain words**. It adds no new result and changes none. Each verdict is copied from its own doc, and the doc wins if this page and a doc ever disagree. The running status page, with more detail, is [`THREE_CONE_SHAPE_STATUS.md`](THREE_CONE_SHAPE_STATUS.md).

**Bottom line, in one sentence:** *not constructed, not disproven.* No compact G₂ space with Shawn's three cones has been built, here or anywhere else. Many pieces of it have been tested with care, and nothing found so far points against it. **No result on this page is called significant**, because no doc's pre-registered rule supports that word.

## Contents
1. Short technical summary (for experts)
2. Plain-language overview
3. How the tests were run: method and integrity rules
4. The main line, part 1: does the tip hold together? (docs 136–137f, 145, 146, 162, 163)
5. The main line, part 2: previews of the full shape (docs 141–143)
6. The main line, part 3: is anything picking out special positions? (docs 138–140, 144, 147, 152–153, 158–160)
7. The main line, part 4: the "+1", the far region, rigidity and sizes (docs 148–151, 154–157, 161)
8. Earlier work, docs 1–135, by theme
9. Open doors, ranked, and what is waiting for funding
10. How to cite
11. Disclosures and gaps

---

## 1. Short technical summary (for experts)

- **Target.** A compact torsion-free G₂ manifold with three isolated conical points modelled on the Bryant–Salamon cone C(SU(3)/T²) (three D6-branes meeting at angles under a U(1) reduction), related by an S₃/Z₃ pattern. No compact G₂ manifold with isolated conical singularities of any kind is known (Lotay; Sá Earp–Stein). Not constructed, not disproven.
- **Tip analysis (local, formal).** On the Atiyah–Witten cone C(CP³) the rate-1 squashing mode (U(2)-invariant, swap-even; it sits in a 14-dimensional irrep of Casimir 20, doc 142) was continued as a formal expansion. Registered outcomes: `SURVIVES_SECOND_ORDER` (137c), `SURVIVES_THIRD_ORDER` (137d), `SURVIVES_WITH_LOG_4` (137e, with a disclosed deviation; literal rule: UNDETERMINED), `SURVIVES_ORDER_5` (137f, one log power, all 9 checks pass). The log at order 4 sits at the predicted (4,0) resonance.
- **All orders (146).** `PROVEN_CONDITIONAL_ON_H`: a Kronecker-pencil log lemma plus d∘d = 0 and the G₂ identity (ι_Xφ)∧dψ = −(ι_Xψ)∧dφ give continuation to every order inside a log-polynomial ansatz, provided hypothesis H (no further compatibility conditions) holds. H is verified in 28 sectors (21 in doc 146 plus the seven with p+q = 12 in doc 162). Not proven in general.
- **Resonance formula and order 13.** All finite roots satisfy (λ+3)(λ+4) = Casimir (not pre-registered in doc 146). Doc 162 pre-registered its consequence: a root 13 in (4,8) and 12 in (6,6). Both were found (to ~1e-14), but with excess (multiplicity) 3 where the registered CONFIRMED wanted 1, so **no registered label applies** and it was not relabelled. Addendum 1 (POST_HOC) found the 3 to be genuine, semisimple, and tied to "Hom-saturated" sectors. Doc 163 then pre-registered that count rule and it passed on 10 new sectors (Part A `PASS`); an explicit-group detector found `NO_SYMMETRY` among registered candidates in (4,8)/(6,6) (Part B); and `ALL_3_REAL` (Part C).
- **Three-brane (flag cone, doc 145).** The unique S₃-even, U(2)-invariant tip mode at rate (−7+√129)/2 ≈ 2.1789 survives orders 2–4 with pure powers (`SURVIVES_ORDER_4`), and order 5 reads `SURVIVES_ORDER_5` after a pre-registered extended-precision rerun (addendum 4). The same code reproduces Foscolo's obstruction (control).
- **Global behaviour.** Only evidence so far is a low-resolution U(2) cohomogeneity-3 march (143): `UNDETERMINED` and `RESOLUTION_LIMITED`. The real boundary-value solve is paid-scale and not run.
- **The "+1" parameter (docs 121–122) stays conditional.** Docs 148, 151, 156, 157, 161 reduce the far-region assumption to a two-weight (quasi-fibred-boundary-type) problem and show, in a linear brane-tube model at first order in ε, that the window gives exactly the 9 rigid shifts, doc 122's tube boundary terms vanish, and one slow sector must be absent (zero "tail charge", found zero at first order). No G₂ theorem for this setting; order ε² not done.
- **Selection / fourth point (125 line).** Within every framework tested (docs 126–135, 138, 138b, 144, 147, 152, 153, 158–160), x = +1 (a = 0) is the only symmetry-pinned position. x = −1 appears only in toys or with one tuned flux relation and is not selected over x = +1. Parked, not closed.
- **Structure results.** No ODE sector (142); lower-symmetry classes: continuous classes empty conditional on A1, finite classes parked as memory-heavy (150); equal sizes forced in doc 114's toy even with Z₃ dropped (149); second-order block stays obstructed for all tested deformations (154); light-first/twistor and hyperreal readings fit exactly but fix no number (140).
- **Method.** Pre-registration before any code, two independent computations plus must-pass and must-fail controls, add-only edits, disclosed deviations, negatives stated as "not found within the tested framework". All free local compute.

---

## 2. Plain-language overview

### The idea
Shawn's picture has **three zeros**: a "plus zero" (+0), a "minus zero" (−0), and a central point where zero meets infinity (**0∼∞**). The +0 and −0 are mirror images, and the central point joins them.

In geometry this becomes a seven-dimensional shape with **three special points, each shaped like the tip of a cone**, related by a three-fold symmetry. In string/M-theory language, the meeting point is where sheets called branes cross.
- Near a crossing of **two** branes, the space looks like the Atiyah–Witten cone over CP³ (written C(CP³)). The two branes play the roles of +0 and −0, and the place where they meet plays 0∼∞. Doc 140 made this match exact.
- Near a crossing of **three** branes, the space looks like the cone over the "flag manifold" SU(3)/T². That is the three-cone version Shawn ultimately wants.

### Why it would matter
M-theory, the leading candidate for one theory that includes gravity, uses seven-dimensional shapes with a special property called **G₂ holonomy** to turn eleven dimensions into the four we see. Acharya and Witten showed that cone-shaped points in such a space can carry **chiral matter**, the kind of matter the Standard Model is made of. A compact G₂ space with three such cones would be a natural geometric home for "three of something", such as three generations of particles.

The catch: **nobody has ever built a compact G₂ space with isolated cone points of any kind.** The literature says so (Lotay; Sá Earp–Stein 2025), and doc 111 confirms that standard constructions cannot produce one. So even partial progress has to be judged carefully.

### The five headline results
1. **At the tip of the two-brane cone, the lowest way of bending keeps working at every level checked (2 to 5)**, needing only one small extra "log" term at level 4, exactly where predicted.
2. **An argument that it works at every level is proven, if one stated condition (H) holds.** H has held in all 28 cases built.
3. **A prediction made in advance came true in part.** The next special level was predicted at order 13, and it appears there. But it appears three times over, not once as the written rule expected, so it is reported as "no registered label applies". A follow-up rule about the "three" then passed on 10 new cases written down before they were built.
4. **The real three-cone tip passes through level 5** with its one symmetric bending mode and needs no log terms.
5. **Nothing found so far fixes the key free number** (the "fourth point"), and no full finite-size shape has been built. The only global test, a cheap free one, ran out of resolution.

### What has *not* been shown
- **These checks are local.** They look at a tiny neighbourhood of the tip, as a formal series. They do not show that a full finite-size shape exists. That needs a global solve, which is the paid, on-hold step.
- **Nothing forces a specific number yet.** The light-first picture fits the three zeros exactly but fixes no number.
- **The earlier particle-physics programme (docs 1–95)** did not derive the Standard Model's numbers from the conoid geometry (see [`../BOTTOM_LINE.md`](../BOTTOM_LINE.md)).

### How to read the labels
- A label in `CAPITALS` is the exact outcome name registered before the test ran.
- "**Not found within the tested framework**" means exactly that. It is never a proof that something cannot exist, and the door is **parked, not closed**.
- "Conditional" means the result holds if a named assumption holds.
- "**Not significant**" is the doc's own pre-registered call for every result here.

---

## 3. How the tests were run: method and integrity rules

1. **Pre-registration before code.** The question, the possible outcomes, the pass/fail rules and the controls are committed to the repository *before* any code, scratch included. Each doc names the commit.
2. **Two independent ways, plus controls.** Every key number is computed two different ways, often also in high-precision arithmetic. Every test includes a **must-pass** control (a known solution such as Bryant–Salamon, or pure-gauge modes) and a **must-fail** control (random sources, or a known obstruction such as Foscolo's), so a pass is never automatic.
3. **Add-only edits.** Earlier docs are never rewritten. Corrections come as new notes or addenda (for example 137e correcting 137c's precision, and docs 143 and 146 correcting modes listed in 137b).
4. **Deviations disclosed.** When a result misses a pre-registered rule, the literal label is reported next to the explanation. Analyses that were not pre-registered are labelled as such (for example the root formula in doc 146 and addendum 1 of doc 162, which is marked POST_HOC).
5. **Negatives are bounded.** A negative means "not found within the tested framework". The untested frameworks are listed in each doc.
6. **No overclaiming.** Nothing is called significant unless the pre-registered significance rule is met. None has been.
7. **No paid compute without the originator's approval.** None was used.
8. **Credit.** Originator of the line: Shawn Dykes.

---

## 4. The main line, part 1: does the tip hold together? (docs 136–137f, 145, 146, 162, 163)

**The big question behind this section.** To build the full shape, each cone has to be glued into a larger space. A cone can only be glued if it can bend a little at its tip without the equations breaking. So the first thing to test is whether the lowest allowed bend survives, order by order, or whether it hits a blockage (an "obstruction"). Each "level" is one more round of correction to the bend.

### Two-brane cone C(CP³), the rate-1 squashing mode

**Doc 136 — The fully backreacted two-brane crossing, conical limit** ([doc](hardening/136_Backreacted_Two_Brane_Crossing_Conical_Limit.md))
- *Why run:* earlier docs had only a probe-level picture of two branes crossing. Is the exact crossing already known when the M-theory circle is infinitely large?
- *Result:* `CONICAL_LIMIT_EXACT_ALC_OPEN`.
- *Meaning:* yes. In that limit the crossing is exactly the Atiyah–Witten cone on CP³ (two D6-branes at the 60° supersymmetric angles), and its smoothing is the recombined brane. Our earlier probe branches match it.
- *Limits:* the finite-circle version is not built. This is a known solution, newly matched.

**Doc 137 — E1 proper: the crossing with a finite circle** ([doc](hardening/137_E1_Proper_ALC_Two_Brane_Crossing.md))
- *Why run:* the real physical setting has a finite circle far away. Can that be reduced to something simple, such as an ordinary differential equation?
- *Result:* `E1_STRUCTURE_MAPPED_NOT_DECIDED`.
- *Meaning:* no. The most symmetry available, U(1)×Sp(1), still leaves a three-variable partial differential equation. An expansion around the cone was set up instead.
- *Limits:* the full solve is costed at about $20–150 per attempt and was not started.

**Doc 137b — Rate-2 deformations of the cone** ([doc](hardening/137b_Rate2_Deformations_Of_The_AW_Cone.md))
- *Why run:* doc 137's matching condition needed a genuine rate-2 deformation with the circle symmetry. Does one exist?
- *Result:* `NO_GENUINE_RATE2`.
- *Meaning:* none exists. Every rate-2 deformation is a change of coordinates (pure gauge), checked two ways with a provably complete scan. This corrected doc 137. It also listed the allowed tip modes, the lowest being one free coefficient at rate 1.
- *Limits:* later docs found that some modes it lists as genuine are not torsion-free (rates 2.6235 and 3 in doc 143; the rate-5 (6,0) mode in doc 146). Nothing in 137c–137f relied on those.

**Doc 137c — Level 2** ([doc](hardening/137c_Second_Order_Survival_Of_The_Tip_Modes.md))
- *Why run:* the first real test of whether the rate-1 bend can be continued at all, or is blocked at second order like the flag cone's bends are.
- *Result:* `SURVIVES_SECOND_ORDER`.
- *Meaning:* a correction exists in all four sectors the source reaches, with no log terms. Pure-gauge controls pass and random sources fail, so the test can tell.
- *Limits:* local formal expansion at the tip only. Its finite-difference Hessian limited precision (see 137e).

**Doc 137d — Level 3** ([doc](hardening/137d_Third_Order_Survival_Of_The_Tip_Mode.md))
- *Why run:* level 3 is where the rate-3 resonance with a genuine (2,2) mode could create a blockage.
- *Result:* `SURVIVES_THIRD_ORDER`.
- *Meaning:* a correction exists in all six sectors reached. In the resonant sector the blockage coefficient is zero to round-off (about 7e-15 against a source of norm 0.18). No logs needed.
- *Limits:* third order only; only the rate-1 mode switched on; local only.

**Doc 137e — Level 4** ([doc](hardening/137e_Fourth_Order_Survival_Of_The_Tip_Mode.md))
- *Why run:* level 4 had been identified in advance as the place where a genuine (4,0) mode resonates with the source.
- *Result:* `SURVIVES_WITH_LOG_4`. By the literal pre-registered rule the outcome is UNDETERMINED (see limits).
- *Meaning:* a correction exists in 8 of 9 sectors with pure powers (≤ 5e-13, two ways). In the resonant (4,0) sector a pure r⁴ is blocked (share 0.57, also 0.573 in high precision), but r⁴(A + B·log r) solves it (1.1e-14). So a log term appears, exactly at the predicted resonance.
- *Limits:* **disclosed deviation:** reproducing doc 137c's recorded numbers reached 5e-9 against a 1e-10 target, because 137c used a finite-difference Hessian. With exact derivatives the match is 2e-14.

**Doc 137f — Level 5, with logs** ([doc](hardening/137f_Fifth_Order_Survival_Of_The_Tip_Mode.md))
- *Why run:* level 5 needed a fresh pre-registration because its source now carries a log term.
- *Result:* `SURVIVES_ORDER_5`, all 9 pre-registered checks pass.
- *Meaning:* all 12 reached sectors are solvable with the same single log power (residuals ≤ 4.3e-12), and the second method agrees. No new log power is needed. Gauge, random-source, log-teeth and gauge-shift controls pass.
- *Limits:* local formal expansion, log-polynomial ansatz, rate-1 mode only.

**Doc 146 — All levels** ([doc](hardening/146_All_Levels_Argument_For_The_Tip_Mode.md))
- *Why run:* checking one level at a time can never cover every level. Can the whole continuation be shown at once?
- *Result:* `PROVEN_CONDITIONAL_ON_H`.
- *Meaning:* proven: a standard linear-algebra fact (the Kronecker form of a matrix pencil) shows each level can be solved with log terms as long as the source meets every consistency condition, and two identities (d∘d = 0 and a G₂ identity, fitted constant −1, residual 1e-15) guarantee the known conditions. One piece, H, says these are *all* the conditions. H holds in all 21 sectors built (every integer rate 1 to 12), re-deriving levels 2–5 with at most floor(k/4) log powers. So continuation to every order holds if H holds in the larger sectors.
- *Limits:* H is not proven in general. Formal expansion only (no convergence). Rate-1 mode only. Side finding: doc 137b's rate-5 (6,0) mode is not a torsion-free mode (relative failure 8.0). **Not pre-registered (an extra scan):** all real roots obey (λ+3)(λ+4) = Casimir, with integer roots only at 1 and 4, and if that holds beyond the 21 sectors the next resonance is at order 13.

**Doc 162 — The p + q = 12 sectors and the order-13 prediction** ([doc](hardening/162_The_P_Plus_Q_12_Sectors_And_The_Order_13_Resonance.md))
- *Why run:* a prediction made before computing is stronger than a fit made afterwards. Doc 146's formula predicted a root at 13 in sector (4,8) and 12 in (6,6), and none in the other five p+q = 12 sectors. Criteria were committed before any code.
- *Result:* H holds in all seven sectors. For the prediction, **no registered outcome label applies.** It is not `CONFIRMED`, not `MISSED`, not `UNDETERMINED`.
- *Meaning:* the resonance is found exactly where predicted: root 13 in (4,8) to 1e-14, kernel jumping from 7 to 10 at 13 and not at 12, 12.37 or 13.37. Both ways agree, no grey call, not pure gauge (genuine = 3). The second prediction also holds: root 12 in (6,6), again excess 3, and (6,6) is not reached by swap-even sources. No other integer root up to 60 in any sector, and all 14 finite roots match the formula to about 1e-14. **But** the registered `CONFIRMED` required excess 1; it came out as 3, in both ways. It was not relabelled after the fact.
- *Limits:* a builder overflow was fixed in the open and the failed attempts are not used. H is verified in these sectors, not proven in general.

**Doc 162, addendum 1 — Why is the excess 3?** (status POST_HOC; [doc](hardening/162_Addendum1_Why_The_Excess_Is_Three.md))
- *Why run:* doc 162's surprise was the number 3. Is it an artefact, or real? Candidate explanations and rules were registered before the addendum's code, but this is explicitly after the fact.
- *Result:* doc 162's verdict is unchanged. Candidates: not a rank artifact (kernel 10 in both ways, gap about 5e14); not confined to one block (10 blocks carry weight, top block 15–16%); sector-structural (`SECTOR_SPECIFIC`): excess 3 at both formula roots in exactly the 10 sectors whose Hom dimensions are the full fibre [1,6,15,20,15,6], and 0 or 1 in the other 18 of the 28 tested; a semisimple triple (three independent simple zeros, exponent 1.00); the jump comes only from the intersection of the two equations. The symmetry-multiplet question (E2) is `UNDETERMINED`: the registered detector failed its own planted control, so nothing is claimed either way.
- *Meaning:* the 3 is real and follows the size of the Hom space, not "order 13". In the SAM-3 source, all three survive in (4,8); none are swap-even in (6,6).
- *Limits:* an observed pattern on 28 sectors, not a proof of why it is 3. Reality conditions were not tested here (doc 163 does).

**Doc 163 — An advance test of the count rule, a better symmetry detector, and the real dimension** ([doc](hardening/163_Advance_Test_Of_The_Excess_Rule_Symmetry_And_Real_Dimension.md))
- *Why run:* addendum 1's count rule was found after the fact, so it needed a test on new data, and the symmetry question needed a detector that first passes planted controls.
- *Result:* **Part A `PASS`** (10 new sectors); **Part B `NO_SYMMETRY`** (on (4,8) at 13 and (6,6) at 12); **Part C `ALL_3_REAL`** (both sectors).
- *Meaning:* (A) The rule, written down before these sectors were built, held on all 10, both ways: excess 3 on the three full-fibre sectors ((12,2), (14,2), (10,4)), excess 1 on the other seven. It includes two new integer roots predicted in advance: 24 in (0,18) and 17 in (2,12), both excess 1. (B) The detector first recognised a planted multiplet and rejected a planted pencil with no symmetry (the control that failed in addendum 1 now passes). On the real resonances, none of the 27 registered candidates other than the identity preserved the pencil, so a 3-fold symmetry was **not found within the registered candidates** (the circle's normaliser element and its connected centraliser in SO(6)). (C) The real dimension is 3 in both ways, so a real source can use all three modes.
- *Limits:* other hidden symmetries are not covered. The rule is still a tested pattern, not a proof of why the number is 3. Sector (14,4) (the smallest full-fibre sector beyond p+q = 12 with an integer root) was registered in advance as not feasible (memory) and was not attempted.

### Three-brane flag cone C(SU(3)/T²)

**Doc 145 — The three-brane analogue** ([doc](hardening/145_Three_Brane_Analogue_Flag_Cone_Tip_Modes.md))
- *Why run:* docs 137b–137f used the two-brane cone as a stand-in. Shawn's actual target has three branes, so the same tests had to be run on the three-brane cone. This was one of the tests found to have been dropped.
- *Result:* levels 2–4 `SURVIVES_ORDER_4`. Level 5 (addenda): first `UNDETERMINED` (the second method missed its precision limit on the gauge control), then, after a pre-registered extended-precision rerun (addendum 4), **`SURVIVES_ORDER_5`**.
- *Meaning:* exactly one tip mode keeps the circle's U(2) and all three-brane permutations, at rate (−7+√129)/2 ≈ 2.1789, in the (2,2) irrep. It survives orders 2, 3, 4 and 5 with pure powers of r, no logs (worst residuals 1.8e-13, 1.5e-12, 1.6e-10 at levels 2–4; the first way's worst residual at level 5 is 6.4e-10). The method is not blind to obstructions: it finds Foscolo's known obstruction (rate-0 mode, relative residual 0.6547 = √(3/7)). The mode list is complete below rate 4.33. Doc 115's "1.772 is gauge" mixed a function rate with a form rate; the gauge modes sit at 0.772.
- *Limits:* local formal expansion at the tip, one mode only. **Disclosed:** at level 5 the same-code ordinary-precision rerun still missed the contour rule (1.8e-10 against 1e-10); by the pre-stated rule it does not override the extended-precision pass (3.5e-12). No tolerance was loosened. Order 6 would need irreps up to (12,12) (dimension about 2,100) and more memory. The finite-circle three-brane solve is paid and not run.

---

## 5. The main line, part 2: previews of the full shape (docs 141–143)

**Doc 141 — Literature search** ([doc](hardening/141_Literature_Search.md))
- *Why run:* to check whether the exact combination in docs 137c–137d had already been studied, so credit and novelty are stated honestly.
- *Result:* ingredients known; exact combination **not found in the sources searched** (arXiv, INSPIRE, Semantic Scholar, Google Scholar and the papers read).
- *Meaning:* the building blocks (the cone and its two-D6 picture, linear conifold deformation theory, flag-cone rigidity, ALC G₂ families) are standard. The specific combination was not found. Closest prior work: Karigiannis–Lotay, Atiyah–Witten, Foscolo, Foscolo–Haskins–Nordström, Cvetič–Gibbons–Lü–Pope.
- *Limits:* a report on sources actually searched, not proof that nothing exists.

**Doc 142 — The cohomogeneity-one "symmetric cousin"** ([doc](hardening/142_Cohomogeneity_One_Symmetric_Cousin.md))
- *Why run:* if the mode lived inside a very symmetric ordinary-differential-equation sector, the full solution could be previewed cheaply.
- *Result:* `NOT_IN_INVARIANT_SECTOR`.
- *Meaning:* no ODE sector contains both the cone and the mode. The mode sits in a 14-dimensional irrep (Casimir 20) with exactly U(2) symmetry (dimension 4, checked two ways). The honest reduced problem has three variables, not one. Controls: the Sp(2) ODE matches Bryant–Salamon and CGLP exactly, reproduces Bryant–Salamon to 1e-12 with two integrators, and a wrong ODE fails.
- *Limits:* within this framework; the only group transitive on CP³ that preserves the cone is Sp(2).

**Doc 143 — A cheap three-variable trial of the crossing mode** ([doc](hardening/143_U2_Cohomogeneity_Three_Trial_Continuation.md))
- *Why run:* the best free preview of what the full shape does away from the cone: does it settle, reach a finite-circle end, or blow up?
- *Result:* `UNDETERMINED` (pre-registered) and, independently, `RESOLUTION_LIMITED`.
- *Meaning:* up to t ≈ 0.5 the two resolutions agree to ≤ 1% and the solution equals the formal series, so the trial adds nothing beyond the series. Beyond about 0.6, compatibility drifts and each run breaks down in a resolution-dependent way (end radii 132% and 57% apart). No ending is reached. It also corrected doc 137b: its rate-2.6235 and rate-3 modes are not torsion-free.
- *Limits:* evidence only, not proof. A Bryant–Salamon control failed at one setting (Casimir ≤ 110 with the Radau integrator). The real solve needs a boundary-value method on rented compute (about $20–150 per attempt), only with approval.

---

## 6. The main line, part 3: is anything picking out special positions? (docs 138–140, 144, 147, 152, 153, 158–160)

**The big question behind this section.** The brane's position on its circle is a free number. If something forced a special position (a "fourth point" beside the three zeros), the model would give a definite prediction instead of a free setting. These tests look for any such selecting mechanism. Earlier docs 125–135 (section 8) found only the mirror point x = +1 (also written a = 0) every time. The tests below widen the search.

**Doc 138 — Does anything dynamical pick the T0 = T1 slice?** ([doc](hardening/138_Dynamical_Selection_Of_The_Coincidence_Slice.md))
- *Why run:* doc 135 found the two tori have the same shape on a special slice. Does any physics make the model sit there?
- *Result:* `SELECTION_NOT_FOUND_WITHIN_TESTED_FRAMEWORKS` (five frameworks: flux, gluino condensate, racetrack, corrected Kähler potential, uplift).
- *Meaning:* none selects it; no Kähler isometry fixes it (curvatures −1/2 against −2), and the potential pushes off it (normal-gradient share 0.53–0.82). x = −1 is critical only with doc 130's flux tuning.
- *Limits:* the vacuum census found no interior vacua in 240 starts (all ran away), so it had no data. Redone in 138b.

**Doc 138b — Duality search and a dedicated census (door two)** ([doc](hardening/138b_Duality_Search_And_Vacuum_Census.md))
- *Why run:* a duality that swaps the two tori would explain the slice, and doc 138's census was empty, so a powered census was needed.
- *Result:* `NOT_FOUND_WITHIN_TESTED_FRAMEWORKS`.
- *Meaning:* the continuous automorphisms form a 10-dimensional algebra, all keeping T0 fixed. 96 of 645,120 signed permutations preserve the volume and 0 send T0 to T1. A degree invariant (T0: 12, T1: 3) separates them. The census found 34 vacua (so it is powered), 0 within 0.05 of the slice (nearest 0.076), and 32 of 34 at the mirror point.
- *Limits:* untwisted linear dualities only. Twisted-sector moduli, non-linear U-dualities, other dual frames, non-geometric fluxes and a larger census are untested.

**Doc 139 — Reserved (the smooth, resolved G₂, "door three").** Not run. Listed in section 9.

**Doc 140 — Light-first and "infinitely small numbers" (door four)** ([doc](hardening/140_Light_First_And_Infinitesimals_On_The_Cone.md))
- *Why run:* Shawn's original picture is light first. It had been tested on older material (docs 96, 105) but not on the new cone results.
- *Result:* (a) and (b) `NOT_FOUND_WITHIN_FRAMEWORK`; (c) `CLEAN_RESTATEMENT`.
- *Meaning:* **an exact fit:** with a twistor norm built from the Atiyah–Witten circle, the two branes sit at Σ = ±1, the antipodal poles of each light-ray sphere (+0 and −0), and the junction (0∼∞) is each sphere's equator. Swapping the branes is exactly swapping +0 and −0. But the rate-1 mode is only 2/7 a fibre-versus-base squash (rest: tilt 10/21, base reshaping 5/21), its +2 / −3 / zero-at-s² = 3/5 profile is forced by the circle symmetry, and the twistor norm cannot fix the size or sign of the coefficient or match a fourth point. The hyperreal reading reproduces the forced log coefficient exactly (three ways, ≤ 1.3e-15) but predicts nothing new.
- *Limits:* identifying doc 96's twistor norm with this one is a stated assumption. A metric-only version on the three points alone was not separately tested.

**Doc 144 — The fourth point, by symmetry** ([doc](hardening/144_Fourth_Point_Symmetric_Criticality.md))
- *Why run:* Shawn asked about the fourth point directly. Which positions can *any* potential that respects the model's symmetries pin?
- *Result:* `NOT_FOUND_WITHIN_FRAMEWORK` (F144).
- *Meaning:* the full symmetry group of the model (order 54, 1,458 normalising maps, checked two ways) acts on the knob only as t → ±t, so there are no fractional-shift points. The half-period x = −1 is symmetric only with tuned flux (going once around changes W by −2pk(2ΦL + t₁L²), non-zero because the tadpole forces p ≠ 0). The two off-mirror vacua of doc 138b drift under 1% changes (Δκ up to 1.4e-3 and 4.7e-3). So x = +1 is the only symmetry-pinned point, which explains why docs 129–138b all landed there.
- *Limits:* non-symmetric pinning, U-dualities and non-geometric symmetries were not covered.

**Doc 147 — S-duality dropped: Dorey's constant left free** ([doc](hardening/147_S_Duality_Dropped_Free_Constant_And_Non_SUSY_Minima.md))
- *Why run:* doc 134 found no zero-superpotential vacuum, but only by assuming a symmetry (S-duality on T0) that forces Dorey's constant C to zero. Without that assumption, can C be tuned to make a "double zero", and are there non-supersymmetric minima?
- *Result:* (a) `DOUBLE_ZERO_CONSTANT_C_ONLY_OUTSIDE_VALIDITY` (tag `TWO_PARAMETER_TUNING_ALWAYS_POSSIBLE`); (b) `NO_NONSUSY_CRITICAL_POINT_IN_FRAMEWORK`.
- *Meaning:* with C one free number, exactly one double zero exists in the searched strip (up to a shift and a mirror), at Im T0 = 0.372 with C = 0.094 ∓ 0.349i (two ways agree). That is strong coupling (g² ≈ 34), outside where the framework can be trusted; none exists for Im T0 ≥ 1. With two free numbers a double zero can be tuned anywhere, so it is a tuning, not a selection. A tuned double zero leaves three volumes flat. (b) Within the framework, for any C, the potential is positive except at double zeros and always falls as the volumes grow, so it has no resting point at all (384 numeric searches agree). Doc 134 is reproduced at C = 0.
- *Limits:* no flux or tadpole limit on C was found; Im T0 < 0.25 was not searched; the strong-coupling point needs physics beyond this supergravity.

**Doc 152 — A hidden brane in a different volume class** ([doc](hardening/152_Hidden_Brane_In_A_Different_Volume_Class.md))
- *Why run:* doc 128 left open whether a hidden brane in another allowed class could push on our brane's position.
- *Result:* `NOT_FOUND_WITHIN_F152`.
- *Meaning:* across the 24 other tadpole-allowed classes (checked two ways, controls pass), no new force acts on our brane's position without matter vevs, and no hidden condensate forms.
- *Limits:* matter vevs, N = 2-sector thresholds with a non-abelian sector, fluxes, non-factorizable branes and K-theory constraints are untested.

**Doc 153 — Periodic Kähler potential, no second Z₃, N = 2 sectors** ([doc](hardening/153_Periodic_K_Flux_Branches_Orbifolds_And_N2_Sectors.md))
- *Why run:* doc 129's framework used assumptions that might have hidden a special position.
- *Result:* Q1 `NOT_FOUND_WITHIN_F153`; Q2 no coupling (the full vacuum search is parked); Q3 `FOUND_WITHIN_TOY`.
- *Meaning:* the half period is not a symmetric point on any flux branch. Without the second Z₃, extra mixed moduli exist but do not couple to our brane (m = 0 by parity, two ways). In a toy with an N = 2 sector, half-periods (and Z₃ points on a hexagonal torus) are supersymmetric positions.
- *Limits:* the toy was never built as a consistent orbifold. That is the concrete next test for the fourth point.

**Doc 158 — Leftover doors of docs 131–133** ([doc](hardening/158_Mixed_Periods_Instanton_Rigidity_Phi_Stabilisation_And_Matter_Vevs.md))
- *Why run:* mixed periods, rigidity of the membrane-instanton triangle, stabilising the other brane moduli, and matter vevs were left open.
- *Result:* one toy-level positive, everything else a clean negative or parked. Mixed periods: the diagonal slice is a consistent truncation. The planar triangle has no moduli. With all three brane masses on, all three position moduli are fixed at 0. With matter fields on and a sum over image triangles, supersymmetric points appear at x = −1 (`FOUND_WITHIN_TOY`, global supersymmetry only); in the supergravity model no such point was found (`NOT_FOUND`).
- *Meaning:* a **lead, not a result.** It is the first place the half-period spot x = −1 appeared at all.
- *Limits:* unit prefactor on every image, a lattice sum taken from the literature, fixed T; twisted periods need the resolution, which is not built.

**Doc 159 — Matter at the mirror-fixed branch** ([doc](hardening/159_Matter_At_The_Mirror_Fixed_Branch_Doc_102_Next_Step.md))
- *Why run:* doc 102's next step: do doc 102's two hopes (a special middle point, and chiral matter) coincide?
- *Result:* `MATTER_AT_JUNCTION_ONLY`.
- *Meaning:* in the doc 103 model, 0 massless chiral fields sit on the mirror-fixed branch for every size tested. Chirality sits at the three-way junction. The mirror is a symmetry of the quotient model.
- *Limits:* it formalises doc 103 rather than finding something new. D-terms and the M-theory resolution are not modelled.

**Doc 160 — Why the x = −1 points vanish in supergravity** ([doc](hardening/160_Why_The_X_Minus_1_Matter_Points_Vanish_In_Supergravity.md))
- *Why run:* doc 158's x = −1 points vanished in the fuller model. Why, and can they return?
- *Result:* x = −1 returns only with **one tuned flux relation**, and is not selected over x = +1.
- *Meaning:* two things break it: the position modulus was held fixed in the simple model, and in supergravity a matter vev forces W to vanish too. With one tuned relation, x = −1 returns, but x = +1 appears alongside it. That relation is exactly what gives the model an extra symmetry. If something deeper forced that symmetry, x = −1 could still be forced. That has not been checked, nor whether the relation can hold with whole-number settings.
- *Limits:* **tentative.** A planted-solution control failed as registered (0 of 6 recovered by coordinates, 4 of 6 by invariant quantities), so the pass rule was not met. Parked, not closed.

---

## 7. The main line, part 4: the "+1", the far region, rigidity and sizes (docs 148–151, 154–157, 161)

**The big question behind this section.** Docs 121–122 counted one spare adjustable setting (the "+1") for the three-brane collision. That count rests on an assumption about how edge effects fade far from the branes. Docs 148, 151, 156, 157 and 161 chip away at that single assumption. They use a linear model, one brane (Taub-NUT times three flat directions, the "brane tube"), not the full G₂ equations. Docs 121 and 122 **stay conditional**.

**Doc 148 — The far-region assumption** ([doc](hardening/148_Far_Region_Assumption_Branes_Reaching_Infinity.md))
- *Why run:* docs 121–122 rest on an unproven step: that Foscolo–Haskins–Nordström theory of spaces with a finite circle still works when the circle shrinks along branes running to infinity.
- *Result:* `SHARPENED_CONDITIONAL` (sub-results `STEPS_HOLD_ONLY_WITH_MULTI_WEIGHT`; `NOT_REPRODUCED_WITHIN_TESTED_FRAMEWORK`).
- *Meaning:* no covering theorem was found (FHN's 2017 paper defers even compact fixed sets to "a future paper"). The steps hold only in a two-weight sense: brane shifts fade at rate −2 off the branes but not at all (rate 0) along them; after removing the rigid shift, the rest fades at −3. That needs a "quasi-fibred boundary" G₂ theory (Kottke–Rochon type), which does not exist yet. Compact branes did not reproduce the +1 in the framework tested (flat space has none; compact branes move only through b₁, McLean). Goal 2: the n_s tension of doc 97 was not found in the literature searched (19 citing papers, 5 full texts, the ACT DR6 paper, 2 reviews).
- *Limits:* several numerical checks were adjusted after first runs (a threshold, a finite-size correction, a tolerance, a faster remainder rate −3 against −2), all listed in the doc.

**Doc 151 — The two-speed fading test** ([doc](hardening/151_Two_Weight_Test_On_The_Brane_Tube.md))
- *Why run:* doc 148's first open door: does a consistent two-speed rule exist that reproduces doc 121's count, and do doc 122's leftover boundary terms on the brane tubes vanish?
- *Result:* `WINDOW_EXISTS_AND_TUBE_TERMS_VANISH`.
- *Meaning:* in the linear model, the allowed fading speeds leave room for exactly the 3 rigid shifts per brane, 9 in all, matching doc 121's count (two ways agree to 3e-15; the non-harmonic control breaks as it must). Doc 122's tube boundary terms fade at rate −7.1 against −4.0 and add nothing in the limit (Gauss law to 0.1%). The infinite-circle control fades differently, so the test can tell.
- *Limits:* linear model only; the two-speed theory for full G₂ is not built.

**Doc 156 — Remaining sectors** ([doc](hardening/156_Remaining_Sectors_And_Lemma_4_75_Terms_On_The_Brane_Tube.md))
- *Why run:* doc 151 covered only part of doc 122's argument. Do all the other pieces fade fast too?
- *Result:* `SLOW_SECTOR_FOUND_CONDITION_NEEDED`.
- *Meaning:* all but one do. The exception is one pattern tied to the brane itself (its own "gauge field", a harmonic 2-form on Taub-NUT), which fades only like 1/distance. A field whose torsion carries it leaves a boundary term that does not shrink. So doc 122 needs **one extra condition**: that pattern must be absent from the actual deformation (zero "tail charge").
- *Limits:* whether the real deformation has it was not computed here (doc 157). A small continuum part was predicted to fade fast but not solved.

**Doc 157 — Does the real deformation carry it?** ([doc](hardening/157_F_Part_Of_dX_For_The_Actual_Doc_122_Deformation.md))
- *Why run:* to check the extra condition from doc 156 on doc 122's actual deformation.
- *Result:* `F_PART_ZERO_AT_ORDER_EPS__HIGHER_ORDER_OPEN`.
- *Meaning:* at first order in ε the tail charge is zero, to about 1e-9 of a single-kink control. What is left is an ordinary dipole tail that fades normally.
- *Limits:* part of that zero holds by construction (it is doc 122's bending equation in other words), so it is a consistency check more than new evidence. **Order ε² is undecided**, because the second-order fields have never been written down.

**Doc 161 — Cross terms** ([doc](hardening/161_Cross_Terms_Of_The_F_Sector_Four_Form_With_NonF_dX.md))
- *Why run:* could the slow pattern and the ordinary fields mix to create a mixed boundary term?
- *Result:* `CROSS_TERMS_VANISH_NO_LINEAR_MIXING`.
- *Meaning:* no linear mixing. Every mixed boundary term vanishes far out for both 4-form types of the actual first-order bending. A control that does carry the slow pattern grows like R² (slope +2.05), so the test can see a problem.
- *Limits:* first order only; quadratic mixing and order ε² were not computed.

**Effect on docs 121–122, in one sentence:** in the model tested, at first order, every edge effect under the far-region "if" is accounted for, but the full G₂ theory behind it and order ε² are open, so both docs stay conditional.

**Doc 155 — Brane–brane interactions at order ε² and ε³** ([doc](hardening/155_Interactions_At_Order_Eps2_And_Eps3.md))
- *Why run:* doc 126's open door 2: could an interaction between the branes' positions at higher order pin the +1 knob?
- *Result:* no interaction found through O(ε²) or in the bending part of O(ε³) (`FLAT_THROUGH_EPS2`, `REGULATOR_ONLY`); the h₂ part of O(ε³) is parked.
- *Meaning:* through second order the only effect is a cut-off term. At third order the bending term depends on the cut-off (11.96 at R = 3 against 21.53 at R = 4) and is exactly zero for a cut-off that moves with the branes.
- *Limits:* the second-order equations with planar brane sources are not written anywhere, so h₂ was not attempted and nothing is claimed about it.

**Doc 154 — Symmetry breaking and the second-order block** ([doc](hardening/154_Symmetry_Breaking_And_ALC_Matching_For_The_Second_Order_Block.md))
- *Why run:* doc 116 found the flag cone's bends blocked at second order. Could breaking the symmetry, deforming the links, or a finite-circle annulus unblock them?
- *Result:* Q1 `OBSTRUCTED_FOR_ALL_TESTED`; Q2 `NOT_FOUND_WITHIN_SELECTION_RULE_UP_TO_RATE_11`.
- *Meaning:* all tested symmetry-breaking and per-cone deformations stay blocked at second order. No rate-and-representation pair up to rate 11 could cancel the block.
- *Limits:* rates above 11, an actual finite-circle metric, other singularity models and the global compact background are untested.

**Doc 149 — Unequal sizes with the Z₃ broken** ([doc](hardening/149_Unequal_Sizes_With_The_Z3_Broken.md))
- *Why run:* doc 114 found the three cones must have equal sizes, but only inside a toy with the three-fold symmetry.
- *Result:* `NOT_FOUND_WITHIN_F149` for doc 114's own toy with Z₃ dropped; `UNEQUAL_SIZES_FOUND_WITHIN_F149` in three loosened versions.
- *Meaning:* all 27 type choices and every orientation-preserving gluing (46,656 configurations, exact test and linear programming agree) either fail to balance or give equal sizes, so the flux balance itself forces equality, not the symmetry. Unequal sizes appear with a reversed arm, four or more cone points, or a flux-carrying core. Unequal sizes cost energy, growing as the square of the size difference.
- *Limits:* whether any real compact model has those loosened features is untested.

**Doc 150 — Lower-symmetry classes** ([doc](hardening/150_Lower_Symmetry_Classes_For_Multi_Cone_G2.md))
- *Why run:* doc 113's computer search covered only the one symmetry class small enough to compute (SU(3)).
- *Result:* `CONTINUOUS_CLASSES_EMPTY_PROVEN_CONDITIONAL_ON_A1`; `DISCRETE_CLASSES_PARKED_HEAVY`.
- *Meaning:* a compact torsion-free G₂ space with even one cone point cannot have any continuous symmetry (a Bochner argument), given one stated assumption A1 about symmetries at a cone tip (exactly true on the cones themselves). Checked by proof and numerically, with two controls (Bryant–Salamon keeps its symmetry because it is non-compact; a flat torus keeps it because it has no tip). This narrows where a three-cone space could be. It neither finds nor excludes one.
- *Limits:* conditional on A1. Finite-symmetry classes (S₃, Z₃) are fully seven-dimensional and need about 75 GB per copy: parked as heavy.

---

## 8. Earlier work, docs 1–135, by theme

### 8.1 The three-cone line before the tip tests (docs 96–135)

For each doc: **why**, **verdict**, **meaning**. Verdicts that are exact registered labels are in `CAPITALS`.

**Light-first, the three zeros and generations (docs 96–101)**

- **96 — Light first: twistors and the three zeros** ([doc](hardening/96_Light_First_Twistors_and_the_Three_Zeros.md)). *Why:* Shawn's foundational picture (no true nothing; zero as information loss; three zeros +0, −0 and 0∼∞; light inside and outside spacetime). *Verdict:* exploratory note, not significant. *Meaning:* twistor geometry gives an exact home for the three-zeros picture but no physical number.
- **97 — The CPT-symmetric universe ("Big Bang = central junction")** ([doc](hardening/97_CPT_Symmetric_Universe_Recomputed.md)). *Why:* test Shawn's reading of the Big Bang as the central zero against 2025–26 data, using the Boyle–Turok framework. *Verdict:* not significant for us. *Meaning:* the dark-matter mass is reproduced; the massless-lightest-neutrino and r = 0 predictions are consistent with data but not yet testable; the n_s = 0.958 tilt of the 2023 dimension-zero-field mechanism is disfavoured at 3.2–5.5σ by 2025 CMB data. That is someone else's model, and the CPT-mirror cosmology itself is not refuted.
- **98 — Why three generations?** ([doc](hardening/98_Why_Three_Generations.md)). *Why:* does the twistor/three-zero picture force exactly three generations? *Verdict:* not significant as new physics; one solid negative for the framework. *Meaning:* the 3-3-1 route ties the generation count to the colour count but does not fix either. The Koide relation holds for lepton pole masses (Q = 0.6666645 ± 0.0000051) but no mechanism here produces it.
- **99 — Octonions, triality and J₃(O)** ([doc](hardening/99_Octonions_Triality_J3O_and_Identical_Charges.md)). *Why:* Shawn's "check the eight-dimensional thread next". *Verdict:* not significant. *Meaning:* the same 1 + 2 pattern keeps appearing (one distinguished element plus a mirror pair), which fits ±0 plus a junction but is the opposite of three identical copies.
- **100 — What geometry does the data force?** ([doc](hardening/100_Bottom_Up_Geometry_From_Data.md)). *Why:* Shawn's "the universe is going to tell us what the geometry is". *Meaning:* data forces a three-part structure: two chiral sheets joined by the Higgs, plus one disconnected colour space. The picture is not reproduced as drawn; "two mirror sheets plus a Higgs bridge" is what the data supports.
- **101 — "The eighth is of the seven"** ([doc](hardening/101_The_Eighth_Is_Of_The_Seven.md)). *Why:* motivation from Revelation 17:11, used only as motivation: the 8th element is generated by the 7. *Verdict:* not significant as new physics. *Meaning:* the idea has an exact mathematical form (G₂ from Im(O) = R⁷), but forces no generation number, mass ratio or mixing angle.

**G₂ cones with chiral points: where the three-cone shape came from (docs 102–112)**

- **102 — The middle point of the G₂-conifold sphere** ([doc](hardening/102_The_Middle_Point_of_the_G2_Sphere.md)). *Why:* can the middle point become special? *Verdict:* not significant as new physics (pure super-Yang–Mills). *Meaning:* forbidding an exact zero forces a non-vanishing condensate, and for odd N the C-field periods are forced to be non-zero and quantised.
- **103 — G₂ cones with chiral points** ([doc](hardening/103_G2_Cones_With_Chiral_Points.md)). *Why:* find concrete cones (CP³ and SU(3)/T²) that carry chiral matter. *Meaning:* the first concrete, computed counterpart of "two mirror sheets plus a Higgs bridge": the left and right brane stacks are the mirror pair, and the field joining them is fixed by the mirror.
- **104 — A compact G₂ home for three S₃-related chiral points** ([doc](hardening/104_Compact_G2_and_S3_Mass_Textures.md)). *Why:* does a known compact G₂ space contain such points? *Verdict:* cannot currently be realised or excluded (existence is open). Orbifolds can never give such points. Not significant.
- **105 — "Light is time": mass as flip rate** ([doc](hardening/105_Light_Is_Time_Mass_As_Flip_Rate.md)). *Why:* Shawn's idea that a massive particle's clock comes from light-like pieces flipping. *Verdict:* not significant. *Meaning:* the idea holds exactly as a reading of the chiral zig-zag, with nothing new testable.
- **106–110 — Koide, Brannen's δ and the junction** ([106](hardening/106_Deriving_Koide_And_Brannen_Delta.md), [107](hardening/107_A_Rule_For_The_Koide_Half_Norm.md), [108](hardening/108_Does_The_Geometry_Supply_Spin1_And_The_Quarter_Turn.md), [109](hardening/109_Is_There_A_Continuous_Family_Symmetry.md), [110](hardening/110_Does_The_Junction_Fix_The_Inter_Point_Ratio.md)). *Why:* can the geometry derive the Koide ratio and Brannen's phase 2/9, and does the junction fix the one ratio they reduce to? *Verdict:* all not significant; nothing forced. *Meaning:* every route reduces Koide to one tuned number (the 45° half-norm condition, equivalently an inter-point ratio β/α = −⅔). No continuous family symmetry is available on the conical points (a standard result for compact G₂), and no junction model lands on the needed value without tuning. The best next lead was the global compact geometry.
- **111 — Attempting a compact G₂ with three flag cones** ([doc](hardening/111_Attempting_A_Compact_G2_With_Three_Flag_Cones.md)). *Why:* the natural next step. *Meaning:* nothing was built and no existence proof was found; standard orbifold constructions cannot produce such points. Lotay (2015): "We know of no examples of CS G₂ manifolds."
- **112 — Counting pair and self associatives** ([doc](hardening/112_Counting_Pair_And_Self_Associatives.md)). *Why:* the Koide ratio might be a count of surfaces between the cones. *Verdict:* not significant; every count we can compute gives ratio 1 (Q = 1/3), not 4. Absence of local compact associatives is proved. The Koide thread is parked until such a space exists.

**The computer search, gluing and rigidity (docs 113–118)**

- **113 — Searching for a three-cone G₂ by computer** ([doc](hardening/113_Searching_For_A_Three_Cone_G2_By_Computer.md)). *Why:* look directly in the only computable symmetry class. *Result:* no nearly torsion-free space with more than one cone; code validated on the exact cone and on Bryant–Salamon. Not significant. (Doc 150 later covered the other symmetry classes.)
- **114 — Reverse gluing test** ([doc](hardening/114_Reverse_Gluing_Test_For_The_Flag_Cone.md)). *Why:* check how a smoothed piece shrinks back into the flag cone. *Result:* the error behaves exactly as predicted; each cone point carries one flux condition; in a Z₃-symmetric toy, the balance forces equal sizes (doc 149 later removed the symmetry).
- **115 — Non-symmetric modes at the flag cone** ([doc](hardening/115_Non_Symmetric_Modes_And_Selection_Rules_At_The_Flag_Cone.md)). *Why:* can the cones bend to fit? *Result:* 8 bending modes; the three-fold symmetry leaves 5.
- **116 — Second-order obstruction on the surviving directions** ([doc](hardening/116_Second_Order_Obstruction_On_The_Surviving_Directions.md)). *Why:* test whether those bends survive. *Result:* all 5 are blocked at second order with the same strength in every direction (Foscolo's theorem reproduced; a factor-4 typo in his paper corrected), proven given his framework. So the flag cone cannot adjust its eight bends to fit. (Doc 154 tested more ways around this.)
- **117 — Hardening the neutrino predictions** ([doc](hardening/117_Hardening_The_Neutrino_Predictions.md)). *Why:* check what the neutrino numbers actually rest on. *Verdict:* not significant. *Meaning:* the numbers amount to normal ordering with m₁ ≈ 0.36 meV (from the borrowed Koide relation) plus measured splittings. The Koide part shifts the sum of masses by only +0.37 meV, at least 40 times smaller than any planned experiment's resolution, so it cannot be tested.
- **118 — Getting the three-cone shape: a multi-route attack** ([doc](hardening/118_Getting_The_Three_Cone_Shape_Multi_Route_Attack.md)). *Why:* scout every route to the shape. *Result:* six routes. No single homogeneous cross-section is chiral, unobstructed and three-fold symmetric at once; no free Heisenberg quotient of the flag exists (free Z₃ quotients lose the chiral structure); a three-generation brane toy has exactly three triple points.

**Branes: the collision point and the "+1" (docs 119–124)**

- **119 — Free 2D test of the three-brane collision** ([doc](hardening/119_Free_2D_Test_Of_The_Three_Brane_Collision_Lift.md)). *Why:* decide whether a 3D cloud computation was worth paying for. *Verdict:* **NO-GO for the 3D cloud run** (C4 fails; C1, C2, C3, C5 pass). *Meaning:* the tuned collision is exactly three D6-branes through a point; the chiral count is 9 before and after; moving a brane makes the problem five-dimensional (proven), so a 3D run cannot answer it.
- **120 — Analytic count for the displaced lift** ([doc](hardening/120_Analytic_Count_For_The_Displaced_Three_Brane_Lift.md)). *Why:* do the parameters outnumber the constraints? *Verdict:* **INCONCLUSIVE** by the registered rule. *Meaning:* constraints outnumber parameters by at least 9 in the purely conical setting, but this rests on an unproven mixed version of the Karigiannis–Lotay theory.
- **121 — Finite-circle (ALC) count** ([doc](hardening/121_ALC_Finite_Circle_Count_For_The_Displaced_Three_Brane_Lift.md)). *Why:* the physical setting has a finite circle. *Verdict:* **POSITIVE-CONDITIONAL**. *Meaning:* parameters exceed constraints by **+1**, the brane displacement relative to the circle size; this rests on an unproven extension of the Foscolo–Haskins–Nordström theory (examined in docs 148, 151, 156, 157, 161).
- **122 — Next-order correction and cone-point obstructions** ([doc](hardening/122_Next_Order_Adiabatic_Correction_And_Cone_Point_Obstructions.md)). *Why:* does the +1 survive the next order? *Verdict:* **SURVIVES-CONDITIONAL** (all four tests pass). *Meaning:* no obstruction; the three cone-point obstructions are harmless.
- **123 — Does the three-zero picture force the triple point?** ([doc](hardening/123_Does_The_Three_Zero_Picture_Force_The_Triple_Point.md)). *Why:* would Shawn's picture force this shape? *Verdict:* nothing forced; not significant. *Meaning:* it fits the triple point exactly, but the three-fold symmetry and π/3 angles come from standard geometry, it sets no scale, and the 3 is a lattice choice.
- **124 — The two-brane core at finite circle size** ([doc](hardening/124_Two_Brane_Core_At_Finite_Circle_Size.md)). *Why:* the hard centre of the crossing. *Verdict:* **INCONCLUSIVE**, not significant. *Meaning:* the far-field kink of 3/16 is reproduced but forced by matching; the core itself was a hard 3D problem not solved within budget (picked up in docs 136–137).

**The fourth point and the "+1" knob (docs 125–135)**

*Why this group exists:* the +1 is a free ratio (brane shift ÷ circle size). If something fixed it, the model would predict a number. Each doc tries a different framework.

- **125 — The fourth special point** ([doc](hardening/125_The_Fourth_Special_Point.md)): natural fourth points exist (−1 and e^{iπ/3}), but each is automatic or repeats the 60° angle; the ratio is not pinned. Not significant.
- **126 — What fixes the +1 knob?** ([doc](hardening/126_What_Fixes_The_Plus_One_Knob.md)): `ENDPOINT_ONLY`. In the local model nothing fixes it (boundary data). The one handle is a triangle 3-sphere of volume 6√3πε|a|²; flux on it pins only the endpoint a = 0.
- **127 — Toy compact embedding** ([doc](hardening/127_Toy_Compact_Embedding_And_The_Plus_One_Modulus.md)): `INTERIOR_FOUND_CONDITIONAL`. Flux plus an assumed instanton gives an interior minimum in the toy; a harmonic ½ appears in the simplest treatment but not in a supergravity check; not pinned to a pure number.
- **128 — Consistent orientifold toy** ([doc](hardening/128_Consistent_Orientifold_Toy_And_The_Halfway_Point.md)): `NOT_FOUND`. The tadpole allows exactly our brane plus one hidden brane; no superpotential, no hidden condensate, supergravity runs away; the halfway point was not found.
- **129 — DGKT fluxes on the orientifold** ([doc](hardening/129_DGKT_Fluxes_And_The_Brane_Position.md)): `ENDPOINT_ONLY` within BGK/DGKT. A stable vacuum exists (DGKT spectrum reproduced) and pins our brane at a = 0; no special cross-ratio (½, 2, e^{iπ/3}) found. The hidden brane is excluded by the flux tadpole.
- **130 — The brane position directly in M-theory** ([doc](hardening/130_M_Theory_Brane_Position_Test.md)): `A0_CRITICAL_ONLY`. Flux through the triangle 3-sphere fixes a = 0; doc 129's AdS mechanism does not carry over (it needs the Romans mass); the half-period point is symmetric only with tuned flux.
- **131 — An explicit compact G₂ orbifold T⁷/S3** ([doc](hardening/131_Explicit_G2_Orbifold_Instantons_And_The_Singular_Point.md)): `A0_SURVIVES` at the level of the superpotential, with one open issue (a light SU(2)×SU(2) at a = 0).
- **132 — Strong dynamics at a = 0** ([doc](hardening/132_Strong_Dynamics_Of_The_Leftover_SU2_At_The_Singular_Point.md)): `A0_SURVIVES_FULLY`. Exact symmetries forbid a generated superpotential (symmetry/holomorphy and Dorey's exact result), so a = 0 holds in the full quantum theory of the rigid N = 1 framework.
- **133 — All three masses and Dorey's x = −1** ([doc](hardening/133_All_Three_Masses_And_Dorey_Half_Period.md)): `N1STAR_ALLOWED_X_NOT_BRANE` (Q1 `MASSES_ALLOWED`; Q2 `X_NOT_BRANE_CIRCLE`). Dorey's x = −1 lives on the gauge-coupling torus, not our brane circle.
- **134 — Dorey's constant and the W = 0 vacuum** ([doc](hardening/134_Dorey_Constant_And_The_W0_Vacuum.md)): `W0_VACUUM_EXCLUDED_IN_FRAMEWORK`. With S-duality assumed, modularity forces C = 0, and no supersymmetric W = 0 vacuum exists at finite volume. (Doc 147 later dropped the assumption.)
- **135 — The tuned-coincidence slice** ([doc](hardening/135_Tuned_Coincidence_Slice.md)): `SHAPE_COINCIDENCE_ONLY`. The two tori have the same shape on a codimension-1 slice, and the half period lands on Dorey's Higgs point for only 2 of the 6 ways to identify the tori; this is a same-shape match, not a physical selection.

*Summary of 125–135:* wherever a vacuum exists it picks the mirror point a = 0 (x = +1). The fourth point stays **parked, not closed**.

### 8.2 Docs 1–95: the conoid, Dual-Zero and the particle-physics programme

These are the earlier programme. They did not produce the three-cone line; they are included so the picture is complete. The single source of truth for the core is [`../STATUS_CLAIMS_AND_RESIDUALS.md`](../STATUS_CLAIMS_AND_RESIDUALS.md); the public summaries are [`../BOTTOM_LINE.md`](../BOTTOM_LINE.md) and [`../PUBLIC_STATUS_SUMMARY.md`](../PUBLIC_STATUS_SUMMARY.md).

- **The locked conoid (docs 1–46 and the math notes).** *Why:* pin down, honestly, what can be proved about the surface with metric f = √(u² + 4ℓ₀² cos²(2v)). *Proved:* the metric from the embedding; an exact C₄ symmetry (A₅ is *not* an isometry); K ≤ 0 and integrable, but unbounded near the four tip nodes; C₀ = 2π ln 2 ≈ 4.35517 on the unit metric; the exact formula E₀(m;U) = (j_{ν,1}/U)² with ν = √(m² + ¼); total curvature −2π; the APS index of the untwisted Dirac operator on the truncated conoid is **0**, not 3; the tip is a geodesic boundary of length 8ℓ₀ with four nodes, not a cone (docs 44, 46). *Corrected by the November 2026 audit:* the older C₀ band 4.43–4.45 does not reproduce; the older bound 1/(4ℓ₀²) on |K| is withdrawn; "three generations from the index" was too strong and is now a labelled conjecture; the G_N prefactor 64π/45 is a convention lock, not a derivation. See [`AUDIT_CORE_SOLIDIFICATION_NOV2026.md`](AUDIT_CORE_SOLIDIFICATION_NOV2026.md).
- **Not derived from the conoid:** ω₀ ≈ 0.927 and the exponent 4/13; the flux M = 3 that would give three generations; the moduli of that surface; the gauge group; mass ratios; CKM/PMNS digits; the Higgs mass; percent-level unification.
- **Dual-Zero as a definition (docs 18, 37, 39, 51–54).** *Why:* keep the regulator honest, and check it is not hiding a derivation. *Result:* Dual-Zero is kept as a definition and as exact residual arithmetic. It does not select flux or moduli (doc 52), and re-running earlier models' numbers found no genuine change, so rounding was not hiding a derivation (doc 54). Doc 51 reviews earlier formulations and concludes the regulator to keep is the current definition.
- **Unification attempts and the missing principle (docs 44–50, 55–64).** *Why:* look for a principle that fixes the flux at 3 and the surface moduli. *Result:* none found. The Pati–Salam line meets at two loops, but with zero free parameters that is a consistency check, not a prediction. The gauge group follows from assumed axioms that no regulator selects. Baryon number is exact (no proton decay). The simple spectral top and Higgs relations miss (M_t ≈ 186–190 GeV, m_H ≈ 168–180 GeV). Lattice and cube structures (docs 62, 64), forced vector-like fermions (63) and matter-content searches (68) did not fix the top as a prediction.
- **Top/Higgs routes with supersymmetry (docs 65–95).** *Why:* the Higgs and top problem above. *Result:* under stated assumptions (SUSY, universal soft terms, μ > 0), doc 75 gets M_t ≈ 171.3–171.7 GeV and M_h ≈ 125.0–127.2 GeV, both within about 1σ with nothing fitted to either. **This is conditional and not a derivation of Standard Model masses**; it carries a stau LSP and a light m_A as open problems (docs 76–77 refine them). Follow-ups on the stau, gravitino dark matter, baryogenesis, collider signatures and BBN (docs 76–95) are calculation notes, each not significant. The gravitino mass is not predicted (doc 89); the bino-LSP window overcloses the universe (doc 81).
- **Shawn's physical intuitions tested against data (docs 65–66, 71, 74, 78, 79, 91, 95).** *Why:* test each idea honestly. *Result:* nothing significant. Time as a medium with reflecting "banks" (doc 71): no signal found in Planck TT (global p = 0.98 and 0.59 for the best echo, which is zero evidence), WMAP rings, gravitational-wave echoes, dispersion or α-drift bounds. Sound/frequency/chirp ideas (74): fail for the simple version, inconclusive for tuned versions. Ripple-then-settle and bounded-pond (65–66): a heavy natural field is fine, a light one with natural coupling is not. Dual-Zero alone cannot give Sen's black-hole log coefficient; it only preserves it (78). Figure-eight "absolute zero" layer (91): an exact reformulation of special-relativistic kinematics, predicting no family number, charge or mass ratio. Avenue scout and "no true nothing" (95): no sharp testable number.
- **Riemann hypothesis (docs 17, 27, 79 and `RESULTS_zeta_identification.md`).** Proposal only, and not a claim of this project. A non-circular identification test found no evidence that Dual-Zero critical points match zeta zeros, and the Hilbert–Pólya test (79) found the conoid Dirac spectrum clustered and time-reversal invariant, not GUE.

---

## 9. Open doors, ranked, and what is waiting for funding

**The math is paused (6 December 2026) until compute funding is available.** Ranked by how much each could change the picture. Nothing here is closed. Items marked **[needs funding]** need rented or paid computing and Shawn's approval for each run.

1. **The full-shape (global ALC) solve (door one) [needs funding].** The only test that could show the shape exists beyond the tip. It needs a boundary-value method at higher resolution, about $20–150 per attempt (docs 137, 143). **On hold; not run.**
2. **Order 6 and beyond for the three-brane tip [needs funding].** Order 5 is finished (doc 145, addendum 4). Order 6 needs irreps up to (12,12), dimension about 2,100, and more memory than the shared machine has free. The finite-circle three-brane solve is paid.
3. **Finite-symmetry (S₃ / Z₃) classes [needs funding].** A seven-dimensional computation of about 75 GB per copy (doc 150). Also doc 163's sector (14,4), registered in advance as not feasible in memory.
4. **Why the count is 3, and a proof of H.** Prove H in general, or prove the root formula (λ+3)(λ+4) = Casimir for all sectors, and explain the Hom-saturation rule (docs 146, 162, 163). A different symmetry search beyond the registered candidates. Free.
5. **Other tip modes switched on together with the rate-1 mode**, and the other three-brane modes (the swap-odd rate-1 mode, the second symmetric mode at 3.685). Free.
6. **The smooth / resolved compact G₂ (door three; reserved doc 139).** Not run.
7. **The far-region assumption beyond first order:** order ε², and a two-weight theory for the full G₂ equations (docs 148, 151, 156, 157, 161); the h₂ part of order ε³ (doc 155).
8. **The fourth point (doc 125).** Parked. Remaining routes: whether the tuned relation of doc 160 can be forced by a deeper symmetry or hold with whole-number flux; a consistent orbifold with an N = 2 sector (doc 153); non-symmetric pinning; U-dualities and non-geometric symmetries; the strong-coupling double zero of doc 147.
9. **Door two leftovers (doc 138b):** twisted-sector moduli and their dualities, non-linear U-dualities, IIA and heterotic dual frames, non-geometric fluxes, and a larger census.
10. **Higher-resolution retry of doc 143's free trial** (beyond t ≈ 0.5 it ran out of resolution).
11. **Loosened toys (doc 149):** whether a reversed arm or a flux-carrying core occurs in a real compact model. **Non-compact multi-cone spaces** and a proof of A1 (doc 150).
12. **Light-first, door four (doc 140):** reopens if a light-first rule bringing in a real scale or a sign rule is stated and tested. A metric-only version on the three points was not separately tested.
13. **Corrections that break volume scaling (doc 147):** Kähler or α′ corrections, other fluxes, D-terms or uplift. Also rates above 11 and an actual finite-circle metric for doc 154.

*Still: not constructed, not disproven.*

---

## 10. How to cite

- **Author:** Shawn Lee Dykes (originator). No company affiliation.
- **Concept DOI (all versions):** [10.5281/zenodo.24868109](https://doi.org/10.5281/zenodo.24868109). It always points to the newest version.
- **Earlier version DOI:** [10.5281/zenodo.24869806](https://doi.org/10.5281/zenodo.24869806)
- **Version of 6 December 2026 (v2026.12.06):** [10.5281/zenodo.24887495](https://doi.org/10.5281/zenodo.24887495)
- **Original deposit:** [10.5281/zenodo.24868110](https://doi.org/10.5281/zenodo.24868110)
- Repository: https://github.com/mohawksd9sd-maker/SAM3-DualZero-Conoid (see also [`../CITATION.cff`](../CITATION.cff)).

Suggested form: *Dykes, S. L. (2026). SAM3-DualZero-Conoid: three-cone G₂ tests and findings. Zenodo. https://doi.org/10.5281/zenodo.24868109*

---

## 11. Disclosures and gaps

- **Exact labels.** Labels in `CAPITALS` are quoted exactly as registered in each doc. Some contain words such as "EXCLUDED" or "COINCIDENCE"; they are the registered names, and the plain-language meaning is given beside each.
- **Not pre-registered / post hoc.** The formula (λ+3)(λ+4) = Casimir was found as an extra scan in doc 146; doc 162 addendum 1 is explicitly POST_HOC; the Hom-saturation rule began as a post-hoc pattern and was only then tested in advance (doc 163).
- **Deviations.** 137e (literal rule UNDETERMINED); 145 level 5 (the ordinary-precision rerun still missed one rule by 1.8e-10 against 1e-10; the designated extended-precision run passed); 148 (several checks adjusted after first runs); 160 (planted control failed as registered); 162 (builder overflow fixed in the open).
- **Corrections to earlier docs** are in later docs, not edits: 137b's modes (docs 143, 146), 137c's precision (137e), 115's "1.772 is gauge" (doc 145).
- **Summary scope.** This page summarises each doc; it does not reproduce the data. Details, commit hashes, code and tests are in each doc and in `experiments/`.
- **Local statements.** Every tip result is a local formal expansion, not a statement about a full finite-size space.

*Last updated 6 December 2026 (America/Chicago). Originator: Shawn Dykes. The math is paused; this page will be updated, add-only in spirit (no results removed), if work resumes.*
