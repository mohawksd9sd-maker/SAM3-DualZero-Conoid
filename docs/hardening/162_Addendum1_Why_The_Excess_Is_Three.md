# Doc 162, addendum 1 — Why is the excess 3 at the order-13 resonance in (4,8) and at 12 in (6,6)?

**Originator: Shawn Dykes. Status: POST_HOC.** This does not change doc 162's verdict (no registered outcome label applies; commit 4619303). The candidate explanations and their rules were pre-registered before any addendum code (`experiments/doc162/addendum1/criteria162a1.json`, commit ff723c3).
- Code: `experiments/doc162/addendum1/explain162a1.py`, `assemble162a1.py`, `run_a1.sh`.
- Results: `results162a1.json` (with a `summary` block). Tests: `tests/test_doc162a1.py` (6).
- Compute: free and light, 4 BLAS threads, a few minutes. It uses only the saved doc 162 data, and no representation is rebuilt except three small ones for a control.

## Short answer
- **The 3 is real.** It is not a rank artifact. In both sectors the kernel is exactly 7 gauge modes plus 3 genuine modes, with a gap of about 5e14 to the next singular value, in both ways. At λ+0.37 the genuine space is empty.
- **The three zeros are independent and simple.** The three smallest singular values near the root all scale like ε¹ (measured exponents 1.00, both ways). That is a semisimple triple, with no Jordan chaining.
- **It is not specific to order 13.** The excess is 3 at both formula roots, integer or not, in every sector whose Hom dimensions are the full fibre dimensions, [1,6,15,20,15,6].
  - That is 10 sectors and 20 roots: (4,2) (4,4) (4,6) (4,8) (6,2) (6,4) (6,6) (8,2) (8,4) (10,2).
  - In every other sector the excess is 0 or 1. This covers 18 of the 28 sectors tested, all with p = 0, q = 0 or p = 2.
  - Numpy and mpmath agree on every row, with no grey call.
  - So the 3 follows the Hom-space size of the sector, and order 13 is just where an integer root first lands in such a sector.
- **A symmetry multiplet was not shown.** The detector I registered for it failed its own control (details below). So nothing is claimed either way.
- **The three modes are not confined to one Hom block.** They mix all 10 label blocks, and the largest block holds 15% of the weight.
- **The jump comes from the intersection of the two equations.** The cone-closure equation alone and the Θ′ closure alone each keep a constant kernel dimension (15 and 20). Only the combined system jumps, by 3.
- **What the SAM-3 source sees: all three survive in (4,8), none are swap-even in (6,6). Not "exactly one".**
  - (4,8) has a 1-dimensional U(2)-invariant space with swap parity +1. All 3 genuine modes give U(2)-invariant, swap-even forms.
  - (6,6) has swap parity −1. All 3 give U(2)-invariant forms, and 0 of the 3 are swap-even, so swap-even sources do not reach it.

## Candidates and their registered status
| Candidate | Status | Evidence |
|---|---|---|
| E1 rank artifact | **ruled out** | kernel 10 in both ways, gap about 5e14 (way 1 and way 2) |
| E2 residual symmetry multiplet | **undetermined (detector failed its control)** | commutant algebra on the 3 modes has dimension 9 in both sectors; see below |
| E3 one Hom/isotypic block | **ruled out** | 10 blocks carry weight; the top block holds 15.8% in (4,8) and 14.6% in (6,6) |
| E4 sector-structural | registered label **SECTOR_SPECIFIC**, with a clean rule | e = 3 exactly in the Hom-saturated sectors, 0 or 1 elsewhere |
| E5 source of the jump | **intersection only** | D3 kernel 15 and D4Θ′ kernel 20 do not jump; M jumps 7 to 10. Poincaré control passes. |
| E6 local structure | **semisimple triple** | exponents 1.00, 1.00, 1.00 in both ways; the excess-1 controls give 1.00 |
| E7 what the source sees | (4,8): 3 invariant, 3 swap-even. (6,6): 3 invariant, 0 swap-even | below |

## E2: why no symmetry claim
The commutant of the pencil restricted to the 3 genuine modes spans a full 3×3 matrix algebra (dimension 9). That looks like a multiplet, but the planted controls show it proves nothing.
- A planted pencil with a genuinely symmetric triple (I₃ ⊗ small pencil) gave NONABELIAN, as it should.
- The registered planted-control **B** has no symmetry: a generic pencil with a semisimple rank-3 drop. It also gave NONABELIAN, and I had registered that it must give NONE.
- The reason is general. In any regular pencil, a semisimple eigenvalue of multiplicity 3 forces a gl(3) in the commutant. So the detector cannot tell a symmetry from an accidental triple.
- Hence E2 is reported as UNDETERMINED, not as "symmetry confirmed". I did not edit the registered rules after the fact. A better test would need a different design, and I did not run one.
- The excess-1 sectors give algebra dimension 1, as expected.
- The planted Jordan control C is read correctly by E6 (exponents 2, 2, 1).

## E7: how the survival count was done
- **Argument.** The U(2)-invariant space N of each sector is 1-dimensional and W is irreducible. So A ↦ f_A(g) = A·ρ(g⁻¹)v₀ is injective on Hom_H(W, forms), and every genuine mode gives exactly one U(2)-invariant form. Its swap parity is that of v₀.
- **Way 1 (the real sectors).** I checked the swap parity saved at build time. At the base point the three genuine modes have only rank 2 (gauge modes rank 4), so at that single point one combination vanishes. The full Hom rank is 3.
- **Way 2 (control sectors).** In (0,4), (2,2) and (4,2), the rank of the form fields over 200 random group elements equals the number of Hom elements in every degree (injective). The swap eigenvalue on N matches the saved one: (0,4) +1, (2,2) −1, (4,2) +1.
- **Limit.** The injectivity was verified numerically on those small sectors, not by sampling the group on (4,8) itself, because that would mean rebuilding a 2415-dimensional representation. These are complex dimensions. Whether the actual real source can use all 3 (reality conditions) was not tested.

## Disclosures
1. The registered E2 control B failed, as described above.
2. The first run of the sector analysis used a rule that hard-coded kernel = 10 for E1. That mislabelled the excess-1 controls as undetermined. I changed it to kernel = gauge rank + genuine dimension, which is the same rule as registered for the real sectors, and reran everything.
3. The criteria were pushed first (ff723c3) and the results afterwards, so this addendum used two pushes. Pre-registration needs the first push before any code.
4. A post-hoc side note for doc 146: its wording "one simple pair per sector" is about distinct root values. In the Hom-saturated sectors each root has multiplicity 3 (rank drop 3). This does not change doc 146 or doc 162.
5. The Hom-saturation rule is an observed pattern, checked on 28 sectors, not a proof. I did not find why the number is 3.

*A negative here means only "not found within the tested framework".*
