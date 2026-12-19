# Complete rational compatibility of the actual four-spectator matter subsystem

Canonical score remains **76/100**. The selected four-spectator
subsystem in ACTUAL_COUPLED_ROWS is now decided by exact row-space
saturation and the Ward identity, without reconstructing the expensive
new old-functional values. This is a solvability certificate for that
entire subsystem for **every member of the prescribed old affine
family**, not a differential certificate or a decision of the full
30117-coordinate augmented problem.

## Exact result

Keep the original fixed ghost words and the four spectator products
from the previous run, in native zero-based colour notation:

| Block | First triple | Second triple |
|---|---|---|
| 0 | 11,12,42 | 11,12,42 |
| 1 | 11,12,42 | 17,18,42 |
| 2 | 11,17,42 | 12,18,42 |
| 3 | 11,18,42 | 12,17,42 |

Every block contains all 2704 ordered-pair rows. The standard
determinant-word dictionary is complete, so these are rows in a
single faithful nine-scalar polynomial space. No columns are selected
by colour or weight; the 163149 *incident* standard columns contain
all nonzero entries of these particular 10816 rows. All nonincident
columns remain free. They are not discarded from a global solve.

The rational rank of the combined rows is **7956**, and the left
nullity is **2860**.

Proof: the complete local split has rank 2652 (MATTER_LOCAL_SOLVER),
with 52 independent predecessor directions. Multiplying by a
spectator polynomial cannot increase that rank. In addition, the
literal spectator relation is

    block 1 - block 2 + block 3 = 0

for every marked pair. Therefore the rational rank is at most
3 times 2652 = 7956.

An independently executed integer implementation decoded the pinned
native F4 input, assembled the four complete split row dictionaries
using determinant straightening and exact signed coefficients, and
performed elimination modulo the prime 1009. The cumulative ranks were

    2652, 5304, 7956, 7956.

There are 500051 nonzero matrix entries. The final echelon dictionary
has 539240 nonzero entries in that implementation's column order.
This proves the matching rational lower bound: an integral minor
nonzero modulo 1009 is nonzero over the rationals. No conclusion
from a modular upper bound is used.

To prove that these are **all** compatibility conditions, work in
the vector space of 10816 row labels. The four local predecessor
subspaces are a direct sum of dimension 4 times 52 = 208. The
subspace of relation vectors (0,t,-t,t), for arbitrary ordered-pair
coefficient vector t, has dimension 2704. Its intersection with the
four local predecessor subspaces consists precisely of t in the
common 52-dimensional predecessor subspace. Their sum therefore
has dimension 208 + 2704 - 52 = 2860, the entire rational left
kernel by the rank equality. There is no additional compatibility
condition on the old coefficients from these four blocks.

## Actual right-hand-side compatibility, not a rank-only inference

Let the old functional satisfy its original three prescribed scalar
values with both original homogeneous coefficients arbitrary.
The native Ward/predecessor identity in MATTER_LOCAL_SOLVER proves
that the full matter RHS vanishes on every one of the 52 local
predecessor directions at each fixed spectator and ghost. This
argument does not require evaluating an old functional at any
new native word, and does not assert local predecessor compatibility
for arbitrary unrelated five-column coefficients.

For the other relations, denote the scalar spectator polynomial by P.
For each pair of native colour labels b,c, define E_bc on the full
literal scalar polynomial ring by replacing a scalar of colour c
by one of colour b, summing over all its occurrences and retaining
its flavour. The seven-active-position fan on marked pair (a,b)
and P is exactly the sum over c of

    fan(a,c) applied to (E_bc + 3 delta_bc) P,

with the eight original ghost factors untouched and both ghost
insertions carrying their literal exterior signs. This is simply
the product rule on the two determinant triples plus the three
same-column terms. It is linear in P. In particular the full
right-hand-side combination of blocks 1,2,3 vanishes since their
spectator polynomial combination vanishes identically. No assumption
about the individual old word values is needed.

The independent integer calculation expanded the three spectator
polynomials directly into all 36 flavour assignments each. It
compared the literal polynomial colour-replacement derivative with
the sum of replacements of individual determinant slots, for
every b,c from 0 through 51. Results:

- 8112 complete derivative dictionary comparisons;
- 756 nonzero derivative dictionaries, with 30528 nonzero terms;
- 2704 zero signed relation dictionaries, including the same-column
  term by the original spectator relation.

These comparisons prove the fan identity before contraction against
any old-functional coefficient, so they apply to all ghost
coefficients and every native a. The already proved exact local
Ward identity then supplies the other generating relations.
The combined RHS is in the exact rational image of the complete
10816-row subsystem for every admissible old affine coefficient.
This proves existence, but does not explicitly construct the new
particular values of the scalar covector or a globally invariant
solution. All homogeneous solutions and the two old homogeneous
directions remain free.

## Failure retained; reproducible replacement

The previous [run 49278476695](https://github.com/lbotao399-stack/quantum-lifts-results/actions/runs/49278476695)
was terminated by runner shutdown (exit 143) in the expensive old
functional evaluation. Before that termination it successfully
reported all 69872 independent split-product polynomial checks,
51732 nonstandard products, 2704 cross-spectator row identities
and 13520 old local residual checks. Its direct new RHS evaluation
and final coupled elimination did not finish. This replacement
certificate proves solvability without those expensive evaluations;
it does not claim a measured speedup or retroactively certify that
failed execution.

A separately written Python verifier rebuilds every row and all
four independent predecessor sets, independently replays the
integer scalar product-rule checks, and computes the rank minor
at the two registered primes. The first modular computation and
the derivative comparison described above were actually executed
in a separate implementation. The [independent Python CI replay](https://github.com/lbotao399-stack/quantum-lifts-results/actions/runs/49299349135) completed successfully, reproducing both the rank and every derivative check. The minor determinant residues are 935 modulo 1009 and 815510 modulo 1048571, in its recorded pivot order. All 208 local predecessor row checks and all 2704 Pluecker row checks vanish. The [complete artifact 16759360277](https://github.com/lbotao399-stack/quantum-lifts-results/actions/runs/49299349135/artifacts/16759360277) preserves the full coordinate dictionary, selected minor row and column indices, and the nonzero pivot-product determinant residues.

    python3 -B algorithms/f4_spectator_syzygy_20261213/COUPLED_COMPATIBILITY.py --output /tmp/coupled-compatibility.json

The next task is the actual **global** augmented membership,
not more fixed-ghost four-block rank controls. This proof eliminates
this particular subsystem as a potential obstruction but does not
eliminate its rows or claim that all other overlapping spectator
relations follow from the same two types. The full differentiated
scalar rows, gauge and ghost equations, both composed compatibility
rows, and fourth-order chain remain mandatory. The SU3 window is
already complete in PR22; no duplicate scan was made. No gate or
ledger change.
