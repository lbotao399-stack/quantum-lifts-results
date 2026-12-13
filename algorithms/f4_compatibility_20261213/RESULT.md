# Exact rank of the composed compatibility rows

**Result:** the two original third-source compatibility rows have rank
exactly **2** on the complete native third source. The stronger metric
contraction test on the old five-column kernel has rank exactly **5**.
Neither assertion is a rank of the induced third differential. The
canonical score remains **76/100**.

The calculation uses main at
`1ab48ec1e5bd34b0bbb972916d674199e4464318`
and does not replace any row of the full 658486-by-5584247 classical
matrix. It resolves the specific unknown composed rank identified in
[the higher-order inventory](../f4_higher_inventory_20261212/README.md#the-complete-remaining-equations).

## Native product identity

Keep the native metric \(B\), its inverse, the ghost insertion
\(S_0=\sum B^{ab}U_aV_b\), and the invariant dual-flavour bilinear
\(L=\sum_{I,a,b}B^{ab}\psi_{I,a}\gamma^I_b\).
Here the complementary two-flavour letters \(\psi_I\) carry the dual
flavour signs. Order the active pair as in the original symmetric
one-loop fan. The pairing with an invariant spectator of eight first
ghosts and six first scalars lies in the original third source:
\((4,4;3,3,3)\), length 16. It does not impose any restriction on the
complete source or assume that this product is classically closed.

In the ordered two-input fan the internal contraction is exactly
\[
\sum_{a,b,i,j} B^{ab} B^{ij}[e_i,e_a]\otimes[e_j,e_b]
=-18\sum_{u,v}B^{uv}e_u\otimes e_v.
\]
The swapped-output term has the same value. For a spectator scalar of
colour \(c\), the cross term has literal coefficient tensor
\[
\sum_{a,b,i,j}B^{ab}B^{ij}e_b\otimes[e_i,e_a]\otimes[e_j,e_c]
=\sum_{i,j} B^{ij}\delta(e_i)\otimes[e_j,e_c],
\]
where \(\delta\) is the metric transpose of the bracket, ordered as
scalar colour followed by ghost colour. The transposed bracket in the
remaining scalar and one emitted ghost is a differentiated-scalar
classical image. The swapped fan term has the same property with the
dotted colours exchanged. Every vector of the old five-column kernel
annihilates these images; no condition from the three matter values is
needed for this cancellation. The three complementary flavour terms
in the invariant insertion have the same signed internal contribution
by equivariance. Thus the restriction of each old functional composed
with the first-order operation to these native product tests is a fixed
nonzero common multiple of its contraction with \(S_0\). In the
per-complementary-pair fan convention the colour coefficient is
\(-18\), not an adjustable coefficient.

The new [native colour replay](colour_check.js) checked the inverse,
the adjoint Casimir, the internal fan, the full metric-transpose
coefficients and the full ordered cross fan. The [receipt](colour_receipt.json)
includes 2704 internal fan coefficients, 140608 metric-transpose
coefficients, and 7311616 ordered cross coefficients, with zero
residual. The swapped-output identity is obtained by exchanging the
two output slots of the checked identity, not by a second claimed
independent scan. Arithmetic is exact integer arithmetic after clearing
the fixed metric denominators.

## Full-column rank certificate

The old complete differentiated-scalar kernel has five independent
columns in the original 239-coordinate ordering. The original matter
restriction has rank three on it. Its homogeneous dual kernel
therefore has dimension two. No column is removed.

The ghost trace tensor for a five-ghost highest vector is tested on the
original four-ghost lowest word. Its coefficient on a second-leg
exterior word is calculated by the literal alternating deletion of
the matching basis letter in each of the 52 native arrays. This
follows from \(B^{-1}B=1\). The independent rational implementation
also contracts the two original metrics explicitly using ordered
exterior words, rather than reusing the coordinate deletion code.

Two input types suffice for a nonzero five-column minor. This is a
lower-bound witness on the **entire five-column domain**, not a
restriction of the unknown domain. Other types are not declared zero.
The full-domain upper bound of five is immediate. The two reconstructed
seed files match their original SHA-256 digests and satisfy the exact
native highest-weight, bracket, mixed and spin equations.

| Type | Scalar copies | Ghost copies | Nonzero trace rows |
|---|---:|---:|---:|
| (0,0,0,0) | 4 | 1 | 1 |
| (0,0,0,2) | 9 | 1 | 149 |

There are \(4+149\cdot9=1345\) literal coefficient rows in these two
types. In the original scalar-copy/ghost-copy order, a single
five-by-five pure trace minor is nonzero over the rationals. Its
integer determinant has 1661 decimal digits and denominator 1.
The exact rational elimination, the direct Leibniz determinant and
the independent Bareiss evaluation of the two residue matrices agree:

| Prime | Pure trace determinant | Joint matter/trace determinant |
|---:|---:|---:|
| 1009 | 864 | 732 |
| 1048571 | 25284 | 15764 |

The [exact receipt](exact_receipt.json) records every chosen row,
both complete residue matrices, determinant digest and seed hashes.
The earlier [modular receipt](modular_receipt.json) records the three
matter rows and two trace rows that jointly give rank five. The exact
review does not require the scalar-bracket basis reconstruction: its
minor uses only the trace map. Thus the pure trace map is injective on
the entire old kernel, in particular on both homogeneous directions.

The invariant pairing between the complete scalar and ghost modules
is nondegenerate. The trace computation gives literal highest-tensor
coefficients of the invariant dual on the full spectator space;
nonzero coefficients establish that this dual is nonzero. Since the
bilinear and metric insertions are invariant, the product identity
therefore proves injectivity of the first-order composition on the
two homogeneous directions on the complete singlet source. No
operator selecting an irreducible part of a cochain has been applied.

## Integration and precise limit

The two composed rows must be retained. The new test proves their
ordinary row rank two, **not** their rank modulo the classical row
space. In particular, the fact that the invariant bilinear has a
classical differential is not ignored. These product tests are not
asserted to be admissible third-page cycles.

For any prospective third Ward functional on the nine-scalar terminal
space, evaluate its extension equation on the invariant bilinear
times the full first-jet spectator. The classical map on this test is
the product of the classical differential of the bilinear and the
spectator, because the spectator has only first jets. The other side
is the metric contraction of the old functional with the common
native fan coefficient above. This supplies two independent linear
anchor equations for the two old free coefficients. The joint minor
specifies coefficient tests that are invertible on those free
directions. They can be used in the coupled solve, retaining every
other original equation and the complete new dual domain.

This result does not decide whether the particular old functional's
first-order composition belongs to the augmented row space. The
full nine-scalar matter and differentiated-scalar equations, all
cross-type cancellations, and both compatibility conditions remain
required. No positive third map, fourth map, physical protected-product
claim, instanton claim, chaos claim, or score point follows.

## Independent replay

The native modular run completed successfully:
[49142258558](https://github.com/lbotao399-stack/quantum-lifts-results/actions/runs/49142258558).
The separate exact rational replay, including the native colour check,
completed successfully:
[49142530776](https://github.com/lbotao399-stack/quantum-lifts-results/actions/runs/49142530776).

Reproduce from the repository root (assertions enabled):

~~~sh
node algorithms/f4_compatibility_20261213/colour_check.js
python3 algorithms/f4_compatibility_20261213/run.py --work /tmp/f4-compatibility-mod
python3 algorithms/f4_compatibility_20261213/exact_review.py --work /tmp/f4-compatibility-exact
~~~

The rational replay reconstructs the two pinned integer seed files
from their original two-prime CRT recipes, verifies the native
equations using GMP, and evaluates the pure trace determinant over
the rationals, independently of the modular rank calculation.
The old five-column kernel and its matter-rank proof are cited
inputs, not new independent results. The witness is an unscored
scientific calculation; it does not change the original discovery
budgets or scoring rules.
