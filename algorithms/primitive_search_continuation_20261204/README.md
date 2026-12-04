# Complete Sp4 classical class and primitive audit

This directory continues the public, prospectively registered Sp4 search in
[`../sp4_discovery_20261204/`](../sp4_discovery_20261204/). It uses the original
native divided-Taylor letters and defining symplectic trace, with every jet
distribution, finite-colour relation, and homogeneous correction retained.
No quarantined/private material is an input.

## Completed classical calculation

At dotted-first weight `(3,3,7,0,0)` and length `11`, the complete classical
finite-rank cohomology of `Sp(4)=USp(8)` is **one-dimensional over Q**.

| Length | Formal dimension | Finite dimension | Complete identity dimension |
|---|---:|---:|---:|
| 10 | 11,419 | 11,352 | 67 |
| 11 | 11,627 | 11,439 | 188 |
| 12 | 5,699 | 5,516 | 183 |
| 13 | 937 | Not needed for the finite quotient | Not used |

The exact stable differential ranks are `6940`, `4687`, and `937` from lengths
10, 11, and 12. Thus the stable middle cohomology vanishes:

```
11627 - 6940 - 4687 = 0.
```

The target stable cohomology has dimension `5699-4687-937=75`. Its entire
cokernel is retained. In particular, the calculation does not confuse a closed
finite identity with an identity in the universal differential image.

The complete connecting-map calculation gives

```
dim(I_12 intersect im Q0) = 183 - 61 = 122,
dim Q0(I_11) = 121,
dim H_finite(Y=11) = 122 - 121 = 1.
```

All 122 intersection coordinates and all 188 homogeneous source-identity
images are exported. The explicit representative contains 14,487 canonical
trace terms; its 12,378-term differential is an exact finite identity. The
complete separating functional has value `1`. The certificate proves fortuity
because the entire stable middle cohomology is zero.

The complete formal complex was independently checked with a different literal
Taylor differential and signed dihedral canonicalizer. The separate package
[`../symplectic_independent_20261204/`](../symplectic_independent_20261204/)
independently rebuilds every Pfaffian recipe, all finite/stable character bounds,
all 183 projection equations, all 122 intersection rows, the full 188-row source
image, both separating witnesses, and the representative. Its Sp4 review
confirms `H=1` over Q.

## Transported lower representative

The four prospectively registered odd actions, including the public correction
of the native suspension sign, give a nonzero finite closed class at
dotted-first weight `(1,1,7,2,2)`, length `11`, level `28`. Its physical charges
in the existing convention are

```
E = 13, R = (7,2,2), J_L = 1, J_R = 0.
```

The raw transported polynomial has 88,193 terms. It fails the first flavour
highest-weight equation; this failure is retained. The exact flavour projector
`1 - 13 A/72 + A^2/144`, where the code expands
`A = E21 E12 + E31 E13 + E32 E23`, gives a 289,073-term polynomial satisfying
both flavour and the dotted highest-weight equations literally. These are
operations on the existing representation, with no change of letter or trace
normalization.

Applying the four registered reverse actions to the projected polynomial and
then pairing its differential with the complete original functional gives
exactly **72**. This proves finite closure, non-exactness, and fortuity of the
projected parent. It does not by itself prove a superconformal primary.

## Proper products

The complete proper-product exclusion is in [PRODUCT_PROOF.md](PRODUCT_PROOF.md).
It uses the symplectic second fundamental theorem below length ten, the complete
length-two factor census, and eight complete length-nine image-rank certificates.
The extra eighth channel is harmless and retained even though its length-two
factor has zero cohomology. All eight finite image ranks equal their universal
ranks, so none supplies a fortuitous product factor. A length-nine factor of
coordinate degree nine is universally closed directly and is included in the
proof.

The reverse transport is a composition of graded derivations. Consequently its
value on every proper parent product is a sum of proper products in the original
sector. The exact nonzero pairing `72` separates the parent from the full proper
product span together with stable classes.

## Descendant audit and current claim boundary

`descendant_actions.py` expands all two conformal and nine odd lowering actions
in the native convention. It verifies their graded commutation with `Q0`, the
creation operators' explicit inner-gauge commutators, and their adjoints under
the repository's existing positive one-letter radial norm. The entire lowering
module reduces to five compact highest-weight components. One is literally
zero. `solve_lowering_identities.py` seeks an explicit finite identity for each
of the other four whose differential equals the complete lowering defect. A
success proves that lowering zero in the fortuitous quotient; a sampled failure
does not prove a nonzero class or a complete obstruction.

The complete descendant proof, the invariant joint product/descendant quotient,
the old-family equivalence review, and the independent decisive checks remain
mandatory before a new primitive-family claim. This directory does not award a
score, claim a quantum lift, claim a complete frontier, or claim an untwisted
physical protection theorem. The unchanged F-C04 gate stays open until every
one of those conditions is met.

## Portable artifacts

[`data/MANIFEST.json`](data/MANIFEST.json) hashes the portable JSON outputs,
including the full formal complex, all finite relations, all projection and
quotient coordinates, explicit parent polynomials, native matrix comparisons,
factor frames, and development logs. None of the complete mathematical outputs
is replaced by a selected candidate or a dimension summary.

The 112 independently generated native-matrix identities are only an additional
comparison with the complete Pfaffian banks: 50 at length eleven and 62 at
length twelve. The unfinished remaining native-matrix blocks are not called
complete. The complete finite identity spaces instead have the independently
verified Pfaffian construction and exact character dimension bounds.

## Reproduction

Run from the repository root with the existing pinned native runtime and
`python-flint`, NumPy, and SciPy. `WORK` denotes a new output directory, not a
required hidden input.

```sh
python -B algorithms/primitive_search_continuation_20261204/build_formal.py --help
python -B algorithms/primitive_search_continuation_20261204/formal_ranks.py --help
python -B algorithms/symplectic_relations_20261204/generate.py --help
python -B algorithms/primitive_search_continuation_20261204/identity_quotient.py --help
python -B algorithms/symplectic_relations_20261204/compressed_quotient.py --help
python -B algorithms/primitive_search_continuation_20261204/transport_parent.py --help
python -B algorithms/primitive_search_continuation_20261204/project_parent_highest_weight.py --help
python -B algorithms/primitive_search_continuation_20261204/factor_channels.py --help
python -B algorithms/primitive_search_continuation_20261204/descendant_actions.py --help
python -B algorithms/primitive_search_continuation_20261204/descendant_highest_components.py --help
python -B algorithms/primitive_search_continuation_20261204/solve_lowering_identities.py --help
```

Exact run commands and interrupted development paths are recorded in
[DEVELOPMENT_ATTEMPTS.md](DEVELOPMENT_ATTEMPTS.md). The original source snapshots
retain the code hashes printed by receipts before parameter-only generalization
or the factor-proof docstring correction.
