# SO(19): complete native next-page duality criterion

Reviewer: `/root/chaos_calibration`, GPT-6 Astra Pro, 2026-12-11.

This is a read-only algebra and implementation audit. No new adjoint,
next-page coefficient, or passing next-page certificate is asserted. The
complete first-image verifier has priority when its producer finishes.

## The actual native domains

The original source parameters remain `N=19, p=10, r=5`. The source and
every allowed correction have total jet excess one: exactly one second jet
and otherwise first jets. The relevant first-jet targets are:

| Native grade | Dotted-first weight | First-jet length | Correction length | Complete stable ordered dimension |
|---|---|---:|---:|---:|
| 4 | `(6,6;4,4,4)` | 24 | 23 | 59169 |
| 3 | `(7,7;3,3,3)` | 23 | 22 | 0 |
| 2 | `(8,8;2,2,2)` | 22 | 21 | 257 |

The grade-three ordered dimension is zero because every surviving sorted
orthogonal trace has even length. The grade-two basis is the complete
257-coordinate basis already present in the public `p10/relations.json`
inside `structural_reduction_20261204/certificates/p10-complete.tar.gz`.
Its SO(15) relation pairings are not SO(19) inputs; only the stable basis is
colour independent.

There is also a direct bijection with the known `(4,4;2,2,2)` basis. There
are only six scalar letters. Five plus occurrences outside pure `S` factors
would require at least seven scalar letters: two traces containing both
ghosts already require at least seven; one such trace and four one-scalar
plus traces would repeat one of the three odd generators; with none, five
distinct plus traces cannot all be linear in the three scalar flavours.
The same argument holds for minus occurrences. Every `(8,8;2,2,2)` ordered
monomial therefore contains at least `S^4`. Removing those four factors is
a bijection, with inverse multiplication by `S^4`, and preserves every one
of the 257 coordinates. This statement does not restrict any incoming
homogeneous correction.

All twelve second-jet species must remain in each correction domain:
three with two dotted slots, six with one dotted and one scalar slot, and
three with two distinct scalar slots. Only the last three can contribute
to the native first quantum action, but the others can occur in classical
columns and homogeneous corrections. They cannot be deleted from the
classical domain.

The whole-weight determinant bounds in
`algorithms/higher_lifts_20261211/ORDERED_RELATION_PROOF.md` give zero raw
finite first-jet relations at grades three and two. At grade four, raw
finite relations are nonzero. The published ten-type character inventory
gives 195 predecessor and 81 first-jet relations in the full spin/flavour
singlet. Those are representation dimensions, not classical map ranks.

The 56 recipes and their 53-dimensional coefficient kernel describe the
image of finite relations in the stable ordered quotient. They do not
describe every raw finite relation, every classical cycle, or every allowed
homogeneous correction.

The independent lightweight character calculation in
`so19-next-page-domain-inventory.json` now distinguishes the complete scopes:

| Grade-four finite-specialization kernel | Raw length 23, excess one | Raw length 24, first jets |
|---|---:|---:|
| Entire balanced weight | 258050 | 74454 |
| Scalar singlet, all balanced dotted components | 1013 | 301 |
| Full spin/flavour singlet | 195 | 81 |

The raw scalar-singlet relation space maps to the accepted rank-three
ordered image. Its kernel therefore has dimension `301-3=298`. This is a
kernel of the ordering map on raw finite relations. It is not a `Q0` rank,
not the complete `Q0`-closed correction dimension, and not the 53-dimensional
kernel of the 56-recipe presentation.

## Exact identities that suffice

Use the inherited covector names `lambda`, `first`, and `second`.
Here `lambda` is a functional of the full grade-two ordered quotient;
`first` acts on raw grade-three first-jet polynomials, and `second` acts on
raw grade-four first-jet polynomials. Require the literal identities

```text
lambda Q1 = first Q0,       on every native grade-three correction column;
-first Q1 = second Q0,      on every native grade-four correction column.
```

In addition, `second` must vanish on the entire raw finite-relation ideal
at grade four. `lambda` and `first` already descend because the full
first-jet finite kernels at their weights are zero.

These conditions remove every homogeneous ambiguity. For two allowed
choices of `O1`, their difference is finite-colour `Q0`-closed; its stable
`Q0` image may be a nonzero raw finite relation. The induced difference of
`O2` satisfies the corresponding classical continuation equation. Thus

```text
lambda Q1 (difference of O2)
    = first Q0 (difference of O2)
    = -first Q1 (difference of O1)
    = second Q0 (difference of O1)
    = 0.
```

An additional arbitrary finite `Q0`-closed change of `O2` also pairs to zero
by the first identity. This covers both stable classical cycles and cycles
whose stable classical image is a raw finite identity. In particular, it
includes all directions with zero ordered-relation image, whether or not
they occur among the 53 recipe-kernel vectors. No native kernel basis has
been restricted to obtain the conclusion.

For a particular continuation in the inherited signs,

```text
Q0 O1 = R - Q1 O0,
Q0 O2 = -Q1 O1,
```

where `R` is an actual native finite relation. The same identities give

```text
lambda Q1 O2 = second (R - Q1 O0) = -second Q1 O0.
```

The full raw pairing on the right is not determined by the ordered
59169-coordinate first image. The new `second` support can require inverse
parents absent from the current 152-frame source pass. Those extra source
coefficients must be evaluated by the unchanged native oracle and retained
with their complete contractions.

## A concrete construction without a cochain projector

Start with the complete 257 target coordinates. For any proposed `lambda`,
form `first` by the exact transpose of `Q1` followed by the tensor-natural
odd-trace primitive. Every grade-three first-jet word has an odd trace, so
the primitive is a right inverse of `Q0` on this entire target. Any solution
of the first adjoint identity must agree with this `first`; it is not a
chosen truncation of the row. Its full-column identity still requires an
actual check.

Next form a raw `second` using the transpose of the literal full sorting
homotopy. Retain an arbitrary functional of the complete 59169-coordinate
ordered grade-four quotient as its homogeneous row freedom. Adding that
functional changes no `second Q0` column. Solve the full adjoint residuals,
finite-relation descent equations, and any claimed covariance equations
together over exact rationals.

The existing `tree_split` uses canonical cuts and is not literally
equivariant. Its covariance must not be assumed. If invariant covectors are
used to reduce relation checks to the accepted flavour-singlet recipes,
their invariance must be established by exact contragredient generator
equations on the complete native domains. Solving these equations is
different from applying a projector to a source or correction. Alternatively,
retain the entire balanced raw relation space and check it directly.

The inherited wrappers in `native_solver_20261204/so11.py` and
`structural_reduction_20261204/construction.py` are not ready-made SO(19)
certificates. The first fixes SO(11), power six, and a pure glueball endpoint.
The second fixes `N=p+5` and explicitly applies a whole-chain singlet
projector. That latter operation is excluded here. Only their literal native
kernels, complete incidence generators, and exact all-column verification
pattern can be reused.

## Every entering column

For each adjoint equation enumerate the union of:

1. Every inverse `Q0` column incident on the upper raw covector support.
   The inherited `tree_columns` generates all adjacent cyclic merges,
   retaining the literal divided-jet coefficients, including repeated odd
   pairs.
2. Every inverse `Q1` column incident on the lower raw covector support.
   Use the full inverse orthogonal reconnection, including an adjacent
   marked pair whose other cut lies on any spectator trace. Use
   `parents(..., active_even=False)`.

All columns outside this union have zero incidence on both sides by the
explicit inverse-incidence theorem. Every column in the union must be
evaluated with the complete native `Q0` and `Q1`, and every exact residual
must vanish. The source primitive's odd-active-trace zero rule cannot be
used to omit columns of arbitrary homogeneous corrections. The specialized
five-partner source acceleration also cannot be used unchanged at grades
three or four.

For the second row construction, the inherited
`so11_oracle.NativeChain.inverse_tree_candidates` is **not complete for the
general even-trace sorting branch**. A merge in a later trace takes place
after every earlier trace has been sorted. Its parent can therefore contain
sorted spectator traces whose original cyclic words were different. The
inherited inverse changes only the active trace and misses these preimages.
The unchanged-spectator statement is valid for the odd primitive branch
and for earlier pure mixed-ghost bilinear spectators, whose orientations
have only one canonical native representative.

The complete replacement must also enumerate every possible earlier
spectator orientation, retain every raw candidate, and determine its
coefficient by the complete forward `tree_split`. The active trace can be
generated by reversing the literal compare-exchange schedule, with both
preimages of each strict comparison retained. Completeness is a structural
inverse-incidence proof; forward tests alone do not prove that a candidate
inventory is complete. The exact full-weight counterexample, corrected
proof, and executable finite controls are recorded separately in
`SORTING_TRANSPOSE_CORRECTION.md`.

The previous version of this note is preserved byte for byte as
`history/NEXT_PAGE_DUALITY_METHOD.before-spectator-correction.md`, with SHA256
`105d49a9f1c3d1439638a390d9f7b25c3935e70775437937db531fdf04f1fed3`.
This correction changes no accepted first-image calculation or current
grade-three primitive: both use the tensor-natural odd-trace operator,
whose spectator traces are unchanged.

## Raw finite-relation descent

Once the full adjoint identities are verified, path straightening inside
the finite determinant ideal is legitimate. A path interchange is `Q0` of
a finite relation containing one second jet. If a ghost participates, its
`Q1` image is zero by the three-scalar-slot rule. If two scalars participate,
its `Q1` image is a finite grade-three first-jet identity; the whole grade-three
finite kernel is zero. Consequently `second` annihilates every such raw
interchange difference.

Only after this argument and the required covariance checks may the 56
complete invariant recipes replace direct enumeration of raw finite
relations. Their complete raw `second` pairings must factor through their
verified ordered rows. The 53 recipe-kernel residuals are necessary checks
of that factorization, but the preceding whole-column and finite-ideal
arguments supply the missing completeness statement. The ordered rank
three cannot be assigned to the raw 195-to-81 classical relation complex.

## Missing decisive calculations

- Construct all coefficients of the proposed `lambda`, `first`, and `second`
  and retain their exact supports.
- Produce both full entering-column inventories and check every adjoint
  identity, including columns with no ordered image.
- Certify any covariance used to limit finite-relation descent; apply no
  cochain projector.
- Verify complete raw relation descent, either directly against a
  character-complete native basis or through the full straightening proof
  and all 56 raw pairings.
- Evaluate the complete raw contraction `-second Q1 O0`, including every
  additional inverse parent required by the new dual support.
- For a nonzero obstruction, one fully descended nonzero pairing suffices
  to rule out every continuation. For a zero/continuable decision, either
  construct the full primal continuation or prove that the computed dual
  rows span the entire annihilator. Zero on a chosen dual does not suffice.

All bare higher kernels vanish on the whole excess-one correction spaces:
an order-`k` operation has `k+1` inputs with at most `k+2` scalar slots, while
it requires `3k`; `3k-(k+2)=2k-2>0` for every `k>=2`. This support statement
does not decide the induced next page or any final-page milestone.
