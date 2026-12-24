# Independent review of the complete ten-type construction

## Scope accepted

The original ten-type registration, initial campaign snapshot, bounded
marked continuation, and complete spectator continuation preserve all
1117 original scalar/ghost variables. Their scalar multiplicities agree
with the independent complete shape-(3,3,3) character. They award no
score credit and make no completed coupled-rank claim.

The retained inventories are

\[
\begin{aligned}
\text{scalar copies}&=37+2+44+39+118+100+16+51+113+5=525,\\
\text{ghost copies}&=2+1+1+3+1+3+1+2+3+1=18,\\
\text{original variables}&=74+2+44+117+118+300+16+102+339+5=1117.
\end{aligned}
\]

The source and inherited-input hashes are authenticated by
`review_ten_type_scope.py`; its exact checks are saved in
`review_ten_type_scope.json`. This source audit does not substitute for
the remaining native scalar or coupled-kernel checks.

## Complete scalar and marked control

The separate tuple implementation `ten_type_scalar_review.py` imports the
pinned native Lie bracket and the earlier independent exterior arithmetic.
It does not import the C++ scalar producer or its recurrence. Its frozen
registration is `TEN_TYPE_SCALAR_REVIEW_REGISTRATION.json`.

For the complete two-copy input (0,0,0,8), the independent check verifies
all 964 scalar coordinate rows, all 20 highest-presentation equations,
both adjacent transfer maps, and all 60235 literal marked rows. Both
transfers vanish exactly. The first transfer reconstructs all five
exterior-cube branches, both exterior-square branches and all 52 colours;
7810 intermediate coefficient coordinates are checked.

The selected scalar-coordinate matrix, with its native row labels saved
in `ten-type-scalar-review-0008.json`, is

\[
\begin{pmatrix}
-5292967680&-103783680\\
-3063060&0
\end{pmatrix},
\qquad
\det=-317895638860800\ne0.
\]

Thus these two scalar columns are independent. The complete character
multiplicity is two, so they exhaust this input type. The coefficient
comparison checks the entire marked map on both columns. No conclusion
about another scalar type or the full 1117-variable rank follows from
this control alone.

## Complete spectator coordinates and inverse

`ten_type_factored.cpp` retains all 53 irreducible types and all 202 copies
of the complete shape-(2,2,2) scalar tensor. The highest-presentation
kernel is constructed from every exterior-cube word of the required
weight. Its direct sum over all spectator types and copies is an
injective coordinate description of the complete scalar highest space.

The marked operation acts on the third exterior-cube factor. After
contraction with a spectator lowest line, a lowering operator on that
spectator gives zero: it cannot turn a lower spectator weight into the
highest one. Consequently the coupling descendants in these coordinates
are obtained by acting on the third factor. This explains the `xs` call
on each complete exterior-cube seed.

All four spectator highest-presentation powers are checked on the marked
seed. `InverseSpectator` supplies the inverse coordinate construction in
the original native metric. It visits all 52 marked colours, all 1326
exterior-square words and all five first-cube branches, summing every
spectator copy. The complete coordinate identification therefore preserves
the rank and every cross-type cancellation of the native map.

The frozen inverse controls cover the complete two-copy and 37-copy
inputs. The independent scope verifier additionally compared every byte
of the 37-copy inverse with the original native result: 50121 rows and
106271653 bytes agree. This is an inverse-consistency control; independent
membership of all ten scalar types remains a separate requirement.

For inputs without an expanded `scalar.txt`, the complete remaining
transfer is tested directly on every integer kernel column by
`ten_type_transfer_check.cpp`. It merges every original native row across
all spectator types and copies before testing the equation. The saved
positive diagonal minor in the free kernel coordinates proves column
independence. Together with the injective complete highest-seed frame,
all transfer equations and the complete character, this proves the scalar
basis when those checks finish. Selected modular equations alone do not.

## All ghost directions remain

The independently reconstructed ghost factors cover 171 input/output
coupling routes and all 52 colours for each of the ten inputs. All 18
selected-output coefficients are nonzero. The review recomputed every
displayed integer kernel vector and its exact rational dot product with
the corresponding ghost coefficients. Their ranks are exactly one less
than the respective ghost multiplicities.

The front ghost-contraction factor consequently has exact rank 525 and
exact kernel dimension

\[
37+78+200+51+226=592=1117-525.
\]

These 592 directions remain in the original variables. The subsequent
marked scalar map may have additional cross-type cancellations, so this
calculation does not set its rank to 525 or its kernel to 592. The two
old homogeneous dual coordinates and both composed compatibility rows
remain required in the full problem.

## Provenance and limits

The initial campaign snapshot preserves its actual 2700-second cap and
does not invent an absolute launch time. The continuations keep the
original registered maximum of 3600 seconds and the same absolute
deadline, one-core limit, 12 GiB address-space limit, 10 GiB task-data
limit and 2 GiB single-file limit. The original marked stage's exit -9
is preserved; its cause is not identified as a configured limit.
Completed native files and the two old continuation attempts are kept.
Lossless compression requires an exact decompressed SHA256 match.

The independent scalar verifier has a separately registered bounded
review profile. Its completed column batches cannot certify any
unexamined columns. This review accepts the construction and the exact
controls above. It makes no global cohomology, full differential, complete
coupled-rank or score claim.
