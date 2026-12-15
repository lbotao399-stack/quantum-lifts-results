# Exact support of the five actual matter RHS columns — 2026-12-15

Canonical score remains 76/100. The actual old affine functional has five
columns; none is frozen. This calculation determines exact **absent
contributions**, not a differential rank or a completed RHS.

## Equivariant factorization without projections

Keep the entire original matter source: the unmarked six scalars, the
ordered marked pair, and the eight ghosts. Let the old invariant pairing
have colour type mu on both its scalar and ghost arguments. Let sigma
be the spectator type and lambda the terminal four-plus-four ghost
type. These are labels of the already complete native highest tensor
presentation, not selected cochain subspaces.

The two emitted colour indices in the actual fan are symmetric, as is
visible directly in the two terms of F(a,c) in MATTER_RHS_ASSEMBLY.md.
The ghost insertion operator is therefore equivariant from the full
four-plus-four ghost tensor times the symmetric square of the adjoint
to the five-plus-five ghost tensor. Evaluation against an old covector
of type mu is zero unless lambda occurs in
V_mu tensor Sym^2(g). Here self-duality of F4 is used, and the two
ghost factors and their exterior signs are retained. The symmetric
square has types 0000, 0002, 2000, each once.

The same-column term is the original spectator paired with the old
scalar covector; it is zero unless sigma=mu. For a spectator term the
replacement of an occurrence of colour c by b, summed over all six
spectator slots, is the action of the rank-one endomorphism
x -> b B(c,x) on the full six-scalar determinant product. This action
is equivariant in its two adjoint arguments. The complete replacement
operator preserves determinant straightening because it is the
infinitesimal general linear action on the six scalar colour slots.
Consequently a spectator replacement contribution is zero unless
sigma occurs in V_mu tensor g tensor g. The same-column term is
included in this latter condition since g tensor g contains the
trivial representation. No surviving term is asserted to be nonzero.

For a fixed old column, omit an old summand only if its original
coefficient block is identically zero, or one of these necessary
representation occurrences is absent. This is an identity for the
evaluation of a known functional, not a projection of a new cochain.
The full matter equations, all 30112 new paired unknowns, and the five
old parameters must still be carried into the solve. In particular a
zero RHS entry is an equation with zero RHS, not an equation to delete.

## Actual calculation

The pinned 239-by-5 integer kernel was decoded locally in an independent
LZMA2 range decoder. All three complete compressed chunks were consumed,
the uncompressed length was 357314 bytes, and the XZ CRC64 matched
6bccfb36f1a1987a. The first column has 19 nonzero old type blocks; the
other four have 33,34,34,34. The published Python replay independently
reads the same kernel using the original SHA-256-authenticated reader.

Two independently implemented shifted Weyl reflection calculations
(Dynkin coordinates and scaled Euclidean root coordinates) agree on
all 5951 nonzero multiplicity entries in the old-type products with
the symmetric, alternating and ordered adjoint pairs. Weyl dimension
products agree exactly and the symmetric plus alternating
decompositions reproduce the ordered product for every old type.
Independent root enumeration also regenerates all 53 spectator
types and their 202 copies.

The complete literal matter receipt contains 5141 blocks and 26459
ordered-pair rows. Of these, 2097 blocks have positive highest
multiplicity, comprising 85646 highest paired RHS coordinates
(with all spectator and ghost multiplicities). Using the actual
five-column coefficient supports gives:

| Old column | Old type summands before routing | Summands still requiring evaluation | Same-column summands | Proved zero highest paired RHS entries |
|---:|---:|---:|---:|---:|
|1|39843|14279|555|616|
|2|69201|33474|1453|0|
|3|71298|34103|1483|0|
|4|71298|34283|1497|0|
|5|71298|34283|1497|0|

For the first column, 125 positive-highest-multiplicity blocks have
identically zero RHS, containing 616 paired coordinates. On the full
literal ordered-pair inventory, 147 nonempty weight blocks with 762
rows have zero RHS by these routes (including 22 blocks whose
highest multiplicity is zero already). These are actual exact zeros
of the first old RHS column; the other four columns may contribute
in those same equations. For the remaining blocks the route table
is a list of summands requiring actual evaluation, not a rank or
timing measurement.

The script matter_rhs_routes.py reconstructs this entire route table
from the pinned kernel and native colour weights, compares two
different root reflection routines and verifies Weyl dimensions.
Every one of the 5141 original blocks is written with the same-column
and spectator-replacement old type lists for each of the five
columns. The native replay in run [49605268720](https://github.com/lbotao399-stack/quantum-lifts-results/actions/runs/49605268720) successfully authenticated the original kernel
hash (62e6a5a5cfbb1043eb9cd74be5dd54f3317fbe3657e2c7a07401012502754e72)
and recovered the counts above; the local decode checked XZ CRC, not
SHA-256. The portable native replay passed completely. Its permanent [acceptance receipt](actual-matter-rhs-routes-accepted.json) pins the complete [route table artifact](https://github.com/lbotao399-stack/quantum-lifts-results/actions/runs/49605268720/artifacts/16909414276).

## Next calculation

Use these exact term lists in the complete highest-coordinate
contraction of the actual matter pullback. In particular the 616
first-column values need no expensive old-word transport, but
remain as literal zero RHS entries in the coupled equation. The 85646-coordinate accounting is on the 97 ghost-active types of the terminal presentation. Any matter RHS outside that presentation must still be proved zero by the actual Ward identities or included as additional compatibility conditions. This route calculation does not establish that compatibility. The
remaining old contributions need actual rational coefficient
evaluation; the route tables do not replace that step. Combine
with the independently accepted homogeneous matter factors and
the full differentiated-scalar operator. Both homogeneous old
directions and both compatibility rows are still mandatory.

The canonical SU3 level-29 chain and the subsequent through-level-30
second-order window have already been decided on the public PR22
continuation; do not repeat them. No fourth-order decision, new
gate, performance credit, ledger change or physical instanton or
chaos claim follows from this support calculation.
