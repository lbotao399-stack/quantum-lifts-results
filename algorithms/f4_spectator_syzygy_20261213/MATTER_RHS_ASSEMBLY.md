# Complete literal matter RHS coefficient assembly

This is a direct implementation of the pullback of the symmetrized
native colour fan on the entire third-order matter source. It supplies
a reusable sparse coefficient-assembly operator rather than another
dimension or rank bound. The five actual old functionals still have to
be evaluated in its native word interface; the coupled augmented
membership is **not** decided. Score: 76/100.

## Literal source and all active positions

Let D(x1,x2,x3) be the original alternating sum of the three scalar
flavours, with no division by 3!. Define the ordered matter source
by the product

    (sum_I psi_I(a) gamma^I(b)) D(x1,x2,x3) D(y1,y2,y3) U(u) V(v)

with the dual-flavour signs in psi_I and sorted four-ghost words u,v.
This is exactly the complete spanning matter presentation used in
MATTER_LOCAL_SOLVER.md. The two scalar triples are ordered, not
identified with an independent basis; all their linear straightening
relations remain. The letter counts are one matter, seven scalars
and eight ghosts.

In the original ordered U,V output convention of PR23, write the
symmetrized colour fan as

    F(a,c) = sum_ij B^{ij} (
        [e_i,a]_U [e_j,c]_V + [e_j,c]_U [e_i,a]_V ).

The code returns **twice** this colour expression (the integral
numerator in the original metric) to avoid fractions. This is explicitly
a fixed arithmetic denominator of 2, not a new Q1 normalization.
Any common pair-kernel coefficient of the pinned Q1 must be carried
when comparing to the original Q0 split; the checker does not fit or
infer that coefficient. Denote evaluation by an old functional on two
determinant triples and five ghosts of each species by h(x,y;U,V).

For fixed output ghost pair, the matter pullback has exactly the seven
terms

    3 F(a,b) h(x,y;U,V)
    + sum_s F(a,x_s) h(x[s:=b],y;U,V)
    + sum_s F(a,y_s) h(x,y[s:=b];U,V).

Here F acting on h means insertion of its two emitted ghosts into the
unchanged four-plus-four spectator ghosts and evaluation of h on the
resulting five-plus-five exterior words. This notation means the
coefficient functional, not multiplication of ghost operators after
evaluation. The same-column term occurs three times because any of the
three complementary flavours can contract. Each of the six other
terms occurs once: for each assignment of flavours to the two
determinants only the matching flavour can be removed, and the remaining
gamma^I(b) occupies precisely its former slot. No other sign arises
from commuting the even first scalar letters. The original eight
ghosts are not acted on. Ordering the emitted U,V pair before the old
four U and four V spectators contributes (-1)^4=1; each within-species
insertion contributes its literal exterior sign. This proves the
formula by expanding every one of the 3*6*6 flavour assignments.
It also explains why ignoring the active spectator terms would change
the RHS, even for a source whose matter and scalar are in the same
invariant factor.

The formula operates on raw evaluations on the full spanning
presentation. It does not replace the original source by a selected
rotation component, nor assume independence of its determinant words.
In particular the actual old five columns must satisfy every old
invariant and straightening relation. The old affine values and both
homogeneous directions are not set here.

## Direct and reverse interfaces

[matter_rhs_assembly.js](matter_rhs_assembly.js) builds all 2704
ordered colour-pair fan columns and separately builds all 2704 reverse
columns using an independently indexed bracket table. It then supplies
two operations: a direct literal matter row and the reverse sparse
assembly of its values from old functional word evaluations.

An old key is

    x0,x1,x2|y0,y1,y2|U0,U1,U2,U3,U4|V0,V1,V2,V3,V4

where each word is strictly increasing in the original zero-based
native colours, and the two triples retain their order. The value is
the evaluation of the old functional on the determinant-product
word, **not** its contravariant metric coordinate or the coefficient
of an individual scalar-flavour monomial. Each old column may be
represented by an integer numerator with a recorded common rational
denominator. The function assembleOldColumns takes an array of maps
of these keys to BigInt values and returns the corresponding array
of raw matter-source evaluation maps. Each output key has the extra
prefix a,b| and the final ghost words each have length four.

The command-line input is a JSON array of columns, each column a list
of [key, decimal-integer-string] records. For example, use

~~~sh
node algorithms/f4_spectator_syzygy_20261213/matter_rhs_assembly.js --old old-columns.json
~~~

The output has the same array-of-columns format. Carry the original
common denominators of each column and the additional factor of two
of the displayed fan. The intended subsequent native row solve compares
these raw evaluations directly against the original Q0 matter-split
evaluations on the same source, or raises the indices with the original
full metric before using the local normal equation. It is incorrect
to treat these output values directly as the metric-raised R tensor.

For the reverse application remove each of the five U and each of
the five V in the old word, using its signed deletion. The reverse
fan column gives every possible active pair (a,c). The same-column
term has b=c; for a spectator term, remove each possible b from
the old triple and put c in its place. Reordering the source triple
gives exactly the same sign as the forward replacement. Both triples
are treated in full. Equal-colour exterior words vanish by the
original alternating relations, not by a numerical rank decision.
The formula is linear in every old coefficient and imposes no
condition on which coefficients may be nonzero. It is therefore
valid for all five original columns at once, and preserves both
homogeneous freedoms in the subsequent solve.

## Exact executed controls

The [receipt](matter-rhs-assembly-control.json) records a successful
exact-integer run on the authenticated native input (local decoding
checked gzip CRC and length; the portable replay checks SHA-256).
The verifier compares complete sparse maps, including all absent
zero entries. It checks 7,311,616 logical fan coefficients and finds
35,012 nonzero symmetrized fan coefficients, using independent
forward and reverse native bracket indexing. A separate full
flavour-polynomial enumeration checks every active position on
49 formal label tests (including coincident colours), for 343
exact slot comparisons. Eight full native polynomial controls
also exercise the exterior ghosts and all spectator terms; their
entire literal output agrees with expansion of the assembled
determinant terms.

For three deliberately sparse signed old word controls, the reverse
assembly checks every one of 5106 possible output rows against
forward row evaluation, including the complete potential support
enumerated from the independent forward fan. All 5106 are nonzero
for this particular control, and their integer squared sum is
12923140. These are arithmetic controls, not actual old invariant
functionals, ranks, or lift certificates. The program and receipt
were saved before adding the portable CI replay.

~~~sh
node algorithms/f4_spectator_syzygy_20261213/matter_rhs_assembly.js
~~~

## Integration status

The missing interface is the exact evaluation of the 239 old paired
highest coordinates in these ordered native determinant and exterior
words (or an exactly equivalent contraction in their compact
representation). Use the pinned five old kernel columns and retain
their three prescribed scalar values and both free directions.
All native equations, both PR23 compatibility rows and all 30112 new
terminal coordinates remain mandatory. The output of this operator
is not by itself an old-functional evaluation or an actual coupled
solution. The differentiated-scalar rows and the fourth-order
continuation remain unchanged. The complete SU3 level-29 chain and
through-level-30 second-order window are already decided on PR22,
so no duplicate calculation is performed. No score or ledger changes.
