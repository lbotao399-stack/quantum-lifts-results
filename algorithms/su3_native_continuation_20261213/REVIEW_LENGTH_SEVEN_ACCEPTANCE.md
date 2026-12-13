# Complete length-seven acceptance at both primes

The complete rotation-highest sector has dotted-first weight (6,5,1,0,0),
degree 12, physical level 35 and exactly 7379 native length-seven
cochain coordinates. The independent complete character receipt supplies
this dimension.

Both registered primes now provide the following native lower bounds.

| Prime | Incoming rank | Outgoing rank | Outgoing functional rows | Outgoing minor determinant |
|---:|---:|---:|---:|---:|
| 1000003 | 3551 | 3820 | 5080 | 407578 |
| 1000033 | 3551 | 3820 | 5080 | 821110 |

The outgoing source is the complete 7379-coordinate frame and the complete
target dimension is 6006. The registered stop retains a literal nonzero
minor; it does not assert that all target functionals were visited. Each
minor supplies the required rational rank lower bound.

The independently checked family in `CLOSED_SEVEN.md` contains eight
native cohomology classes whose Cartan coefficient matrix has determinant

\[
369768517790072832\ne0.
\]

The first six are free-trace closed products. The last two are descendants
of the archived finite-colour primitive. Their closure, operator
intertwining and highest-class conditions use the complete finite-colour
identity proof recorded there. Exactness of the highest-weight functor
gives highest cocycle lifts with the same Cartan classes. The independent
direct-colour review checked all 64 entries of the displayed matrix from
all 46186 trace terms.

Classical boundaries have zero Cartan restriction. Consequently these
eight independent Cartan images give eight independent cohomology
classes. The complete native dimensions and adjacent minors give

\[
8\le\dim H^{\mathrm{classical}}_{\mathrm{length}\,7}
\le7379-3551-3820=8.
\]

Thus both adjacent ranks are exact, the complete length-seven classical
cohomology has dimension eight, and its Cartan restriction is injective.
The original two-prime acceptance requirement is satisfied for this
length. No further source coordinates or equations have been removed.

`review_length_seven_acceptance.py` authenticates the two incoming and two
outgoing receipts, the complete character, the complete primitive archive
and its independent coefficient review. It recomputes the eight-class
determinant by integer elimination and the rank saturation above. Its
receipt is `review_length_seven_acceptance.json`.

The successful second-prime directory
`data/review-target-y7-prime1000033-extended` is frozen in full, including
its actual selected minor, checkpoint, standard output, standard error,
source pins and resource receipt. This result does not by itself close
the remaining lengths, the global differential census or a score gate.
