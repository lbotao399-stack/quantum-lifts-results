# Independent review of the autonomous SU3 panel member

## Verdict and exact scope

The complete SU3 task at native dotted-first charges `[4,4,3,0,0]`,
length seven, dotted spin zero and odd charge conjugation passes the
scientific completeness review. The audit is of the newly autonomous
source/proper-product construction, not a claim of a new cohomology class,
performance improvement, quantum lift, or frontier result.

The decisive result is

\[
1896-825-1037=34,\qquad 34-33=1.
\]

The complete target-relation calculation independently gives

\[
2311-2310=1.
\]

The full independent native verifier checks the 12,224-term representative,
all 1,588 target coordinates, 1,169 incoming columns, 33 proper products,
and 86 stable graviton columns. Every required annihilation pairing is
zero; the representative pairs to one with the full 349-coordinate dual.
The source-rebuilt flag in the inherited exact verifier describes that
verifier alone. The preceding cold-construction stages supply its fresh
inputs and are recorded separately.

## The potentially decisive loophole: all proper factors

The audit read `proper_factors.py`, `parity_channels.py`, `proper_products.py`,
`su3_task.py`, the exact tensor-character implementation, the native product
polynomials, and the pinned C++ parity-map source. It then independently
re-enumerated the factor channels with a different charge loop:
left dotted charges run through `0 <= minus <= plus <= 4`, and the other
highest weight is exactly `(4-minus,4-plus)`. Both conjugation assignments
were retained. This reproduced **65 charge pairs and 130 assignments**,
including every row of the published parity receipt.

Every proper partition of length seven contains a length-two or length-three
factor. A length-one gauge invariant vanishes because every native letter is
adjoint and traceless. Equal dotted spins are necessary and sufficient to
contain a singlet in the tensor product; scalar charges must be complementary
because the complete target has flavour weight `(3,0,0)`. These conditions
explain why the enumeration covers every proper product, including products
with more than two factors grouped into the complementary factor.

For each factor and each conjugation parity, exact tensor characters bound
the entire cochain dimension. The fresh native incoming and outgoing maps
give rational rank lower bounds through nonzero minors modulo the stated
prime. Consequently

\[
\dim H(Q_0)\le
\dim(\text{complete cochains})
-\operatorname{rank}(\text{incoming minor})
-\operatorname{rank}(\text{outgoing minor}).
\]

Omitting an unneeded adjacent minor replaces its rank by zero and only
weakens this upper bound. It never produces a false zero. All 104 excluded
assignments have a factor with upper bound zero. The other 26 assignments
belong to the 112-sector factor classification.

Every closed product is first constructed with the actual native differential.
Its Cartan restriction is evaluated only after closure. A Q0 boundary
restricts to zero on commuting Cartan fields, including the graded odd
coefficients. Thus a nonzero Cartan minor supplies a cohomology lower bound.
For all 112 factors that lower bound equals the complete upper bound.
No additional factor cohomology can contribute a missing product.

`proper_products.py` constructs the resulting length-seven native products,
solves the dotted-raising equations, and verifies closure and conjugation.
The full and raised weight ranks are 176 and 143, giving the 33-dimensional
singlet space. The exact Cartan rank selects 33 independent classes, and
the complete source quotient and dual independently annihilate their span.

## Source boundary and numerical exactness

The audit hash-checked all nine supplied formula/source files. They are
Python/C++ source/header files, with no saved source vector, proper-product
recipe, rank, kernel, detector, or scientific result file among them. The
native C++ `complete-image` path constructs both complete source and target
frames before evaluating Q0 and its conjugate.

The audit checked all 114 map receipts against the independent exact character
dimensions, verified that every minor's row/column indices are unique and
in range, and checked every nonzero determinant. The total regenerated minor
entry count is 192,519. This receipt audit does not pretend to be a second
C++ map implementation: the fresh native reconstruction and full independent
integer verification are separate evidence.

[su3-independent-boundary-review.json](su3-independent-boundary-review.json)
records the exact source/receipt hashes and enumeration results.

## Cold-run provenance

The cold SU3 construction completed in `1009.2790578790009` seconds, with all
17 recorded stages successful. The small final parity audit was run separately
against that run's fresh factor outputs and then inserted into the coordinator.
The source/map/class extraction was unchanged. The final coordinator bytes
must not be represented as having produced an earlier receipt; the package
README states this distinction explicitly.

No material correctness issue remains in the SU3 panel member. This review
does not certify the other two panel members merely by association. Sp3 has
its separate complete reconstruction, 6,949-column native differential check,
1,281-coordinate integer closure check, and independent reviewer. SO11 needs
its own complete first-image/correction/lower-page receipt; in particular an
unproved covariance assumption cannot replace its direct 257-coordinate
verification.
