# Additional middle-terminal scalar boundaries and complete orbit-pair transfer test

Continuation from 6ceabf4e557099f539db11b7e7019708aec034b1. Main score
remains 76/100. No score gate or positive induced map is claimed.

## SU3 middle charge (2,1;6,3,1), length 13

The complete terminal invariant dimension is 6118. The earlier
middle_terminal_su3.py calculation uses the complete ghost bracket
ideal of dimension 119 in its 224-dimensional ambient factor and
the scalar bracket ideal involving the first and third flavours.
Its resulting invariant quotient has dimension 938. This run adds
genuine independent boundaries involving the first and second
flavours, while preserving the whole preceding ghost and scalar
ideals.

Write X,Y,Z for the three first scalar jets. In this paragraph the
letters denote traceless defining matrices, with entries regarded
as commuting variables. Every degree-(6,3,1) scalar polynomial
multiple of any coefficient of [X,Y] is a literal classical
boundary when multiplied by any first-ghost spectator: replace
that pair of scalars by the degree-two matter letter. The degree-two
letter is the only non-first jet in that primitive, so the first
spectators are closed. The same assertion holds for [X,Z]. No
derivatives or finite-colour relations are removed.

To certify independence modulo the already counted [X,Z] ideal,
test polynomial identities by substituting Z=X. The substitution
annihilates that ideal and intertwines simultaneous colour
conjugation. The image of the new [X,Y] ideal under this test is
the entire bidegree-(7,3) bracket ideal: any monomial coefficient
of [X,Y] of degree (6,2) has at least one X variable, and replacing
one such variable by the corresponding Z variable gives a preimage.
This is an identity test on the full polynomial spaces, not a
cochain projection, a replacement of the native differential, or
a restriction of the admissible cochains to coincident scalars.

The independently reconstructed complete ghost quotient character
decomposes into exactly one copy each of the irreducible representations
of dimensions 8,27,35,35 (the last two are conjugates).
Consequently each independent scalar highest vector in one of these
four types certifies one additional invariant boundary in the full
terminal quotient, by exactness of invariants for the equivariant
surjection just established. No multiplicity is counted solely from
a dimension of an ambient space.

For the bidegree-(7,3) scalar bracket ideal, construct covariant words
in X,Y,[X,Y] with at most four factors, with exactly one bracket
factor in the full product, and multiply by all trace-word products
of the required remaining bidegree. The following highest vector
recipes are used. A,B,C denote any of these conjugation-covariant
matrix words (not new native fields); all matrix indices here are
one-based.

- Type 8: A31.
- Type 27: A31 B31.
- Type 35: (A31 B21 - B31 A21) C31.
- Conjugate type 35: (A31 B32 - B31 A32) C31.

For simultaneous conjugation by an upper-unitriangular matrix,
entry 31 is unchanged; entry 21 changes by a multiple of entry 31,
and entry 32 also changes by a multiple of entry 31. Hence all four
recipes are unipotent-invariant and have the claimed torus weights
for the pullback action. They remain in the bracket ideal because
every summand contains exactly one bracket factor. Repeated or
linearly dependent trace recipes are allowed in the witness list;
their rank is certified, not assumed.

Evaluate on 220 deterministic pairs of integer traceless matrices,
using full matrix multiplication without any commuting restriction.
All candidate columns are retained. Modular elimination at two
primes finds the following ranks. Each selected square minor is
then reconstructed independently with SymPy exact matrix multiplication,
and its determinant is computed over the integers, not inferred
from a numerical tolerance.

| Type | Candidate columns | Certified independent highest vectors | Integer minor mod 1000003 | Integer minor mod 1000033 |
|---|---:|---:|---:|---:|
| 8 | 226 | 58 | 133934 | 557427 |
| 27 | 755 | 127 | 718496 | 578719 |
| 35 | 3103 | 116 | 224207 | 733750 |
| conjugate 35 | 3103 | 116 | 378767 | 203558 |

The four nonzero exact minors certify 417 additional independent
invariant boundary directions. The full middle-terminal conclusions are

    rank(Q0: length 12 -> 13) >= 5180 + 417 = 5597
    dim H_classical(length 13) <= 6118 - 5597 = 521.

The upper bound was previously 938. Neither exact full rank nor a
second-page rank follows. The separate target length-11 bound 167
is unchanged. Both parities, earlier-page images and all homogeneous
first-correction freedoms remain mandatory.

## F4 complete second-transfer test of the known Weyl orbit pair family

Retain the same 192 four-ghost harmonic root words and take every
distinct unordered pair, not just the intersection-two pairs
examined in the preceding checkpoint. For each pair apply the
literal second dotted raising derivation to the sum of the two
exchanged exterior words. Identical pairs have zero transfer.
There are 18336 distinct unordered pairs. The nonzero columns
have intersection sizes 0,1,2 with counts 12960,3840,1152,
respectively; all other columns vanish.

The full exterior word coefficients for every pair agree between
the insertion-sign implementation and the independent bit-crossing
implementation. Exact integer elimination in all 9337 nonempty
torus-weight blocks gives total rank 17784 for this particular
witness family, agreeing blockwise at primes 1000003 and 1000033.
The weight ranks are Weyl-invariant. There are 39 dominant weights
with nonzero ranks, including weight zero of rank 96. The complete
dominant table is printed by the replay script.

This is the rank of the explicit orbit-pair witness family in
the raw transfer codomain, not the full transfer rank or an
invariant scalar-paired constraint count. The nonzero-intersection
and disjoint columns can overlap, and the raw rank must not be
added to the previous F4 classical rank bound. A further attempt
to derive the full scalar-paired constraint lower bound by
character decomposition and rational dual inequalities reached
its resource cap before a complete certificate; a packed-weight
replay completed the exterior-six times exterior-two codomain
character decomposition but not the subsequent inequality
certificate. No stronger invariant rank bound is asserted.
The classical rank lower bound remains 352374.

The full augmented row-space problem of size 658488 by 5584247,
with both compatibility rows and both homogeneous dual directions,
is still unresolved. No conclusion about survival to page four
or a positive fourth map is made.

## Reproduction and status

Run in this directory (Python 3, NumPy, SymPy):

    python -B middle_scalar_additional.py
    python -B full_second_transfer_orbit.py

The completed local runs used the same loops and arithmetic as the
published scripts; the publication adds assertions and factors the
F4 root-system setup into the existing check.py. Both new scripts
were fetched back byte-for-byte. The independent arithmetic checks
are not an independent scientific review of the full PR.
The score ledger is unchanged. No quarantined work, new prohibited
low-rank scan, or claim about protected physical products,
instantons or chaos is involved.
