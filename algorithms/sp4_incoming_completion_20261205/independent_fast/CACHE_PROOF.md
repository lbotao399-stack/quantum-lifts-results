# Exact factorization of the independent native canonicalizer

The new worker retains native Taylor tuples and imports no packed production
canonicalizer, projector or differential. Its optimization is a factorization
of the existing independent tuple operations and memoization of complete word
actions. No coordinate is removed.

## Canonicalization

The original `canonical_literal` first treats each trace independently: it
chooses its signed dihedral representative and returns zero if the trace has
a conflicting self-identification. Calling that unchanged function on the
one-trace word yields exactly its trace representative and sign.

The rest of the original canonicalizer depends only on these chosen traces.
It counts one minus sign for each inversion of two odd traces, returns zero
for repeated identical odd traces, and sorts the trace factors. The new
`canonical` performs exactly these remaining operations. Trace parity is
preserved by every signed dihedral move. Therefore the factorized output
agrees with the old whole-word output on every native word, including all
zero cases. Cached values are keyed by the entire native trace or word.
Eviction causes recomputation and changes no value.

## Flavour projection

For each whole word and each ordered pair of flavour indices, the cached
word action visits every letter, calls the unchanged native `letter_action`,
and canonicalizes each term by the equivalent factorization above. Linearity
then gives the old polynomial action coefficient by coefficient. The root
order, numerator, denominator, reduction and exact termination bound in
`project` are the unchanged independent verifier's operations. Highest-weight
checks remain on the full output polynomial.

## Classical differential

The weight is `(8,3,3;0,0)`, so both dotted Taylor orders are exactly zero for
every allowed letter in every complete cochain. In the independent literal
Taylor splitter, the two dotted partitions are consequently forced to be
zero. The empty and full flavour subsets give a forbidden zero letter and
are the only deleted terms. The new code enumerates every remaining split,
with the unchanged preceding-letter parity, exterior reordering sign and
splitting coefficient. It then uses the equivalent tuple canonicalizer.
Thus its full image agrees with the original independent literal `Q0` on
every cochain in the complete stated sector.

## Decisive controls and complete replay

`check_arithmetic.py` selects the first registered recipe of each of the three
Pfaffian patterns. It compares complete source and image polynomials with the
unchanged independent root projector and upstream native differential. It
also compares the independent literal differential, all six flavour actions
on the raw sources, and the original canonicalizer on every source/image
word. The retained controls compare 39,803 complete coefficients.

The suffix worker reconstructs rows 32 through 194 in full. Cartan evaluation
keeps the unchanged sixteen points, all twelve signed colour entries and the
literal dictionary exterior product. Its normal-form collection applies only
to the Cartan restriction and never to the native source or differential.
Every row must match all 384 complete-image functionals and all 16 Cartan
functionals. The unchanged reference receipt supplies rows 0 through 31.
`aggregate.py` checks both implementations' pins, exact disjoint coverage,
all retained overlap polynomial hashes, and the complete order-195 minor.

The resulting rank is the rank of the combined `Q0` and universal-Cartan map.
It is not the rank of `Q0` alone. No performance benchmark or research score
is claimed by this verification optimization.
