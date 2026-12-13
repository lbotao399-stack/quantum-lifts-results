# Independent review of streamed native classical and Cartan minors

The registered `streamed_cartan.cpp` has SHA256
`abd387ce6eb63d65725795b0bec25000a104f147df82f06a7d20748b87d2898e`.
The review leaves that implementation and its registration unchanged.

## Complete domain and meaning of the evaluated rows

For every positive entry of the exact native `hw_by_skel` character,
`build_skel_basis` supplies that many independent native trace polynomials.
The summed number is checked against the complete source character. The
native highest-weight generator construction and its finite-colour
dimension theorem are inherited pinned inputs; two random raising-operator
controls alone would not constitute those proofs.

Every target skeleton is visited. `q0_rows` performs the literal native
classical substitution and reads all generated evaluation rows. A complete
target basis is unnecessary for a lower bound on this map's rank. Each
additional Cartan row is the exact diagonal evaluation of the same source
polynomial. Its columns outside the relevant skeleton are zero by the
independent field-content grading. No source coordinate is discarded.

The number `target_dimension + 3*target_skeletons` of chosen target
functionals is **not** assumed to be an injective target frame. A nonzero
minor of these evaluations is a lower bound over the rationals, regardless
of whether other target functionals are dependent or missing from a frame.
Zero entries and failure to saturate do not by themselves prove a rational
rank upper bound.

Classical nilpotence and the exact vanishing of a commutator on Cartan
matrices place the incoming image in the kernel of the joint outgoing and
Cartan map. Consequently, if the independently justified incoming-rank
lower bound plus the joint-rank lower bound equals the complete source
dimension, both bounds saturate and the Cartan kernel on classical
cohomology is exactly zero. The same argument using outgoing rank alone
proves zero classical cohomology. Rank lower bounds from different native
frames or primes may be used together because they concern the same
rational maps and the inclusions hold exactly.

Cartan injectivity of a **source** excludes incoming boundaries there; it
does not alone exclude its outgoing second differential. For an outgoing
zero claim one needs, for example, zero source classical cohomology, a
complete closed-completion theorem, or Cartan injectivity of the complete
target. The full earlier-page argument remains necessary.

## Independent row-profile and determinant checks

`review_streaming.py` extracts the exact `RowProfile` class from the
registered source and compiles a bounded arithmetic harness with the
undefined-behaviour sanitizer and no recovery. It exercises 114 matrices
at the two registered primes, including zero dimensions, sparse and dense
rows, dependent rows, and pivots introduced out of column order. Every
case prints the profile midway and then continues inserting rows.

For all **228** reported minors, independently implemented integer Bareiss
elimination reproduces the recorded determinant modulo the prime. A
separate modular Gaussian elimination reproduces the complete test-matrix
rank. The selected row order and sorted column order therefore agree with
the recorded determinant convention. No undefined arithmetic is detected.

There are at most 8,000,000 unreduced pivot subtractions per coordinate.
At the larger allowed prime, the worst negative magnitude is bounded by

\[
8{,}000{,}000(1{,}000{,}033-1)^2
=8{,}000{,}512{,}008{,}192{,}000{,}000
<9{,}223{,}372{,}036{,}854{,}775{,}807.
\]

Thus delayed residues fit signed 64-bit integers. The positive initial
residue is at most 1,000,032 and later operations only subtract before the
next explicit reduction. The sparse column index fits signed 32 bits at
the same width cap. The source-width cap is checked after construction;
the current prospective runs separately preflight their much smaller exact
dimensions and apply their declared process memory limit before execution.

## Independent replay of an actual native minor

The reviewer instruments only the row-insertion point of the registered
source to save each input row, preserving its random-seed evolution and all
mathematical operations. The pinned native files are authenticated before
compilation. The complete length-three pilot at dotted-first weight
`(6,5,1,0,0)` reproduces every recorded output field except elapsed time:

| Quantity | Exact result |
|---|---:|
| Source coordinates | 44 |
| Outgoing evaluation rows | 584 |
| Total rows after Cartan evaluations | 676 |
| Outgoing rank | 42 |
| Joint rank | 42 |
| Each selected 42-by-42 determinant modulo 1,000,003 | 586,519 |

All 676-by-44 literal entries are captured during this replay. Independent
integer elimination checks each selected determinant, and independent
full-matrix elimination checks both ranks. The row and integer-determinant
hashes are recorded in `review_streaming.json`. This is an actual native
matrix check, not merely a rank-summary or manifest comparison. The
separately certified incoming rank two gives `44−2−42=0` at this length.

The first instrumented wrapper attempt failed to compile because its added
newline literal was escaped incorrectly. This occurred before any new
native calculation. The corrected wrapper completed the exact replay.

## Independent source dimensions and representation scope

Weyl-denominator multiplication on the complete ordinary finite-colour
cochain CSV gives the following rotation-highest-weight dimensions, summed
over both conjugation parities:

| Dotted-first weight | Length 4 | Length 5 | Length 6 | Length 7 |
|---|---:|---:|---:|---:|
| `(1,0,5,4,4)` | 0 | 22 | 424 | 2,952 |
| `(2,0,4,4,4)` | 4 | 131 | 1,459 | 7,514 |
| `(1,1,4,4,4)` | 1 | 87 | 1,100 | 5,893 |

The full length-one through length-fourteen tables are in the receipt.
Applying the same Weyl denominator to independently computed hook-Schur
characters gives the multiplicities below. These are representation
multiplicities at the displayed rotation weight; they do not assert a
cohomology multiplicity or nonzero differential.

| Weight | `(5,3,3,3)` | `(4,4,3,3)` | `(4,3,3,3,1)` |
|---|---:|---:|---:|
| `(1,0,5,4,4)` | 0 | 0 | 1 |
| `(2,0,4,4,4)` | 1 | 0 | 1 |
| `(1,1,4,4,4)` | 0 | 1 | 1 |

Zero complete classical cohomology at the first rotation weight therefore
excludes only the third source type at that length. It does not remove the
first two. The remaining wide types and every closed width-three source
summand must be accounted for when moving to another weight.

## Reproduction

Use the repository's pinned native checkout as `production`:

```sh
python -B algorithms/su3_native_continuation_20261213/review_streaming.py \
  --repository "$production" \
  --output /tmp/streamed-native-review.json
```

This review validates the method and the displayed pilot. It establishes
no unfinished length, new positive second differential, complete routed
map, physical claim, or new score gate.
