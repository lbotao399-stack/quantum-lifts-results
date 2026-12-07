# Independent review of complete symmetric-26 mixed equations

Reviewer attribution: internal AI review by the separate `score_audit` agent. This is not a human or external peer review.

This review accepts the complete homogeneous mixed-ghost blocks of scalar
Dynkin types `(0,0,0,3)`, `(0,0,0,4)` and `(0,0,0,5)` in the existing F4
seventh-power Ward problem. Their exact ranks are 13, 23 and 23. It does not
decide the complete second differential.

The standalone checker is `review.py`. It writes deterministic mathematical receipts and supports exact `--verify` replays. Optional execution-cost observations are stored separately. It imports no producer,
`Colour`, `Harmonics`, `Mixed`, producer seed solver, or producer character
function. It reads the pinned native structure constants, invariant form,
26-dimensional matrices and invariant cubic. Their hashes and the exact
producer-packet and reviewer hashes are recorded by each successful receipt.

## Identification and completeness of the scalar modules

The unique highest weight of the native 26 is `(0,0,0,1)`. In its degree-k
symmetric power, the highest weight `(0,0,0,k)` has multiplicity one. Every
other highest weight is strictly lower in the dominance order. The difference
of the quadratic Casimir eigenvalues is the inner product of that nonzero
positive-root difference with the sum of the two highest weights plus twice
the Weyl vector; it is strictly positive. Consequently the equations with
Casimir eigenvalue `k(k+11)` specify exactly this complete irreducible module.
No subspace projection is constructed by either the new producer or reviewer.

The independent checker computes its complete weight character by Freudenthal
recursion on the full symmetric-power weight support, verifies all simple
Weyl reflections, and checks the total against the Weyl dimension formula.
The resulting dimensions at k=2,3,4,5 are 324,2652,16302,81081.

The checker independently enumerates the abelian highest exterior ideals of
degrees four and five using literal raising equations and native brackets.
The four-ghost harmonic has label `(0,0,2,1)`; the five-ghost labels are
`(0,1,0,3)` and `(0,0,3,0)`. Their native Casimir eigenvalues are 72 and 90.

For each ordered extremal pair, the full scalar weight basis is enumerated.
The Casimir, every simple-root highest/lowest-power equation, and the exchange
equations are rebuilt. The exported rational seed columns satisfy every
equation exactly. Independent modular rank bounds at 1009 and 1013 saturate
their number. The unexchanged tensor multiplicity is computed separately
using the complete scalar character and a 1152-element signed Weyl orbit.
Thus every admissible seed is included. The three exchange-symmetric channel
dimensions are `7,3,4` at k=3, `12,6,6` at k=4 and `12,7,6` at k=5, in the
checker's documented ghost order. They sum to 14, 24 and 25. At k=5, the
unexchanged tensor multiplicities are independently found to be `15,7,6`.

The longest Weyl matrix is verified against all 52 generator intertwining
equations, the invariant quadratic form, its square, and the invariant cubic.
The cubic fixes its otherwise possible overall sign.

## Independent mixed contraction

The producer propagates scalar vectors. The checker reconstructs one output
coordinate at a time, transferring the scalar action to its dual coordinate.
Its scalar action uses monomial multiplicity differentiation; its exterior
action computes the sign of the complete replaced tuple. The mixed bracket
is rebuilt by raising both indices of the original structure tensor with the
native invariant form. No stored mixed row is used to construct a coefficient.

All 52 external adjoint colours are included, together with every symmetric
monomial at the required weight. Rows omitted as zero by the producer are
also reconstructed. The degree-three block has 1512 possible output rows,
the degree-four block has 7380 and the degree-five block has 30480. Their
matrices are rebuilt at both primes.

A nonzero independently reconstructed minor supplies the rational lower-rank
bound. For the matching upper bound, the checker independently evaluates the
claimed rational kernel combination through the entire dual-coordinate
contraction over the rationals, at every allowed output row. This is stronger
than checking the kernel only against the exported producer matrix. Both
independent degree-five rational kernel vectors pass all 30480 output rows.
The checker does not independently reconstruct every individual matrix entry
over the rationals: complete entry reconstruction at two primes gives the
lower bound, and independent exact rational kernel contraction gives the
matching upper bound.

## Accepted results

All four deterministic receipts have `accepted_complete_mixed_block=true`.
The k=2 result is a previously known control.

| Degree | Scalar dimension | Complete seed columns | Exact rank | Exact nullity | Complete output rows | Minor modulo 1009 | Minor modulo 1013 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 2, control | 324 | 9 | 8 | 1 | 276 | 259 | 572 |
| 3 | 2652 | 14 | 13 | 1 | 1512 | 507 | 647 |
| 4 | 16302 | 24 | 23 | 1 | 7380 | 51 | 732 |
| 5 | 81081 | 25 | 23 | 2 | 30480 | 197 | 70 |

For the three new blocks, the number of independently rebuilt coefficients
at each prime is `1512*14+7380*24+30480*25=960288`. Across both primes this is
1920576 coefficient comparisons. Independent rational kernel contraction
checks `1512+7380+2*30480=69852` equations. These totals exclude the control.
The degree-five nullity is two; a one-dimensional kernel cannot be assumed
for this family.

The receipts are [degree2.json](reviews/degree2.json),
[degree3.json](reviews/degree3.json), [degree4.json](reviews/degree4.json) and
[degree5.json](reviews/degree5.json). They authenticate the final portable
reviewer and the final compressed producer packets. Observed execution costs
are recorded separately in `reviews/degree*-run.json` and do not enter the
deterministic mathematical receipts.

The extremal four-ghost pair and all 52 external colours determine the full
mixed equation: diagonal raising generates the second harmonic from its
lowest vector while fixing the first highest vector. Diagonal lowering then
generates the first harmonic, by induction on its lowering degree. The
independent coefficient reconstruction shares this representation-theoretic
cyclicity argument and the harmonic Casimir identity with the published native
calculation; its decisive implementation is separate.

## Scope of the bound

The existing complete scalar inventory contains one copy of each new type.
They are distinct from all four types already resolved in the public ledger.
Equivariance makes the homogeneous mixed ranks additive across these scalar
types. The new ranks 13, 23 and 23 therefore remove 59 additional homogeneous
directions. Within these 63 seed directions, exactly four remain after the
mixed equations. The corresponding remaining upper bound is
`3547-13-23-23=3488`, equivalently `3642-95-59=3488`.

The 20936 homogeneous first corrections are retained. The other scalar
types, the differentiated-scalar equations, the inhomogeneous extension and
the actual scalar-bracket intersection remain part of the full second-map
problem. This result alone supplies no new scored gate.

## Reproduction

Use the current public repository as `repository` and the pinned native
checkout `c778cd7c3ceb72ad8082d791b2aee5f0df082164` as `native`. The required
Python packages are `numpy` and `python-flint`. From this algorithm directory,
the following commands recompute the full mathematics and compare the exact
deterministic receipt bytes:

```sh
for degree in 2 3 4 5; do
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B review.py \
    --repository "$repository" --native "$native" \
    --packet "data/degree${degree}.json.gz" \
    --verify "reviews/degree${degree}.json" || exit 1
done

OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B corruption_controls.py \
  --repository "$repository" --native "$native" \
  --packet data/degree2.json.gz \
  --verify reviews/corruption-controls.json
```

Use `--out` instead of `--verify` to write a new receipt. Both uncompressed
JSON and gzip packets are supported. All four accepted full mathematical
runs used the final portable reviewer and compressed repository packets.
The byte-comparison command was additionally replayed for the degree-two
control and the corruption controls; the other three accepted runs wrote
their receipts with `--out`.

No `--skip-exact-kernel` option was used for an accepted review. The option is
only a development mode and explicitly writes a false acceptance flag.

The historical k=2 module is a control: its complete rank is eight in nine
columns. A successful replay does not count as a new homogeneous reduction.
Reviewer-only development failures are recorded in
[development-failures.json](reviews/development-failures.json), with the
preserved empty-equation-matrix traceback. They did not alter any producer
coefficient or mathematical definition.

`reviews/corruption-controls.json` records four rejected changes: a changed extremal
seed coefficient, omission of a required mixed row, a changed rational kernel
coefficient and the wrong cubic sign of the longest Weyl matrix. The missing
row is rejected by the independently reconstructed contraction, even though
deleting a row cannot invalidate the original exported kernel.
