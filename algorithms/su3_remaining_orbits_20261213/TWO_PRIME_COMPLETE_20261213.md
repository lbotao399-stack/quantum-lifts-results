# Complete two-prime target; independent five-orbit review pending

The complete native target at rotation highest weight `(6,5,1,0,0)`
is Cartan-injective at every letter length. Both prospectively registered
prime replays, at `1000003` and `1000033`, now give complete rational
saturation. The [bound receipt](complete_two_prime_bounds_20261213.json)
sets both separate prime-completion flags and the rational-completion
flag to true. Full five-orbit map acceptance still requires the independent
review of [the pagewise consequence](FIVE_ORBIT_CONSEQUENCE_20261213.md).
No score change is claimed.

## Final length-eight certificates

| Prime | Complete source | Complete target | Original columns evaluated | Nonzero minor order | Determinant residue | Native elapsed nanoseconds |
|---:|---:|---:|---:|---:|---:|---:|
| 1000003 | 6006 | 2832 | 3180 | 2180 | 570788 | 1108442987158 |
| 1000033 | 6006 | 2832 | 3180 | 2180 | 95008 | 1082928518285 |

Both finalized attempts have exit code zero, `validated_literal_minor`
status, and `minor_goal_met=true`. Their complete outputs, selected
original column indices, atomic final checkpoints and attempt metadata
are retained in the two `data/minor-columns-final-pivots-prime*`
directories. The same full twelve source skeletons were constructed in
each run. The number `3180` is solely the size of the evaluated column
selection for a literal minor and never replaces the full dimension
`6006` in a cohomology formula.

Both runs evaluate `2534` native functionals and stop in the fifth of
seven target skeletons. Their cumulative witnessed ranks are exactly
`1000,1742,1796,2174,2180`. The registered goal is a stopping condition
after an actual nonzero minor is obtained; no untested row is asserted
to vanish. Independent source review and the complete `52` by `36`
small-control comparison certify that these are unchanged literal
entries in the full native map, with original column labels retained.

The three decisive equalities are

```
6006 - 3820 - 2180 = 6
6006 - 3820 - (2180 + 6) = 0
2832 - 2180 - 652 = 0
```

The six complete closed length-eight representatives have exact Cartan
minor determinant `8358844170240`. Their independent images therefore
give the matching lower bound six for cohomology and add six independent
rows to the outgoing rank bound. The equalities prove exact dimension
six at length eight, zero Cartan kernel there, and zero cohomology at
length nine. The separately certified length-nine and length-eleven
edges also give `744 - 652 - 92 = 0` at length ten.

## Every length, with exact rational ranks

| Letter length | Complete cochains | Incoming rank | Outgoing rank | Cohomology dimension | Cartan kernel dimension |
|---:|---:|---:|---:|---:|---:|
| 1 | 0 | 0 | 0 | 0 | 0 |
| 2 | 2 | 0 | 2 | 0 | 0 |
| 3 | 44 | 2 | 42 | 0 | 0 |
| 4 | 488 | 42 | 442 | 4 | 0 |
| 5 | 2166 | 442 | 1722 | 2 | 0 |
| 6 | 5292 | 1722 | 3551 | 19 | 0 |
| 7 | 7379 | 3551 | 3820 | 8 | 0 |
| 8 | 6006 | 3820 | 2180 | 6 | 0 |
| 9 | 2832 | 2180 | 652 | 0 | 0 |
| 10 | 744 | 652 | 92 | 0 | 0 |
| 11 | 98 | 92 | 6 | 0 | 0 |
| 12 | 6 | 6 | 0 | 0 | 0 |

The exact length-four dimension uses the adjacent length-five result.
The two independent closed length-five Cartan images and its outgoing
rank lower bound `1722` imply

```
rank(outgoing length four) <= 2166 - 1722 - 2 = 442.
```

The native length-four minor has order `442`, so equality holds over the
rationals. The adjacent length-three rank is exactly `42`. Hence the
length-four cohomology is `488 - 42 - 442 = 4`. Its separate joint minor
of order `446` gives `488 - 42 - 446 = 0` for its Cartan kernel. This
argument does not treat a modular rank as a rational upper bound and
does not assume four unconstructed length-four representatives.

At lengths five through eight the complete closed-image lower bounds
are `2,19,8,6`. Their exact determinant certificates are respectively
`-663552`, `-84495767949234467194240606666752`,
`369768517790072832`, and `8358844170240`. The length-seven primitive
descendants retain their entire inherited finite-colour residuals; only
the published compressed coefficient archive and its authenticated
decompressed hash are required. No free-trace residual is silently set
to zero.

The total is `25057 - 2*12509 = 39`. Even and odd cohomology totals are
`29` and `10`, giving the complete alternating count `19`. Both
conjugation parities and every native finite-colour relation are present.

## Provenance and acceptance

The [input-pin list](complete_two_prime_input_pins_20261213.json) records
the complete domains, all consumed minor certificates, exact cocycles,
independent checks, the Ward inputs and the immutable inherited Cartan
theorem. It also authenticates the original 98-file publication manifest.
That snapshot, including its historical unsettled-length flags, remains
unchanged. The first-prime-only note remains a dated intermediate result.

The original `900`- and `1800`-second failed attempts retain their
failure status and exact partial certificates. The successful selected-
column runs use the separately registered `1800`-second profile and its
unchanged-arithmetic control. They do not retroactively satisfy a failed
original resource profile or claim an optimization gate.

The conditional length-nine product registration remains **not executed**:
the complete incoming and outgoing ranks already prove zero cohomology.
The five-orbit conclusion is a negative formal second-page result. It
does not provide a positive second differential, physical energy,
instanton or chaos result, and the canonical score remains `76/100`.
