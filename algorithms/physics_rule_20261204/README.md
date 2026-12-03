# Complete scalar singlet multiplicities at three finite ranks

The native sector is `theta=(m,m,m)`, `n_plus=n_minus=0`, `Y=3m`, `j=6m`,
with the complete flavour SU(3) singlet and gauge group `SU(4)`, `SU(5)` or
`SU(6)`. Every native classical predecessor and finite-colour identity is
included. The result gives the complete multiplicity at **every integer
`m>=1`**, together with formal all-order survival in this sector.

## New result

| Gauge group | First odd m with a nonzero singlet | Native level j | Complete multiplicity there |
|---|---:|---:|---:|
| SU(4) | None, at every odd m | — | 0 |
| SU(5) | 13 | 78 | 1 |
| SU(6) | 7 | 42 | 3 |

For `SU(4)`, the multiplicity is one at even `m` and zero at odd `m`.
For `SU(5)`, its complete generating series is

\[
\frac{1+t^8+t^{13}+t^{15}}
{(1-t^2)(1-t^4)(1-t^6)(1-t^{10})}.
\]

For `SU(6)`, [the proof](series_proof.md) gives the explicit positive
degree-29 numerator over
`(1-t^2)(1-t^4)^2(1-t^6)^3(1-t^10)`.
These rational series determine every higher-level multiplicity by exact
finite recurrences. The `SU(5)` odd threshold follows from the sign
character and the degree-ten Vandermonde factor, while the complete
`SU(6)` sequence follows from its finite permutation action.

The scheme-level scalar quotient and generic scalar protection are old
inputs, explicitly attributed in [scope and novelty](scope_and_novelty.md).
The new results are the complete component multiplicities, the two odd
thresholds and the unbounded recurrences.

## Prospective tests and retained rejection

The first twelve predictions were frozen at
[`8a0b10a6`](https://github.com/lbotao399-stack/quantum-lifts-results/commit/8a0b10a6f4e47aba3a861109c16fd41e6d887bf3).
All twelve matched the independent native calculation, but two sectors
overlapped earlier censuses. The entire first trial receives **zero
prospective-prediction credit**. Its registration, complete correct outputs
and [novelty rejection](trial1_novelty_assessment.json) remain unchanged.

A fresh whole twelve-sector trial, with the identical rule, was frozen at
[`56c311f4`](https://github.com/lbotao399-stack/quantum-lifts-results/commit/56c311f429143cf76844b077e6c97c066af1b0ee)
before any independent target computation. **All twelve predictions passed**
the independently implemented complete native count:

| Gauge group | m=20, j=120 | m=21, j=126 | m=22, j=132 | m=23, j=138 |
|---|---:|---:|---:|---:|
| SU(4) | 1 | 0 | 1 | 0 |
| SU(5) | 28 | 7 | 34 | 10 |
| SU(6) | 1425 | 1464 | 2324 | 2425 |

The [second registration](registration-trial2.json) records every case,
zero, nonzero output, exclusion and hash. The independently executed result
is in [prediction_verification-trial2.json](prediction_verification-trial2.json).
The four `SU(4)` cases exceed its frozen
full-jet endpoint 28. This is not a complete census of levels through 138.

## Exact verification

The prediction method uses symmetric-power characters and a rectangular
Schur determinant. The independent target code instead counts a literal
integer basis of permutation orbits of scalar monomials, removes all three
trace directions, and imposes the full flavour highest-weight condition.
It receives only the gauge rank and native charges, and cannot read the
prediction rule or saved answers. [Native completeness proof](native_proof.md).

From the repository root, with Python 3 and a C++17 compiler:

```sh
python3 -B algorithms/physics_rule_20261204/verify_predictions.py
python3 -B algorithms/physics_rule_20261204/verify_trial2.py
python3 -B algorithms/physics_rule_20261204/prove_series.py
```

The last command verifies 422 exact coefficients for each of the three
series. A proved common-denominator degree bound makes these finite
identities sufficient for every level; this is not a numerical fit.
`tiny_orbit_review.py` supplies an additional independent literal
small-degree orbit check. The review and execution receipts record their
precise scope.

## Scope

This is the complete specified **native scalar sector**, not all native
blocks at the same physical charges. Gaugino-containing blocks at those
physical charges remain part of the theory. The exact native grading
prevents them from entering the zero-dotted scalar sector at positive
perturbative order.

The result provides no new primitive fortuitous generator, positive
two-loop or four-loop lift, global frontier census, instanton coefficient
or chaos statistic. Untwisted physical conclusions retain the repository's
operator-comparison hypotheses. Those separate tasks are unchanged.
