# Complete rational target saturation; second-prime acceptance pending

The first-prime native calculation is complete at all twelve target
lengths. The ordinary rotation-highest weight is `(6,5,1,0,0)`; all native
finite-colour relations and both conjugation parities remain included.
The separately registered second-prime length-eight calculation is still
active. This checkpoint does not mark the full five-orbit map acceptance
complete, and the canonical score remains **76/100**.

The final first-prime length-eight certificate has complete source
`6006`, complete target `2832`, and a nonzero minor of order `2180`, with
determinant `570788` modulo `1000003`. It evaluates `3180` original source
columns after constructing and certifying all `6006` source coordinates.
The selected functionals are `2534` rows from the first five of seven
complete target skeletons. The stopping criterion is a witnessed lower
bound; no untested functional is inferred to vanish.

The three decisive equalities are

```
6006 - 3820 - 2180 = 6
6006 - 3820 - (2180 + 6) = 0
2832 - 2180 - 652 = 0
```

The first gives exact length-eight cohomology dimension six, because six
independent closed Cartan images are already certified. The second proves
zero Cartan kernel on that entire cohomology. The third gives exact zero
cohomology at length nine. Length ten was independently settled at both
primes by `744 - 652 - 92 = 0`.

## All complete rational dimensions

| Length | Complete cochains | Exact incoming rank | Exact outgoing rank | Exact cohomology | Cartan kernel |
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

The cochain total is `25057`; the sum of the nonzero differential ranks is
`12509`, giving total cohomology dimension `25057 - 2*12509 = 39`. The
positive and negative alternating cohomology totals are `29` and `10`,
so their difference is `19`, matching the complete cochain index.

Every exact rank follows from nonzero native minors and complementary
upper bounds. No vanishing modulo a prime is promoted to rational
vanishing. The [new bound receipt](first_prime_complete_bounds_20261213.json)
separately records rational completeness and the unfinished second-prime
acceptance. The earlier frozen publication packet is unchanged.

## Where the missing six pivots occurred

| Completed target skeleton | Full target-skeleton dimension | Cumulative witnessed rank |
|---:|---:|---:|
| 1 | 1001 | 1000 |
| 2 | 746 | 1742 |
| 3 | 54 | 1796 |
| 4 | 689 | 2174 |
| 5, stopped at the registered goal | 140 | 2180 |

The final first-prime native elapsed time is `1108442987158` nanoseconds.
The previous full-column `1800`-second attempt remains a timed-out run with
its valid `2174`-rank lower-bound certificate. The missing six pivots were
found in the next target skeleton; they were never assumed from a stalled
rank or a desired outcome.

The complete seven target-skeleton dimensions are
`1001,746,54,689,140,186,16`, whose sum is `2832`. The selected-column
method stops after the goal is actually witnessed, while every complete
cochain dimension in the upper-bound argument remains unchanged.

The conditional length-nine quadratic-product registration is retained
with status **not executed**. Its trigger is no longer present; zero
Cartan image has never been treated as a nontriviality certificate.

The complete five-orbit second-page consequence is prepared separately
for independent review. Its registered full-map acceptance awaits the
second-prime length-eight replay. No positive second differential,
physical operator, instanton, chaos or frontier claim follows from this
negative-map calculation.
