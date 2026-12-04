# Independent review of the exact spectator-polynomial extraction

**Decision:** the extraction in
`algorithms/structural_uniform_20261204/normalized_coefficients.py` preserves
the original raw, ordered and Cartan coefficients on the registered core
families. The original final trace convention is unchanged. This review
does not replace the complete symbolic row identities, finite-grid source
calculations or final nonvanishing proof.

## Factorials and marker exponents

A bounded core with spectator offset `offset` has `p-offset` identical
pure factors. Splitting the literal single-factor polynomial into its
bulk term and finite-marker part, choosing `k` finite contributions
gives the ordinary binomial coefficient. The core must supply exactly
`degree=offset+k-6` bulk markers. A negative degree is impossible and
contributes zero.

For raw and ordered trace coefficients, the original multitrace
denominator includes `(p-offset)!` and the factorials of repeated core
traces. Multiplying by the displayed factor `(p-6)!/bulk^(p-6)` gives
the exact identity

```
binom(p-offset,k)/(p-offset)!
* (p-6)! * bulk^(p-offset-k-(p-6))
= (p-6)!/(p-offset-k)!
  * bulk^(-degree)/k!.
```

The factorial ratio is exactly the falling polynomial of degree
`degree` starting at `p-6`. The core factorial denominator remains
unchanged. No factor of `k!`, an unmarked double-path factorial, or a
repeated trace multiplicity is dropped.

Distinct Cartan-plane coefficients have no divided multitrace denominator.
Removing only `bulk^(p-6)` therefore leaves

```
falling(p-offset,k) * bulk^(-degree)/k!.
```

This is the separate Cartan branch in the implementation. Using the raw
factorial formula on that branch would be incorrect.

## Closed factor and phases

The closed row is ordinary multiplication by the existing canonical
`S`. In the raw coefficient this removes one occurrence of that trace
before coefficient extraction. In ordered coordinates it also supplies
the native minus sign between the two odd trace orders. The new
spectator offset increases by one; the factorial denominator must be
the denominator of this reduced word, as implemented.

On distinct Cartan planes, each plane carrying both odd slots may
supply the closed factor. Pure-plane choices contribute their exact
number `p-offset`; scalar-bearing planes remain an explicit sum, each
with the original factor2. Combining equal pure-plane terms is valid
because the factors are even. The registered ordered basis at power6
always has at least one pure factor, so the anchor representation does
not accidentally suppress a later nonempty closed-factor branch.

The three bulk coefficients are `-2`, `+2` and `-4` for raw, ordered
and Cartan expressions. The implementation checks each directly from
the literal local polynomial. The closed ordered sign and the final
`(-1)^p` conversion to the original target are separate effects; neither
is absorbed into a newly normalized source.

## Independent literal checks

`normalized_coefficients_independent_check.py` passed417 exact checks.
The finite-row controls cover all eight path types at powers6,7,8 in
all three coefficient representations. Their expected raw and ordered
values use the original trace-log recurrence and multiply every pure
factor individually. The expected Cartan values multiply every site
individually and retain the explicit full closed-factor sum. None uses
the new falling-factorial formula.

Three scalar-source cores are checked separately against the original
`PfaffianCoefficient` implementation. Two have constant normalized
coefficients `-360` and `-540`. The third has nine scalar letters,
eight odd letters and no pure factor at power7. Its normalized exact
polynomial is

```
-90*p^4 + 1080*p^3 - 2610*p^2 - 8100*p + 25920.
```

It is zero at power6, where that core is absent, and its independently
computed values at powers7 and8 are `-4320` and `-21600`. This directly
checks a nonconstant degree-four source coefficient and the lower-endpoint
falling zero, rather than only a constant or a large-power regime.

The receipt `2026-12-04-normalized-coefficients-check.json` records every
control and authenticates the reviewed source. These finite checks test
the implementation; the exact binomial identities and bounded-core
argument establish its unbounded scope.
