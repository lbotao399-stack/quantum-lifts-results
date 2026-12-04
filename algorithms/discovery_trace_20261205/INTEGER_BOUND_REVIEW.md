# Independent bound review

This is the independent derivation used to review the bounded integer trace
backend. It concerns the repository's native degree-zero and degree-one
matrix letters and keeps their trace, exterior, and Taylor conventions.

In this review only, `n` is the positive matrix size, `B` the maximum absolute
integer input entry, `L` the word length, and `d` its number of odd letters.
These are implementation bounds, not new physical variables or normalizations.

## Matrix prefixes

Fix both matrix indices and an exterior subset of size `d`. For a prefix of
`l` native letters, there are exactly `n^(l-1)` possible internal color-index
tuples. There are `d!` assignments of the distinct exterior generators to the
ordered odd positions. Each primitive product has absolute value at most
`B^l`. The triangle inequality gives

```text
absolute matrix coefficient <= d! * n^(l-1) * B^l.
```

This bounds the sum of absolute values of primitive summands. Consequently it
bounds every partial accumulation in the code, including partial sums that
are larger than the final coefficient after cancellation.

Multiplying by an even final letter retains the exterior assignment count and
adds one summed color index. Multiplying by an odd final letter supplies
`d+1` possible choices for its exterior generator, converting `d!` into
`(d+1)!`, and again adds one color sum. This proves the prefix bound by
induction. It also bounds each multiplication before accumulation.

## Trace and terminal contraction

Tracing a prefix sums `n` diagonal entries. For a trace of length `l`,

```text
absolute trace coefficient <= d! * (n * B)^l.
```

Computing the final contraction directly as the diagonal of a prefix times its
last letter gives the same bound. The final double color sum has `n^2` terms;
the length `l-1` prefix has the bound `d_left! * n^(l-2) * B^(l-1)`.
The final exterior split count is `1` for an even final letter and `d` for an
odd final letter. Thus its absolute summand sum is exactly bounded by the
same `d! * n^l * B^l`. The terminal contraction does not require an extra
factor of `n` beyond the full trace bound.

## Products of traces

Suppose the traces have lengths `l_i` and odd degrees `d_i`. Distributing a
fixed exterior subset between the trace factors supplies
`d! / product(d_i!)` choices. Their coefficient bounds multiply, hence

```text
[d! / product(d_i!)] * product[d_i! * (n * B)^l_i]
= d! * (n * B)^L.
```

Every partial trace product has no larger length and odd degree. With
`n >= 1` and `B >= 1`, its bound is no larger than the full word bound.
For an all-zero frame the output is zero; using `max(B, 1)` also preserves
a conservative monotone bound.

The sufficient arithmetic guard is therefore

```text
d! * (n * max(B, 1))^L < 2^63.
```

It must be evaluated with arbitrary-precision integers before converting the
input to signed 64-bit storage. In particular, computing the absolute value
of `-2^63` in a signed 64-bit array is unsafe. Input parities other than zero
and one are outside this proof and must be rejected. All trace lengths,
matrix dimensions, word degrees, letter identifiers, and buffer dimensions
must be validated before an unchecked native call.

## Separate coefficient-combination bound

The word bound does not bound a linear combination with arbitrary coefficients.
For the existing modular CSR combination, reduce the exact integer word values
modulo the current prime before multiplying. Its separate sufficient bound is
the maximum number of nonzero coefficients per row times `(prime-1)^2`,
strictly below `2^63`. A different accumulation order needs its own bound.

## Independent check

`independent_exact.py` uses nested Python lists and arbitrary-precision integer
matrix products, with exterior signs recomputed from ordered generator sets.
It imports neither the producer nor the historical C++ evaluator. Production
comparison receipts and backend guard checks are recorded separately after
execution; this proof file alone is not a completed implementation validation.
