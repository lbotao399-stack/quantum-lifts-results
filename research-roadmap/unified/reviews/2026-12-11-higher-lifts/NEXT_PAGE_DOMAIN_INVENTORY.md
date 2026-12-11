# SO(19) next-page native domains: exact inventory

Reviewer and implementation: `/root/chaos_calibration`, 2026-12-11.

The calculation uses the complete public SO(19) finite-relation character
tables at lengths 23 and 24. Their accepted December 8 independent review
is authenticated before use. No native source, `Q0`, or `Q1` action is run.
No cochain projector is imported or applied.

## Full grade-four finite-relation counts

The weight is `(6,6;4,4,4)`.

| Complete space | First jets, length 24 | One second jet, length 23 |
|---|---:|---:|
| Entire balanced weight | 74454 | 258050 |
| Scalar singlet, complete balanced dotted weight | 301 | 1013 |
| Full spin/flavour singlet | 81 | 195 |

Every first-jet species is kept. For each five-species cycle decomposition,
the induced-character sum multiplies the exact conjugacy-class sizes
`count! / centralizer(cycles)`, the two odd-species signs
`(-1)^(count-number_of_cycles)`, and the archived missing-adjoint character.
The final integer numerator is divided by the product of the five species
factorials, with an exact zero-remainder check.

For the one-second-jet space, the implementation separately takes every
one of the twelve native second jets, removes its full weight from the
first-jet multiplicities, and appends one marked fixed point to the colour
cycle type. Its parity does not introduce a permutation sign because this
marked species occurs once. The complete sum is

```text
3 * 908 + 6 * 11041 + 2 * 57543 + 73994 = 258050.
```

The three terms of size 908 have two distinct scalar slots. The six terms
of size 11041 have one dotted and one scalar slot. The two same-direction
dotted second jets each contribute 57543; the mixed dotted second jet
contributes 73994. Every individual native letter and value is stored in
the receipt.

The complete scalar Weyl sums are

```text
74454 - 65834 - 65834 + 49886 + 52719 - 45090 = 301,
258050 - 228373 - 228373 + 173351 + 183053 - 156695 = 1013.
```

At the adjacent dotted weight, the corresponding scalar sums are

```text
61197 - 54197 - 54197 + 41069 + 43419 - 37071 = 220,
214310 - 189763 - 189763 + 144141 + 152192 - 130299 = 818.
```

Therefore the full spin/flavour multiplicities are

```text
301 - 220 = 81,
1013 - 818 = 195.
```

These independently recover the prior ten-Taylor-type totals. The receipt
retains all twelve Weyl terms in each domain and the complete ten-type
inventory, including every zero block.

Combining the raw scalar-singlet first-jet dimension with the separately
verified complete ordered image gives

```text
301 - 3 = 298
```

raw finite identities with zero ordered image. The 53 vectors belong to
the different map from 56 recipe coefficients to that rank-three image.
Neither number is the rank of the native classical relation differential
or the dimension of all homogeneous classical corrections.

## Both complete native adjoint-column domains

| Identity domain | Weight | Native length | Allowed second jets |
|---|---|---:|---:|
| First adjoint | `(7,7;3,3,3)` | 22 | All 12 |
| Second adjoint | `(6,6;4,4,4)` | 23 | All 12 |

`next_page_domains.entering_columns` takes the complete raw upper and lower
supports. It unions every inverse classical adjacent merge with every inverse
quantum reconnection, then validates the full weight, native length, canonical
trace signs, and unique allowed second jet of every column. It uses no
active-trace parity filter and no ordered-image filter. In particular, the
three dotted second jets and six dotted/scalar second jets remain in the
classical domain even though their first quantum action is zero.

The generator contains all cyclic merge positions and both orthogonal
reconnections, including spectator-trace cuts at adjacent output marks.
The native quantum inverse uses the independent graph implementation in
`first_image_inventory.py`; it imports no producer module. The full native
column coefficients still have to be evaluated and checked after the new
dual supports are constructed.

There is currently no complete SO(19) dual support to supply. Thus the
receipt explicitly records `actual_entering_columns_generated=false` and
leaves the entering-column counts unspecified. The generator is a concrete
preparation for that calculation, not an invented completed column list.

## Whole lower finite kernels

The determinant has 20 edges. After removing them, a single first ghost
has at most three endpoint types per dotted species; every other path
contains at most twice its ordinary-edge count in first ghosts.

| Grade | First-jet required ghosts | Maximum | Minimum first ghosts with one second jet | Maximum |
|---|---:|---:|---:|---:|
| 3 | 14 | 12 | 12 | 10 |
| 2 | 16 | 10 | 14 | 8 |

All four strict inequalities prove zero finite-specialization kernel in
these entire native domains. The one-second-jet minimum allows it to carry
two dotted slots, so it covers all twelve species. These are whole-weight
proofs, independent of any singlet restriction.

## Reproduction and scope

```sh
python -B research-roadmap/unified/reviews/2026-12-11-higher-lifts/next_page_domains.py \
  --out /tmp/so19-next-page-domain-inventory.json
```

The observed calculation used 630260270 processor nanoseconds and 18980 KiB
peak resident memory. Its exact character inputs remain shared, authenticated
mathematical data; this program independently recombines them into the complete
native-weight and invariant dimensions. It does not regenerate the underlying
orthogonal colour characters or construct the native finite-relation basis.

`so19-next-page-domain-inventory.json` has SHA256
`1e2873674c8c8c83cfc4716e695c2e4ca3898cff6058c650d92bc7693182eac4`.
The script has SHA256
`a47a2a47414e229de7192af4562b9f79964ab1c8495c6b7cff947c6800da3a43`.

No adjoint identity, first-image membership, induced differential, complete
homogeneous quotient, or scoring milestone is decided by this inventory.
