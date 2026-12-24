# Complete native ghost constants for output (1,0,0,6)

All ten admissible scalar/ghost input types have now been matched against
the complete marked ghost tensors in the original metric. The calculation
retains all 18 ghost columns, hence all 1117 original scalar/ghost
variables. Both implementations recover every original contraction in
all 52 colours. They compare the sum over **all 171 input/output coupling
pairs**. This is the total across ten inputs, not a count of distinct
output labels.

The four-ghost highest coordinate for output (1,0,0,6) is the single native
exterior word **(20,21,45,47)**. Coefficients below use the published native
ghost-column order and the original trace metric. The first ghost factor
is contracted against the lowest exterior-cube word **(11,12,42)**.

| Input label | Scalar copies | Ghost coefficients for the complete selected output |
|---|---:|---|
| (0,0,0,6) | 37 | (-1224/43, 441/43) |
| (0,0,0,8) | 2 | (1) |
| (0,0,1,5) | 44 | (-36/11) |
| (0,0,2,4) | 39 | (2916/1925, 1467/1925, -1521/275) |
| (0,1,0,4) | 118 | (-216/131) |
| (1,0,1,4) | 100 | (-341355/23608, 15645/23608, 465885/23608) |
| (1,0,1,5) | 16 | (-21/8) |
| (1,1,0,4) | 51 | (-14, -118/15) |
| (2,0,0,4) | 113 | (373171750/29159749, -245243460/29159749, -139997060/29159749) |
| (2,0,0,6) | 5 | (-1/2) |

## Exact reconstruction and normalization

`ten_type_ghost.cpp` recovers the literal first-ghost contractions from
the complete marked tensor using the original metric. It derives every
allowed adjoint coupling, matches all highest-coordinate equations with
the full contravariant Gram matrix, reconstructs each complete coupled
factor by the native Casimir recurrence, and checks every remaining
colour equation. This includes all zero-weight multiplicities. Every
output also passes the full exterior-cube raising powers (1,1,3,1) and
the second four-ghost bracket equations.

`ten_type_ghost_review.py` uses a separate Python tuple implementation.
It derives adjoint seeds with exact rational row reduction, reconstructs
all complete factors from the saved coefficients using the original
metric, and compares their sum against every original marked contraction.
The complete set of allowed output types is independently regenerated.
The derivative of a four-ghost word carries its literal exterior sign;
the invariant contraction uses the unrescaled inverse trace metric.

The native invariant-pairing calculation in
`../f4_seventh_extension_20261212/TENSORS.md`, section
"One-adjoint recoupling of the marked equation", proves that these
coefficients multiply the corresponding native marked scalar factors.
The full Gram and the intermediate highest-line normalization cancel
exactly. No change to the cochain normalization occurs.

## Retained null directions

For every scalar copy, the following integer ghost-column vectors give
zero in this one output. Their entries are in the same column order as
the coefficient table. Direct dot products with the table are exactly
zero, and the displayed vectors are independent.

| Input label | Integer vectors retained in the original coordinates | Number of directions |
|---|---|---:|
| (0,0,0,6) | (49,136) | 37 |
| (0,0,2,4) | (-163,324,0), (1183,0,324) | 78 |
| (1,0,1,4) | (149,3251,0), (4437,0,3251) | 200 |
| (1,1,0,4) | (-59,105) | 51 |
| (2,0,0,4) | (3503478,5331025,0), (1999958,0,5331025) | 226 |
| **Total** | | **592** |

Thus the complete 1117-variable equation factors through **525 scalar
combinations**. These 592 directions remain in the full solve. Additional
cross-type scalar cancellations may enlarge its kernel. The scalar
factors must be summed on the same native row labels before computing
rank. This packet asserts no coupled marked rank, no global elimination,
and no score credit. The two old homogeneous dual directions and both
compatibility rows remain required.

## Reproduce

From the repository root:

```sh
python -B algorithms/f4_matter_extension_20261213/ten_type_ghost_build.py --work /tmp/f4-ten-ghost
python -B algorithms/f4_matter_extension_20261213/ten_type_ghost_review.py
```

The full saved factors are `data/ten-type-ghost-all.txt.gz`, and the
selected constants are `data/ten-type-ghost-selected.txt`. Both production
and independent receipts pin their input and source hashes. The review
reads only the pinned native Lie algebra, the previously certified
complete marked ghost archive, and the new factor files.

The stable producer-receipt key `all_adjoint_output_types` stores that
aggregate count of input/output coupling pairs. Each per-input
`all_adjoint_output_types` count in the independent receipt counts the
distinct allowed outputs for that fixed input. No frozen numeric data or
coefficient has been changed by this clarification.
