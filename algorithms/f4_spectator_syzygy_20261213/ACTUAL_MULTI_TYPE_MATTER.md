# Five further actual matter systems and all-column continuation — 2026-12-15

The canonical main score remains **76/100**. The five complete
actual-type jobs registered in ACTUAL_EXTREMAL_MATTER.md all succeeded
in [run 49631486159](https://github.com/lbotao399-stack/quantum-lifts-results/actions/runs/49631486159).
Their original-row rational witnesses and three modular lower ranks
agree on each complete system. The independently computed accounting
from the five completed job logs is in [five-type-matter-log-audit.json](five-type-matter-log-audit.json).
The log audit is not an independent regeneration of the old transport.

| Type | Scalar coordinates | Ward equations | Matter equations | Left rank | Augmented rank | Scalar homogeneous dimension |
|---|---:|---:|---:|---:|---:|---:|
| 0204 | 1126 | 2218 | 187 | 1122 | 1122 | 4 |
| 0131 | 1546 | 3176 | 352 | 1542 | 1542 | 4 |
| 2006 | 2380 | 4692 | 541 | 2378 | 2378 | 2 |
| 0220 | 3015 | 6529 | 910 | 3009 | 3009 | 6 |
| 1032 | 3410 | 6906 | 1082 | 3402 | 3402 | 8 |
| Total | 11477 | 23521 | 3072 | 11453 | 11453 | 24 |

The five old parameters are shared, not replicated independently for
each type. For every one of these types the five old coordinate
vectors have explicit extensions, so the shared five-dimensional
old space is unrestricted by their joint matter equations. The
combined kernel dimension, counting the old parameters only once,
is exactly 24+5=29. Including the already solved 0042 type gives
26 scalar homogeneous parameters and five old parameters, hence 31.
These are exact matter-only statements, not a global coupled rank.
The five new certificates check 275701 original-row kernel residuals.

## Complete multiplicity generalization

For a terminal type with ghost multiplicity greater than one, let
the complete native highest ghost space be the kernel of the same
literal pure/mixed bracket, raising and spin equations. The archived
seed minor is the identity, so contraction against the first lowest
word followed by evaluation on the archived seed pivots is a linear
isomorphism on that complete space. In particular its matrix on any
complete literal kernel basis is invertible. Solving this square
matrix against every standard coordinate gives the entire archived
basis in native exterior words. Each resulting column is checked
against every original ghost equation, the complete seed (not just
the pivot entries), and dotted interchange. This is an invertible
basis change, not a projection or a new ghost census.

For a fixed ghost column, the scalar Ward and matter left matrix
is independent of the ghost column; the actual matter RHS depends
linearly on that column and on the five old parameters. A separate
scalar functional is permitted for each independent ghost column,
as required by the full invariant multiplicity pairing. Consequently
the complete matter condition on the shared old parameters is the
intersection of the admissible old subspaces for **all** columns,
not the sum and not the result from an arbitrary selected column.
The complete solution retains the individual scalar homogeneous
kernels and the shared old parameters; if the intersection has
dimension d, the combined matter kernel dimension is d plus the
sum of the individual homogeneous dimensions. This argument uses
only literal equations and does not claim that differentiated-scalar
equations decouple in this manner.

[ACTUAL_MULTI_TYPE_MATTER.py](ACTUAL_MULTI_TYPE_MATTER.py) authenticates
all 190 ghost records, 182 columns and 30112 paired variables,
excludes the six solved types, and orders the remaining 91 types
by complete pair count times multiplicity. The next campaign takes
eight whole types and solves every column. It reuses the existing
actual RHS driver unchanged. In this first version the native
basis reconstruction and the scalar left solve may repeat between
columns of a type; this is redundant computation, not new evidence.

[review_actual_type_matter.py](review_actual_type_matter.py) separately
checks the stored original-row rational residuals, free-coordinate
minor, a fresh modular rank, and the exact five-column old-coordinate
constraints. It computes their common dimension by rational elimination.
The reviewer shares the producer's original-row archive; it is not a
separate native coefficient generator. The initial workflow uses the
first reviewer revision, while the subsequent reviewer revision adds
the exact intersection check and expected-type-count option.

[Run 49654199365](https://github.com/lbotao399-stack/quantum-lifts-results/actions/runs/49654199365)
is registered under a separate nonbenchmark profile (eight workers,
90 minutes per worker, 12 GiB address-space cap and 2 GiB file cap).
The plan and prior-artifact replay are in progress. Inspect both
the replay output and the actual uploaded review receipt before
acceptance: the initial previous-review pipeline uses tee without
an explicit pipefail, so exit status alone is insufficient.
No results of the newly registered multi-column calculation are
claimed here.

Complete differentiated-scalar coupling, all remaining matter types,
RHS outside the terminal ghost domain, the prescribed three old
values, both old homogeneous freedoms and both composed compatibility
rows remain necessary. The full augmented third-order membership
and the fourth-order decision are open. No original test has been
relaxed; no new score, performance, physical instanton or chaos claim.
The already complete registered SU3 level-29 chain is not repeated.
