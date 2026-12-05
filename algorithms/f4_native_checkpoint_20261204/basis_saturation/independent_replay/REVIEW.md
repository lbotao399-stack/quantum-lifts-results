# Pre-execution review of the separate native terminal replay

Date: 2026-12-04. **The v2 method is accepted for execution. This review does
not assert that the replay has run or completed.** No candidate evaluation
or additional candidate search was performed during this review.

The reviewer read the runner, receipt checker, amendment, original primary
opening implementation, all nine external snapshot files, the shared Gram
arithmetic, and the unchanged primary resource plan. Every registered file
hash and every snapshot file size/hash was authenticated. The accepted pins
are:

| File | SHA256 |
| --- | --- |
| `registration.json` | `e750f1c5caf21753154cc9b4ec96e9f0aacac36cc9468251b8993e880bd8415d` |
| `run.py` | `ff09247ed072b8db107dc0469f128372bb51e401d4288b7b6ea3b646b391196a` |
| `verify_receipt.py` | `cf6bd01d6de41d95a7118b20e23ded4f91a05c89deeb47ca53fb66b46c946de3` |

The external snapshot is pinned to public commit
`f1fae4d2ad703afcdec2810b4fdde99c4b7bc339`. The primary trial has stopped at
its registered resource cap with 543 selected recipes. The new replay must
wait for the planned 1013 validation to finish, authenticate that validation
against the final primary checksum, and use exactly its selected schedule.
The intended complete comparison therefore contains

```text
543 * 5 * 4 * 52 = 564720 native derivative coordinates,
543 * 5 = 2715 scalar values.
```

## Full native mathematical calculation

The native input contains all 52 generators, each a complete 26-by-26
integer matrix. Its largest absolute entry is 2. The same pinned
20-by-52 coefficient assignment in `[-3,3]` supplies the four first jets
at each of the five registered points. No colour subspace, Cartan
restriction, colour projector, or excluded historical implementation is
imported or executed. The thin snapshot imports the native evaluator and
its dependencies, not an external candidate bank.

The external C++ implementation encodes a first-jet group word directly
in two-bit slots and caches all five full matrix values together. The
primary implementation instead uses per-point prefix nodes and its own
native opening and spectator routines. The external last-letter recurrence
uses every available label in the correct epsilon column. Its sign counts
the remaining greater labels; deleting the selected label does not change
that count, so it agrees with the literal one-token extension formula.
The word/mask cache key is injective over the registered lengths at most
14, and its shifts fit the declared integer types. Recursive cached
matrix pointers remain valid: the cache is cleared only between top-level
calls, and the Python adapter copies a returned matrix before the next
top-level call.

The Python terminal evaluator opens every one of the fourteen original
first-jet occurrences, recomputes the original labelled epsilon phase
after each cyclic cut, and includes every spectator split. First jets are
even, so no physical exterior sign is introduced by the cyclic cut or
movement of the marked trace. The final contraction is
`sum(T_a[i,j] * opened[j,i])`, the derivative in the unchanged native
generator direction. No division by fourteen or new normalization occurs.

The comparison order is exactly the primary binary block order: point in
seed order, then first jet 0 through 3, then native colour 0 through 51.
The array shape `(5,4,52)` and C-order unsigned-16 serialization therefore
match all 1040 stored derivative values. All five scalar values are also
compared. This validates complete native evaluation vectors at the fixed
points; it is not a claim of symbolic polynomial reconstruction or
faithfulness of the evaluation frame.

The two implementations share the native generators and the original
labelled-slot validator as disclosed mathematical conventions. Their
matrix recurrences, spectator assembly and derivative accumulation are
separate numerical implementations. This is additional evidence beyond
repeating the primary compiled kernel at a different prime.

## Exact arithmetic and Gram derivative

For the larger registered prime, `p-1=1012`, the following bounds hold:

| Operation | Exact bound |
| --- | ---: |
| One 26-term matrix dot product | `26*1012^2 = 26627744` |
| Four signed dot products in the external word accumulator | `4*26*1012^2 = 106510976 < 2^31` |
| A reduced scalar product plus the previous residue | `1012^2+1012 = 1025156` |
| Full native generator contraction | `676*2*1012 = 1368224` |
| Flavour contraction | `52*3*1012 = 157872` |
| Integer Gram entry before reduction | `676*1012^2 = 692321344` |
| Integer Gram-entry derivative before reduction | `2*676*2*1012 = 2736448` |

The first five bounds keep every binary64 product and every partial sum
strictly below `2^53`; all inputs are integers and reduction occurs before
reuse. Reassociation or fused multiply-add does not change these exact
integer values. The C++ signed accumulator stays inside int32, and the
integer Gram operations stay inside int64. Determinant products use Python
integers with reduction at each step. The frozen C++ comment's different
decimal product is the already disclosed comment-only typo; the actual
valid bound is 106510976.

For the coefficient-one product of the 3-by-3 and 4-by-4 native trace Gram
determinants, the new runner evaluates all 208 ordinary dual-number
directions at every point. Each Gram entry differentiates both occurrences
of the relevant first jet. Each determinant is expanded over its literal
permutations, using `(value,derivative)*(scalar,perturbation)` with derivative
`derivative*scalar + value*perturbation`. The simultaneous assignment uses
the previous value as required. The final product rule is applied once.
This path imports no cofactor derivative from the primary producer and
retains the coefficient-one trace convention.

## Unchanged validation allowance and acceptance

The cumulative validation allowance remains **1200 CPU seconds**. The
runner deducts the completed planned 1013 replay, recorded prior checker
costs, the initial independent controls, and a 30-second reserve. Existing
duplicate checker paths identify identical copied receipts; they do not
represent additional measured runs. The failed earlier metadata check has
no recorded actual duration, so the declared **600-second hard bound** is
conservatively deducted as an upper-bound charge. It is not described as
a measured 600-second run.

The unexecuted v1 sources and registration are preserved. The reviewed v2
uses sorted-key left-associated additions and the identical sequential
budget subtractions in producer and checker. Cumulative replay stage times
are also checked in the producer's left-associated order. This repairs the
reported timestamp-parenthesization issue without a tolerance, a changed
native value, or an increased budget.

Parent and completed-child CPU time, compilation and interpreter restarts
are charged by the runner. A stage retains the 500-second soft limit,
600-second hard limit, and 2 GiB address-space limit, tightened when less
allowance remains. Atomic checkpoints occur after each complete recipe.
The final checker must confirm the actual charged total is within the
remaining allowance; watchdog limits are safeguards, not substitutes for
that receipt check. An exhausted allowance must leave the completed prefix
and explicit unverified suffix, with no complete-replay assertion.

The receipt checker authenticates the primary full-vector blocks, every
replayed vector hash, all scalar values, fixed schedule and coordinate
counts, stage accounting, and remaining suffix. It does not itself repeat
native coefficient evaluation. Full replay acceptance requires all selected
recipes to be checked. A successful 543-recipe replay strengthens the
certified rank lower bound 543. It proves neither terminal dimension 543,
completion of the 704-dimensional terminal space, nor completion of L-C04.
No score change is authorized by this review.
