# Exact trace-partition upper bounds

The fixed middle space has one odd second jet, twelve even first jets and the
ordinary Taylor highest weight `(4,4,4,2)`. Removing the second jet's exterior
two-slot representation gives precisely the two Pieri shapes `(4,4,3,1)` and
`(4,3,3,2)` on the twelve first-jet slots. The calculation below retains both.

An unmarked trace of length `l` is invariant under its `l` rotations. Its `l`
reflections have the native transpose character `(-1)^l`. The script enumerates
these actual permutations, obtains their cycle types, and averages the signed
characters over all `2l` group elements. This is representation-theory counting;
it does not rescale an operator or alter the native matrix normalization. The
nonfaithful length-two dihedral action is included with its full group average.

For the unique trace containing the odd second jet, cyclicity moves that letter
to its first position. Only reversal of the remaining `l-1` even slots is left,
with character `(-1)^l`. Its cycle index is the signed average of the identity
and that literal reversal. There is only one odd factor in the whole trace
product, so exchanging two unmarked traces has positive sign. Repeated
unmarked trace lengths are therefore combined by the ordinary symmetric-power
cycle index. Marking one of several equal-length traces leaves a symmetric
product of the remaining traces; it introduces no extra multiplicity factor.

For every partition of thirteen into lengths at least two, the script sums
over every distinct possible marked length. Cycle-index multiplication and
the independent rim-strip character evaluator give the exact multiplicities
of both Pieri shapes. Their sum bounds the corresponding native trace bank
before any F4 matrix identities. It makes no assertion that traces span all
F4 invariants, or that different trace partitions are independent after finite
matrix identities.

The connected partition gives `1500+1500=3000`, agreeing with the separate
domino-path proof in `connected_trace_bound.py`. All twenty-four partitions
together give formal upper bound `9378`. The five two-trace partitions give:

| Trace lengths | Sum over both marked cases |
|---|---:|
| `(11,2)` | 1770 |
| `(10,3)` | 578 |
| `(9,4)` | 564 |
| `(8,5)` | 486 |
| `(7,6)` | 479 |
| Total | 3877 |

The machine-readable result retains all fifty-six marked cases and both
Pieri multiplicities. Every already sampled group rank is bounded by its
corresponding formal value; fifteen groups reach that value. For example,
the `(3,3,3,2,2)` partition has exact upper bounds three and five for marked
lengths two and three, respectively, and the existing native frames attain
both. This comparison diagnoses exhausted subfamilies and undersampled large
ones without adding any new candidate evaluation.

The computation does not certify a complete3720-dimensional basis, either
adjacent action, a cohomology rank or a performance gate. It earns zero points.

## Reproduce

```sh
python -B algorithms/f4_action_completion_20261204/trace_partition_bounds.py
```

`trace-partition-bounds.json` pins the script and independent character code.
Small controls check the symmetric length-two and alternating length-three
trace modules, including vanishing of their opposite symmetry types.
