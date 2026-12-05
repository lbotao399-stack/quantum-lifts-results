# Independent review of the disjoint replay transport

The partition changes only the scheduling of independent row reconstruction.
The native arithmetic, source recipes, prime, Cartan assignments and all 400
functionals per row remain those reviewed in `CACHED_NATIVE_REVIEW.md` and the
unchanged external source packet.

Before launching the range workers, the reviewer read `verify_range.py` and
`aggregate_parallel.py` and authenticated all eight file hashes recorded in
`PARALLEL_PLAN.json`: source, cached native arithmetic, shared verifier, range
verifier, arithmetic controls, aggregator, retained serial suffix, and unchanged
reference receipt. The range verifier and aggregator hashes are respectively
`d637ad5c7fcdb7b1e5e00b301bcc05bf01bae141c9aff322ae3951d4999ffa3d`
and
`a4065d50cd30a18c195b160db09f22b30c4a750fc45e83ed388b3c0f1ce1d7d9`.

The original reference receipt has 35 complete rows, and the interrupted
cached serial receipt has 10 complete rows, at indices 32--41. Both internal
row-list hashes were checked. For every overlapping index 32, 33 and 34,
the recipe, source/image term counts, full source/image polynomial digests,
and Cartan normal-form term count agree exactly.

The accepted coverage is prospectively fixed as follows; right endpoints
are exclusive.

| Receipt | Indices used | Count |
|---|---|---:|
| Unchanged reference | `[0,32)` | 32 |
| Retained cached serial run | `[32,42)` | 10 |
| New range 0 | `[42,93)` | 51 |
| New range 1 | `[93,144)` | 51 |
| New range 2 | `[144,195)` | 51 |

Concatenating these lists gives exactly `list(range(195))`; there are no
omitted or repeated accepted rows. The three extra reference rows remain
retained and supply the independent overlap checks.

Each worker reconstructs the literal Pfaffian source, native highest-weight
projection, entire native `Q0` image, all 384 image functionals and all 16
Cartan functionals. Only after the complete 400-entry equality check does it
atomically save the row and its full-polynomial digests. Restart authenticates
the exact plan and arithmetic pins. The aggregator additionally requires every
range to be complete, checks each original recipe and receipt hash, and
recomputes the full 195-by-195 determinant.

The process allocation is at most three range workers, each bounded by
3,221,225,472 bytes address space and 600 CPU seconds per invocation; the soft
checkpoint threshold is 500 CPU seconds. Thus their combined address-space
limit is 9,663,676,416 bytes. Separate CPU affinities are fixed in the plan and
applied by the launcher. The deliberately interrupted preliminary runs retain
their honest accounting limitation. No total-time benchmark or score claim is
inferred from the partition.

**Transport accepted for execution.** Acceptance of rank 195 remains conditional
on completion and aggregation of all three new ranges and the final independent
minor check. This is the rank of the combined `Q0` and Cartan map, not the rank
of `Q0` alone.
