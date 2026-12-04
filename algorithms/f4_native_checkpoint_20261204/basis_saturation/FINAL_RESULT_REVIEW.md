# Final review: 543 independently verified native rows

Reviewer: `/root/sp4_quantum`. **Accepted within the declared lower-bound
scope.** This final review authenticated receipts, hashes, schedules, counts
and resource arithmetic. It performed no new native replay, candidate search,
elimination or duplicate matrix computation. The mathematical and source
review is `independent_replay/suffix_validation/REVIEW.md`, SHA-256
`a6316d2c2ceb7a1baf3b9f3efb574689fe0580854b8adb2fc20c1932af7d8549`.

## Frozen evidence

| File under `independent_replay/suffix_validation/` | SHA-256 |
| --- | --- |
| `receipt.json` | `86644e2d04d0f6f0b62d058f39dc96fb31e0e7446cd27a0756f7a4198bf915bf` |
| `verification.json` | `ef69f2167d7eeb8fda08ff898fe52313446204fee0295eb94f701a8dc1d12edb` |
| `registration.json` | `b394a7b8abc1ee1d7c9ed3094c4ee41ba29900eb338484992d21c2a3f0a35d92` |

All 33 registered source/input hashes still match. The primary, original
replay and suffix receipt checksums authenticate; the final scientific digest,
registered plan, source/binary pins and checker receipt links agree.

The original 433 rows followed by the registered 110 suffix rows give the
exact original selected schedule of 543 distinct candidate IDs. Every row
records a complete successful 1040-coordinate comparison and five scalar
checks, with the original selected positions preserved. Therefore:

```text
433 + 110 = 543
543 * 1040 = 564720 derivative coordinates
543 * 5 = 2715 scalar values
543 * 543 = 294849 checked duality entries
remaining selected candidate IDs = []
```

The frozen checker reports `passed: true` for the full saved-minor/inverse
identity modulo 1009. The reviewed right-inverse argument consequently
certifies 543 independent native rows and the corresponding characteristic-zero
rank lower bound. The separate evaluator uses the complete native colour
space; no excluded projector or new normalization was introduced.

## Resources and retained scope

The suffix producer used 86.535745483 CPU seconds; the checker records
0.5160044269999999 CPU seconds. Their recorded binary64 sum is
87.05174991 seconds, below the distinct 180-second supplement allowance.
The exact recorded accounting relation is:

```text
1185.026418306 + 87.05174991 = 1272.078168216 <= 1380
```

The original charge retains the conservative 600-second bound for the earlier
accounting-check failure and its existing reserve. Suffix producer peak RSS
was 96116736 bytes; checker peak RSS was 37728256 bytes, each below the
2147483648-byte bound.

The original 1200-second experiment still has status
`registered_resource_cap`; it did not complete all selected replays within
that original allowance. Completion here uses its frozen 433-row prefix and
the separately registered supplement. The final result is **rank at least
543**, not a complete 704-dimensional terminal basis. C04 remains open,
`complete_terminal_basis` and `complete_C04` remain false, and no score points
are claimed.
