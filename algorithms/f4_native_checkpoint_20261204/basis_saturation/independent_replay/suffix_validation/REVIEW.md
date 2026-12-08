# Prospective review of the fixed 110-row suffix verification

Reviewer: `/root/sp4_quantum`. This is a source and mathematical-method review
performed before suffix evaluation. No producer, frozen source, original
receipt, candidate bank, or Sp4 artifact was changed by the reviewer.

**Accepted for the separately authorized bounded execution.** Acceptance of a
completed result still requires the frozen checker to pass its actual receipt.

## Authenticated scope

The reviewer authenticated all 33 entries in `registration.json` against the
current file bytes and checked that the registered schedule is exactly the
original receipt's 110 unverified candidate IDs. Its 433 checked rows and the
110 scheduled rows partition the already selected 543 rows in their original
order. The new schedule contains only trace recipes; the coefficient-one Gram
recipe belongs to the retained prefix and was already independently replayed
using ordinary dual numbers.

| File | SHA-256 |
| --- | --- |
| `plan.json` | `86b25ec258f52b9f8f5ed76544b1086c2626af80031e4982b25ea13362d04bee` |
| `registration.json` | `b394a7b8abc1ee1d7c9ed3094c4ee41ba29900eb338484992d21c2a3f0a35d92` |
| `run.py` | `722141b588381769b316077f9a8b98c4e8499e9b42995a018fcbef3c6a501029` |
| `verify.py` | `8ed2eb906ef1ce70146aee891e602f27078fafb8bd35d69e2391d31ea424d425` |
| `../prefix_duality.py` | `0b3ca21c2c69e785dbff3cb1b6d555dd71e87dd3d60db9482970573d6800d36f` |

The original independent replay remains a stopped 1200-CPU-second experiment
with 433 completed rows. Its receipt and verification remain unchanged.
The new plan declares a distinct, single-stage suffix verification, with at
most 180 additional CPU seconds for evaluator and checker together. The
conservative combined validation cap is 1380 CPU seconds. The original
1185.026418306-second charge plus reserve retains the full 600-second upper-bound
charge for the earlier accounting-check failure whose actual CPU duration was
not recorded. No measured duration is substituted for that missing duration.

## Native arithmetic and coverage

The runner uses the same externally pinned native implementation and compiled
binary already reviewed in `../REVIEW.md`. The registered source SHA-256 is
`8065147cb5472bff51c49eceea2cdaaf3b50d0a02ba96f18041c1a26fb81c7b9`;
the binary SHA-256 is
`18d56bca5c9c177697c4dbc0e4f5bdf4c8ab52a6cf0c77a782c749e7ebbbd7ed`.
This supplement changes the fixed schedule and resource accounting, not the
native evaluator. It retains all 52 native colours in the 26-dimensional
representation, without excluded projectors or a colour restriction.

For every completed suffix row, the runner compares all 1040 derivative
coordinates and all five scalar values against the authenticated primary
blocks at prime 1009. The order remains point, first jet X0 through X3, then
native colour 0 through 51. The five point seeds are unchanged. The checker
authenticates the vector blocks, their decompressed bytes, candidate IDs,
primary positions, derivative-vector hashes and scalar values. The old and
new checked lists must equal the corresponding initial segment of the
original selected schedule, with no duplicate candidate IDs.

The numerical implementation remains distinct from the primary evaluator.
Shared generator data and mathematical conventions are explicitly pinned;
this review does not claim independence of those conventions. The earlier
review's exact integer bounds and the separate Gram dual-number calculation
continue to apply. The suffix contains no new Gram evaluation and introduces
no coefficient normalization.

## Prefix and combined independence certificate

Both `../prefix_duality.py` and the suffix checker authenticate the saved
543-by-543 minor and its inverse. They first identify the replayed full vectors
with the corresponding initial rows of that minor at its selected functional
positions. They then multiply all 543 columns of those rows by the matching
initial columns of the saved inverse and check every entry of the resulting
identity matrix modulo 1009.

For the original 433-row prefix this is a 433-by-543 matrix multiplied by a
543-by-433 matrix, with all 187489 entries checked. A right inverse proves the
433 rows independent without assuming that the other 110 rows have correct
native evaluations. The origin of the saved inverse does not weaken this
argument: its explicitly verified right-inverse identity is sufficient.

If all 110 new rows pass, the combined check covers the 543-by-543 identity,
including all 294849 entries. If the supplement stops earlier, the same test
certifies only the actual combined prefix length and retains the unverified
suffix explicitly. No elimination or new candidate search occurs.

Every matrix entry is a residue from 0 through 1008. The largest unreduced
dot-product sum is bounded exactly by

```text
543 * 1008 * 1008 = 551722752 < 9223372036854775807.
```

Thus the signed 64-bit matrix products used by these checkers cannot overflow.

## Bounded execution and claim limits

The runner refuses an existing output, authenticates inputs before evaluation,
and writes an atomic receipt after each complete row comparison. It uses one
worker and one BLAS thread, a 2 GiB address-space cap, a 165-second soft CPU
stop, a 175-second profiling safeguard and a 180-second hard CPU limit.
Acceptance additionally requires the measured suffix evaluator and checker
CPU total to be at most 180 seconds. The original experiment is not relabelled
complete if this separate supplement succeeds.

A successful full result certifies the 543 selected native rows independently.
It remains a rank lower bound. It does not prove that the complete terminal
space has dimension 543, does not establish the required 704-row saturation,
and does not close C04 or award score points. These controls concern finite
evaluation vectors and a nonzero rank certificate; they do not assert symbolic
coefficient equality for every polynomial or faithfulness of the entire
evaluation frame.

## Publication archive provenance

The reviewer also read `../../publication/pack.py` and `unpack.py`, authenticated
the actual 14 part-file hashes and sizes, and checked that the 513 logical
manifest names are canonical and unique. Their script hashes are:

| File | SHA-256 |
| --- | --- |
| `../../publication/pack.py` | `2d6a06368e5e8c7d4e6efc0e19116f5dc06afcdf9da13d98a882eef3613970be` |
| `../../publication/unpack.py` | `10391749d3ac07073df8730e7b204370df3f394de01fbe1ad9022ef31dc7c2d6` |

The 9341226-byte archive has SHA-256
`0f1623d2fe801420de6faad0bdd622363da873e43940a0fc7ff65f1ca7d5df85`.
It preserves 33508205 logical file bytes in 513 files. Each part is at most
700000 bytes. The packer deduplicates identical contents using tar hardlinks;
the unpacker accepts such links only to an earlier authenticated member,
resolves their literal bytes, checks every logical file hash and size, and
requires exact manifest membership. It does not use unrestricted tar
extraction. Thus hardlinks preserve the declared duplicate checkpoint files
without omitting their contents from the reconstructed package. This is a
review of the actual published package and its reconstruction method; it
introduces no new numerical claim.

**Decision:** the prefix checker and the frozen 110-row suffix plan are sound
for execution within their declared scope. Final result acceptance remains
conditional on the recorded exact comparisons, identity check and resource
checks passing.
