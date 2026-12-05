# Native terminal lower bound: 543 independently verified cochains

The registered finite trial has **exact sampled rank 543** at both 1009 and
1013. A separately written evaluator independently reconstructed all 543
selected native rows at 1009: **564720 full derivative coordinates and 2715
scalar values**, with no unmatched entries. The exact inverse certificate
therefore certifies **543 characteristic-zero independent native cochains**.
The complete terminal dimension remains 704; **no terminal completeness,
L-C04 completion, score increase, or performance gate is claimed**.

The separate evaluator's original run stopped at 433 rows. Its final
110-row suffix was verified under a distinct prospective registration and
180-second allowance; the original stopped receipt remains unchanged.

The primary producer stopped at its unchanged resource limit after 4605
of the 4990 registered recipes. All 385 unattempted recipes remain explicitly
outside the result. A rank plateau in this five-point frame is not an upper
bound on the full polynomial trace space.

## Exact data and conclusion

Every evaluated recipe retains all five points, all four first jets and
all 52 native colour coefficients: 1040 derivatives per recipe. The full
26-dimensional matrices, original epsilon columns `(4,4,3,3)` and Taylor
weight `(4,4,4,2)` are unchanged. The extra Gram candidate is exactly the
coefficient-one product of the three-by-three and four-by-four determinants
with entries `Tr26(X_i X_j)`.

| Frozen calculation | Actual result |
| --- | ---: |
| Registered recipes | 4990 |
| Primary recipes evaluated at 1009 | 4605 |
| Primary stored native coordinates | 4789200 |
| Primary selected minor order | 543 |
| Primary determinant modulo 1009 | 663 |
| Selected recipes replayed at 1013 | 543 |
| Second-prime stored native coordinates | 564720 |
| Second-prime selected minor order | 543 |
| Second-prime determinant modulo 1013 | 71 |
| Separate native implementation, original stopped prefix | 433 |
| Separate native implementation, distinctly registered suffix | 110 |
| Total independently reconstructed selected native rows | 543 |
| Unverified selected native rows remaining | 0 |
| Required terminal dimension | 704 |
| Further independent directions needed for saturation | 161 |

The selected recipes are integral native invariant polynomials. Once their
native coefficients are independently reconstructed, a nonzero modular
evaluation minor proves their independence over the rationals. The
independent rank checker extracts that minor from the
saved full vectors, verifies every entry of both inverse products, and
reconstructs every entry of every sampled row. The two inverse products
contain `2 * 543 * 543 = 589698` checked entries at each prime. This is an
exact rank proof for each retained sampled matrix; it does not establish
injectivity of this evaluation frame on the unknown complete space.

The character construction, finite quotas and admissible missing tensor
families are recorded in [CANDIDATE_AUDIT.md](CANDIDATE_AUDIT.md).
[IMPLEMENTATION.md](IMPLEMENTATION.md) derives the cofactor derivative,
complete coordinate order, native identities and certificate reconstruction.

## Validation scopes

Three checks have distinct purposes.

1. **Exact certificate arithmetic.** `verify_accounting.py` imports no
   elimination library and checks full matrix products and row
   reconstruction using bounded integer NumPy operations. It also repeats
   the scalar Euler, flavour and full native gauge identities. This checks
   all sampled linear algebra, rather than independently deriving every
   polynomial coefficient.
2. **Independent prime.** The selected 543 recipes are evaluated at 1013
   by the same frozen compiled opening kernel used at 1009. All 564720
   coordinates are retained, and an independently checked order-543 minor
   survives. This is a different-prime check with the same native evaluator.
3. **Separate implementation.** The prospective amendment in
   `independent_replay/` pins a thin snapshot of the separately written
   batched evaluator at public commit
   `f1fae4d2ad703afcdec2810b4fdde99c4b7bc339`. Its C++ word recurrence and
   Python opening arithmetic reconstruct selected primary vectors in all
   1040 coordinates, including their five scalar values. The original
   native matrices and literal slot definitions are shared inputs. The
   Gram row uses ordinary dual-number permutation sums instead of the
   primary cofactor derivative. Its original registered run checked 433
   rows, 450320 coordinates and 2165 scalar values before stopping at the
   resource limit. The complete 110-ID unverified suffix is preserved.
4. **Distinct suffix verification.** A separately frozen, independently
   reviewed plan permits at most 180 additional CPU seconds for exactly
   those 110 recipes, using the same separate evaluator and points. The
   original stopped trial is never relabelled complete. The combined
   outcome is complete: all 110 recipes, 114400 derivative coordinates and
   550 scalar values match. The final checker authenticates the combined
   543 rows and every one of the 294849 entries of their exact native dual.
   Exact resource accounting appears in `FINAL_RESULT.json`.

The retained prefix already has an explicit exact native dual: its
433-by-543 minor rows times the first 433 columns of the retained inverse
give the 433-by-433 identity. All 187489 entries were checked independently,
with zero elimination calls or new candidate evaluations. Thus those 433
native cochains are independently certified without assuming that the
remaining 110 stored rows have correct native coefficients. The final
suffix checker applied the identical argument to all 543 verified rows
after combining the two disjoint receipts. The largest unreduced integer
dot-product sum is `543 * 1008 * 1008 = 551722752`, below the signed-64-bit
limit.

The separate evaluator stores exact small integer residues in binary64
arrays. Its explicitly checked intermediate bounds lie below `2^53`;
there is no floating-point rank decision or tolerance. The frozen external
C++ comment contains a decimal bound typo; the actual bound is
`4 * 26 * 1012^2 = 106510976`, below the signed-32-bit limit. The amendment
and peer review disclose this without changing the external source.

## Resource and restart record

| Phase | Recorded cumulative CPU seconds | Maximum per-process RSS bytes | Restarts |
| --- | ---: | ---: | ---: |
| Primary finite bank | 1775.4898193769998 | 440987648 | 4 |
| Selected 1013 replay | 201.504076281 | 264134656 | 0 |
| Original separate native replay, 433 rows | 317.778215878 | 129531904 | 0 |
| Distinct separate native suffix, 110 rows | 86.535745483 | 96116736 | 0 |

The primary cap was 1800 CPU seconds; the validation allowance was 1200.
Each numerical process used one native worker, one BLAS thread and a
2147483648-byte address-space limit. RSS is the maximum process high-water
value, not simultaneous whole-tree peak memory. Compilers, numerical
assembly, elimination and checkpoint work are charged to their executing
phase. No end-to-end speed or resource-performance milestone follows.

The deliberately interrupted initial two-recipe checkpoint and all three
intermediate production snapshots remain preserved. Their ranks were
2, 463, 543 and 543; the final resource stop retained rank 543. All zero
and dependent rows, native vector blocks, scalar values, inverse matrices,
candidate schedules and intermediate certificates remain available.

The frozen original checker encountered an exact CPU-accounting assertion
failure at the third production stage, after its scientific assertions.
The producer's left-associated addition and Python's `sum` differed by
exactly `1/4398046511104` second. The original checker, failed-attempt record,
registration and receipts are preserved. The separate corrected checker
uses the producer's identical addition order, with no tolerance. The failed
checker duration was not captured, so its full 600-second hard bound is
conservatively charged to the unchanged validation allowance. See
[ACCOUNTING_ERRATUM.md](ACCOUNTING_ERRATUM.md). This reduces the separate
replay allowance to 332.751797572 CPU seconds after already completed
validation/checker charges and a 30-second reserve.

The original validation charge, including the full conservative failed-check
charge and reserve, is 1185.026418306 CPU seconds. The later 110-row suffix
has its own prospective 180-second evaluator-plus-checker allowance. The
combined conservative cap is therefore 1380 CPU seconds; the original
1200-second registered trial remains explicitly incomplete as a full
selected-row native replay. This is known-result verification with no
performance claim or candidate selection.

The suffix evaluator and checker used `87.05174991` CPU seconds together,
below their 180-second allowance. The final combined conservative validation
charge is `1272.078168216` CPU seconds, below 1380. The original 433-row dual
check and archive work fit within the retained 30-second reserve; the full
600-second failed-check charge is still included.

Five deliberate checkpoint corruptions reject before numerical imports or
compilation and leave all checkpoint files unchanged; the complete controls
are retained in `checkpoint-controls.json`.

## Reassemble the complete checkpoint

The primary archive was published separately in commit
`af7b72ca4e395561fb065a6bbae0ee11c956179b`, preserving the incomplete native
replay status at that checkpoint. The publication archive uses deterministic gzip and authenticated tar
hardlinks for identical checkpoint-prefix files. Deduplication preserves
every original logical path and byte. Each part is at most 700000 bytes.
`publication/primary/MANIFEST.json` records all 513 original files,
33508205 uncompressed bytes, every part hash and the complete archive hash.
The primary archive is 9341226 bytes in 14 parts. A separate validation
supplement preserves later results without rewriting these frozen parts.

Run from the repository root:

```bash
python3 algorithms/f4_native_checkpoint_20261204/basis_saturation/publication/unpack.py \
  algorithms/f4_native_checkpoint_20261204/basis_saturation/publication/primary \
  --destination .
python3 algorithms/f4_native_checkpoint_20261204/basis_saturation/publication/unpack.py \
  algorithms/f4_native_checkpoint_20261204/basis_saturation/publication/validation \
  --destination .
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  python3 algorithms/f4_native_checkpoint_20261204/basis_saturation/verify_accounting.py \
  algorithms/f4_native_checkpoint_20261204/basis_saturation/results/primary \
  --out /tmp/f4-terminal-primary-rank-check.json
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  python3 algorithms/f4_native_checkpoint_20261204/basis_saturation/verify_accounting.py \
  algorithms/f4_native_checkpoint_20261204/basis_saturation/results/validation \
  --out /tmp/f4-terminal-validation-rank-check.json
python3 algorithms/f4_native_checkpoint_20261204/basis_saturation/independent_replay/verify_receipt.py \
  --results algorithms/f4_native_checkpoint_20261204/basis_saturation/results \
  --receipt algorithms/f4_native_checkpoint_20261204/basis_saturation/independent_replay/receipt.json \
  --out /tmp/f4-terminal-independent-receipt-check.json
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  python3 algorithms/f4_native_checkpoint_20261204/basis_saturation/independent_replay/suffix_validation/verify.py \
  --results algorithms/f4_native_checkpoint_20261204/basis_saturation/results \
  --receipt algorithms/f4_native_checkpoint_20261204/basis_saturation/independent_replay/suffix_validation/receipt.json \
  --out /tmp/f4-terminal-complete-native-duality-check.json
```

The unpacker verifies all part hashes, complete archive hash and all logical
file contents before accepting the archive. It refuses to overwrite a
different existing file. Omitting `--destination` performs verification
without extraction. The rank checker requires NumPy, while the archive and
replay-receipt authenticators use the Python standard library. The separate
`--out` paths preserve all published timing receipts. The replay-receipt
authenticator verifies the saved
independent comparisons and input hashes; it does not itself recompute the
native coefficients.

## Remaining native work

The exact full problem remains `904 + 9103 -> 3720 -> 704`. This terminal
lower bound leaves all missing terminal directions, full predecessor and
middle bases, complete incoming/outgoing maps and homogeneous corrections
unresolved. No omitted source sector is inferred away.

The separately checked full52 adjoint input and freshly defined literal
Albert cubic/metric graph bank provide permitted future inputs. A later
bounded evaluator and its own frozen registration can test their marginal
rank against these actual 543 vectors. This checkpoint executes no new
adjoint or Albert candidate scan and imports no historical colour projector,
selected channel or excluded decorator.
