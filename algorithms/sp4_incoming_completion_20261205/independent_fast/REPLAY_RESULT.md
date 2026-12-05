# Complete independent Sp(4) combined-map replay

Date: December 5, 2026, Asia/Shanghai.

**All 195 registered source rows passed independent native reconstruction.**
Each source and its complete native differential were rebuilt. All 384
differential functionals and sixteen universal Cartan values matched each
frozen combined-map row. Two separate determinant
implementations give **919103 modulo 1000003** for the selected order-195
minor. Together with the separately accepted order-116 boundary minor, this
closes the complete finite incoming source:

```text
116 + 195 = 311,
rank finite incoming = 3751,
rank finite outgoing = 5638,
dim finite incoming-source cohomology = 9389 - 3751 - 5638 = 0.
```

The exact-sequence and formal parent-fate proof is in
[`../independent/COMPLETION.md`](../independent/COMPLETION.md). The rank 195
statement concerns the **combined differential and universal Cartan
functionals**. It is not a rank 195 assertion for the differential alone, and
does not assert vanishing of all length-twelve identity cohomology.

## Constructive complete identity bases

The accepted certificates also provide complete identity bases by their
existing native recipes. No further random source saturation is needed.

For `I11`, take the sixteen full `Q0` images of the complete sources in
`algorithms/sp4_quantum_checkpoint_20261204/i10-identities.json.gz`, and the
116 source recipes in `../boundary-rank116.json:selected_recipes`. The
sixteen images are independent by the accepted
`sp4_quantum_checkpoint_20261204/i10-independent.json` certificate. They are
closed by exact nilpotence. The other 116 sources have independent `Q0`
images by the accepted boundary certificate. Apply `Q0` to any linear
relation among these 132 vectors: all 116 coefficients of the latter
sources vanish. Independence of the sixteen closed images then kills the
remaining coefficients. Since `dim I11 = 132`, these vectors form a
complete basis.

For `I12`, take the 116 full native boundary images from the same boundary
recipes, and the 195 source recipes in
`algorithms/sp4_quantum_checkpoint_20261204/extended-rank.json:selected_recipes`.
The combined differential and universal Cartan map kills the first 116
vectors. Its values on the other 195 vectors are independent by the accepted
order-195 minor. Applying the combined map to a relation kills all 195
coefficients; independence of the boundary images then kills the other 116.
The count `116 + 195 = 311 = dim I12` proves completeness.

These are constructive bases specified by the published recipes and their
unchanged highest projections. This statement does not assert that a new
dense matrix of all basis coefficients was stored. It does not identify
the differential alone as having rank 195 and does not imply `H12(I) = 0`.

## Exact arithmetic coverage

| Accepted object | Count |
| --- | ---: |
| Distinct source recipes | 195 |
| Complete native source coefficient positions reconstructed | 4614471 |
| Complete native image coefficient positions reconstructed | 3941062 |
| Source and image coefficient positions together | 8555533 |
| Full-image differential functionals | 74880 |
| Literal universal Cartan values | 3120 |
| Combined functional values checked | 78000 |
| Entries in the selected square minor | 38025 |

The replay works modulo the fixed prime 1000003, with native tuple trace words
and the original rational highest projection reduced at an allowed prime.
The coefficient counts describe full finite-field polynomials reconstructed
by the independent implementations. They do not claim an integer
coefficient comparison with the producer for all 8555533 positions. Every
reconstructed row reproduces all 400 registered values, and the complete
source and image polynomial digests are retained.

The source is
`algorithms/sp4_quantum_checkpoint_20261204/extended-rank.json`, SHA256
`ab8de404a3630dd73018ce59cc57d170f1fa78cd34b5f5e11325bd1699b68938`.
Its original search goal 196 remains recorded as unmet. The new boundary
rank 116 proves that the combined rank is at most 311-116=195; the accepted
minor now attains that bound. This is a completed verification of an existing
candidate, not a retrospectively relabelled discovery or performance trial.

## Independent implementations and coverage

The unchanged original tuple verifier supplies rows 0 through 31. Its frozen
receipt actually contains 35 rows. The separately reviewed cached tuple
implementation supplies rows 32 through 194. All three overlapping rows 32,
33 and 34 agree as entire receipt dictionaries, including complete native
source and image polynomial digests. The cache factorization and controls
are documented in `CACHE_PROOF.md`, `CACHED_NATIVE_REVIEW.md` and
`arithmetic-controls.json`; the controls compare 39803 complete coefficients
with the unchanged original arithmetic. No packed producer canonicalizer,
highest projector or differential is used by this verifier.

The accepted disjoint coverage is:

| Receipt | First index | Last index, inclusive | Rows |
| --- | ---: | ---: | ---: |
| `reference-prefix.json` | 0 | 31 | 32 |
| `suffix-review.json` | 32 | 41 | 10 |
| `range-0.json` | 42 | 92 | 51 |
| `range-1.json` | 93 | 143 | 51 |
| `range-2.json` | 144 | 194 | 51 |

The prospective parallel plan, arithmetic and transport review were
published before launching the three range workers at commit
`02a595b564dfb9b63959c0424dfb0e3e18f0f6bd`. Every completed row was written
atomically. Resumed stages used the same code, inputs, plan and fixed row
range. The previous single-worker plan and interrupted receipts remain
unchanged historical records.

`aggregate_parallel.py` authenticates all inputs and receipts, checks the
complete disjoint coverage, and computes the selected determinant by modular
Gaussian elimination. Its receipt is `complete-rank195.json`, SHA256
`4bbc9d2e407bad1e9e4b2e1e6ccdaf3da030d124ad4967071f97fed1944f5123`.

The separate final checker
[`../independent/verify_augmented_assembly.py`](../independent/verify_augmented_assembly.py)
imports neither producer nor aggregation implementations. It reauthenticates
the receipts, all 195 recipes and overlapping rows, recomputes the determinant
by fraction-free modular elimination, and binds the accepted rank 116 boundary
review. Its completed receipt is
[`../independent/augmented-assembly-review.json`](../independent/augmented-assembly-review.json).

## Resource accounting

Each range stage had a 500 CPU-second stopping target checked between rows,
a 600 CPU-second process limit with 610-second hard termination, and a 3 GiB
address-space limit. At most three range workers ran concurrently. The
recorded process affinities were CPUs 5,6 and 7; completed workers released
their slots to other registered research tasks.

| Range | Stage | Rows added | CPU nanoseconds | Peak RSS, KiB |
| --- | ---: | ---: | ---: | ---: |
| 0 | 1 | 51 | 452866776239 | 473272 |
| 1 | 1 | 44 | 501612544157 | 471188 |
| 1 | 2 | 7 | 82110944526 | 436916 |
| 2 | 1 | 40 | 501585662394 | 458856 |
| 2 | 2 | 11 | 70596356634 | 414020 |

The 153 rows in these completed ranges used exactly 1608772283950 recorded
process CPU nanoseconds. The maximum individual recorded range RSS was
473272 KiB. The final aggregation used 374927863 CPU nanoseconds and 59312 KiB
peak RSS. The separate final determinant/assembly review used 890005934 CPU
nanoseconds; its receipt records its own peak RSS.

The original and first cached trial were deliberately interrupted after
retaining their completed rows. Their final process CPU totals are
unavailable. Their last observations and interruption records are preserved
separately; they are not substituted for exact final usage. Therefore this
packet makes no whole-job CPU total, wall-time speedup or performance-budget
claim. No new research score point is claimed.

## Reproduction

Use the existing pinned native Python environment, including python-flint 0.9.0,
NumPy and SciPy, with one BLAS thread. From the repository root:

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B \
  algorithms/sp4_incoming_completion_20261205/independent_fast/aggregate_parallel.py \
  --out /tmp/sp4-complete-rank195-replay.json

python -B \
  algorithms/sp4_incoming_completion_20261205/independent/verify_augmented_assembly.py \
  --assembled /tmp/sp4-complete-rank195-replay.json \
  --output /tmp/sp4-complete-rank195-independent-review.json
```

For a fresh complete arithmetic replay, use the unchanged original verifier
with a new output path, repeating the bounded command until 195 rows finish:

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B \
  algorithms/sp4_quantum_checkpoint_20261204/verify_lower_bound_normalized.py \
  --source algorithms/sp4_quantum_checkpoint_20261204/extended-rank.json \
  --out /tmp/sp4-fresh-independent195.json --soft-cpu 500
```

The archived native inputs can be restored with the existing
`sp4_quantum_checkpoint_20261204/materialize_inputs.py`; it checks every
archive member before use. A fresh cached range run should be performed in
a separate copy of the frozen directory, without the three completed
`range-N.json` files, using `verify_range.py --range-id N`. Preserve the
published completed receipts in the original checkout.
