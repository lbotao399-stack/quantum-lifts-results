# Exact integer trace arithmetic: verified Sp3 integration and resource result

This experimental native backend evaluates complete matrix/exterior words
over the integers, contracts the final matrix directly into a trace, and
can reuse the same integer values across CRT primes. It changes no native
letter, Taylor coefficient, graded sign, coordinate order or normalization.

The complete fresh Sp3 discovery and decisive verification passed. **All
eight mathematical output files are byte-for-byte identical** between the
unchanged modular backend, this integer backend, and the archived complete
Sp3 certificate. The constructor supplies no candidate, relation, rank,
kernel, frame or dual. The result remains the known fortuitous dimension one.

The actual one-pair resource result does **not** pass a performance gate:

| Complete known-sector run | Total CPU, ns | Parent peak RSS, KiB |
|---|---:|---:|
| Unchanged modular backend | 325610736705 | 1319952 |
| Integer backend with 128 MiB accounted cache | 304106574780 | 1540072 |

CPU includes native compilation, construction, certificate production and
decisive verification. The parent peaks are not simultaneous process-tree
memory measurements. Other independent research processes were active on
the shared machine. These are one-pair observations, not paired medians or
a tenfold claim. Memory increased; no algorithm gate or new research point
is awarded. The original backend remains unchanged.

The complete observations and hashes are in
[certificates/COMPARISON.json](certificates/COMPARISON.json), with both raw
execution logs, constructor receipts and verification receipts. The identical
mathematical files are already present in the authenticated historical packet,
so this release does not duplicate that archive.

## Exact arithmetic and cache identity

For a word of length `L`, with `d` odd letters, matrix size `n`, and signed
integer entries bounded by `B`, the sufficient bound is

```text
d! * (n * max(B,1))^L < 2^63.
```

The derivation bounds every multiplication and partial accumulation, not only
the final value. The guard is checked with Python integers and independently
with checked native integer arithmetic. Unsafe inputs are rejected. Matrix
letters must have exterior degree zero or one. General polynomial letters
are outside this implementation.

`trace(prefix * last_letter)` is evaluated as the full diagonal contraction;
the unused terminal matrix product is never materialized. Every exterior
subset and its native Koszul sign remain included. Signed integer values
are reduced modulo the requested prime before the existing sparse
coefficient-combination step, whose separate overflow guard remains active.

Cache equality compares the **entire serialized input**, including signed
matrix tensors, shapes, ordered alphabet, parities and word. A digest or a
random seed is not treated as mathematical equality. The integer and
modular representations of every frame must agree. Cached arrays cannot be
modified through returned values. Complete frame payloads and word payloads
are included in the explicit cache accounting; Python process RSS is measured
separately and is not asserted to equal this accounting budget.

The cache was cleared before decisive verification. The verifier regenerated
every native coordinate independently of constructor cached values, retained
its separate literal differential and canonicalizer, and checked all complete
minor entries, bounded-CRT identities and detector pairings.

## Independent arithmetic checks

[Independent bound review](INTEGER_BOUND_REVIEW.md) and
[implementation review](INDEPENDENT_REVIEW.md) accompany an independent
Python arbitrary-precision matrix/exterior oracle. It passed **1224 exact
coordinate comparisons** and **12 invalid-input rejection controls**.
The controls include degree zero, mixed odd/even traces, multitraces,
exterior ordering, repeated odd letters, different primes, mutable returned
arrays, changed integer entries with the same seed, inconsistent frame
representations and the signed-integer minimum-value hazard.

The full Sp4 integer-versus-modular frame replay in the registration is not
claimed by this checkpoint. The complete integrated validation here is Sp3;
the separate generic bound proof is stated explicitly.

## Reproduction

Use the repository's existing Python/NumPy/SciPy/python-flint runtime and a
C++17 compiler, from the repository root. Each work directory must be empty.

```sh
python algorithms/discovery_trace_20261205/independent_review.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python \
  algorithms/discovery_trace_20261205/run_complete.py \
  --mode reference --workdir /tmp/sp3-trace-reference
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python \
  algorithms/discovery_trace_20261205/run_complete.py \
  --mode integer --cache-mib 128 --workdir /tmp/sp3-trace-integer
```

Compare `mathematical_output_sha256` in both `algorithm_receipt.json` files.
The backend can be used without caching by setting `--cache-mib 0`; no
unmeasured speed or memory claim is made for that setting.
