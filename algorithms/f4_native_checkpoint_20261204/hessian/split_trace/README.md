# Exact contraction when odd jets lie in separate traces

This implementation replaces repeated propagation of a fixed odd colour by
the complete exterior outer product of two partial native gradients. It
works for any number of even spectator traces, provided the two odd second
jets lie in distinct trace factors. The connected two-odd case keeps the
preceding general evaluator. [Termwise proof](PROOF.md).

Every14-slot Taylor division, its sign, all52 colours and all312-by312
exterior coefficients are retained. The construction is an integer
polynomial identity and changes neither the native normalization nor the
cochain space. It requires no colour projector or presumed trace-spanning
theorem.

## Complete control result

The four fixed cases contain two odd trace products and one additional
nontrivial even spectator. Two cases compare with the preceding complete
matrix packet; two reconstruct all312 rows afresh using the separate
native-coordinate implementation. Every case also has64 direct original
scalar-coordinate checks, complete skew/diagonal checks and the original
generic source reconstruction.

```text
4 * 312 * 312 = 389376 complete entry comparisons;
4 * 64 = 256 original literal scalar comparisons.
```

All checks pass. One deliberate interruption and restart completed.
The total restarted process used68.492448787CPU seconds and46444544bytes
peak resident memory. The scientific SHA256 is
`026030cd3395cd7fb7decb3627bcd851ea1287eacd5ee3b78fb41b9a29c0614d`.
The four complete matrices, with778752uncompressed residue bytes, are in
`results/`. [Independent stdlib receipt audit](verification.json).

The two fresh complete-row comparison cases had these measured phases:

| Case | Taylor divisions | New contraction CPU seconds | Complete scalar-row reference CPU seconds |
|---|---:|---:|---:|
| Published pilot13, prime1009 | 54 | 0.1298464140000002 | 17.973484184 |
| Pilot9 with an even spectator, prime1013 | 648 | 0.6843453239999988 | 25.815465844000002 |

These are contraction-stage correctness measurements on fixed examples.
They exclude neither failed attempts nor work by implication: prior small
development controls are disclosed in [plan.json](plan.json), and the two
reused complete matrices are named. This is **not** a cold production
performance test, an unseen discovery, a complete invariant basis or a
score gate. **Zero points; L-C04 remains open.**

## Reproduce

Only Python and NumPy are required. From the repository root:

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B \
  algorithms/f4_native_checkpoint_20261204/hessian/split_trace/run.py \
  --output /tmp/f4-separated-odd-traces --max-cases 1
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B \
  algorithms/f4_native_checkpoint_20261204/hessian/split_trace/run.py \
  --output /tmp/f4-separated-odd-traces
python3 -B algorithms/f4_native_checkpoint_20261204/hessian/split_trace/verify.py \
  /tmp/f4-separated-odd-traces
```

Every completed case stores its full matrix and an atomic receipt. Source,
input, prior-matrix and resumed-output hashes are checked before use.
Completed receipts are immutable. One worker has a600CPU-second total
allowance and2GiB address-space limit. Timings and checkpoint bookkeeping
are excluded from the scientific checksum.
