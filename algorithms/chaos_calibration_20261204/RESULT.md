# Complete registered calibration result

The frozen trial at
[`d3ebe5f92d9f894bef66c04be552cb4787c9cba7`](https://github.com/lbotao399-stack/quantum-lifts-results/commit/d3ebe5f92d9f894bef66c04be552cb4787c9cba7)
completed successfully, with **one false positive among 128 structured
references and zero misses among 128 random references**. No seed,
statistic, threshold, numerical certificate or acceptance rule changed
after any matrix or spectrum was generated.

The [independent scientific review](INDEPENDENT_REVIEW.md) accepts the
unchanged L-G02 gate after regenerating every input and spectrum, recomputing
all complete residuals and defects in extended precision with rational
error bounds, and replaying all statistics exactly.

The preceding registration `046ff0d6b69f1c622bd273fbada631c8f64185ec` was
never executed. Independent prereview requested an append-only flushed
checkpoint before execution. The replacement commit added that preservation
fix while retaining all scientific parameters. Every completed raw spectrum
and the last attempted unit are retained.

## Exact registered decisions

| Reference | Complete matrices | Dimension of each | Wrong labels | Correct labels |
|---|---:|---:|---:|---:|
| Finite dyadic Poisson-type seed ensemble | 128 | 128 | 1 | 127 |
| Finite dyadic real symmetric seed ensemble | 128 | 128 | 0 | 128 |

The two exact integer inequalities are

\[
40\left(19^{128}+128\,19^{127}\right)\le20^{128},
\qquad
40\,19^{128}\le20^{128}.
\]

They pass the frozen one-sided alpha `1/40` tests for false-positive
probability at most `1/20` and power at least `19/20`, with joint confidence
coverage at least `19/20` **in the declared independent uniform-seed model**.
This inference does not treat adjacent ratios within a matrix as independent
samples. It does not identify the finite seeded references with continuous
GOE/Poisson or assert that a physical target has either distribution.

The one false positive is retained explicitly: Poisson reference index 86.
Its certified mean-ratio interval is wholly above the threshold `23/50`.
It was not removed or used to retune the threshold.

## Complete numerical and physical checks

- All **32,768** eigenvalues have full residual/orthogonality certificates.
  The largest certified eigenvalue error is less than `9/10^10`.
- All **32,256** adjacent-gap ratios and both binomial tests were independently
  replayed in exact rational arithmetic. Every mean interval has width less
  than `7/10^8`, satisfying the registered `1/1000000` tolerance.
- Both reference families have a 127-edge certified spanning tree of
  nonzero couplings. Together with the simple first spectrum, it proves
  that the common unitary commutant is scalar and fixes the real
  antiunitary class to square +1.
- The eight registered complete nonorthogonal basis changes and alternate
  eigensolver comparisons passed. The deliberately changed eigenvalue was
  rejected by its numerical certificate.
- The exact `0,2,2,3` control retained its null vector and was rejected as a
  simple-spectrum spacing sample.
- The complete two-state protected SU(3) benchmark reproduced its physical
  metric and exact eigenvalues **40 and 112**. It supplies **zero spacing
  triples** and is not presented as a statistical chaos sample.

The recorded process-tree CPU time is below 5 seconds and maximum resident
memory is 54,900 KiB. The original run output is 7,370,746 bytes, including
the append-only completed records. It respects the frozen one-worker,
120-CPU-second and 20-MiB limits. Authentication of lazy Git source blobs
is included in the recorded wall-time provenance.

## Evidence and limits

The public packet stores these raw outputs as deterministic gzip files.
`RESULTS_MANIFEST.json` fixes both the compressed bytes and every original
uncompressed byte count and SHA256. The eight files use **2,062,215 bytes**
and restore exactly **7,378,975 bytes**, including both independent numerical
review receipts. The original run output and registered code remain unchanged.

After restoration, `RESULTS.json` contains every raw spectrum, seed-derived
matrix hash, certified interval, symmetry graph, decision and environment/
resource receipt. `records.jsonl` preserves each completed record in flushed
append-only form. `current_attempt.json`, `progress.json`, `independent.json`
and the three independent review receipts preserve the execution history.

```bash
python -B algorithms/chaos_calibration_20261204/restore_outputs.py \
  --out /tmp/calibration-restored
python -B algorithms/chaos_calibration_20261204/independent_statistics.py \
  /tmp/calibration-restored/RESULTS.json --out /tmp/statistics-review.json
python -B algorithms/chaos_calibration_20261204/independent_numeric_review.py \
  /tmp/calibration-restored/RESULTS.json --out /tmp/numerical-review.json
```

The portable independently implemented numerical verifier is included with
its source hash. Its final durable-source replay rechecks all 256 complete
eigensystems and all 254 symmetry edges in 6.945943758 recorded CPU seconds.

The current contribution supplies the independently accepted registered
L-G02 calibration result. It computes no
one-sixteenth-BPS target spectrum and earns no L-G03 or later chaos result.
The physical target's complete exact states, metric, probe entries, actual
symmetry class and perturbative/nonperturbative accuracy remain necessary
before any physical chaos conclusion.
