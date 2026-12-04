# Registered calibration: complete result and independent review

Date: 2026-12-04, Asia/Shanghai.

**L-G02 passes its unchanged matched-control test.** This is reference-pipeline
calibration, not a physical one-sixteenth-BPS spectrum or a chaos discovery.

The registration is public commit
`d3ebe5f92d9f894bef66c04be552cb4787c9cba7`. The registered plan, seed book,
implementation, numerical proof and README have not been changed. All 256
matrices and every level were retained. The original complete execution was
recovered byte-for-byte from the preceding workspace and authenticated against
its saved `RESULTS_MANIFEST.json`; the current independent replay uses a new
output directory and does not replace that execution.

## Unchanged test and exact outcome

| Quantity | Result |
|---|---:|
| Matrix dimension in each reference | 128 |
| Independent trials per reference | 128 |
| Complete spectra | 256 |
| Certified eigenvalue intervals | 32768 |
| Checked adjacent-gap ratios | 32256 |
| Frozen threshold | 23/50 |
| False positives among the structured references | 1/128 |
| Misses among the random references | 0/128 |
| Maximum allowed count of each error | 1 |

The single false positive is structured-reference index 86. It is preserved in
both complete datasets, with the certified mean interval
`[0.4611111254786372, 0.4611111671577381]`. No test parameter or seed was changed
to remove it. The exact binomial comparisons in `results/RESULTS.json` are

```text
40 * (19^128 + 128*19^127) <= 20^128,
40 * 19^128 <= 20^128.
```

These are the preregistered one-sided tests at alpha `1/40` for each reference,
giving simultaneous coverage at least `19/20` under the stated independent
uniform-seed sampling model. They do not assert that either finite seed ensemble
is exactly a continuous GOE or Poisson ensemble, or that a physical target has
either law.

## Scientific acceptance review

The three unchanged L-G02 acceptance conditions are met as follows.

1. **Symmetries.** Each reference matrix is one specified sector; no different
   matrices were combined into a level sequence. For each reference, the first
   spectrum is certified simple and the second matrix has a certified connected
   coupling graph in its true eigenbasis. Its 127 edges connect all 128 vertices
   and prove that the common unitary commutant is scalar. Real conjugation fixes
   the common antiunitary class, with square `+1`. This resolves the reference
   families only. The protected one-scalar SU(3) benchmark has its own real
   oscillator conjugation and fixed charges; it does not supply a classification
   for the eventual physical one-sixteenth-BPS target.

2. **Numerical and physical controls.** All 256 complete eigensystems have
   residual and orthogonality bounds. The polar-decomposition/Weyl proof encloses
   all ordered exact eigenvalues of the actual dyadic inputs; disjoint intervals
   certify their order. The prospectively fixed first four matrices of each
   reference additionally pass the second LAPACK driver and complete exact
   nonorthogonal basis-change tests. The exact null control retains its null
   vector and repeated eigenvalue, and is rejected as a simple-spectrum spacing
   sample. An intentionally incorrect eigenvalue is detected. The full physical
   two-state mixing pencil has, with no coefficient-Euclidean substitution,

   ```text
   det(product_metric - x * source_metric)
     = 309657600*x^2 - 47067955200*x + 1387266048000
     = 309657600*(x - 40)*(x - 112).
   ```

   The source metric is positive definite (`46080 > 0`, determinant `309657600 >
   0`). Thus its exact generalized eigenvalues are `40,112`. It provides no
   spacing triple and is used only for normalization and mixing calibration.

3. **Prospective statistical power.** The exact two binomial tests above pass
   with all 128 trials retained in each denominator. Independent rational
   interval propagation checks all 32768 intervals and 32256 ratios. A spacing
   inside a matrix is not incorrectly treated as an independent Bernoulli trial.

## Independent decisive calculation

`exact_residual_audit.py` independently reconstructs every residual and
orthogonality entry of all eight prospectively selected numerical-control
matrices using FLINT integer matrix arithmetic. It does not call the floating
certificate routine. It treats every saved/reconstructed binary64 number as its
exact dyadic value and verifies containment in the published bounds.

This checks **262144 exact entries**, and separately checks all **254 connected
graph edges** by exact integer coupling products and the saved true-eigenvector
perturbation bounds. The same audit verifies the complete physical determinant
above. Its source of input matrices is the frozen generator; its eigensystem
reconstruction uses the same NumPy driver. Independence is claimed for the
decisive residual, orthogonality, coupling and determinant arithmetic, not for
the random-input generator or eigenvector constructor. The polar/Weyl proof and
its rounded positive-sum bounds were reviewed directly against the code.

The new full process replay reproduces every scientific value, input hash,
statistical decision and control exactly. `REPLAY_MANIFEST.json` records the
component-by-component comparisons; time and process-resource fields differ.

| Execution | Process CPU seconds | Peak RSS, KiB |
|---|---:|---:|
| Original frozen calibration, including rational replay | 4.124014085000001 | 54900 |
| Fresh complete calibration, including rational replay | 3.656051487 | 54912 |
| Additional independent integer audit | 0.729312012 | 77296 |

The original and fresh calibration each satisfy the registered one-worker,
120-CPU-second and 20-MiB output limits. The last row is an additional scientific
review and is not an extra statistical trial.

## Reproduction

Use a new empty output directory; the runner refuses an existing nonempty one.
The immutable registration files must retain their registered bytes.

```sh
python -B algorithms/chaos_calibration_20261204/run.py \
  --registration-sha d3ebe5f92d9f894bef66c04be552cb4787c9cba7 \
  --out NEW_CALIBRATION
python -B algorithms/chaos_calibration_20261204/independent_statistics.py \
  NEW_CALIBRATION/RESULTS.json --out NEW_STATISTICS.json
python -B algorithms/chaos_calibration_20261204/exact_residual_audit.py \
  NEW_CALIBRATION/RESULTS.json --out NEW_EXACT_AUDIT.json
```

The complete original data and checkpoints are packaged in
`results-complete.tar.gz`; the fresh process replay is packaged in
`replay-complete.tar.gz`. Extract both archives in this directory to restore
`results/` and `replay/` byte-for-byte. `ARCHIVES.json` records every original
file hash and both archive hashes. No spectrum or failed classification is omitted. `RESULTS_MANIFEST.json`,
`REPLAY_MANIFEST.json` and `exact-residual-audit.json` pin their hashes and checks.
No L-G03, L-G04, physical-chaos, rank-dependence or black-hole claim is made.
