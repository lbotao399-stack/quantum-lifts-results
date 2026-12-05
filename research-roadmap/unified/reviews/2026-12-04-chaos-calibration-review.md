# Independent scientific review of the registered L-G02 calibration

Date: 2026-12-04, Asia/Shanghai.

**Decision: accept L-G02, conditional only on its already accepted L-G01
prerequisite.** The unchanged reference-calibration test passes. This review
does not accept a physical target spectrum, a physical-chaos conclusion, or
any later G-series gate.

The review read the actual generator, interval-certificate implementation,
complete numerical proof, independent rational-statistics implementation,
integer residual audit, and the full result's coverage and error counts. It
did not infer scientific acceptance from a Boolean success field.

## 1. Unchanged scope and prospective registration

The source test in `source-tests.json` requires exactly specified structured
and random reference models and a protected physical benchmark. The frozen
experiment has 128 levels and 128 trials in each of its two reference models;
it contains no prospective physical target spectrum.

All seven registration files were independently compared byte-for-byte with
Git commit `d3ebe5f92d9f894bef66c04be552cb4787c9cba7` using `git show`.
Their current hashes also match the hashes in the completed result. The
threshold, all seeds, use of every level, two reference dimensions, trial
counts, numerical controls, and binomial acceptance rule are unchanged.

In particular, the one structured-reference false positive, at index 86, is
retained. Its statistic interval lies entirely above the fixed threshold
`23/50`. Neither a changed threshold nor a post-outcome seed replacement
is used to obtain acceptance.

## 2. Acceptance clause: resolve symmetries before combining levels

The two reference constructions are real, so ordinary complex conjugation is
an antiunitary symmetry squaring to `+1`. Each realized matrix is a single
declared sector, and no level sequence joins different matrices.

The first two matrices of each family receive a stronger check than genericity
by assertion. The first has 128 disjoint certified eigenvalue intervals.
Consequently every unitary commuting with it is diagonal in its exact
eigenbasis. The second matrix has a certified spanning tree of 127 nonzero
off-diagonal entries in that basis. Commutation equates the diagonal phases
along every edge, and connectivity makes the common unitary commutant scalar.
The same argument excludes both continuous and discrete fixed nontrivial
unitary sectors of the reference family. Every common antiunitary is a
unitary times real conjugation, so its class is fixed up to a scalar phase.

The eigenvector-error argument is sufficient: the column normalization error
is bounded by the orthogonality defect, the normalized residual is bounded by
twice the column residual, and the positive separation between all certified
intervals bounds the angle to the corresponding exact eigenvector. The saved
distance bound

```text
delta + 4 * column_residual / separation
```

therefore controls every column used in the coupling graph. Replacing both
exact unit eigenvectors changes a coupling by at most

```text
matrix_row_norm * distance_bound * (2 + delta).
```

The implementation adds the separate roundoff bound for both matrix products.
Every accepted edge has a strictly positive remaining margin. The integer
audit rechecked all 254 edges from exact dyadic matrix products.

The protected SU(3) one-scalar benchmark has its own real oscillator
conjugation and fixed physical charges. Its two levels are not used in a
spacing sample. These checks make no assertion about the symmetries of a
future one-sixteenth-BPS target.

**Clause passes in its stated reference-model scope.**

## 3. Acceptance clause: residuals, precision, null modes and exact basis changes

Every reference input is the actual symmetric dyadic matrix represented in
the result. The structured generator's four sign-Householder factors have
denominator 64. Their product has denominator dividing `2^24`; even the
absolute intermediate sums require fewer than 53 significant bits. Thus
that product is exactly represented in binary64. The subsequent level
conjugation and rounding to the input grid have a separate displacement
bound. Statistical decisions use the actual rounded input, not an
uncontrolled ideal matrix.

The residual proof was checked against `numeric_certificate.py`. For all
columns it bounds both `A V - V Lambda` and `V^T V - I`, including dot-product
roundoff and outward rounding of every bound. Positive row sums and column
norm sums include their own rounding factors. The exact centering checks
preserve both the matrix and returned spectrum. Symmetry gives the required
operator-norm bound from the maximum absolute row sum.

For the polar orthogonal factor of the returned matrix, its distance from
the returned matrix is at most `delta`. The resulting complete ordered
eigenvalue error is bounded by

```text
residual_norm_bound + (centred_matrix_row_norm_bound
                       + largest_absolute_centred_eigenvalue) * delta.
```

This is a simultaneous certificate for all 128 ordered eigenvalues; it is
not merely an individual approximate-eigenpair check. All 256 spectra have
disjoint intervals. The independent statistics code checks every interval
endpoint and propagates all 32256 consecutive-gap ratios over exact rational
numbers represented by the stored dyadics.

The first four matrices of each reference receive both a second LAPACK-driver
check and the exact nonorthogonal basis change with its physical metric.
That basis matrix has at most two unit entries per row or column, so each
changed matrix entry sums at most four original dyadic entries. These exact
sums, and the inverse reconstruction, fit inside the binary64 significand
for both registered input grids. The generalized eigenvectors are mapped
back to the original coordinates and receive the same complete residual
certificate. A coefficient-Euclidean eigenproblem is not substituted for
the physical pencil.

The exact null control has spectrum `0,2,2,3` and explicit kernel vector
`(1,-1,0,0)`. The code verifies the kernel and rejects it as a simple-spectrum
spacing sample. Altering an eigenvalue while retaining its old eigenvector
fails the registered residual-error acceptance criterion.

The complete protected physical mixing block was also checked over integers:

```text
det(product_metric - x * source_metric)
  = 309657600*x^2 - 47067955200*x + 1387266048000
  = 309657600*(x - 40)*(x - 112).
```

The source metric has positive first leading minor `46080` and determinant
`309657600`; its generalized eigenvalues are exactly `40,112`. Both states
are retained, and they yield zero spacing triples.

The independent integer audit was rerun successfully on every entry of the
eight prospectively selected numerical-control residual and orthogonality
matrices: `8 * 128 * 128 * 2 = 262144` entries. It imports the frozen input
generator and reconstructs eigenvectors with the original NumPy driver,
but its decisive residual, defect, coupling and determinant arithmetic uses
FLINT integer matrices instead of the floating certificate routine. This is
independent verification of those operations, not a second random generator
or a second construction of all 256 eigenvector matrices.

**Clause passes.**

## 4. Acceptance clause: prospective false-positive rate and power

The unchanged decision statistic uses all 126 gap ratios of each individual
128-level spectrum. Every reported mean interval has width less than
`1/1000000`. There are 128 complete trials of each reference, with one false
positive and zero missed random references. An entire matrix, not an
individual within-matrix spacing, is the Bernoulli trial.

The preregistered one-sided boundary error probability is `1/20`; each
test uses significance `1/40`. Direct integer recomputation gives

```text
40 * (19^128 + 128*19^127) < 20^128,
40 * 19^128 < 20^128,
40 * (19^128 + 128*19^127 + 8128*19^126) > 20^128.
```

Thus the observed counts satisfy the predeclared tests, while two errors
would not have passed. The two one-sided guarantees have simultaneous
coverage at least `19/20` by the union bound under the explicitly stated
independent uniform-seed model.

The finite SHA256-seed ensembles are not identified with continuous GOE or
Poisson laws. No theorem of independence for the expanded words is needed:
independent seeds define independent outputs of the fixed deterministic
generator. The use of OS entropy is the stated Monte Carlo sampling
assumption, not a proved physical randomness theorem.

**Clause passes.**

## 5. Fresh review commands and immutable objects

The following two checks were rerun during this independent review against
the complete original result, without replacing its execution receipt:

```sh
python -B algorithms/chaos_calibration_20261204/independent_statistics.py \
  algorithms/chaos_calibration_20261204/results/RESULTS.json --out REVIEW_STATISTICS.json
python -B algorithms/chaos_calibration_20261204/exact_residual_audit.py \
  algorithms/chaos_calibration_20261204/results/RESULTS.json --out REVIEW_EXACT.json
```

Both exited with status zero. The integer review used `0.652943832` process
CPU seconds and `77180` KiB peak RSS. The original registered execution
reports `4.124014085000001` total process CPU seconds and `54900` KiB peak
RSS, and its complete artifact size satisfies the registered limit. These
additional review checks do not add statistical trials.

| Reviewed object | SHA256 |
|---|---|
| `PLAN.json` | `de746d8824221a71d36a903db7fa42beaffd4eff02a84b890677435dd8d1d486` |
| `NUMERICAL_PROOF.md` | `6973ed413650e10189062bf3c4d21b2a8d778e5721083d316e74cfd338f564d2` |
| `numeric_certificate.py` | `d81fa829cc50a384d0a5485a4f4693741f1c2409169286fd17f7fbe77cd7863a` |
| `run.py` | `4b22403048aba4129f05a19a644962756ce5be0a19133927d027d8c2d1b3d0bc` |
| `independent_statistics.py` | `720625e23d969219ede72d1654b2d8f58214d8eaaba3feddba18cbcf5d4cb740` |
| `results/RESULTS.json` | `65ebaf5ec977853c5e1dace3cb2669bda2e11f562eb0a650857d5eb7347aef6d` |
| `exact_residual_audit.py` | `ed1fc4e3fb4766a07b7d2dce72cec6916e09f4bb2b04e01c55d225003e82d796` |

No unmet scientific clause was found for L-G02. Its one point is justified
once the evidence is linked in the active ledger. No physical target data,
exact target-state count, survivor probe matrix, or physical-chaos conclusion
has been supplied by this calibration, so later gates remain open.
