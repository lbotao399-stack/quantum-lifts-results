# Independent acceptance of the one-percent calibration

Date: December 11, 2026, Asia/Shanghai.

**L-G02 is supported by the new, prospectively registered experiment.**
The original false-positive limit `1/100`, power requirement `9/10`, matched
matrix dimension, numerical controls and protected physical benchmark are
unchanged. This review does not reinstate the December 4 experiment: that
experiment still fails the one-percent requirement.

## Inputs and independence

The nine production files were published before the validation run in
registration commit
[`6590bf3a610bfbfca99759e6752a3eda12ab6c4a`](https://github.com/lbotao399-stack/quantum-lifts-results/commit/6590bf3a610bfbfca99759e6752a3eda12ab6c4a).
The reviewer compares every registered local file byte for byte with that
commit and checks the recorded SHA256 hashes. All 2,048 registered seeds are
distinct, and each of the 1,024 seeds per reference occurs once, in order.
There is one complete validation sample, with no omitted failures or revised
operating point.

The production result SHA256 is
`eb6ef4443ff08789f06fd13041fe7a6deaa497894d7cba398d074aba9738753c`.
The exact reviewer source SHA256 is
`a59f696471a42fd10a48bedfddb41a4a4fd7fb94f7aa65a97157f774ebfb923e`.
The complete receipt is [review.json](review.json); the executable source is
[verify.py](verify.py).

The production implementation and this reviewer were written in separate
agent workstreams. The reviewer shares only the frozen seed-to-input
generator with production. It independently obtains a complete eigenvector
frame using SciPy's classical QR driver `ev`; production uses NumPy's
divide-and-conquer symmetric eigensolver. The saved production eigenvalues
and the independent eigenvectors are treated as exact dyadic numbers.
The reviewer imports neither the production spectral-certificate routine
nor its statistical routines. The roles are separate executions within one
GPT-assisted project, rather than external human peer review.

## Complete arithmetic checks

For every actual dyadic input, FLINT integer matrix products evaluate every
entry of both the full residual and the orthogonality defect. The reviewer
then evaluates the complete ordered-eigenvalue error bound from
[the numerical proof](../../../../algorithms/chaos_calibration_20261211/NUMERICAL_PROOF.md)
over exact rational numbers. Its independent-frame bound must fit inside
the already saved production radius; no radius or spectrum is changed.

| Independently checked object | Complete count |
|---|---:|
| Input matrix hashes and eigensystems | 2048 |
| Integer residual and orthogonality entries | 67108864 |
| Ordered eigenvalue intervals | 262144 |
| Rational adjacent-gap ratios | 258048 |
| Certified symmetry-tree edges | 254 |

Every one of the 128 ordered levels in each matrix is present. All intervals
are pairwise separated in order. The full interval mean of all 126 ratios
has width less than `1/1000000`; its position relative to the fixed threshold
`12/25` is checked exactly. No within-matrix ratios are counted as independent
statistical trials.

For each reference, the registered first two inputs give a connected graph
of 127 rigorously nonzero couplings on all 128 eigenvalue labels. The
reviewer independently recomputes these entries by integer multiplication
and bounds the eigenvector replacement errors rationally. The first
matrix's simple complete spectrum and this graph prove a scalar common
unitary commutant; real conjugation gives antiunitary square `+1`.
This verifies the fixed reference families' symmetry classification.

## Statistical decision

The full sample contains `0/1024` false positives and `38/1024` misses.
The independent integer comparisons are

\[
40\,99^{1024}\le 100^{1024},
\qquad
40\sum_{j=0}^{38}\binom{1024}{j}9^{1024-j}\le10^{1024}.
\]

The reviewer recomputes the exact acceptance boundaries, four false
positives and 83 misses, from all positive binomial-tail summands. Each
one-sided test has significance `1/40`; simultaneous coverage is at least
`19/20`. The inference uses the explicitly registered independent uniform
256-bit seed model. It does not assert independence of SHA256-expanded
words, and it is not a statistical inference about a physical target.

## Protected and numerical controls

The complete protected two-state benchmark retains its physical metric.
The reviewer recomputes the generalized characteristic polynomial as

\[
309657600x^2-47067955200x+1387266048000
=309657600(x-40)(x-112).
\]

The leading metric has positive first principal minor `46080` and
determinant `309657600`. The independent exact control check also reproduces
both diagonalized metrics, the explicit rank-three null control with
eigenvalues `0,2,2,3`, all eight registered alternate-solver/basis-change
controls, and corruption rejection. See
[protected-controls-check.json](../../../../algorithms/chaos_calibration_20261211/protected-controls-check.json).
The two-state physical benchmark supplies zero spacing triples and is not
part of either statistical denominator.

## Retained verification attempt

The first independent full-review attempt used SciPy's `evr` driver. Its
conservative full-frame error bound exceeded a saved production radius,
so that review stopped without acceptance. Both its exact source and error
log are retained in [attempts](attempts). This was an inconclusive numerical
certificate, not a failed reference sample or an altered statistical result.

The classical QR driver was then used to construct another independent
frame. The unchanged full acceptance inequalities passed for all 2,048
saved inputs. The successful review source, complete record and resource
receipt are published together. The experimental generator, all nine
registered files, seeds, spectra, intervals, threshold, sample size and
statistical criteria remained unchanged throughout both reviews.

## Reproduction and resources

First restore the archived production output, from the repository root:

```sh
tar -xJf algorithms/chaos_calibration_20261211/results-complete.tar.xz \
  -C algorithms/chaos_calibration_20261211
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
python -B research-roadmap/unified/reviews/2026-12-11-chaos-calibration/verify.py \
  --calibration algorithms/chaos_calibration_20261211 \
  --results algorithms/chaos_calibration_20261211/results/RESULTS.json \
  --out NEW_REVIEW.json
```

The completed reviewer returned exit code zero. It recorded
`356855057143` CPU nanoseconds, `447868869004` elapsed nanoseconds and
`162020` KiB resident-memory high-water observation, before final receipt
serialization. These are review resources; the separate production
resource measurements and enforced limits are described in
[RESULTS.md](../../../../algorithms/chaos_calibration_20261211/RESULTS.md).

All three unchanged L-G02 acceptance clauses are met. L-G03 and the
physical chaos gates remain open: the present evidence is a calibrated
reference pipeline and its physical normalization control.
