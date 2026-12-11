# One-percent reference calibration: complete held-out result

Date: December 11, 2026, Asia/Shanghai.

**The frozen validation passes the original one-percent false-positive and
ninety-percent power requirements.** All reference trials, numerical controls
and exact rational statistic checks completed. This result calibrates the
reference pipeline; no physical one-sixteenth-BPS spectrum was computed.

Public preregistration:
[`6590bf3a610bfbfca99759e6752a3eda12ab6c4a`](https://github.com/lbotao399-stack/quantum-lifts-results/commit/6590bf3a610bfbfca99759e6752a3eda12ab6c4a).
All nine registered files retained their original bytes. The single validation
run began only after that public registration was available locally. There was
no pilot run, omitted seed, revised threshold or stopping-rule change.

## Exact outcome

| Quantity | Result |
|---|---:|
| Complete levels in each reference matrix | 128 |
| Independent validation trials per reference | 1024 |
| Total complete spectra | 2048 |
| Certified eigenvalue intervals | 262144 |
| Exact rational adjacent-gap-ratio checks | 258048 |
| Frozen statistic threshold | 12/25 |
| Structured false positives | 0/1024 |
| Missed random references | 38/1024 |
| Accepted random references | 986/1024 |
| Largest permitted false-positive count | 4 |
| Largest permitted miss count | 83 |

`SUMMARY.json` lists all 38 missed-reference indices, both exact binomial tail
numerators and denominators, the complete controls and every registered file
hash. The archive contains every raw spectrum and interval, including all
misses. The independent rational checker used every matrix and every ratio.

For false positives the complete exact comparison is

\[
40\,99^{1024}\le100^{1024}.
\]

For missed random references it is

\[
40\sum_{j=0}^{38}\binom{1024}{j}9^{1024-j}\le10^{1024}.
\]

These are one-sided binomial tests at significance `1/40` each for null error
probabilities `1/100` and `1/10`. Both pass in integer arithmetic. Their
simultaneous confidence coverage is at least

\[
1-\frac1{40}-\frac1{40}=\frac{19}{20}.
\]

The ensemble probability is not identified with the empirical error fraction.
The inference uses the explicit independent-uniform-256-bit-seed model and the
frozen deterministic finite seed ensembles. It does not prove that expanded
SHA256 words are independent or that physical spectra obey either reference
law. Within-matrix spacings are not used as independent Bernoulli trials.

## Relation to the previous failed award

The December 4 experiment, its `23/50` threshold, all 256 old spectra and its
one-percent failure remain unchanged. That dataset was used only as historical
development evidence. The new `12/25` operating point and 1024-trial validation
sample were frozen before any new reference matrix was generated. None of the
old trials enters either new denominator.

The gate's original false-positive limit `1/100`, minimum power `9/10`, complete
symmetry requirements and numerical/physical controls are unchanged. This is a
new successful experiment under those requirements, not a reclassification of
the old five-percent experiment.

## Complete numerical, symmetry and physical controls

Every returned eigensystem received a complete residual and orthogonality
certificate. The proved ordered-eigenvalue bounds enclose all 128 eigenvalues
of each actual dyadic input. All intervals are disjoint, all ordered levels
are retained, and every mean-ratio interval has width less than `1/1000000`.
The independent rational replay verifies all 262144 intervals and all 258048
ratios without importing the floating certificate kernel.

The first four matrices of each reference passed the independently selected
eigensolver driver and the complete exact nonorthogonal basis-change control.
The corrupted eigenvalue was rejected. The explicit four-state null control
retained rank three and eigenvalues `0,2,2,3`, and was rejected as a
nondegenerate spacing sample.

For each reference, the first two matrices supplied a certified connected
coupling graph with 127 edges on all 128 eigenvalue labels. Together with the
simple first spectrum, this proves the shared unitary commutant is scalar.
Real conjugation supplies the corresponding antiunitary class with square
`+1`. No distinct symmetry blocks or separate matrices were pooled. These
reference symmetry conclusions do not determine the eventual physical
one-sixteenth-BPS target's symmetry class.

The inherited complete SU(3) degree-six one-scalar benchmark retains both
states and their physical radial metric. Its generalized determinant is

\[
\begin{aligned}
&\det\!\begin{pmatrix}
5160960-46080x&215040-1920x\\
215040-1920x&277760-6800x
\end{pmatrix}\\
&=309657600x^2-47067955200x+1387266048000\\
&=309657600(x-40)(x-112).
\end{aligned}
\]

The leading physical metric has first principal minor `46080` and determinant
`309657600`, both positive. Its exact generalized eigenvalues are therefore
`40,112`. This complete mixing/normalization control supplies zero spacing
triples and is excluded from the statistical validation sample.

## Decisive independent review

The separately authored full integer reviewer at
`research-roadmap/unified/reviews/2026-12-11-chaos-calibration/verify.py`
has passed on all 2048 matrices. Its
[complete receipt](../../research-roadmap/unified/reviews/2026-12-11-chaos-calibration/review.json)
checks **67108864** exact residual and orthogonality entries, all 262144
eigenvalue intervals, all 258048 gap ratios, both binomial tests and all 254
symmetry-tree edges. It reproduces zero false positives and 38 misses.

The review shares the frozen input generator but uses a separate classic-QR
eigensolver (`scipy.linalg.eigh` with driver `ev`); production uses NumPy's
divide-and-conquer eigensolver. Its integer and rational certificate arithmetic
does not import the production numerical or statistical certificate kernel.
The initial alternate-`evr` verification attempt and its script remain in the
review's `attempts/` directory. That method's conservative enclosure was too
wide to verify containment in a saved interval; this was not a disproof of the
production interval. The change of verification driver changed no input,
trial, statistic, threshold or acceptance condition.

The additional [protected/null control check](protected-controls-check.json)
uses an exact rational complete basis change and explicit null eigenvectors,
without a floating eigensolver. It verifies the retained control coefficients
and the presence of all eight prescribed alternate-driver/basis controls.

## Resources and reproducibility

The saved production receipt records `42.024762745000004` CPU seconds,
`95.208371573` wall seconds, and resident-memory high-water observation
`100688` KiB. The timing observation precedes final result serialization; the
memory observation precedes the independent rational replay. They are not
measurements of the final process peak or complete serialization cost. The
process was pinned to one CPU worker and enforced its frozen 600-CPU-second
and two-GiB address-space limits throughout. The complete exact rational
statistics replay is included in the saved processor receipt. Independent
scientific review is a separate verification operation, with no additional
statistical sample.

`ARCHIVES.json` records the hash and byte size of `results-complete.tar.xz` and
every original member. Packaging preserves all original bytes and verifies
every member after decompression. To restore the complete record from this
directory:

```sh
tar -xJf results-complete.tar.xz
```

To reproduce the frozen validation, use a different empty output directory:

```sh
python -B algorithms/chaos_calibration_20261211/run.py \
  --registration-sha 6590bf3a610bfbfca99759e6752a3eda12ab6c4a \
  --out NEW_EMPTY_DIRECTORY
python -B algorithms/chaos_calibration_20261211/independent_statistics.py \
  NEW_EMPTY_DIRECTORY/RESULTS.json --out NEW_STATISTICS.json
python -B algorithms/chaos_calibration_20261211/exact_residual_audit.py \
  NEW_EMPTY_DIRECTORY/RESULTS.json --out NEW_EIGHT_CONTROL_INTEGER_AUDIT.json
python -B algorithms/chaos_calibration_20261211/verify_protected_controls.py \
  --results NEW_EMPTY_DIRECTORY/RESULTS.json --out NEW_PROTECTED_CONTROLS.json
```

The integer-audit command checks the eight prospectively specified numerical controls;
the separate full reviewer extends the independent integer audit to all 2048
matrices. None of these reference-pipeline results supplies L-G03 or a physical
chaos claim.
