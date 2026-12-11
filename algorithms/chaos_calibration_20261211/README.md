# Prospective one-percent matched-reference calibration

Principal gate: **L-G02**. Date: December 11, 2026, Asia/Shanghai.

This is a fresh fixed-sample validation of the permitted physical-product
diagnostic's numerical and statistical pipeline. **No new reference matrix or
spectrum may be generated until this entire registration has an immutable
public commit.** The runner authenticates every registered file against that
commit before generating its first matrix. The old December 4 experiment and
its failed one-percent inference remain unchanged.

## Development and validation are distinct

The old experiment used threshold `23/50` and had one false positive in 128
structured trials. It certified its own five-percent error test but did not
satisfy the frozen one-percent requirement, as the December 9 independent
audit proved. Even zero errors in 128 trials cannot pass the required exact
one-sided test at significance `1/40`.

That historical record is development data only. This new experiment freezes
threshold **12/25**, 128 levels per matrix, and **1024 independent trials of each
reference**, before inspecting any new matrix. A stricter threshold assigns
more margin to rejecting structured false positives than to accepting random
controls, reflecting the required asymmetric error limits. The operating point
is a hypothesis to test, not an assumed probability bound. No historical trial
enters the new validation denominator. `SEEDS.json` contains all 2048 fresh
OS-entropy 256-bit seeds; no seed is selected or removed by its output.

The immutable scope requires false-positive probability at most `1/100` and
power at least `9/10`. No scientific acceptance condition, observable, source
test, scope or score weight is changed. The new threshold is an experimental
parameter, not a rubric amendment.

## Exactly specified matched controls

The two 128-dimensional finite reference ensembles are inherited byte-for-byte
at the generator level from `chaos_calibration_20261204/run.py`:

- The random reference is a real symmetric dyadic matrix. Its upper triangle
  comes from signed 21-bit words divided by `2^20`; reflection and the fixed
  scalar shift 129 give the actual positive matrix.
- The structured reference starts with 128 distinct 40-bit dyadic levels in
  `[1,2)`. Four exactly represented sign-Householder factors conjugate them.
  Rounding to the fixed `2^-40` grid, followed by symmetric reflection, defines
  the actual input. Its displacement from the ideal levels is certified.

Every trial is the image of one uniform 256-bit seed under the frozen SHA256
stream and deterministic generator. Independent ideal-uniform seed draws imply
independent identically distributed matrices in that finite seed ensemble.
OS-entropy sampling is used under this explicit Monte Carlo model. No theorem
of independence of SHA256-expanded words, equality to a continuous Gaussian or
Poisson ensemble, or transfer to a physical target is asserted.

Each matrix is one declared symmetry sector. Spectra of different matrices are
never combined into a level sequence. For each ensemble, the prospectively
selected first two matrices must certify a scalar common unitary commutant:
the first has a complete simple spectrum, and the second has a certified
connected coupling graph in its true eigenbasis. Together with real
conjugation, this fixes the reference antiunitary class to square `+1`.
The numerical proof controls every retained graph edge. This statement is
about the reference ensemble, not the eventual physical target.

## Frozen statistic and exact acceptance

For each complete ordered spectrum, all 126 adjacent-gap ratios are included
in one mean. There is no unfolding, trimming, selected bulk window, omitted
eigenvalue, post-outcome threshold change, or optional stopping. The diagnostic
follows the adjacent-gap-ratio construction of
[Atas, Bogomolny, Giraud and Roux](https://arxiv.org/abs/1212.5611).

An outward-certified interval wholly above `12/25` is labelled random; one
wholly below it is labelled structured. An interval crossing the threshold is
an error for its reference. Numerical failure fails the entire experiment;
every completed trial and the failing context are preserved.

At one-sided significance `1/40` for each ensemble, the unchanged probability
limits give these exact integer conditions:

\[
40\sum_{j=0}^{k}\binom{1024}{j}99^{1024-j}\le100^{1024}
\quad\text{for false positives},
\]

\[
40\sum_{j=0}^{k}\binom{1024}{j}9^{1024-j}\le10^{1024}
\quad\text{for misses}.
\]

The first condition holds exactly for error counts at most **4**; the second
holds exactly for error counts at most **83**. Both must pass. The runner and
independent checker verify both integer boundary inequalities, not a rounded
table. The simultaneous confidence coverage is at least `19/20` under the
declared sampling model. All 1024 matrices of each reference remain in their
respective denominators. The 126 ratios within a matrix are not treated as
independent trials.

## Numerical and physical controls

All 2048 matrices receive complete residual and orthogonality certificates.
The polar-decomposition and ordered-eigenvalue perturbation proof encloses all
128 exact eigenvalues of each actual dyadic input. Intervals must be ordered
and disjoint. Exact rational replay checks all 262144 eigenvalue intervals and
all 258048 adjacent-gap ratios.

The first four matrices of each reference also receive a second eigensolver
and an exact nonorthogonal basis change retaining every coordinate. A false
eigenvalue with its unchanged vector must be rejected. The exact four-state
null control has eigenvalues `0,2,2,3`, retains its explicit null vector, and
must be rejected as a nondegenerate spacing sample.

`exact_residual_audit.py` independently reconstructs all 262144 residual and
orthogonality entries in those eight prospectively chosen numerical controls
over the integers. It separately checks all 254 certified connected-graph
edges. Its independent claim concerns residual, orthogonality, coupling and
determinant arithmetic; it reuses the registered input generator and NumPy
eigensystem constructor.

The protected benchmark is the entire two-state SU(3) degree-six one-scalar
block, with fixed inherited radial and product forms

\[
\begin{pmatrix}46080&1920\\1920&6800\end{pmatrix},
\qquad
\begin{pmatrix}5160960&215040\\215040&277760\end{pmatrix}.
\]

Its generalized characteristic polynomial is exactly

\[
309657600(x-40)(x-112).
\]

The physical metric, complete mixing, real oscillator conjugation and
normalization are retained. This inherited control supplies zero spacing
triples. It is not a new SU(2) scan or a claimed one-sixteenth-BPS dataset.

## Frozen execution

```sh
python -B algorithms/chaos_calibration_20261211/run.py \
  --registration-sha PUBLIC_REGISTRATION_COMMIT --out NEW_EMPTY_DIRECTORY
python -B algorithms/chaos_calibration_20261211/independent_statistics.py \
  NEW_EMPTY_DIRECTORY/RESULTS.json --out NEW_STATISTICS.json
python -B algorithms/chaos_calibration_20261211/exact_residual_audit.py \
  NEW_EMPTY_DIRECTORY/RESULTS.json --out NEW_INTEGER_AUDIT.json
```

The production run is restricted to one CPU worker, 600 CPU seconds, two GiB
of address space and 256 MiB of artifacts. It includes the independent exact
statistics replay in its measured processor budget. The separate integer
audit is scientific review, not an extra statistical trial. Every spectrum,
input hash, error bound, classification, failed outcome and resource receipt
is preserved. Eigenvectors can be regenerated exactly from the frozen input
and recorded numerical environment. A process failure cannot leave a success
marker. No later physical-spectrum or physical-chaos gate follows from this
calibration alone.
