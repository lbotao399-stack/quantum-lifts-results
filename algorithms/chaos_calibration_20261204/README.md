# Prospective matched controls for the physical product diagnostic

This is the preregistered L-G02 calibration experiment. **Do not run it before
the plan, seed book, proof and implementation have an immutable public commit.**
The command requires that commit and authenticates every registration file
against it before generating a matrix. No target one-sixteenth-BPS spectrum
is an input or an output.

The prerequisite is the independently accepted physical construction in
[physical_diagnostic_20261204](../physical_diagnostic_20261204/README.md).
The current experiment calibrates a local-spacing statistic on exactly
specified reference matrices, alongside a protected physical normalization
and mixing benchmark. A later target calculation remains a separate gate.

## Frozen comparison

Both references have **128 levels**, and each has **128 independent trial
seeds**. The seed book was drawn from OS entropy before generating a matrix
or inspecting any spectrum. `PLAN.json` and `run.py` specify the finite
seed-to-matrix maps completely. All parameters and all seeds are immutable
for this trial. An unsuccessful result remains recorded; changing a
parameter would require a new registered experiment.

The random reference is a positive real symmetric dyadic matrix whose upper
triangle comes from signed 21-bit words, reflected across the diagonal, with
a fixed scalar shift. It is a finite Wigner-type reference. It is not
asserted to be exactly the continuous Gaussian orthogonal ensemble.

The structured reference starts with distinct dyadic uniform levels,
conjugates them by four real sign-Householder factors, and rounds the result
to the frozen dyadic grid. This defines the actual matrix being tested.
The complete displacement from the intended diagonal levels is certified.
It is a finite Poisson-type reference; no continuous Poisson-law theorem
is claimed for the quantized seeded construction.

Each matrix is treated as one already declared symmetry sector. No level
sequence joins distinct matrices. Both reference representations are real
and have the explicit antiunitary conjugation with square +1. To certify that
there is no fixed nontrivial deterministic unitary block symmetry common to
either finite seeded reference family, the first two matrices receive an
additional check. The first has a complete certified simple spectrum, so any
commuting unitary is diagonal in its true eigenbasis. The second must have
a certified connected graph of nonzero off-diagonal couplings in that basis.
Every edge equates the two commuting diagonal entries; connectivity leaves
only the scalar commutant. The same pair then fixes the antiunitary class
up to a scalar phase. The residual/gap proof controls eigenvector error in
this check; a merely nonzero floating entry is not accepted.
The eigenprojectors of a realized matrix are not extra externally prescribed
charge sectors. In particular, the original diagonal list does not give
permission to pool physically distinct symmetry blocks.

The actual quantum field theory's antiunitary class is not deduced from
these reference choices. The separate protected one-scalar control admits
real oscillator conjugation: it fixes the real adjoint creation coordinates,
the vacuum, the gauge-invariant real polynomials and their radial form.
It squares to +1 and commutes with its multiplication-adjoint observable.
This verifies that control's class only.

## Statistic and acceptance

For every individual ordered 128-level spectrum, compute all 126 adjacent
gap ratios and their mean. The exact threshold is **23/50**. There is no
unfolding, trimmed edge window, post-hoc fit, selected probe or omitted
small gap. A certified interval wholly above the threshold receives the
random-reference label; one wholly below receives the structured-reference
label. An interval meeting the threshold is an error. Numerical failure
fails the complete experiment.

[Atas--Bogomolny--Giraud--Roux, arXiv:1212.5611](https://arxiv.org/abs/1212.5611)
provides the ratio diagnostic and its Poisson/random-matrix motivation.
For the ideal continuous Poisson ratio the exact mean is `2 log(2)-1`;
the three-by-three orthogonal surmise gives `4-2 sqrt(3)`. The fixed rational
threshold lies strictly between those two reference values. Neither formula
is used as an exact finite-n prediction for the matrices generated here.
The actual finite experiment must meet its own registered acceptance test.

At most **one false positive** and **one missed random reference** are
allowed among the 128 trials of each type. This follows from the exact
binomial tests in [NUMERICAL_PROOF.md](NUMERICAL_PROOF.md), with per-test
one-sided alpha `1/40`, false-positive threshold `1/20`, and power threshold
`19/20`. The simultaneous confidence coverage is at least `19/20` under
the declared independent sampling model. All trial denominators remain 128;
individual level spacings are not incorrectly counted as independent trials.

The precise finite statistical model is a uniform 256-bit seed for each
independent trial, passed through the frozen deterministic SHA256 expansion
and matrix generator. Independent ideal-uniform seed draws imply IID
matrices in that **finite seed ensemble**. They do not imply that all
within-matrix SHA256 words are mathematically independent, that the finite
ensemble equals continuous GOE/Poisson, or that a physical target follows
its law. The OS-entropy seed book is used with that explicit Monte Carlo
model. The frozen deterministic stream alone proves no randomness theorem.

## Complete numerical and physical controls

Every matrix has a complete residual and orthogonality certificate with
rigorous floating roundoff bounds. A polar-decomposition/Weyl argument
encloses **all** exact eigenvalues of the dyadic input, and disjoint intervals
certify their ordering. Interval propagation certifies the statistic and
decision. This is stronger than accepting a solver tolerance. The full
proof states the arithmetic assumptions.

For the prospectively fixed first four matrices of each reference, a second
LAPACK driver and a generalized physical eigenproblem after an exact
nonorthogonal basis change must give matching certified intervals. A changed
eigenvalue with the old eigenvector is deliberately rejected. An exact
rank-three null control with eigenvalues `0,2,2,3` checks zero modes and
correctly refuses a degenerate simple-spectrum spacing calculation.

The protected physical benchmark is the entire two-state SU(3) degree-six
one-scalar block, with the inherited forms

\[
\begin{pmatrix}46080&1920\\1920&6800\end{pmatrix},\qquad
\begin{pmatrix}5160960&215040\\215040&277760\end{pmatrix}.
\]

The generalized physical spectrum is exactly `{40,112}`. The complete mixing
space is retained; the coefficient Euclidean metric would give a different
answer. This benchmark supplies **zero usable spacing triples**. Its role
is physical normalization, metric and complete-mixing calibration, not
statistical power and not a one-sixteenth-BPS target spectrum.

`independent_statistics.py` replays all interval arithmetic, all 32,768
eigenvalue intervals, all 32,256 gap ratios, and both exact binomial tests
using rational arithmetic. It imports neither the floating certificate
module nor a matrix library. The eigenvector residual theorem is a separate
audited step; the independent statistics script does not mislabel itself
as a second eigenvector constructor.

## Execute only after public registration

```bash
python -B algorithms/chaos_calibration_20261204/run.py \
  --registration-sha PUBLIC_REGISTRATION_COMMIT --out /tmp/chaos-calibration
python -B algorithms/chaos_calibration_20261204/independent_statistics.py \
  /tmp/chaos-calibration/RESULTS.json --out /tmp/chaos-calibration/independent.json
```

The budget is one CPU worker, 120 CPU seconds and 20 MiB of artifacts. Output
contains every raw spectrum, seed-derived input hash, numerical bound,
classification, environment and resource receipt. Eigenvectors are regenerated
on a full replay rather than saved as a large redundant payload. A running or
failed process cannot leave a complete success marker. No L-G03/L-G04 or
physical-chaos result is inferred from successful reference calibration.

The runner executes the independent rational-statistics replay itself and
includes it in the total CPU receipt. The second displayed command is an
optional standalone reproduction of that same independent step.
