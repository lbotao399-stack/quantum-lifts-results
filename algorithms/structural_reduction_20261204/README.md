# Complete structural reduction for SO(p+5), page3

This is a prospectively registered attempt at **F-B08** in the unified
research score. Its purpose is lbt's test of GPT-assisted mathematical
exploration. It has no independent score table and awards itself no points.

The family registration is immutable at
`fd23a5e71e7bbb9377b9fd26c75dac8619e2f196`. It names the fixed SO11, j36,
S6 panel and the new tasks SO14, j54, S9 and SO15, j60, S10. The latter
two must not be computed before the implementation supplement is remotely
sealed. The sources enforce that condition through the implementation
registration file. Development may use the already published p6,p7,p8
controls.

## Mathematical change

For `N=p+5`, the complete grade2 finite-relation space has ghost-capacity
slack2. Finite-ideal path straightening, together with the **complete**
preceding adjoint and the absence of grade1 finite relations, reduces its
relevant functional checks to56 fixed path components dressed by the
original commuting mixed-ghost path. The entire grade0 and grade1 finite
kernels vanish by strict whole-weight ghost bounds.

The ordered quotient has only six scalar letters. Its unbounded factors
are identical copies of the original bilinear. The exact Cartan conversion
partitions only the scalar-bearing factors, attaching the pure factors
with an exact falling factorial. An independent checker instead assigns
trace factors to distinct output planes and multiplies every pure factor
literally in the original Pfaffian trace-log recurrence.

The required old Cartan conversion contains a row with `p+1` labelled
factors and visits at least `2^p` set partitions. The new full construction
and complete verifier have the conservative bit-work bound
`2^8192*(p+1)^24`. The comparison includes rational coefficient heights,
native input generation, every entering adjoint column, all56 finite rows,
all homogeneous correction freedom, complete first-image reconstruction,
all source contractions and the complete operator-DAG certificate.

Read the proofs and reference scope in this order:

1. [SFT_STRAIGHTENING.md](SFT_STRAIGHTENING.md): whole finite-ideal descent.
2. [CARTAN_SPECTATORS.md](CARTAN_SPECTATORS.md): exact summand bijection and
   independent plane-assignment verification.
3. [BIT_COMPLEXITY.md](BIT_COMPLEXITY.md): uniform incidence, coefficient
   height, arithmetic, output and verification costs.
4. [REFERENCE_AUDIT.md](REFERENCE_AUDIT.md): every eligible complete pinned
   native reference, the existing terminal theorem, and the incomplete
   historical Dot replay's exact scope.

The source uses the already published tensor-natural odd-trace primitive.
Its use of a complete invariant-kernel frame is justified by that primitive's
equivariance. No covariance of the older canonical-cut homotopy is assumed.
No novelty credit is claimed for the published natural homotopy or cyclic
transfer. Original divided jets, defining trace and supercharge are retained.

The internal canonical trace is `Tr(lambda_- lambda_+)`, while the original
target is `S=Tr(lambda_+ lambda_-)`. The reported final coefficient includes
the exact `(-1)^p` conversion. This is a recorded trace-order sign, not a
source or coupling rescaling.

## Reproduction

Requirements: the public repository at the implementation registration,
CPython, `python-flint`, and a C++17 compiler. All78 inherited public
mathematical source files and their two source manifests are authenticated by
`mathematical-inputs.json`; no saved answer, source vector, dual, correction
or task-specific rank is an input.

Run from the repository root, using a new empty output directory:

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
python algorithms/structural_reduction_20261204/run.py \
  --power 6 --work /tmp/structural-so11-fresh
```

The bounded-storage independent original-log backend is compiled inside
the run. Construction, exact verification and seven targeted corruption
checks all belong to the entry. A passing `execution.json` is written only
after the sources remain unchanged throughout the complete run.

For the new tasks, also supply the remotely sealed implementation record:

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
python algorithms/structural_reduction_20261204/run.py \
  --power 9 --work /tmp/structural-so14-fresh \
  --implementation-registration /path/to/implementation-seal.json

OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
python algorithms/structural_reduction_20261204/run.py \
  --power 10 --work /tmp/structural-so15-fresh \
  --implementation-registration /path/to/implementation-seal.json
```

The seal contains the remote commit and the exact `source_sha256` map from
`IMPLEMENTATION.json`. Creating a local marker without the remote seal does
not satisfy the prospective protocol. No hard-task run is authorized by
this README alone before that publication.

An independent complete replay of an existing newly generated packet is:

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
python algorithms/structural_reduction_20261204/verify.py \
  --work /path/to/generated-packet
```

`oracle.NativeChain` makes every unprojected and singlet-projected correction
coefficient executable. Its general coefficient oracle is exhaustive.
Full expansion, or arbitrary later coefficient queries, are outside the
polynomial-cost output contract, as they are for the complete reference's
operator DAG. Universal homotopy identities and complete quotient/descent
checks verify the whole DAG, not merely a selection of coefficients.

## Exact output and acceptance

Each complete run writes:

| File | Content |
|---|---|
| `source.json` | All1000 scalar monomials, every raising block, generated determinant projector and native Pfaffian recipe |
| `relations.json` | All56 components, every complete quotient coordinate, full Cartan transform, raw second pairings, exact dual and complete recipe kernel |
| `certificate.json` | Both complete adjoints, full first image, every contraction, complete correction solve, whole-chain projector, native terminal theorem and original-S third coefficient |
| `independent-verification.json` | Original-log/literal-product replay, independent direct all-parent contractions, complete exact checks and authenticated source hashes |
| `mutation-checks.json` | Seven corruptions rejected by the actual exact checker |
| `execution.json` | Unchanged-source snapshot, wall and process-tree CPU accounting, separate RSS high-water marks and final status |

RSS high-water marks are reported separately for the Python process and
children. Their sum is not an aggregate simultaneous process-tree peak,
because compiler descendants can overlap. No memory-gate or tenfold CPU
claim is made by this package.

A failed selected source, zero coordinate, failed continuation or software
error is recorded as unsuccessful. It is **not** a complete no-d3 or no-lift
decision. Uniform all-p nonvanishing is not inferred from finite successful
cases. The three named positive tasks and the unbounded algorithm/proof
must pass the unchanged F-B08 criteria and independent review before
scoring.

## Development provenance

The full original p6 comparison checked all56×257 ordered coefficients and
all56×251 raw coefficients. Known p6/p7/p8 controls also checked the cyclic
and original-log backends, original marked-versus-unmarked factorials,
complete Cartan matrices, and the independent distinct-plane conversion.
These are explicitly known controls and never final-task inputs.

`development/attempt01` preserves the first cold entry's exact20-file source
snapshot and its failure: all construction stages finished, but Python
resolved `verify` to an older package of the same module name. The only
correction was unambiguous local import precedence.

`development/independent_attempt01` preserves the first independent replay's
source versions and exit137. It had passed all56 finite rows and all25,221
direct Q1 parents, and reported1,280 of2,537 source contractions when it was
terminated. The external cause was not independently identified. No passing
receipt or complete result was issued. The following implementation uses
three explicit100,000-state polynomial-cache budgets and iterative literal
spectator multiplication; it preserves the original mathematics.

`development/attempt02` records a separate environmental failure: every
construction stage completed, but the shared4.9GiB `/tmp` filesystem had
zero free bytes when the certificate was written. The next cold run uses
this package's ignored `work/` directory on the workspace filesystem and
an explicit compiler `TMPDIR`. No mathematical source changed for that
restart. All incomplete attempts remain unsuccessful.

The independent projector transpose additionally checks all322 words in
complete small native tensor banks, all4,186 generator columns and all644
Casimir columns, including all12 second-jet types. The finite raw-catalogue
audit checks14,250 prefixes/matrix states and proves the signed64-bit bound
used by the independent C++ recurrence. These checks accompany the uniform
proofs and full task certificates.
