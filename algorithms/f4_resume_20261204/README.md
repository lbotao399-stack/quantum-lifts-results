# F4 native opened-colour recovery

**Status: complete bounded control with a successful restart; L-C04 remains
open. Zero points.**

The preceding score60 branch saved the trace-bank diagnosis and its plans but
did not publish the native gradient executable, the old 1945-column recipes
or their complete sampled values. The weighted continuation cannot truthfully
resume those absent numerical arrays. This package supplies a self-contained
replacement with atomic receipts. It does not manufacture missing checkpoints.

The new calculation exposes all six second jets and all 52 native colours in
one matrix differentiation: **312 coefficients per source at every first-jet
assignment**. The unique odd matrix is cyclically opened and the even prefix
products are shared across every colour. The full classical action is obtained
by inserting each native commutator in the same six matrix slots.
[PROOF.md](PROOF.md) establishes the exact polynomial identity, Taylor signs
and original normalization. The underlying native trace recipe is unchanged.

## Frozen trial

[plan.json](plan.json) fixes the first two existing public one-second-jet pilot
recipes, two existing native point seeds and primes 1009 and 1013. It requests
eight gradients, **2496 native coefficients**, eight independent scalar
source/action comparisons and **368 scalar coordinate checks**, including all
312 components of one full gradient. The complete list is fixed before the
run; it is a correctness and recovery control, not a search for a favourable
rank. [registration.json](registration.json) authenticates the plan, code,
proof and original scalar evaluator.

The runner deliberately stops after two gradient units and then resumes from
the atomic receipt. Every unit is an explicit tuple with a unique position in
the complete frozen schedule. The checksum of the scientific values excludes
elapsed-time and checkpoint bookkeeping. The total process CPU allowance of
240 seconds includes restarted Python processes and imports. The resident
memory allowance is 2 GiB and the worker count is one.

From the repository root, authenticate the one public native input before
publishing the registration:

```sh
python -c "import sys; sys.path.insert(0, 'algorithms/f4_resume_20261204'); from opened_gradient import materialize_native; materialize_native('.')"
```

After the registration commit is published, execute the frozen trial:

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B algorithms/f4_resume_20261204/run_control.py --output algorithms/f4_resume_20261204/receipt.json --max-units 2
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B algorithms/f4_resume_20261204/run_control.py --output algorithms/f4_resume_20261204/receipt.json
```

The process saves a checksummed atomic receipt before and after every unit.
Resume verifies the entire checkpoint payload as well as the frozen schedule.
A failure or
CPU limit preserves every completed value and the exact attempted unit. A
complete receipt is immutable; a fresh replay uses a different output path.

## Scope

This recovers a complete coordinate oracle for each actual literal cochain,
not a complete basis of all F4 cochains. No finite evaluation frame is assumed
injective. No field reduction is presented as proof of a zero polynomial.
The old ranks 1937 and 1945 are not freshly reproduced here. Complete native
dimensions 3720, 10007 and 704, exact action and all homogeneous directions
remain outstanding. No resource speedup gate, Pro discovery, new primitive
class or quantum differential is claimed.

## Completed result

The frozen source registration was published at
`3aa0501389fb2d5c472a27915d76fe9ca7d4a24f` before the first evaluation. The run
completed both registered stages and every comparison:

| Exact quantity | Result |
|---|---:|
| Complete native gradients | 8 |
| Native coefficients, with every colour retained | 2496 |
| Scalar coordinate comparisons | 368 passed |
| Full source and classical-action comparisons | 16 passed |
| Deliberate interruptions followed by successful resume | 1 |
| Total restarted process CPU seconds | 8.427810711 |
| Peak resident memory, bytes | 46571520 |

The scientific payload SHA256 is
`1866862ba76f88e3540a357cbb68d3b98ab7253bce05e2c74beaa2436a86a540`.
The complete receipt is [receipt.json](receipt.json). The separate stdlib
checker [verify_receipt.py](verify_receipt.py) checks every native coordinate,
all 376 scheduled units, all saved comparisons and both payload checksums.
It does not substitute for the literal numerical calculation.

For the one completely compared gradient, opening all312 coefficients used
`0.06965469399999999` CPU seconds. The312 original scalar coordinate calls
used `3.678200625000005` CPU seconds in total. These are measured contraction
stage times on this pilot only, and do not establish an end-to-end performance
gate or a complete F4 basis. Input authentication and checkpoint costs are
included in the larger process receipt above.

The separate fresh-process replay completed in `7.876567214` process CPU
seconds with `47349760` bytes peak RSS and exactly the same scientific
SHA256. [recovery-check.json](recovery-check.json) verifies equality of the
fresh and resumed payloads and records rejection of a deliberately corrupted
checkpoint before any cochain evaluation. The rejected file remained unchanged.
Reproduce these checks with:

```sh
python -B algorithms/f4_resume_20261204/verify_receipt.py algorithms/f4_resume_20261204/receipt.json
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B algorithms/f4_resume_20261204/check_recovery.py
```
