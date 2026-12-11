# Streamed discovery runtime v4: independent static and receipt review

Reviewer: `/root/chaos_calibration`, GPT-6 Astra Pro, 2026-12-11.

**Decision:** the retained v4 generic receipts authenticate successfully.
They do not yet justify approval of the complete fresh-trial envelope.
The concrete source issues below require correction or an explicitly
verified source-specific bound before a fresh task is selected.

No controller, worker, discovery task, or native quantum calculation was
launched by this review. `verify_runtime_receipts.py` is an independent
read-only implementation and imports neither production controller nor
production dependency verifier.

## What the receipts establish

The archived source files agree with their exact prospective hashes. The
source manifest and final permanent state agree with the hashes in
`controls/runtime-v4/review.json`. Each retained stage receipt agrees with
the corresponding permanent-state entry; its reserved command, resource
allowances, source pins, and output roots are unchanged.

The independent verifier reads each distribution's `RECORD`, inventories
every actually installed package-owned tree, and hashes every file. The
runtime is a trimmed installation: absent wheel files named in `RECORD`
are not installed files. The frozen `RECORD` bytes are themselves retained.

| Package | Installed files |
|---|---:|
| NumPy | 415 |
| SciPy | 1427 |
| python-flint | 115 |
| psutil | 18 |
| charset-normalizer | 23 |
| setuptools | 350 |
| **Total** | **2348** |

All 2348 files match byte for byte, totalling 195133213 bytes. The actual
package roots and the currently executing Python binary also match the
recorded manifest. These last two checks were independently added here;
the reviewed production verifier does not itself enforce both comparisons.

The successful generic import/integer control is accepted. Standard-input
cancellation and direct `SIGINT` cancellation both kill and reap the
registered worker, retain exit `-9`, and finalize the original reserved
stage as `cancelled, accepted=false`.

The complete charged CPU sum is

```text
4 + (2 + 5) + (1 + 5) + (1 + 5) + 4 = 27 seconds.
```

The permanent elapsed time is 19077227872 nanoseconds. Each worker context
contains its full CPU reservation before release; each reaped worker is
charged by the ceiling of its measured CPU. Controller finalization has a
separate conservative CPU reserve. No generic cancellation is relabelled
as a mathematical success.

Earlier controls remain exactly as recorded:

| Version | Retained stage statuses | Resource compliant |
|---|---|---|
| v1 | blocked input | true |
| v2 | blocked input, cancelled | true |
| v3 | accepted import, unresolved reserved stage | false |

The v3 tool-PTY teardown is not a passed cancellation control. Its reserved
stage and conservative outstanding reservation remain in its original state.

## Concrete issues in the reviewed source

### 1. Full-file artifact hashing defeats a streamed memory design

`resource_envelope.digest` calls `Path.read_bytes()`. Final output hashing,
prior-artifact authentication, and source authentication therefore allocate
the entire file. A single multi-gigabyte database or matrix can exceed the
controller's declared one-gibibyte address-space cap after an otherwise
successful worker finishes. The generic text controls do not exercise this.

Use chunked hashing, as the separate dependency helper already does. A
control should exercise hashing of a file larger than the controller's
allowed allocation without creating an equivalent in-memory buffer.

### 2. Aggregate disk sampling is not a hard peak bound

The worker's `RLIMIT_FSIZE` limits each individual file. The 0.5-second
directory scan detects observed aggregate excess but can miss a transient
aggregate burst followed by deletion. The final logical-byte check cannot
recover an unobserved peak.

The proposed capped-tmpfs replacement can bound physically allocated file
data if every artifact, log, SQLite journal, and temporary file stays on
one authenticated mount. With the observed proposed capacity, the exact
memory split would be

```text
5225701376 + 1073741824 + 10880425984 = 17179869184 bytes.
```

The mount identity, filesystem type, capacity, and resolved device identity
must be checked before each stage. Worker mount/namespace changes must not
invalidate that condition. A shared mount filling from other activity can
only produce an earlier allocation failure. Physical file-data capacity
and logical file-size checks remain different statements: sparse files can
have a larger logical extent. Process address spaces plus reserved tmpfs
data also must not be described as a bound on all kernel/slab metadata.

This proposed replacement was not present in, and is not retroactively
credited to, the v4 controls.

### 3. Unexpected-exception cleanup is incomplete

The normal cancellation path correctly kills and waits for the registered
worker. The `run` function's `finally` block only restores handlers and
releases the lock. An exception after spawning a live worker relies on CLI
process death and the worker's parent-death signal. If a caller catches the
exception in process, the lock can be released while the worker remains
alive. Even in the CLI case, the stage remains unresolved rather than
receiving a measured cleanup receipt.

Keep a registered child handle and unconditionally kill/reap it on every
exceptional exit. Preserve a failed/reserved result when accounting cannot
be finalized; do not manufacture acceptance or reset the permanent clock.

There is also controller work before a stage reservation is written.
Exceptions during early preflight currently leave no CPU charge for that
attempt. Successful paths charge their full controller process, but a
fresh-trial protocol must also account for failed task-dependent preflight
attempts. Reserve or charge these before allowing another stage.

### 4. Dependency attestation has two missing comparisons

The production verifier checks every declared installed file, versions,
and package origins. It does not compare the manifest's `package_roots`
with the roots of the actual installed distributions. Those roots drive
input-policy decisions. It also hashes the manifest's recorded executable
path without requiring that it is the interpreter currently running.

Both comparisons passed in this independent review of the actual v4
environment. They should nevertheless be enforced by the next production
version, together with the exact total-byte metadata.

### 5. Python audit policy is not complete operating-system I/O confinement

The policy properly restricts ordinary Python file opens, immutable prior
artifacts, process spawning, and the declared socket operations. It does
not establish that every native library's I/O passes through those events.
SQLite connection paths and native temporary files need explicit treatment.
The standard-library and operating-system roots remain declared environment
assumptions, rather than fully frozen mathematical inputs.

The worker also inherits the ambient environment and normal Python startup.
`-B` disables bytecode writes but does not disable environment import paths,
site hooks, or dynamic-loader startup. For a clean prospective input freeze,
isolate startup or record and validate the precise permitted environment
and startup files. The generic controls do not test arbitrary input-policy
bypasses, and this review did not attempt one.

A Python audit hook must not be advertised as an adversarial filesystem
sandbox. Frozen, reviewed source and explicit native-path checks can form
a scientific provenance boundary, but their scope must be stated. The
original prohibition on outside task-dependent calculations and undeclared
answer inputs still requires the full immutable session/command record.

### 6. Generated-file rename bookkeeping needs a control

The policy records a newly written path in `created`, but its filesystem
mutation branch does not transfer that membership when the file is renamed.
A later Python read of a newly renamed output can consequently be rejected
as an unregistered input. Any streamed stage that atomically renames and
then reads a file must be covered by a generic control and correct
generated-file bookkeeping.

## Unchanged scientific boundary

`resource_compliant=true` is a resource statement. It is not a complete
mathematical acceptance rule: failed or cancelled stages can remain within
the resource budget, as these controls intentionally demonstrate. A real
trial must also authenticate its task/registration commits, exact unchanged
budget, complete scientific result, novelty exclusions, all required
verification, and the complete interaction/command record. Generic import
and cancellation controls establish none of those task-specific results.

## Primary runtime references

- [CPython `sys.addaudithook`](https://docs.python.org/3.12/library/sys.html#sys.addaudithook): audit-hook scope and the explicit absence of a sandbox guarantee.
- [PEP 578](https://peps.python.org/pep-0578/): runtime auditing design and its boundary.
- [Linux `getrlimit`/`setrlimit`](https://man7.org/linux/man-pages/man2/getrlimit.2.html): per-process address-space/CPU limits and per-file size limits.

The independent receipt is `runtime-v4-receipt-review.json`. It deliberately
sets `passed_receipt_authentication=true` and `full_envelope_approval=false`.
