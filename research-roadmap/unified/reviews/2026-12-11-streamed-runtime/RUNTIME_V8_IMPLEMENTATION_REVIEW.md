# Final generic runtime controls: version 8

Date: 2026-12-11. Author: `/root/chaos_calibration`.

Scope: implementation changes and their complete task-independent controls. The
author initially reviewed version 4 independently, then took ownership of the
controller/probe/supervisor fixes. Consequently this note and the version-8
archive checker are **implementation-author evidence**, not an independent
execution of the revised controller. `/root/pro_discovery` independently read
the invocation accounting and child-gate logic, identified the inherited
`SIGXCPU` issue, and that issue was fixed before the final control. Parent review
of the final source remains distinct. No quantum discovery target was supplied,
selected, screened, or computed by these controls. Score claim: zero.

## Exact final result

The retained control is
`algorithms/pro_discovery_streamed_20261211/controls/runtime-v8`.

| Receipt | SHA256 |
|---|---|
| `review.json` | `204a2405bf8bd44705c8de08d64ddbefa33764e587c1676dbd98071a5c79d2e1` |
| `workspace/TRIAL.json` | `1d515efe3632b125dfb3fa256e0460e071a8e9738fe891a0914666cea42e489b` |
| `ARCHIVE_INTEGRITY.json` | `77a80c07fc99d49157c3ff998e6725c94de7af508f518a8805b303811cf6bb56` |

The permanent state is `finished`, with `resource_compliant=true`, five worker
stages, seven controller invocations, **44 charged CPU seconds**, and
**35,781,219,739 elapsed nanoseconds**. This synthetic envelope used 300 elapsed
seconds and 600 CPU seconds; it does not replace the unchanged scientific
trial's resource limits.

| Operation | Outcome | Worker charge | Controller charge |
|---|---|---:|---:|
| Start | Finished initialization | 0 | 4 |
| Complete dependency imports | Accepted | 1 | 5 |
| Refused output root before worker reservation | Refused and retained | 0 | 3 |
| Deliberate worker exception | Failed, exit 1, partial retained | 1 | 5 |
| Standard-input cancellation | Cancelled, exit −9 | 1 | 5 |
| Direct `SIGINT` cancellation | Cancelled, exit −9 | 1 | 5 |
| SQLite, atomic write, complete large-file hash | Accepted | 2 | 6 |
| Finish | Resource-compliant | 0 | 5 |

The exact sum is

```text
4 + (1+5) + 3 + (1+5) + (1+5) + (1+5) + (2+6) + 5 = 44.
```

Every invocation retained the same permanent wall deadline and a positive
remaining controller alarm at its final checkpoint. A cancelled or deliberately
failed generic worker was never represented as an accepted mathematical result.

## Resource and input changes

The workspace must use an identified, unchanged capped `tmpfs`. Its complete
capacity is reserved against the aggregate memory allowance:

```text
controller address space       1,073,741,824 bytes
worker address space          10,880,425,984 bytes
whole tmpfs capacity           5,225,701,376 bytes
sum                           17,179,869,184 bytes

tmpfs capacity                 5,225,701,376 bytes
declared task-data allowance   10,737,418,240 bytes
```

The `tmpfs` bound covers physically allocated file data, including transient
journals and unlinked SQLite temporary files. Logical file sizes are checked
separately. The memory statement covers process address spaces and task file
data; it does not claim to bound all kernel or slab metadata. Shared use of this
mount can cause earlier exhaustion, and cannot increase its capacity.

The controller persists its CPU reservation immediately after reading an open
trial. A normal pre-stage refusal is finalized and charged. A child CPU
reservation is separate. Once the child is reaped, its reservation is replaced
with the ceiling of measured child CPU. This also uses the child-usage delta
when `Popen` raises after internally reaping a failed pre-execution child.

Before the fork, the controller has kernel-enforced soft address-space and CPU
limits, with hard limits large enough for the one child to install its own
declared limits. The controller resets `SIGXCPU` to its default disposition.
After the fork it lowers its own hard limits before releasing the worker gate.
The worker has a parent-death kill signal; caught controller exceptions also
kill and reap the registered child. An unexpected termination leaves the
original reservation unaccepted. No replacement trial clock is created.

A controller `SIGALRM` enforces the original permanent deadline through
preflight, imports, output hashing, and finalization. The worker keeps its own
per-stage timer. Both controller and worker require `python -I -S -B`; only the
prospectively hashed package roots are added after startup. Worker environment
variables come from an explicit allowlist. Native-library environment paths
must themselves be frozen sources.

The process filter denies new processes, execution, affinity changes,
resource-limit changes, mount operations and namespace changes. It allows only
thread creation sharing the worker's address space. The original four-core
affinity is retained.

Python writes must resolve within current output roots on the authenticated
filesystem device. Atomic rename/replace transfers generated-file membership,
so a newly written and renamed artifact remains readable. Existing immutable
artifacts cannot be overwritten. SQLite connections receive explicit path
checks. All four temporary-directory variables point to the stage's accounted
directory. The frozen `Store` authorizer rejects `ATTACH`, `DETACH`, temporary
directory redirection, changes to the declared temporary-store mode, and SQL
extension loading. Extension loading is disabled.

The audit hooks are a prospective-input policy for the reviewed, frozen engine,
not an operating-system filesystem sandbox against hostile native code. The
standard library, kernel, and unbundled system libraries remain stated
environment assumptions. This distinction follows the Python documentation on
[audit hooks](https://docs.python.org/3.12/library/sys.html#sys.addaudithook) and
[PEP 578](https://peps.python.org/pep-0578/). SQLite's native temporary-file order
is documented in [Temporary Files Used By SQLite](https://sqlite.org/tempfiles.html#temporary_file_storage_locations);
its SQL authorizer is documented in
[Compile-Time Authorization Callbacks](https://www.sqlite.org/c3ref/set_authorizer.html).

## Complete storage and dependency controls

All **2,348 installed package files**, totaling **195,133,213 bytes**, are
frozen and verified. Package roots and the running Python executable/version
must match the manifest. Changed file hashes and incomplete inventories are
rejected. The retained manifests include all installed package-owned files and
bundled native libraries; mutable package bytecode caches are not admitted.

The actual SQLite `Store` round-tripped the complete rational row
`{1: 3/2, 7: -5/3}`. A **4,616-byte real rollback journal** restored the original
metadata value. A temporary table with 2,048 rows and 8,388,608 payload bytes
produced a **9,445,376-byte native temporary file** on the same `tmpfs` device.
All five prescribed SQL redirection/extension attempts failed through the
SQLite authorizer. A full write, atomic replacement, and read returned the
original deterministic bytes.

The large-file control physically wrote **1,074,790,400 bytes**, greater than the
controller's **1,073,741,824-byte** address-space limit. Its allocated extent was
also 1,074,790,400 bytes; this was not a sparse truncate. The controller's
complete streamed hash agreed with the worker's sequential hash:

```text
0e5784b2441347f7c1cbfe2ee03dd421ff87c3086fdf0ce280cf26cbcf114462
```

The archive stores this deterministic file as a **1,044,673-byte gzip** with an
empty filename and timestamp zero. Its gzip hash is
`09bd4d3dc294650a2b8f95bcdfaab697865a5d47584de0508c9a636d41fc1753`.
The archive consistency checker decoded and hashed all 1,074,790,400 bytes again,
verified all 43 archived files, rehashed all package files, matched every stage
receipt to permanent state, and independently added the recorded CPU ledger.
It launches no runtime controller or quantum calculation and imports no
production module:

```bash
python -B research-roadmap/unified/reviews/2026-12-11-streamed-runtime/verify_runtime_v8_archive.py
```

Its saved result is `runtime-v8-archive-review.json`; its source hash is
`8b8ac3536e199bc7943e112f8eb04b007cb532a06e6363a0a8a9b468a2a41c2d`.

To reproduce the generic control with the frozen sources and a new empty path:

```bash
python -B algorithms/pro_discovery_streamed_20261211/runtime_controls.py --workspace /dev/shm/quantum-streamed-runtime-control-new
```

The supervisor is outside this synthetic envelope and supplies control events
only. The control does not claim its supervisor's resources as a discovery run.
The actual controller invocation prefix is `python -I -S -B`.

## Preserved earlier outcomes

Versions 1–4 were not modified. Versions 5–8 each retain their executed sources,
manifest, original state and control outputs. Version 5 passed the earlier
imports/cancellation controls. Version 6 failed before the first worker gate:
the controller's premature hard limits prevented the child from installing its
larger limits. That version also failed to account for a pre-execution child
when `Popen` raised before assignment. Its original failure state is preserved;
it has no successful control receipt. Version 7 passed the expanded controls
with 47 charged CPU seconds and 31,663,694,503 elapsed nanoseconds. Version 8 adds
the explicit default CPU signal, permanent controller wall alarm, and retained
invocation handle before limit installation. No earlier failure was rewritten
as a success, and none of these generic controls earns discovery credit.
