# Strict data bound for the reviewed execution schedule

The original runtime retains its full processor, address-space, source-pin,
input, elapsed-time and failure-preservation controls. Its disk sampler alone
did not bound a file created and removed between samples. The separate
`trial_runtime_bounded.py` therefore adds two conservative controls **before
any new scientific task is selected**.

Every controller and worker receives a kernel hard `RLIMIT_FSIZE` of
67108864 bytes. A Python audit hook conservatively inventories every existing
and newly used regular-file path under the complete trial workspace, including
controller metadata, worker artifacts, temporary paths and log files. More
than 144 such paths is refused before opening the next file. Each controller
rescans the workspace before its writes, thereby including the files produced
by its preceding worker. There is one locked controller and at most one
heavy worker, as in the original runtime.

The strict upper bound for the full reviewed write schedule is

```text
144 * 67108864 = 9663676416 bytes,
9663676416 < 10737418240 bytes.
```

The mathematical benchmark's 10737418240-byte limit is unchanged. The
stricter implementation guards can stop a computation with an unknown result;
they cannot justify a partial scientific answer. The original disk observer
and final data inventory remain additional checks.

Regular-file deletion, hard links, symbolic links and anonymous temporary
files are refused. Replacing a file while either its source or destination is
open in the writing process is refused as well. This prevents the registered
Python writers from leaving hidden live allocations behind an unlink or
replacement. The original input policy additionally separates current worker
write roots from immutable prior artifacts and from controller metadata.
The controller only replaces its closed JSON snapshots; it does not replace
worker files. A conservative path allowance is never reclaimed within a
process merely because a path is no longer present.

This is a bound on the **complete registered write schedule**, not a security
claim about arbitrary adversarial native libraries. Registered scientific
code uses Python file I/O, gzip and closed atomic JSON replacement. Its
native linear-algebra libraries perform arithmetic in memory and create no
data files. Source review and the prospective stage inventory must establish
these hypotheses before a trial. All hypothetical raw native, anonymous,
unlinked-open, externally written or undeclared output paths are outside
this proof and cannot be used to certify a run.

`review_file_budget.py` exercises the actual kernel file-size limit and the
actual path, alias, deletion and open-replacement refusals in an isolated
synthetic child with three 4096-byte slots. It uses no scientific input.
The original runtime remains byte-for-byte unchanged. The new runtime,
its exact source hash, complete write schedule and successful synthetic
receipt must be part of the generic source freeze before any discovery.
