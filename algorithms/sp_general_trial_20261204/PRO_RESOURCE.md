# Fresh Pro trial: enforced runtime and prospective boundary

This is preparation, not a Sp4 numerical run or a score award. The unchanged
contract is the `Pro trial` section of the focused README pinned at
`cde4e5b59cc3a3af8224fe38805447a410c0d26a`, now retained under
`research-roadmap/history/retired-2026-12-04/focused/README.md`.

The resource launcher does not run a gauge calculation by itself. A formal
execution additionally needs a published registration, the reviewed complete
input list, the frozen engine and independent checkers, a transcript, and the
mathematical acceptance review. A complete negative answer can finish a
bounded execution; it does not earn F-C04 or F-B06.

## Exact bounds

There is one C supervisor and one Python scientific worker. The supervisor
forks once. Before executing Python, a seccomp filter denies `fork`, `vfork`,
`clone`, `clone3`, network sockets, namespace/mount changes, and changes to
resource limits or CPU affinity. Native numerical libraries run with one
thread; no compiler, Git process, shell, or checker subprocess is allowed.
The already tested generic runtime-colour/runtime-prime evaluator is a frozen
dependency. Its target-specific evaluations remain inside the trial.

| Resource | Unchanged maximum | Enforced allocation |
|---|---:|---:|
| Wall time | 3,600 s | Worker watchdog at 3,540 s; persistent supervisor SIGKILL timer at 3,580 s |
| Aggregate process CPU | 14,400 s | Worker hard limit 14,000 s; supervisor hard limit 60 s; exact sum checked again |
| Simultaneously available cores | 4 | Both processes inherit a frozen affinity of at most four cores; worker changes are denied |
| Worker address space | Part of aggregate memory | 10,737,418,240 bytes |
| Supervisor address space | Part of aggregate memory | 134,217,728 bytes |
| Generated workspace tmpfs | Part of memory and data | 4,294,967,296 bytes |
| Root-metadata tmpfs | Part of memory and data | 16,777,216 bytes |
| Exported archive | Part of data | 4,294,967,296 bytes |
| Frozen source-only input tree | Part of data | At most 536,870,912 bytes |
| External receipt/log reserve | Part of data | 1,048,576 bytes |

The chosen simultaneous memory accounting is **the sum of the two process
RSS values plus allocated bytes in the two private tmpfs mounts**. Mapped
read-only library pages are already included in RSS. Unmapped external
read-only dependency page cache and kernel slab are not relabelled as process
RSS; this is not an exact cgroup-memory or physical-RAM peak.

Every process RSS is bounded by that process's enforced address-space limit.
Consequently, at every instant,

```
10,737,418,240 + 134,217,728 + 4,294,967,296 + 16,777,216
    = 15,183,380,480 < 17,179,869,184 bytes.
```

The source tree, root metadata, generated files and simultaneously retained
archive/receipts obey

```
536,870,912 + 16,777,216 + 4,294,967,296 + 4,294,967,296 + 1,048,576
    = 9,144,631,296 < 10,737,418,240 bytes.
```

Generic installed dependencies are prepared and pinned before disclosure;
they are not copied into the task workspace. The complete file hashes of
the interpreter, standard library, selected numerical packages, bundled
shared libraries and their dynamic-library dependencies are authenticated
before and after the calculation. Every imported Python module must belong
to that list or to the authenticated source tree. Python runs with `-S -B`
and a fresh `/work/pycache` prefix, so installed `.pth` files and old cached
bytecode do not supply another input channel.

The supervisor records simultaneous RSS samples as diagnostic **lower bounds
on the peak**, separately from the hard upper bound. It never adds historical
per-process maxima and calls that an observed simultaneous peak. F-B06 needs
budget compliance, not a memory-speedup measurement.

## Wall, CPU and process-tree closure

The disclosure clock is the launcher's first `CLOCK_BOOTTIME` timestamp.
Namespace setup, input authentication, native construction, all corrections,
all independent checks, source reauthentication, archive construction and
archive `fsync` count. Realtime timestamps are also recorded; no wall duration
is inferred from the date clock.

POSIX timers are removed by `exec`. Accordingly, the hard timer belongs to
the persistent supervisor, not to a pre-exec worker timer. The supervisor
opens a pidfd for itself **before** the only fork. The worker first installs
`PR_SET_PDEATHSIG(SIGKILL)` and then polls that pidfd. A parent already dead
causes immediate failure; a later parent death delivers SIGKILL. This closes
the setup race even though PID1 sees `getppid()==0` inside the PID namespace.

The child has no descendants. `wait4` therefore returns the CPU of the entire
scientific runtime, and supervisor `getrusage` adds the accounting/export
cost. The receipt reports integer nanoseconds converted from the kernel's
microsecond `timeval` accounting; it does not claim nanosecond measurement
resolution. A receipt passes only if the actual aggregate CPU and completed
wall duration obey the unchanged limits. An early signal, MemoryError,
ENOSPC, unsupported dependency, scientific `unknown`, incomplete archive or
missing final receipt fails openly.

## Input isolation and output

The private root contains only `/engine`, read-only generic dependency
mounts, an isolated read-only `/proc`, and the bounded `/work` tree.
`/tmp` and `/dev/shm` lead into `/work`. There is no host repository, `.git`,
prior target workspace, result archive, credential directory, or network
access. The input tree forbids symlinks and extra unmanifested files.

`pro_runtime.py` calls the frozen entry

```
discovery_driver.run(task=task, workdir=Path('/work/calculation'))
```

in that one process. Success requires exactly
`scientific_status='complete'` and `decisive_check_passed=true`. It rechecks
all source/dependency hashes and streams the entire output tree through fd3
to the bounded external archive. No tar subprocess is used. Normal failures
also export their receipts. Fatal resource exhaustion may prevent a complete
archive; the supervisor retains STARTED, its failure receipt and a bounded
log tail. Those partial outputs are retained as failure provenance and may
not become input to a later fresh attempt.

## Before a formal run

1. Finish and independently review the source-only file list, complete
   mathematical scope, frozen generic dependency build and all checkers.
   `pro-trial-draft.json` is not registration and cannot pass the runtime's
   formal admission check.
2. Keep earlier unbounded Sp4 planning/preparation in the attempt history.
   The target was already discussed. The unchanged protocol permits a later
   fresh attempt, but no candidate, target matrix, finite relation, frame,
   rank, correction, dual or answer may be reused.
3. Publish the prospective registration and exact source/input/dependency
   hashes. Prepare the fresh source-only tree with `pro_prepare.py`; this
   generic preparer never imports the scientific engine or runs a charge
   sector. Record its build receipt and final input-manifest hash.
4. Pause every other agent's task-dependent tool work. All mathematical
   tools and checkers must run inside the one worker. Ordinary ChatGPT
   reasoning and viewing the launcher's already emitted progress are logged;
   an external Python/math process is not admitted silently.
5. Start in a new output directory using the exact registered command, with
   affinity set before the clock starts:

```
exec taskset --cpu-list 0,1,2,3 FROZEN_LAUNCHER \
  FROZEN_SOURCE_TREE NEW_OUTPUT_DIR FROZEN_PYTHON \
  INPUT_MANIFEST_SHA256 formal
```

The four CPU IDs must be actually available and frozen in the environment
receipt. The launcher rejects an inherited affinity exposing more than four
cores. Formal mode has no resource-override flags.

Keep the complete prompts, tool calls, model/version as actually exposed,
human interventions, timestamps and usage information when available. Missing
provider usage or model build IDs are recorded as unavailable, never invented.
Later GitHub/CI replays are additional correctness evidence; they cannot
replace verified output inside the original bounded runtime.

## Synthetic controls

`pro_resource_controls.py` compiles the generic launcher and runs only
synthetic cases: forbidden capabilities, address-space exhaustion, aggregate
tmpfs exhaustion, generic dependency imports, CPU exhaustion, wall timeout,
scientific unknown, post-result authentication failure, a modified input and
an unregistered formal draft.
These controls contain no gauge-sector computation and award zero points.
The first development control exposed an overly narrow exception class in
the test harness (`ValueError` on a denied limit raise); it was preserved and
fixed. It was not a Sp4 attempt or an enforcement failure.

A later known-Sp3 packaging control exposed a real bootstrap acceptance
defect: a complete scientific result set a success flag, then a post-run
dependency check failed, but the flag was not reset. The external receipt
said bounded completion while the archived inner result correctly said
`unknown`. That apparent acceptance was explicitly retracted. The exception
handler now resets success, the return value is also derived from the final
status, and a dedicated regression control requires nonzero exit after a
complete scientific result followed by failed authentication.

The same preparation controls corrected two input issues without changing
mathematics: standard `/lib` aliases are preserved so canonical mapped paths
match their frozen hashes; NumPy/SciPy's transitive `charset_normalizer`
dependency is included. Positive quantum modules now execute directly from
the authenticated read-only kernel source; their `/work` copies are output
artifacts only. The failed inner receipts and the corrected known controls
are retained together. No Sp4 numerical result or score was produced by
these preparation failures or repairs.
