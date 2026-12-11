# Trial 2026-12-11-01: interrupted, no accepted discovery

**F-B06 remains unearned. No explicit class, primitive-family certificate
or complete lift decision was produced, and no cohomology-absence theorem
was proved.** The completed exact screen does imply the limited
[existence corollary](SCREEN_RESULT.md): finite negative odd-length
cohomology at `(9,9)` lies outside the stable image. The frozen
implementation nevertheless requires more than the permitted worker
address space to finish its complete target frame. The operator interrupted
the execution after that static allocation bound was identified. The
original runtime receipts are preserved without repairing or replacing
the interrupted stage's status.

## Immutable source and disclosed task

- Generic source publication:
  [`a91c77792f906b7fc4cad74d48e3c7be2ee3dfdb`](https://github.com/lbotao399-stack/quantum-lifts-results/commit/a91c77792f906b7fc4cad74d48e3c7be2ee3dfdb).
- Prospective task publication:
  [`66452b9dbca27f273024f6e29045834646ac939a`](https://github.com/lbotao399-stack/quantum-lifts-results/commit/66452b9dbca27f273024f6e29045834646ac939a).
- Exact task: `SU(7)`, total dotted degree `[18,18]`, all three flavour
  degrees zero. The disclosed window includes both conjugation parities,
  every native length and every nonnegative dotted pair at that degree.
- [Original TASK.json](workspace/artifacts/disclosure/TASK.json) SHA-256:
  `61618445651c8dac4b9ba6abc51b56f1d656318dca8439e04527e5f6947f445b`.
- [Original disclosure receipt](workspace/artifacts/disclosure/DISCLOSURE.json).

The source was published before task selection. The original permanent
clock was started before disclosure. These provenance statements do not
turn the later interruption into a completed scientific trial.

## What the preserved runtime actually records

The following fields are copied from [the original TRIAL.json](workspace/TRIAL.json).
Its UTC timestamps are retained verbatim.

| Field | Original value |
|---|---|
| Started | `2026-12-11T06:43:56.003721+00:00` |
| First task disclosure | `2026-12-11T06:44:30.282047+00:00` |
| Finished | `2026-12-11T06:52:20.042514+00:00` |
| Permanent elapsed wall time | `504075351210` nanoseconds |
| Charged CPU upper bound | `14071` seconds |
| Final status | `finished` |
| `resource_compliant` | `false` |
| `source_files_unchanged` | `true` |
| `artifacts_unchanged` | `true` |

The disclosure stage has `status: accepted`, `accepted: true`, and exit
code `0`. The mathematical stage, `complete-native-discovery`, still has
`status: reserved` and `accepted: false`. It has no finalized worker exit
code, no final worker CPU measurement and **no `run_receipt.json`**.

The charged CPU total includes the mathematical stage's outstanding
reservation of `14061` seconds: worker allowance `14000`, controller
reservation `60`, and the wrapper's additional `1` second margin. The
reported `14071` seconds must therefore **not** be presented as measured
processor consumption. Likewise, the incomplete mathematical stage has
no finalized peak-memory measurement. A completed disclosure-stage
measurement cannot be substituted for it.

The original runtime's recorded `workspace_bytes` is `93415`. The final
preserved snapshot contains `93768` regular-file bytes, including the
final rewritten `TRIAL.json`. Both values are retained with their original
meanings; no original accounting field is edited to make them agree.

## Last preserved mathematical output

The [original stdout](workspace/stages/002-complete-native-discovery-96e8ce60/stdout.log)
records a complete character screen with `10` dominant and `19` ordinary
charges. It then starts the attempt at dotted weight `(9,9)`, native
length `15`. The last logged target-character statement is:

```json
{"stage":"complete characters","colours":7,"shape":[9,9],"length":16,"stable":56945,"finite":54725}
```

The [complete screen](workspace/artifacts/discovery/complete-screen.json)
and [unmodified worker transcript](workspace/artifacts/discovery/transcript.jsonl)
are preserved. There is no completed target-frame file, rational cycle,
primitive-family certificate, quantum-decision certificate or final
`result.json`. These recorded character values were not recomputed during
archival work.

## Exact static allocation obstruction

In the frozen
[`highest_frame.py`](https://github.com/lbotao399-stack/quantum-lifts-results/blob/a91c77792f906b7fc4cad74d48e3c7be2ee3dfdb/algorithms/pro_discovery_20261211/highest_frame.py),
`evaluate_saved_rows` eagerly constructs:

```python
result = [[0] * (framed[0][-1].shape[1] if framed else 0)
          for _ in saved_rows]
```

To complete the declared frame, `saved_rows` has `54725` entries and each
row has `56945` entries. On the established 64-bit CPython runtime each
list entry is an eight-byte object reference. Sharing the integer object
`0` does not remove the references stored in those lists.

The number of references is exactly

\[
54725\times56945=3116315125.
\]

Their storage alone requires

\[
3116315125\times8=24930521000\ \text{bytes}.
\]

The frozen worker's hard address-space limit is

\[
15\times2^{30}=16106127360\ \text{bytes}.
\]

Therefore, before including any row headers, outer-list references,
native basis, integer objects, NumPy storage or FLINT storage, the list
slots alone exceed the entire worker cap by

\[
24930521000-16106127360=8824393640\ \text{bytes}.
\]

This is an address-space obstruction under `RLIMIT_AS`; swapping,
virtual-memory overcommit, and shared zero objects do not resolve it.
The later construction of a dense rational square matrix additionally
requires

\[
54725^2=2994825625
\]

matrix entries. No estimate of that later matrix's byte representation is
needed for the preceding impossibility proof.

The proof concerns the unavoidable allocation in this particular frozen
implementation. It neither bounds the memory required by every possible
exact algorithm nor decides whether a fortuitous class exists.

## Interruption and preservation

The operator reports that a separate worker PID could not be addressed
from the available execution surface. The fallback was to send `Ctrl-C`
to execution session `67388`, which returned exit status `130`. That is
the reported **controller-session** outcome. It is not an observed worker
exit code and is not inserted into the absent discovery-stage receipt.

The frozen wrapper installs a parent-death `SIGKILL` for its worker, so
the controller-interruption fallback is the recorded termination path.
The original `finish` command was then run on the same workspace. It
retained the mathematical stage as `reserved` and returned
`resource_compliant: false`. No accepted stage or successful resource
receipt has been synthesized.

There is no recorded `MemoryError` or operating-system out-of-memory
termination in the partial output. The interruption followed a static
proof that successful completion would require an allocation exceeding
the cap. The last stdout line does not identify the exact internal
instruction executing at interruption.

The root operator supplies the actual interaction log separately. That
log is external provenance, not an original worker-produced file. The
archival package does not invent its contents.

## Scientific and scoring scope

- No explicit class representative or primitive-family certificate was
  produced. The [screen corollary](SCREEN_RESULT.md) is a nonconstructive
  existence result and does not assert either certificate.
- No absence of cohomology, fortuity or a lift was proved.
- No complete all-order decision for a discovered class was produced.
- The interrupted attempt receives zero F-B06 credit.
- This task and all partial outputs are now exposed. A later source
  revision cannot silently reset this attempt's original clock or relabel
  these inputs as a new held-out discovery.

The [future architecture proposal](FUTURE_ARCHITECTURE.md) contains no
implementation, benchmark or target calculation. The separate
[dependency provenance note](DEPENDENCY_PROVENANCE.md) states the precise
scope of the frozen dependency records.
