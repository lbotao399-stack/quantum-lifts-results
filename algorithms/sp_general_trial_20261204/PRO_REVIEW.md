# Runtime admission review before the fresh target

**Verdict:** the frozen resource implementation and the two known-Sp3
end-to-end controls are ready for prospective source/registration sealing.
No Sp4 numerical trial has started. No scientific or resource point is
awarded by this review.

The preserved evidence is
[controls/pro_runtime_v1/MANIFEST.json](controls/pro_runtime_v1/MANIFEST.json),
SHA256 `7241203283d31459c7e3d4a0d2c4ec1160b01cb0675661722b2e9c77b571571d`.
Its21 files total1,257,884 bytes. The package contains complete frozen inputs,
complete output archives, external resource receipts, inner runtime and
scientific results, build receipts, ten synthetic controls, and the
withdrawn earlier controls. Every final archive was inspected directly.

## Three-layer acceptance checks

| Known control | External resource receipt | Inner runtime/source/dependency audit | Scientific result |
|---|---|---|---|
| Sp3 pure-scalar degree4 discovery driver | Pass; wall5,499,676,338ns, aggregate CPU5,249,354,000ns | Pass;459 imported modules,76 mapped files; end hashes unchanged | Complete negative primitive quotient; decisive checks pass |
| Existing two-slice Sp3 quantum strip | Pass; wall10,501,920,304ns, aggregate CPU10,499,414,000ns | Pass;460 imported modules,76 mapped files; end hashes unchanged | Complete known control; direct full-strip, block-certificate and literal-candidate checks pass |

Both ran the single-process strict native backend, with no task-time
compiler, Git child, external solver or new-rank input. They are correctness
and environment controls. Their values are not imported into the new target.

The ten synthetic controls verify denied process/thread/network/namespace/
affinity/limit changes, read-only sources, address-space exhaustion, aggregate
tmpfs exhaustion, dependency imports, CPU termination, wall termination,
scientific unknown, post-result authentication failure, modified-input
rejection and unregistered-formal-input rejection. Several related denials
are tested in one capabilities case.

The post-result-authentication case explicitly obtains a complete scientific
result, then fails the mandatory dependency audit. Its outer execution now
fails too. This guards the real acceptance defect found in the earlier
known-Sp3 run. The earlier outer `bounded_runtime_completed` receipt is
preserved beside its true inner `unknown` result and is labelled rejected;
it is never counted as a pass. The obsolete bootstrap is retained for exact
failure provenance.

## Frozen executable and dependency pins

| Item | SHA256 |
|---|---|
| Launcher C source | `83f7a237fa2638b86db0faaeb8b94f8d8062d5094e2a87ff9fa9a7619475ff06` |
| Compiled launcher | `c596b2e441dcdbcecc88158ebbfb8351f326d515f02b34867b33821b604b86e2` |
| Runtime bootstrap | `3efd8b6d0d85f0542ed986ed8c9ece972c055697630ae64f05747d5334c7a9a0` |
| Generic preparation script | `157677d9a4e950a7f263ad4c57eab64f67487f3c8dcb82ff9e482f8666e3ccc7` |
| Generic native frame binary | `f196f22965573812ca9c211275b34325afeca231ed15bad4ca45e4403f8107fd` |
| Final numerical dependency file manifest | `51642a5f92633583c64d90ce1ef60d9ab4558cc2e53b6062446dd1ea4951426d` |

The dependency manifest contains2708 files,250,434,243 bytes. It includes
NumPy, SciPy, python-flint, their standard-library/shared-library closure,
and `charset_normalizer`, which NumPy's imported f2py path requires. Both
final controls used those exact dependency hashes. Positive quantum kernels
execute from authenticated read-only source files; their writable copies
are artifacts only.

The final launcher is at
`/workspace/scratch/5464ebb5158b/runs/pro-known-sp3-launcher-02`, with the
adjacent `.build.json`. The complete build receipt is also in the package.
The generic backend is at
`/workspace/scratch/5464ebb5158b/runs/runtime-frame-build-01/runtime_frame.so`,
with its adjacent `.build.json`. A fresh preparation rebuild is permitted
only as generic work before disclosure and must match the registered source
and binary/dependency pins.

## Resource proof and limitations

The detailed implementation/proof boundary is in
[PRO_RESOURCE.md](PRO_RESOURCE.md). The audited parent-death guard uses a
pidfd opened before fork; the child installs PDEATHSIG and then checks that
pidfd, closing the PID1 parent-death race. The persistent supervisor timer
supplies the hard wall guard; a pre-exec POSIX timer is not falsely claimed
to survive exec.

For the chosen simultaneous process-RSS plus two-private-tmpfs accounting,
the hard memory upper bound is15,183,380,480 bytes. The complete task-data
upper bound is9,144,631,296 bytes. The CPU allocations total14,060 seconds.
These are below the unchanged16GiB,10GiB and14,400-second maxima. The worker
watchdog is3,540 seconds and the supervisor's SIGKILL deadline is3,580 seconds.
The final receipt also checks the actual completed duration against3,600
seconds and actual aggregate CPU against14,400 seconds.

These are enforceable bounds, not claimed exact cgroup or physical-RAM
peaks. Simultaneous RSS samples are diagnostic lower bounds only. Ordinary
unmapped read-only dependency page cache and kernel slab are outside the
explicit process-RSS convention. No performance-memory reduction is claimed.

## Actual target preparation and publication order

The reviewed source-only draft is
[pro-input-spec-draft.json](pro-input-spec-draft.json), SHA256
`5b8ad843668229182917df486035bd4454e862d416cf8a3fb8d23e6331d9303e`.
It contains45 explicit source/dependency/convention/coverage files. It
excludes known-control packets, result archives, task-specific planning
predecessor lists and unused prose. The only included mathematical note is
the uniform `SFT_WINDOW.md` proof required by the verifier. The target is
exactly groupSp, rank4, dot-first weight`[1,1,7,2,2]`, length11, with the
uniform first-identity reduction enabled. No candidate, rank, relation,
frame, dual, correction or answer is supplied.

[PRO_REGISTRATION_TEMPLATE.json](PRO_REGISTRATION_TEMPLATE.json) records the
full scientific scope, known failed/unbounded preparation history and the
remaining seals. It is a template, not an accepted formal input.

1. Publish the unchanged generic scientific/runtime code and controls and
   record that immutable source-freeze commit.
2. Fill and publish the actual registration with that commit, the exact
   source-only file hashes, task, dependency/build pins, complete prompt/tool/
   model/human-input log and retained earlier unbounded disclosure. The
   unchanged protocol permits a later fresh attempt without reusing any
   case-specific outputs.
3. Materialize a fresh local spec with
   `status='frozen_for_registered_fresh_attempt'`, the actual registration
   commit, and the explicit paused-agent attestation. This is metadata
   finalization; change no scientific source/input hash. `pro_prepare.py`
   copies the declared files, authenticates generic dependencies and builds
   the generic launcher without importing the scientific engine.
4. Verify or publish the resulting input-manifest hash before mathematical
   execution. Inserting the already published registration SHA into this
   deterministic metadata avoids a self-referential registration hash.
   A final metadata seal may be published if desired.
5. Pause every other agent's task-dependent tool work, choose a new output
   directory, and execute the registered `taskset` plus launcher `formal`
   command. No charge-dependent preparation occurs outside that clock.

A bounded runtime pass still cannot establish novelty. F-C04 requires the
actual complete joint primitive quotient and an independent family-lineage
review. F-B06 also requires that same native class's first nonzero
differential or exhaustive formal all-order survival certificate. A complete
negative answer or `unknown` receives no discovery/lift points. Later CI
cannot replace verification inside the bounded original run.
