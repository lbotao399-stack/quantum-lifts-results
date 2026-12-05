# Disjoint execution of the independent 195-row replay

The frozen normalized verifier completed rows 0 through 48 in one bounded
stage. `prefix.json` is an exact byte copy of that completed stage, explicitly
adopted by the new `PLAN.json`; its verifier and original plan remain frozen.
The two new worker jobs cover `[49,122)` and `[122,195)`. Each uses one CPU,
at most 3 GiB address space, and 500 soft CPU seconds per stage. Neither worker
changes any source recipe, native coefficient, projector, differential,
Cartan functional, image functional, or acceptance criterion.

The only change in `worker.py`, compared with the frozen normalized verifier,
is scheduling: it validates its fixed half-open interval, emits global row
indices, and never claims the global determinant. All 384 image values and
16 Cartan values are reconstructed for every assigned row. Its resumption
checks authenticate the entire completed prefix within that interval.

`join.py` authenticates the adopted prefix, both complete workers, every
inherited source pin, the normal-form proof and controls, and exact once-only
coverage of all 195 rows. It checks the selected 195 by 195 determinant using
standard-library modular elimination. A nonzero determinant gives a rational
rank lower bound through the original unchanged denominator argument.

The original production goal 196 remains unmet. This scheduling change does
not strengthen that goal or turn a partial incoming bound into a vanishing
theorem. It only permits the unchanged independent calculation to finish in
two disjoint processes with separate resource receipts.

CPU times are summed across processes. Per-phase wall times remain separate
because concurrent wall times overlap. The recorded maximum per-process RSS
is not asserted to be the simultaneous aggregate memory peak. Prior slow and
interrupted attempts remain separately archived.

Run the two jobs with the package's existing Python dependencies available:

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 algorithms/sp4_quantum_checkpoint_20261204/partition_replay/run_stage.py --partition 0 --stage 1 --soft-cpu 500
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 algorithms/sp4_quantum_checkpoint_20261204/partition_replay/run_stage.py --partition 1 --stage 1 --soft-cpu 500
```

They may run concurrently. Each continuation uses a fresh increasing stage
number and automatically resumes the corresponding fixed interval. The
launcher retains stdout/stderr, exact command, exit status, child resource
usage, and before/after checkpoint hashes for every process.

## Registered continuation and complete basis

The original second interval stopped cleanly after `[122,145)`. That exact
23-row prefix is now frozen as `checkpoint-part1-stage01.json`. The distinct
plan under `continuation3/` splits only its uncomputed tail into `[145,170)`
and `[170,195)`, while the original first interval continues unchanged. The
old plan and its partial receipt are preserved; its old join is not the final
acceptance path. The accepted final assembly commands are:

```sh
python3 algorithms/sp4_quantum_checkpoint_20261204/partition_replay/continuation3/join.py
python3 algorithms/sp4_quantum_checkpoint_20261204/partition_replay/export_complete_basis.py
python3 algorithms/sp4_quantum_checkpoint_20261204/partition_replay/archive_manifest.py
```

The complete-basis export additionally authenticates the independently
published boundary-rank-116 extension and the direct character replay
`9466 - 9155 = 311`. Its 116 boundary recipes and 195 joint-map recipes form
311 independent rational identities. The output `identity-basis-311.json.gz`
uses the original rational recipe conventions and records `complete=true`.
The finite-source and outgoing conclusions belong to the separate root
exact-sequence proof.
