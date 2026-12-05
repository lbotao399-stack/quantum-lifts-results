# F4 independent third-jet action checkpoint

This packet extends the native contraction oracle to the independent third
jet in the **904-dimensional predecessor summand**. For every actual supplied
trace recipe, it computes all **208 source coefficients** and all **312
classical-action coefficients** in the unchanged native F4 generators.
No complete basis or new score is asserted: **L-C04 remains open**.

The exact cyclic-opening identity and all twelve nilpotence terms are in
[PROOF.md](PROOF.md). The source third jet is independent. The code never
replaces it by a Jacobi image or calls a colour-selection decorator.
All fourteen labelled Taylor slots and their original epsilon alternations
are retained. The 52 native generators are exactly the pinned published
full26 representation, in its existing normalization.

## Fixed control and recovery

[plan.json](plan.json) fixes two existing public one-third-jet recipes,
two first-jet assignments and primes 1009/1013. The eight cases contain

```text
8 * (208 + 312) = 4160 complete native coefficients.
208 + 312 + 7 * (8 + 8) = 632 independent scalar coordinate checks.
```

All source and action coordinates are checked separately for the first
case. Eight coordinates of each type are checked for each remaining case.
Each case also compares the full original scalar source/action and checks
the action's second classical derivative against the proved Jacobi zero.
The action comparison first expands all six literal third-jet differential
terms and evaluates them through the original scalar trace implementation;
it does not call the new opened commutator formula.

The verification registration is deliberately described as a **post-development
correctness control**. Two recipes had passed small development checks before
registration. It is not an unknown-answer prediction, a Pro discovery trial,
or a measured performance gate. Every mathematical source and input read by
the run is authenticated in [registration.json](registration.json).

Every unit is checkpointed atomically. The run deliberately stops after two
opened cases and resumes with the full original schedule and a checked
checksum. Already-complete receipts are immutable. Total restarted process
CPU, including Python imports, is bounded by 600 seconds; address space is
bounded by 2 GiB; there is one worker. The scientific checksum omits timings
and checkpoint bookkeeping so that an independent fresh run can be compared.

From the repository root:

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B \
  algorithms/f4_native_checkpoint_20261204/run.py \
  --output /tmp/f4-third-jet-checkpoint.json --max-units 2
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B \
  algorithms/f4_native_checkpoint_20261204/run.py \
  --output /tmp/f4-third-jet-checkpoint.json
python3 -B algorithms/f4_native_checkpoint_20261204/verify.py \
  /tmp/f4-third-jet-checkpoint.json
```

For a fresh one-stage replay, use a different output path and omit
`--max-units`. Only Python and NumPy are required. The complete integer
native-generator file is already present in the pinned public input packet.

## Remaining complete-space obligations

The 208/312 coefficients refer to the full native variables of **one supplied
cochain**, not to an invariant cochain basis. A finite sample frame is never
assumed injective. The 904-dimensional third-jet space still needs a complete
basis, as do the 9103-dimensional two-second-jet predecessor space and the
3720/704 adjacent spaces. Their combined incoming action and every
homogeneous correction remain outstanding. The previous conditional
16-matrix Hessian experiment is left unchanged and unexecuted.

This checkpoint gives a directly reusable, restartable component of that
calculation and earns **zero points** by itself.

## Completed resumed run

[receipt.json](receipt.json) and the independent stdlib
[verification.json](verification.json) record complete success:

| Exact count | Result |
|---|---:|
| Complete native source/action coefficients | 4160 |
| Independently expanded scalar-coordinate comparisons | 632 passed |
| Full generic source/action comparisons | 16 passed |
| Nilpotence evaluation controls | 8 passed |
| Atomic work units | 640 |
| Deliberate interruptions followed by resume | 1 |
| Total restarted process CPU seconds | 122.875684064 |
| Peak resident memory, bytes | 46059520 |

Scientific SHA256:
`2354193b3582757833ca2c14b897d63c695ec9c179fa6b27fa708f2875aec2d3`.
These measurements concern this exact bounded correctness control. They do
not establish a CPU/memory speedup or the cost of a complete F4 basis.

`check_checkpoint.py` separately corrupts a scientific coefficient, then a
schedule prefix with a recomputed checksum. The runner rejects both before
evaluation and leaves the attempted input unchanged. Results are retained
in [checkpoint-controls.json](checkpoint-controls.json).
