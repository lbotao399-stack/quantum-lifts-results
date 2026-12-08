# Independent review of the complete third-jet coefficient oracle

Date: 2026-12-04, Asia/Shanghai.

**Accepted as an exact recipe-level contraction algorithm and a completed
bounded control. L-C04 remains open; this checkpoint earns zero points.**

The reviewer inspected `third_jet.py`, `run.py`, `PROOF.md`, the frozen plan
and source hashes, the inherited opened-gradient and literal-trace engines,
and the receipt and recovery checkers. A fresh one-stage calculation rebuilt
all outputs without importing the saved coefficient arrays.

## Exact algebra and complete coordinates

The input has one independent even third jet and eleven first jets in total.
For a multitrace recipe the eleven first jets are distributed between the
ordered marked matrix word and spectator traces. Moving the third jet to
the cyclic end and its trace to the first position introduces no graded
sign. The labelled-slot validator and epsilon masks retain every original
Taylor alternation.

For the opened matrix belonging to each triple, the three terms in its
classical action have signs `+,-,+`. Trace cyclicity gives, respectively,
the coefficients

```text
M X_i - X_i M,
-M X_j + X_j M,
M X_k - X_k M
```

of `Y_jk`, `Y_ik`, and `Y_ij`. This matches each of the six uncontracted
terms of the native `Q0 Z_ijk` rule. The implementation accumulates these
terms over all four triples into all six pair matrices before contracting
with every one of the 52 unchanged native generators. It therefore returns
all `4*52=208` source and `6*52=312` action coefficients of each supplied
recipe. It does not restrict colour directions or replace the third jet
by a differential image.

The displayed twelve terms of `Q0^2 Z_ijk` cancel in six pairs as a free
noncommutative polynomial. First jets are closed, so the same identity
holds with every ordered matrix word and spectator trace. The numerical
nilpotence checks are controls of this identity, not its justification.
All matrix factors are reduced modulo the registered prime; the fixed
26-dimensional matrix products, 676-entry contractions, and native
generator bounds fit signed 64-bit arithmetic. No floating matrix operation
or normalization change enters these coefficient calculations.

## Fresh verification and deliberate restart

The saved two-stage run and the fresh one-stage run both pass the separate
stdlib receipt checker and have the identical mathematical digest

```text
2354193b3582757833ca2c14b897d63c695ec9c179fa6b27fa708f2875aec2d3
```

Both runs rebuild all **4160** native coefficients. All **208 source and
312 action coordinates** in the first case agree with the independent
scalar evaluation; the seven remaining cases supply another **112**
prespecified coordinate comparisons. All **632** coordinate comparisons,
**16** generic scalar comparisons and **8** nilpotence evaluations pass.
The controls are nontrivial: every source and action coordinate in the
first case is nonzero modulo its prime.

The scalar action checker expands all six native differential terms before
using the original scalar evaluator. It does not call the new opened
commutator calculation. It shares the pinned native generators and Taylor
conventions, so this is independent verification of the new coefficient
operation, not a second derivation of F4 representation theory.

| Receipt | Stages | Process CPU recorded at final checkpoint | Peak RSS |
|---|---:|---:|---:|
| Published resumed run | 2 | 122.875684064 seconds | 46059520 bytes |
| Fresh reviewer run | 1 | 114.247234986 seconds | 46534656 bytes |

The enforced whole-process caps are 600 CPU seconds and 2 GiB address
space. The displayed CPU values are the runner's final-checkpoint readings;
final JSON-writing/printing overhead is covered by the process cap but is
not separately timed. These are correctness/recovery receipts and support
no measured speedup or new-discovery claim.

Fresh replay command:

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B algorithms/f4_native_checkpoint_20261204/run.py --output FRESH.json
python3 -B algorithms/f4_native_checkpoint_20261204/verify.py FRESH.json
```

The published receipt SHA256 is
`ea88804d47b8b7e53d4f86d1346d051d0f13f90bf08a88370be3b27442c36ec5`;
the fresh review receipt SHA256 is
`cc93627c2d91dcf3e1194f86fdc46909dfe4261ee5918348375b6c3842dd12d4`.
Their scientific arrays and prescribed comparison records agree exactly.

The reviewer independently reran both corruption controls against the
fresh receipt. Altering a scientific coefficient fails the payload checksum;
altering the unit sequence while recomputing a valid checksum fails the
frozen-prefix check. Both exit with status 1 before evaluation or mutation
of the submitted checkpoint. The producer's deliberate two-unit stop and
resume is retained and agrees with the fresh uninterrupted calculation.

## Accepted limit

The complete variables of one supplied cochain are retained. This is not
a complete invariant basis or an injective sample frame. The 904-dimensional
third-jet predecessor space, 9103-dimensional two-second-jet predecessor
space, and 3720/704 adjacent spaces still need their complete bases and
combined exact action. The complete incoming rank and all homogeneous
freedom remain unresolved. Neither L-C04 nor a dependent solver gate is
closed by this checkpoint.
