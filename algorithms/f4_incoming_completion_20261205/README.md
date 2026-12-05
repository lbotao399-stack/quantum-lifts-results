# Complete F4 predecessor construction: third-jet summand

The prospective computation targets the entire **904-dimensional** summand
with one independent third jet and eleven first jets. It is part of the
10007-dimensional predecessor space for **L-C04**. The separate 9103-dimensional
summand with two exterior second jets remains necessary. The two incoming
images must eventually be combined in the same 3720-dimensional middle space.
No score gate is completed by a partial predecessor result.

The existing exact inventory is

```text
one third jet + eleven first jets:          904
two second jets + ten first jets:          9103
complete predecessor dimension:          10007
one second jet + twelve first jets:       3720
fourteen first jets:                       704
```

The native dotted-first weight is `(4,4,2,2,2)`, the Taylor contraction has
epsilon heights `(4,4,3,3)`, and the ordinary four-coordinate highest weight
is `(4,4,4,2)`. The original `X`, `Y`, `Z` conventions and the sign of the
archived third jet are unchanged. In particular, `Z` remains an independent
variable and is not replaced by its classical differential.

## Complete coefficients and exact action

`ThirdBatch` opens the unique third jet in each full26 trace product and
computes all four third-jet slots and all 52 native colour coefficients at
each first-jet assignment. It then computes all six second-jet slots and
all 52 colours of the classical action. Thus every recipe saves 208 source
and 312 action coefficients per point.

The source opening is identical to `OpenedThirdJet` in the published
`f4_native_checkpoint_20261204/third_jet.py`. The action uses its literal
commutator identity, with no change of normalization:

```text
Q0 Z_ijk = [X_i,Y_jk] - [X_j,Y_ik] + [X_k,Y_ij]
tr([X_i,Y_jk] M) = tr(Y_jk [M,X_i]).
```

Every source recipe also retains the six full word terms from the unchanged
`literal_trace.derivative`. These terms are an exact polynomial action oracle;
the sampled vectors are evaluations of that oracle, not a replacement for it.
The original Jacobi identity proves `Q0` squared vanishes. The evaluator checks
the corresponding exact zero at every assignment as an additional control.

The shared C++ cache computes only the even first-jet prefixes. Its exact
integer arithmetic and bounded binary64 accumulation are unchanged. The new
third-jet opening reduces after each individual matrix contribution, so its
number of Taylor terms does not enlarge the temporary arithmetic bound.
Each scalar-matrix update is bounded by `(p-1)^2+(p-1)`. Each commutator is
the difference of two dot products with 26 terms. Colour contractions have
676 terms and the unchanged native generator bound. All quantities remain
integers below the exact binary64 limit at primes 1009 and 1013.
There is no floating tolerance or numerical rank criterion.

## Frozen whole-summand trial

`third-plan.json` fixes 8192 deterministic full26 trace-product recipes and
eight first-jet assignments. The source frame has
`8 * 4 * 52 = 1664` coordinates. The recipe bank includes every marked trace
partition with a positive universal multiplicity bound. All 42 cases are
retained in the case table. Their bound sum is 2346; the connected case has
the two Pieri multiplicities 594 and 226. These bounds distribute work only;
they do not prove that traces span the F4 invariant space.

The run stops upon an order-904 nonzero minor, exhaustion of its entire bank,
or its registered cumulative 1800 CPU-second bound. It uses one worker and
at most 3 GiB address space. Each original recipe, its exact polynomial
action, every computed source/action coefficient, and the complete row-rank
checkpoint are retained. Resumption authenticates all code, native inputs,
recipe data, completed frame blocks and every completed row in a partial
block. The original build receipt is charged in full and copied into the run.

A rank below 904 is only a lower bound. If the trace bank fails to saturate,
full invariant networks involving the Albert cubic remain an unresolved
direction. Replacing full26 by the adjoint trace representation does not
repair that possible missing span, as explained in the separate adjoint
trace-reduction proof.

## Completed arithmetic controls

`third-controls.json` records three fixed trace-product patterns, two points
and two primes. All **6240** source/action coefficients agree with the
unchanged integer `OpenedThirdJet` oracle. Twelve separately expanded literal
derivative scalar checks and twelve `Q0`-squared checks also pass. The whole
control process used **13.589077502 CPU seconds**. These are disclosed
correctness controls, not a held-out discovery trial or a speed benchmark.

## Reproduction after the prospective checkpoint

Use the unchanged common build driver and a fresh build receipt:

```sh
python3 -B algorithms/f4_complete_source_20261205/build.py \
  --library /tmp/f4-third-words.so --receipt /tmp/f4-third-build.json

python3 -B algorithms/f4_incoming_completion_20261205/check_third.py \
  --library /tmp/f4-third-words.so --output /tmp/f4-third-controls.json

OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
python3 -B algorithms/f4_incoming_completion_20261205/run_third.py \
  --library /tmp/f4-third-words.so --build-receipt /tmp/f4-third-build.json \
  --controls /tmp/f4-third-controls.json --output /tmp/f4-complete-third --max-blocks 1

OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
python3 -B algorithms/f4_incoming_completion_20261205/run_third.py \
  --library /tmp/f4-third-words.so --build-receipt /tmp/f4-third-build.json \
  --controls /tmp/f4-third-controls.json --output /tmp/f4-complete-third
```

The first command in the actual trial will deliberately pause after one
complete 64-recipe block; the next invocation resumes the same registered
bank. A published completeness conclusion additionally requires independent
reconstruction of the selected order-904 minor. The shared native input and
Taylor convention assumptions remain explicit.

## Remaining two-second-jet direction

For the 9103-dimensional exterior summand, a complete basis need not be
identified using the entire 312-by-312 Hessian at each point. Fixing a generic
full first odd direction and retaining every coefficient of the second odd
direction gives 312 legitimate coordinate functionals of the full polynomial.
The skew identity removes at least one independent coordinate at each point,
so 30 such points provide at most 9330 independent functionals. Only an actual
order-9103 minor would certify success.

A practical evaluator would cache mixed words with one fixed odd insertion
separately from the even-word cache, retain both openings and their graded
signs, and include same-trace and separate-trace placements. It would be checked
against the original full Hessian row oracle. This is a proposed next
implementation, not a completed source basis or an incoming-rank result.
