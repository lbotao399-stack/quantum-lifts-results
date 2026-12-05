# Full native F4 adjoint input

This packet derives the complete 52-dimensional adjoint representation over
the rational numbers, in the original order and normalization of all 52
generators of the pinned native 26-dimensional representation. The resulting
52 matrices have **1196 nonzero integer entries**; their common denominator
is **1** and the largest absolute entry is **4**.

`adjoint52.json.gz` contains sparse entries `[c,b,numerator,denominator]` in
matrix `a`: the coefficient of the original generator `c` in the commutator
of original generators `a` and `b`. To evaluate a point, use the same 52
native coefficients as before. For a prime, reduce each rational entry by
multiplying its numerator by the inverse of its denominator. No basis or
trace-index conversion is involved.

The exact original-coordinate minor has determinant **1**. The unchanged
trace form `Tr26(T_a T_b)` has determinant
**1952742179632648180960375487281873152836427055104**. Its nondegeneracy and
all invariance equations are checked over the rationals.

| Independent operation | Complete count |
| --- | ---: |
| Original 26-dimensional commutator entries | 1827904 |
| Adjoint 52-dimensional commutator entries | 7311616 |
| Original trace-form entries | 2704 |
| Trace-form invariance equations | 140608 |
| Adjoint trace-zero checks | 52 |

The producer used **814843948 CPU ns** and **12451840 bytes** peak RSS. The
separate standard-library checker used **6182362510 CPU ns** and **13631488
bytes** peak RSS. The input/source plan was frozen before execution. A
second agent read both implementations and proof, ran the frozen scripts,
and wrote `INDEPENDENT_REVIEW.md`.

```sh
python3 -B algorithms/f4_native_checkpoint_20261204/adjoint_native/build.py
python3 -B algorithms/f4_native_checkpoint_20261204/adjoint_native/verify.py
```

The scientific payload SHA-256 is
`6f4239cfd07749013640aa0281d5f2fee55060cc06df8dae31dbef8aac07b544`.
The compressed input file SHA-256 is
`73891f9975628604fa96c5049cb56f9cb77252f8e68bd48e8f60692f89b012e6`.
Replays retain the same mathematical payload; resource metadata can differ.

This is representation input for future literal adjoint-trace candidates.
No terminal candidate bank has been evaluated here, and no invariant-space
completeness or score increment is claimed. Any later native evaluator and
candidate trial require their own frozen sources and validation.
