# Independent review of the complete native adjoint input

Accepted as a complete 52-dimensional adjoint representation in the
unchanged original 52-generator basis. This review makes no invariant-bank
completeness, terminal-rank or scoring claim.

I read `build.py`, `verify.py` and the proof before execution. The producer
selects an invertible coordinate minor of the faithful native 26-dimensional
matrices, solves each bracket over the rational numbers, and reconstructs
every entry of every original commutator. Selecting matrix entries for this
coefficient recovery changes no Lie-algebra basis: all 52 original native
generators remain and the reconstruction checks all 676 matrix entries.

The adjoint matrix convention is correct. Column `b` of matrix `a` contains
the original native coefficients of `T_a T_b - T_b T_a`. The independent
checker treats every declared rational denominator exactly. If it clears a
common denominator internally, both sides of the adjoint bracket identity
carry that denominator squared; it does not identify the cleared array with
a renormalized physical generator. The saved representation is the original
rational representation. In the actual result its common denominator is one.

The native trace form is exactly `Tr26(T_a T_b)`. Its nonzero determinant and
the full skew-adjoint identities are checked without rescaling the form.
This supplies the invariant nondegenerate form needed for the ordinary
transpose-reversal trace identity. No colour-subspace idempotent is read,
constructed or executed by these sources.

I executed the frozen producer and independent stdlib checker during the
terminal-bank stage pause. The producer reports 1,196 nonzero integral
adjoint entries and 814,843,948 process CPU nanoseconds. The checker reports
6,182,362,510 process CPU nanoseconds, with all of the following passing:

| Independent check | Complete entry count |
|---|---:|
| Native 26-dimensional commutator reconstruction | 1,827,904 |
| Full 52-dimensional adjoint bracket identity | 7,311,616 |
| Unscaled native trace form | 2,704 |
| Invariant-form identities | 140,608 |
| Traceless adjoint matrices | 52 |

The generated file SHA-256 is
`73891f9975628604fa96c5049cb56f9cb77252f8e68bd48e8f60692f89b012e6`.
Its scientific payload SHA-256 is
`6f4239cfd07749013640aa0281d5f2fee55060cc06df8dae31dbef8aac07b544`.

The producer and checker share only the pinned original native input and the
stated matrix convention. The checker uses separate dense integer products
and direct entrywise reconstruction, rather than the producer's sparse
coordinate solver. No candidate terminal trace was evaluated in this input
construction or review.
