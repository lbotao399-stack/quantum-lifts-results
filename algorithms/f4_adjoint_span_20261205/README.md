# F4 adjoint trace span: exact noncommutative audit

**Result:** every full ordered adjoint52 trace word reduces to a rational
sum of full native26 multitraces. This is true with noncommuting letters,
odd jet slots, and the original Taylor contractions. The proof needs both
native invariant generators **and** a universal-enveloping adjacent-swap
induction. A single-matrix trace identity alone would be insufficient.

The four unchanged native traces at degrees2,6,8,12 have exact Cartan
Jacobian determinant

```text
-504845270917949116228338634457088000000000000000
```

at original native Cartan coordinates `(1,5,25,125)`. Chevalley restriction,
the F4 invariant degree table, and equality of Hilbert series prove that
these traces generate all single-input invariant polynomials. Polarization
and adjacent-swap induction then prove the complete ordered-word statement.

| Exact validation | Result |
|---|---:|
| Native26 generator Jacobian | Nonzero integer above |
| Polynomial coefficient checks at degrees2 through14 | 1407 |
| Noncommuting ordered word checks | 6 |
| Odd-slot parity checks | 64 |
| Trace-index-only and missing-Koszul-sign shortcuts | Both rejected |
| Recorded process CPU | 1002155660 ns |
| Peak process RSS | 26083328 bytes |

Read [PROOF.md](PROOF.md) for all scope conditions and the full ordered
degree-four identity. [PLAN.json](PLAN.json) and
[REGISTRATION.json](REGISTRATION.json) were frozen before evaluation;
[RESULT.json](RESULT.json) contains exact coefficients, all native control
inputs, and the resource receipt. The planned maximum was one worker,
120 CPU seconds and1073741824 address-space bytes.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
python3 -B algorithms/f4_adjoint_span_20261205/verify.py
```

Replaying replaces only this packet's result receipt; the scientific
payload is deterministic and its SHA256 is
`14035a3fd7879225d43b77a41ea71a69adde8d27a6c932ebfb54f68d7458e5f4`.

**Finite-bank limitation:** a new adjoint row may extend a particular
incomplete sampled native26 bank. The theorem concerns the **complete**
native26 multitrace span. Neither that span's dimension nor saturation of
the704/3720/10007 native spaces is established. Albert cubic invariant
networks remain a separate direction. No score increase is claimed.

This supplies the missing reduction argument referenced by the frozen
`f4_incoming_completion_20261205/README.md`. It does not contradict the
adjoint input packet's statement that an adjoint trace is an allowed
literal invariant: the required reduction can contain multiple native
traces and commutators with nontrivial rational coefficients. No original
matrix, trace, or cochain is renormalized.
