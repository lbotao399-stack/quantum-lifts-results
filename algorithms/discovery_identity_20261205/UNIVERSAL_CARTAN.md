# Exact universal Cartan coordinates for the identity complex

`universal_cartan.py` maps every term of a complete native Sp trace
polynomial to exact symbolic Cartan coordinates. It neither samples a
finite frame nor assumes finite-rank Cartan injectivity. The original
native coefficients and all graded signs are preserved.

## Representation and exact arithmetic

The input is the existing sparse dictionary

```python
{tuple_of_native_traces: integer_or_rational_coefficient}
```

Each native letter remains `(a,b,theta)`, and its odd parity is
`(1+len(theta)) mod 2`. A returned coordinate is a sorted product of
positive-colour power sums. Each factor is encoded by its sorted tuple of
the same native letters.

The exact rules for one trace are:

1. An odd-length trace restricts to zero, because its two paired diagonal
   colours have coefficients `1` and `(-1)^Y`.
2. A repeated identical odd letter in a single colour gives zero.
3. Sorting the remaining letters gives one minus sign for each inversion
   between two odd letters.
4. Every surviving even-length native trace contributes the literal
   coefficient **2**, from the positive and negative diagonal colours.

The resulting factors themselves supercommute. Sorting two odd factors
gives a minus sign, and two identical odd factors give zero. Therefore the
coefficient of a surviving product of `k` native traces contains the
original `2^k`. This is not a replacement trace normalization: that factor
is present explicitly in the returned coefficient. Empty multitraces map
to the unit; empty individual traces are rejected because their value
would depend on a specified colour count.

No floating-point arithmetic is used. Integer or rational input
coefficients remain exact. A caller using an already registered prime may
reduce the exact result afterwards.

```python
from universal_cartan import cartan, joint_image

cartan_coordinates = cartan(native_polynomial)
complete_joint_coordinates = joint_image(native_polynomial, native_q0)
```

The second function tags the direct-sum coordinates by `"Q0"` and
`"Cartan"`. Omitting those tags would be wrong: a tuple spelling a native
trace word may also spell a Cartan power-sum product, even though they are
different coordinate spaces.

## Why these coordinates are useful for fortuity

The differential of every native letter is a signed colour commutator.
On diagonal supercommuting matrices each such commutator vanishes with
its original Grassmann signs. Consequently

```text
Cartan(Q0 X)=0
```

as an exact symbolic polynomial, for every native cochain `X`.

The complete stable connected-cohomology theorem and the graded
symmetrization argument are reviewed separately in
`REVIEW_STABLE_REVERSAL.md`. They imply injectivity from **formal stable**
Sp cohomology to the universal Cartan power-sum algebra. One way to see the
absence of universal colour relations is to take a purported relation and
its largest trace count. Coefficients supported on that many distinct
positive colours isolate each product of power-sum monomials; the surviving
permutation factors are nonzero in characteristic zero. Repeated odd
factors have already been removed by the exterior relation. This argument
does not fix the number of colours and does not assert injectivity at a
given finite rank.

For the existing formal complex `C` and finite identity subcomplex `I`,
the complete identity polynomials at length `Y+1` therefore obey

```text
ker(Q0,Cartan) on I^(Y+1) = I^(Y+1) intersect Q0(C^Y).
```

Taking the quotient by the complete image `Q0(I^Y)` gives the usual
fortuitous quotient. Its exact dimension is

```text
dim ker((Q0,Cartan) on I^(Y+1)) - rank(Q0 on I^Y).
```

Thus the large universal boundary matrix can be replaced by two maps on
the finite identity spaces, once the complete identity bases and the
stable theorem are established. No source identity, correction direction,
or target word is dropped.

This is a quotient and obstruction computation. A positive class still
requires its actual formal preimage, exact finite closure, and a complete
non-exactness/fortuity certificate. The separate `exact_preimage.py` owns
that construction. Primitivity, novelty and quantum survival require their
own complete tests.

## Rank certificates remain exact

Nonzero minors modulo a prime are characteristic-zero **lower bounds**.
If the lower bound on `rank(Q0 on I^Y)` plus the lower bound on the joint
map exhausts the complete dimension of `I^(Y+1)`, the zero quotient is
proved because `Q0(I^Y)` lies in that joint kernel. If they do not exhaust
the dimension, a positive quotient is not inferred from the deficit alone.
Exact rational upper bounds or independent matching certificates are
still necessary. Two equal modular ranks are not by themselves a rational
rank proof.

## Frozen complete implementation controls

Public freeze `6185e983adf222a1bc21e2586cd8a55f8827e3b4` contains the
implementation, verifier and `CARTAN_CONTROL_REGISTER.json` before execution.
The separate verifier evaluates actual paired diagonal entries using its
own dictionary exterior multiplication, without using the producer's
sorting/sign routine for that evaluation.

| Complete declared domain | Exact count |
| --- | ---: |
| Ordered length-two/three single traces on all 17 degree-one/two letters | 5202 |
| Ordered products of two length-two traces on all 5 degree-one letters | 625 |
| Literal paired-diagonal/exterior comparisons at Sp(3) and Sp(4) | 11654 |
| Symbolic `Cartan(Q0(word))=0` checks | 5827 |
| Nonzero symbolic input restrictions | 786 |

Every input also passes invariance under the complete native cyclic,
reversal and multitrace canonicalization. `cartan-controls.json` records
`passed: true`, the literal-evaluation hash, all source hashes,
`825217451` CPU nanoseconds, `825893371` wall nanoseconds and `17301504`
bytes peak process RSS. These are implementation controls, not a complete
discovery performance benchmark.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B \
  algorithms/discovery_identity_20261205/verify_universal_cartan.py \
  --registration algorithms/discovery_identity_20261205/CARTAN_CONTROL_REGISTER.json \
  --out /tmp/cartan-controls.json
```

The helper and these controls alone earn zero score points.
