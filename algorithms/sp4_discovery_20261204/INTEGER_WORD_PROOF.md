# Exact integer-word reuse in the registered Sp(4) construction

This is an implementation change inside the existing registered native task.
It supplies no new score, no Pro-budget claim and no measured end-to-end
performance claim. The same cochain bases, native trace normalization, point
seeds, complete coordinate frames and whole-row Chinese-remainder proof are
retained. The independent verifier still contracts the native matrices
separately modulo every required prime.

## Signed integer word values

Every native defining matrix is 8 by 8, obeys the full symplectic Lie-algebra
condition and has integer entries with absolute value at most two. At a fixed
frame point, a trace word of `length` letters and exterior degree `degree`
has the coefficient bound already used by the native solver,

```text
degree! * (4*rank)^length.
```

There are at most `8^length` colour-index choices after taking all traces,
each product of matrix entries has absolute value at most `2^length`, and
an exterior coefficient has at most `degree!` contributing orderings. For
multiple traces, distributing the exterior indices and taking the product
of the separate factorials gives the same total `degree!` bound.

The literal evaluator builds each trace by appending one native letter.
Every intermediate prefix has no more letters or exterior degree than the
complete word. Its partial sum of absolute terms is bounded by the same
quantity, before any possible cancellation. Scalar multiplication between
completed traces obeys the same factorial count. Therefore the bound applies
to every multiplication and accumulation in the signed 64-bit word kernel.
For the source and target of this registered task:

```text
4! * 16^11 = 422212465065984
5! * 16^12 = 33776997205278720
2^63 - 1  = 9223372036854775807.
```

Both complete word bounds are strictly below the signed 64-bit maximum.
`integer_word_zero.py` verifies the bound, actual length and exterior degree
before invoking `integer_word_frame.cpp`. The C++ implementation has exactly
the original signed exterior-product tables, native matrix multiplication,
trace order and prefix sharing. Its `residue` operation is the identity,
because its arguments and results have just been bounded over the integers.
It receives the signed integer matrices, not their modular residues.

## The cochain sum still uses every CRT prime

A rational cochain is first multiplied by its positive common denominator,
as in the original solver. The bound for its integral coordinate is

```text
(sum of absolute integer trace coefficients) * degree! * (4*rank)^length.
```

That bound can exceed signed 64-bit range. The new code therefore does not
sum the full integral cochain in signed 64-bit arithmetic. It reduces each
exact word value modulo every prescribed prime, multiplies the reduced sparse
coefficient matrix and checks every resulting row coordinate. The existing
per-row bound

```text
(number of nonzero trace coefficients) * (prime-1)^2 < 2^63
```

is checked before each sparse modular multiplication. All listed modular
checks are actually executed. The only work shared across primes is the
exact, bounded contraction of the native trace words.

The product of the actual checked primes must exceed twice the whole-row
integer bound. Each zero residue then certifies that the corresponding
integer coordinate is exactly zero. The complete frame has already reached
its independently computed character dimension with a nonzero modular
minor. Its rational evaluation map is therefore injective. Zero on all its
coordinates proves the entire native polynomial identity over the rationals.
No sampled numerical zero alone is used.

## Complete validation control

The first source jet-type block contains 262 formal cochains and 255 finite
cochains. Its seven complete finite identities supply 1785 coordinates at
each of four primes:

```text
1000003, 1000033, 1000037, 1000039
product = 1000112004278059472142857
whole-row bound = 31387274653005250560
2 * whole-row bound = 62774549306010501120.
```

The complete new integer replay reproduced every one of those modular zero
checks. It evaluated 436860 word coordinates once and separately compared
1280 native coordinates with the independent NumPy implementation. The
control runner then added a certified finite-basis cochain to one identity.
The corrupted copy was rejected modulo 1000003, with 40 nonzero coordinates
already in its first sample. These are validation results for one full
block; the final certificate still requires all registered blocks.

The original modular construction was intentionally interrupted before its
first incomplete large source frame. All three completed source blocks and
their 50 exact identities were retained. The continuation uses the same
mathematical input. Its interruption receipt explicitly distinguishes
recorded resource observations from unavailable final CPU accounting. It
is not a performance benchmark.

## Reproduction commands

The first command builds the complete formal input; the second constructs
all finite frames and exact source identities from those fresh inputs.
Their work directories are separate so they may run on two processors
without overwriting progress records. The third command runs the positive
and deliberately corrupted full-block controls.

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python -B algorithms/sp4_discovery_20261204/construct_omega.py --workdir FORMAL_WORK --through formal
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python -B algorithms/sp4_discovery_20261204/integer_omega.py --formal-workdir FORMAL_WORK --workdir FRAME_WORK --frames-only
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python -B algorithms/sp4_discovery_20261204/validate_integer_backend.py --formal-workdir FORMAL_WORK --frame-workdir FRAME_WORK --output-workdir CONTROL_WORK
```

The definitive fortuity result additionally needs the complete finite
outgoing action, rationally closed representatives, complete separating
functionals and independent verification. An additional primitive-family
claim needs the full proper-product, descendant and prior-family quotient.
None of those conclusions follows from this implementation note alone.
