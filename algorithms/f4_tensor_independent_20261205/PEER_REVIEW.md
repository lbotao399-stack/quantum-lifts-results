# Independent peer review of the literal integer Albert oracle

Date: 2026-12-05. Reviewer: a separate agent from the producer and integer
oracle author. The review reads the frozen code and validates its formulas;
it does not relabel correctness controls as a completed production replay.
No producer, runner, plan, or previously frozen source was edited.

## Verdict

The reviewed C++ scalar/forward-dual and full integer-gradient implementations
use the complete literal four-cubic network and the original native tensors.
Their tensor-axis conventions, transposed left action, join permutation,
matrix derivatives, commutator adjoints, and 208+312 native coordinate
contractions are correct. The fixed primes permit exact bounded integer
arithmetic throughout. There is no finite-colour projector or selected colour
subspace in the reviewed construction.

This is a genuinely separate implementation from the producer's binary64
BLAS contractions and generic `Tape.backward`: rational sparse corner
construction, explicit unsigned-integer tensor loops, and explicit
epsilon-four/epsilon-three derivatives replace those mechanisms. The
mathematical graph, native matrices, cubic, metric, candidate recipes and
evaluation seeds are necessarily shared inputs and are disclosed as such.

The full selected-row replay was **still running** when this review was
written. Its final `passed`, completed candidate/point coverage, input hashes,
resource accounting and rank certificate must be inspected before a claim of
complete independent certification. This review itself asserts no rank or
new score.

## 1. Pins and original input tensors

The reviewer independently authenticated all8 entries in `REGISTRATION.json`,
all6 entries in `REVERSE_CONTROL_REGISTRATION.json`, and all106 entries in
`full-replay-first48-registration.json`; every hash matched the current file.
The native cubic's294 nonzero entries were separately checked under every
permutation of their three indices; all agree.

Reviewed principal source hashes:

| File | SHA256 |
|---|---|
| `forward_dual.cpp` | `c2e5685b961ad6d21ee19dd4d1d7380dfb30854cd018de986aded95ec7f05531` |
| `integer_reverse.cpp` | `6d5704d3f177f14b8b33f45a29462c1db74b400ccc3f322af28aabba37172aef` |
| `oracle.py` | `3f05e19afabe85223a35d822e25bb9de5bfca5c3aa440e53d5a473f84172a93a` |
| `check.py` | `c5edb82fb71c22f48d0a250e03e1291906df6379f7049cf0248280493d578dee` |

`rational_corners()` reconstructs the full metric over the rationals, inverts
it by exact Gauss elimination and checks all676 entries of its inverse
identity. Its lower tensor is exactly the contraction of two unchanged
cubics with one original inverse metric. It raises all four free indices
with that same inverse metric. There is no scalar division by the cubic
metadata28/3. Reducing these rational tensors modulo1009 or1013 is legitimate:
the integral original metric has determinant3, so its inverse and every
network coefficient have denominators supported only at3.

The producer constructs the same tensors through different dense modular
contractions. Equality of all `2*26^4=913952` corner coordinates is explicitly
tested in the forward-dual controls. The native52 colour generators remain
the original26-dimensional matrices; the number52 here counts the Lie
algebra basis, not a substitution of the adjoint representation.

## 2. Integer bounds

Every tensor or matrix operand in the C++ kernels is reduced to a residue in
`[0,p-1]` before the next operation. The largest allowed prime is1013.

| Complete unreduced contraction | Integer upper bound |
|---|---:|
| One tensor-axis output: `26*(1012)^2` | 26627744 |
| Forward tangent axis output: `52*(1012)^2` | 53255488 |
| One matrix-gradient entry: `26^3*(1012)^2` | 18000354944 |
| Full scalar contraction: `26^4*(1012)^2` | 468009228544 |
| Full scalar directional derivative: `2*26^4*(1012)^2` | 936018457088 |

The first two bounds are strictly below `2^32`. The last three are strictly
below `2^64`. The forward tangent accumulation has two products per old-axis
index and uses the second bound, not the first. C++ integer promotions do
not lose a product: each individual uint32 product is at most1024144, and
the two-product addition is at most2048288 before accumulation.

Every commutator is evaluated in signed64 arithmetic before modular
reduction. Even the conservative four-product-per-index forward derivative
bound `4*26*(1012)^2=106510976` is below `2^63`. Modular signed additions
remain between0 and`2p-1` before one conditional subtraction. The final
Python contractions use int64 native matrices and int64 modular gradients;
their676-entry sums also remain far below the signed64 limit. No floating
point participates in this independent oracle's graph evaluation or rank.

These inequalities follow from the fixed allowed dimensions and primes,
not from observed small values in selected tests. `integer_reverse.cpp`
fixes26 and explicitly rejects unregistered primes.

## 3. Tensor-axis, transpose and join conventions

In `apply`, the matrix row is the new axis index and its column is the old
axis index. The other three indices retain their positions. This equals the
producer's `moveaxis`, matrix multiplication and inverse move operation.

Both kernels first form the literal commutator `[X_i,X_j]`. The left half
then uses its transpose. They do **not** substitute `[X_i^T,X_j^T]`, which
would have the wrong sign. The remaining left first-jet operators are also
transposed. The right half uses the untransposed operators.

For left index tuple `digits`, C++ places `digits[r]` at right position
`join[r]`. This is precisely the entry selected by NumPy's
`right.transpose(join)`. The join is checked to be a permutation, so
`seed_left[k]=right[q]` and `seed_right[q]=left[k]` give both complete
contraction covectors. No accumulating multiple entries at one right
position is required. The existing candidate17 control uses the
non-involutive join `[2,3,1,0]`, so it already checks a case where confusing
the join with its inverse would be detectable.

All12 epsilon-four terms and all6 epsilon-three terms are present with the
same parity of the recorded permutations. Repeated middle axes are allowed;
the code preserves chronological matrix application on those axes.

## 4. Exact derivatives and the independent middle source

For an axis operation, differentiating its coordinate sum with respect to
the old tensor applies the transpose matrix to the output covector.
Differentiating with respect to the matrix contracts the output covector
with the old tensor over the other three indices. `matrix_derivative`
implements all `26^3` terms of each of the676 matrix entries.

`half_derivative` writes these two rules explicitly at each of the three
epsilon-three operations, accumulates the complete middle covector, and
then writes them at each of the epsilon-four operations. It retains every
contribution to each of the four first-jet and six commutator matrices.

The left matrix covectors are transposed back only after this derivative
with respect to the already transposed operators. For a full entrywise
commutator covector `G`, the original-coordinate gradients are exactly

```text
d/dX_i: [G, X_j^T]
d/dX_j: [X_i^T, G]
```

These formulas follow by expanding all four terms in
`d(X_i X_j - X_j X_i)` and matching the coefficient of every matrix entry.
The C++ implementation uses precisely these brackets and adds the direct
first-jet derivatives from both halves.

The middle preimage is a different object: it replaces only the left
commutator occurrence with the corresponding independent odd second jet.
The left half is linear in that occurrence, so its six left commutator
covectors are exactly the six polynomial coefficients of this source.
The code correctly exports `dl[4+pair]` alone here, after undoing the left
transpose; it does not erroneously export the sum of left and right
commutator derivatives. Inserting the six original commutators recovers
the terminal polynomial by the coefficient-one free-word `Q0` identity.

Finally `oracle.py` contracts every matrix coefficient with every original
native generator, by entrywise contraction in the original coordinates.
No inverse Lie-algebra metric is needed for differentiation with respect to
the original generator coefficients. It returns all `4*52=208` terminal
derivatives and all `6*52=312` middle-source coefficients per point. Five
points retain1040 and1560 entries respectively. These sources have one odd
second jet; there is no omitted second odd variable or implicit restriction
to one colour direction.

## 5. What the controls and replay establish

The four frozen controls use candidates0 and17 at both1009 and1013. Their
scalar values match across the producer, separate integer forward-dual
kernel, and separate explicit integer reverse kernel. All208 terminal and
312 preimage coordinates match between the producer and integer reverse
kernel in each control. The independently propagated forward tangent
matches the contraction of the208-coordinate gradient with its registered
direction.

The forward-direction check alone is **one scalar check on the gradient**;
it does not independently reconstruct all208 entries or any of the312
preimage entries. Full-coordinate certification comes from the complete
integer reverse reconstruction, its explicit derivative proof above, and
the subsequent row-by-row replay. Sharing the native input tensors and
candidate definitions is an explicit input assumption, not a shared
producer differentiation implementation.

`replay.py` freezes the selected source-row metadata and hashes before
evaluation. It authenticates both compressed and raw row payloads. For
every listed point it compares all208+312 coordinates and the scalar,
records both full-vector hashes, and atomically persists the completed
point. A mutable producer receipt is not needed for subsequent checks:
the registration retains the actual snapshot rows and their payload hashes.

The process cap is enforced per invocation. The1200 CPU-second whole
validation allowance in `FULL_REPLAY_PLAN.json` must additionally include
all relevant compilation, correctness controls and replay invocations under
the declared accounting policy. The runner does not automatically debit a
shared cumulative balance across separate invocations. A later suffix run
must preserve the stopped prefix and its costs and must not retrospectively
relabel a resource-capped run as complete.

The original543 native rows are explicitly reused from their preceding
independent certificate. They are not claimed as freshly recomputed here.
Every newly claimed row must be covered in the final independent receipt;
a valid prefix does not verify an uncovered suffix.

## 6. Characteristic-zero rank inference and remaining obligations

Each retained graph is an actual rational native cochain with allowed
denominators. A nonzero minor of its evaluation/derivative matrix modulo1009
therefore proves a nonzero rational minor and independence of the complete
underlying polynomials. This implication requires no injectivity claim for
the sampled frame on an unconstructed ambient space.

The final rank claim still needs the actual selected original rows,
derivative-column positions, exact nonzero minor/inverse certificate,
coverage by the original543 certificate and new independent replay, and
complete resource/failure records. A lower bound below704 does not prove
the complete terminal frame injective. Neither full terminal independence
nor this kernel review alone constructs the3720-source action or closes
L-C04. No score-bearing claim is made by this review.

No additional native control was run by this reviewer: the existing
noncommuting and non-involutive-join controls already address the concrete
coordinate risks, and the full replay is the decisive remaining check.
