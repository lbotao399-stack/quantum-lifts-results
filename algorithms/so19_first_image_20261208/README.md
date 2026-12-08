# SO(19) fifth-order source: complete first-image relation inventory

Date: 2026-12-08, Asia/Shanghai.

**New exact result:** the full first-image channel of the original SO(19)
determinant-power-five ancestor of `S^10` has **59169** stable ordered
coordinates. Its complete spin/flavour-singlet finite-relation inventory is
**195 predecessor relations and 81 terminal relations**, distributed over
the ten Taylor types below. Only four types have nonzero finite relations.

**The complete first image and its quotient have not been decided.** The
numbers below are representation dimensions, not differential ranks. This
supporting calculation earns no point and leaves L-D05 open.

The computation was registered before execution in
[REGISTER.json](REGISTER.json), remotely sealed at
[`9e34a8844efccbfb967e6f2f689fef9368caf2ad`](https://github.com/lbotao399-stack/quantum-lifts-results/commit/9e34a8844efccbfb967e6f2f689fef9368caf2ad).
The scientific baseline is
[`f211a54107d2d44128538bf445f293837640762a`](https://github.com/lbotao399-stack/quantum-lifts-results/commit/f211a54107d2d44128538bf445f293837640762a).

## Complete native channel

The unchanged source parameters are `N=19,p=10,r=5`. Its native leading
weight is `(5,5;5,5,5)`, with length 24. The original Pfaffian relation has
degree 23 and first-jet length 25. Its six ordered single odd markers and two
unmarked mixed double paths are kept in the original normalization.

The first image has dotted-first weight `(6,6;4,4,4)` and length 24. The
complete stable quotient by adjacent classical supercommutators has 249
allowed even-length trace generators at or below this weight. The generating
series retains arbitrary powers of even generators and at most one copy of
each odd generator. Exact coefficient multiplication gives

\[
\dim\bigl(\text{complete stable ordered weight}\bigr)=59169.
\]

The same independent counting implementation gives 257 in the existing
third-order control weight `(4,4;2,2,2)`, with 53 trace generators. The new
59169 count retains the **whole balanced weight**; it is not a singlet slice
and does not remove finite-colour relations.

## Every Taylor type and its exact relation dimensions

The two odd dotted species give the ordinary gauge-tensor partition
`(2,2,2,2,2,2)`. The three scalar flavours give `(4,4,4)`. Direct enumeration
of every Littlewood--Richardson tableau decomposes their product into ten
partitions, each with multiplicity one. Transposition gives the Taylor
partitions used by the pinned parity-shifted character implementation.

| Taylor partition | Predecessor relations, length 23 | First-jet relations, length 24 |
|---|---:|---:|
| `(9,6,3,3,3)` | 0 | 0 |
| `(9,7,3,3,2)` | 0 | 0 |
| `(8,6,3,3,3,1)` | 13 | 6 |
| `(9,8,3,3,1)` | 0 | 0 |
| `(8,7,3,3,2,1)` | 0 | 0 |
| `(7,6,3,3,3,2)` | 82 | 25 |
| `(9,9,3,3)` | 0 | 0 |
| `(8,8,3,3,1,1)` | 0 | 0 |
| `(7,7,3,3,2,2)` | 10 | 8 |
| `(6,6,3,3,3,3)` | 90 | 42 |
| **Complete sum** | **195** | **81** |

In particular,

\[
13+82+10+90=195,\qquad6+25+8+42=81.
\]

The separate direct induced-character calculation of the entire
spin/flavour-singlet first-jet relation space also gives exactly 81. This
independently checks the sum of the ten-type decomposition. The full tables,
all tableau reading words, all cycle-type character values, and exact hashes
are retained in [complete-taylor-inventory.json](complete-taylor-inventory.json).

The selected type `(6,6,3,3,3,3)` accounts for only 42 of the 81 relations.
Spin/flavour covariance alone does not justify discarding the other 39.
Using just the `90 -> 42` block requires a proved full Taylor-covariant
identification of the actual map, including its allowed corrections.

The fifth-order ancestor itself has the selected Taylor type
`(5,5,3,3,3,3,3)`. Fresh exact character sums give 4322 finite relations at
source length 24 and 1241 at first-jet length 25. Neither is a native map rank
or a source cohomology dimension.

## What the next actual solve must do

The small relation dimensions provide a concrete route past ambient dense
expansion. Construct complete native relation recipes and their action in
all four nonzero blocks:

\[
13\longrightarrow6,\quad82\longrightarrow25,
\quad10\longrightarrow8,\quad90\longrightarrow42.
\]

Each arrow is the still-uncomputed classical action between complete
finite-relation spaces. A character count alone does not construct any arrow
or establish its rank. The source image must then be compared with the full
induced finite-relation span, using an injective exact coordinate frame or a
complete symbolic identity. All homogeneous corrections remain available.

The natural odd-trace homotopy can retain tensor covariance without an
idempotent. It must not be confused with the older canonical-cut primitive,
whose literal covariance cannot be assumed. Nor does naturality under
spin/flavour transformations by itself supply the stronger all-order Taylor
Ward identity.

No indefinite dense inverse-word expansion was launched. The registered size
pilot resolves the actual domain of that next calculation; it does not
substitute a coordinate check for the quotient decision.

## Existing selected-coordinate control

The already published uniform selected-coordinate formula, evaluated at
`N=19,p=10,r=5`, gives

\[
\frac{3\,2^{10-5-4}}{(10-5-3)!}=3,
\qquad
\frac{5!7!}{6\,2!\,8^2}=\frac{1575}{2},
\]

\[
2\cdot19-3\cdot10-3\cdot5-1=-8,
\qquad3\cdot\frac{1575}{2}\cdot(-8)=-18900.
\]

This is the coefficient of
`S^6 Tr((phi^1)^2)^2 Tr((phi^2)^2)^2 Tr((phi^3)^2)^2`
in that prescribed first image before the unresolved finite-colour quotient.
It is an inherited-formula sanity control, not a new native image replay or
a nonzero cohomology certificate. The nonzero stable coordinate can still
be absorbed by the uncomputed finite relation span.

## Source orders and higher bare kernels

[SOURCE_ORDER_SUPPORT.md](SOURCE_ORDER_SUPPORT.md) derives the complete
charge-only cutoffs `r<=10,13,14` for SO(19), SO(25), SO(26), respectively.
It separately spells out the stronger `r<=7,10,11` cutoffs under the existing
full Taylor-Ward selected-type assumption. No new all-order Ward proof is
claimed.

Every allowed correction has jet excess one. The inherited native arity and
flavour support argument therefore excludes all bare `Q_k` for `k>=2` on
these entire spaces, including all homogeneous freedom. Higher induced
pages still require the full coupled `Q0,Q1` continuation. This reduction
was already explicit in the uniform third-order proof and is attributed as
such.

## Exact replay

Python 3.12 and NumPy are sufficient. The two native character modules are
vendored byte-for-byte with source commit, public paths and SHA-256 values
in [SOURCE_MANIFEST.json](SOURCE_MANIFEST.json). None of these commands reads
private inputs or constructs a colour, Taylor or cohomology projection.

From the repository root, choose new output paths to preserve the published
receipts:

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
python -B algorithms/so19_first_image_20261208/character_pilot.py \
  --out /tmp/so19-character-pilot.json

OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
python -B algorithms/so19_first_image_20261208/full_singlet_relation_pilot.py \
  --out /tmp/so19-full-singlet-relations.json

OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
python -B algorithms/so19_first_image_20261208/complete_taylor_inventory.py \
  --out /tmp/so19-complete-taylor-inventory.json
```

All three observed runs exited successfully within their enforced per-process
180-second soft processor limit and 2147483648-byte address-space limit.
Exact code/receipt hashes, execution commands, exit status and dependency
versions are recorded in [RUN_MANIFEST.json](RUN_MANIFEST.json).

| Run | Processor seconds | Peak resident memory, KiB |
|---|---:|---:|
| Complete ordered counts and selected native relations | 32.319046670000006 | 1340168 |
| Separate full spin/flavour relation character | 10.345186306 | 422388 |
| All ten Taylor types and complete character tables | 18.366663281 | 538756 |

These are development receipts, not an end-to-end speedup or a Pro-budget
discovery claim. A fresh run retains identical mathematical integers and may
change timing-dependent receipt hashes.
