# Three further complete mixed-ghost blocks for the seventh F4 power

The native rational calculation gives ranks **13, 23, 23** on the complete
scalar types `(0,0,0,3)`, `(0,0,0,4)`, `(0,0,0,5)`. Their coefficient spaces
have dimensions **14, 24, 25**, so the exact kernel dimensions are **1, 1, 2**.
All three have passed independent decisive reconstruction, including exact
rational evaluation of every claimed kernel vector.

These are blocks of the homogeneous mixed-ghost equation in the existing
seventh-power problem. The full second differential, the other scalar types,
and the differentiated-scalar intersection remain open. All **20936**
homogeneous first corrections remain allowed. This calculation does not earn
a new gate.

## Complete scalar and ghost spaces

The calculation uses the native 26-dimensional F4 representation, its original
invariant metric, structure constants and Albert cubic. All input hashes are
in [INPUTS.json](INPUTS.json). No normalization is changed.

The complete symmetric powers are generated as monomials in all 26 native
coordinates. The scalar type `(0,0,0,k)` occurs once, at the unique largest
quadratic Casimir eigenvalue `k(k+11)`. The full Casimir equations therefore
identify this entire irreducible module inside the symmetric power. Every
other highest weight is lower in dominance order and has strictly smaller
Casimir eigenvalue. No projection operator is constructed.

The two five-ghost harmonics have Dynkin labels `(0,1,0,3)` and `(0,0,3,0)`.
At every extremal ghost pair, all scalar monomials of the required weight
are retained. The complete Casimir, simple-root power and ghost-exchange
equations determine the admissible scalar seeds. Their dimensions agree
with the independent Weyl-character multiplicities. The longest Weyl action
obeys all 52 generator relations; the invariant cubic fixes its overall sign.

| Scalar type | Scalar dimension | Casimir eigenvalue | Three ghost-channel dimensions | Complete columns | Rational rank | Rational nullity |
|---|---:|---:|---|---:|---:|---:|
| `(0,0,0,2)` control | 324 | 26 | 5, 1, 3 | 9 | 8 | 1 |
| `(0,0,0,3)` | 2652 | 42 | 7, 3, 4 | 14 | 13 | 1 |
| `(0,0,0,4)` | 16302 | 60 | 12, 6, 6 | 24 | 23 | 1 |
| `(0,0,0,5)` | 81081 | 80 | 12, 7, 6 | 25 | 23 | 2 |

The ghost channels are the symmetric square of the first module, the mixed
tensor product, and the symmetric square of the second module, in that order.
This order reverses the two identical-factor entries in the older complete
inventory; the resulting dimensions agree exactly.

The mixed bracket is evaluated for all 52 adjoint colours and all scalar
output coordinates. The four-ghost harmonic is irreducible with label
`(0,0,2,1)`. Its highest vector in the first factor, lowest vector in the
second, and all external adjoint colours determine the entire mixed equation:
raising generates the second factor while fixing the first; lowering then
generates the first by induction. This is the same complete cyclicity argument
as in the [earlier four-type calculation](../f4_complete_source_20261124/D04_STATUS.md#mixed-ghost-equations-on-four-scalar-colour-types).

The saved packets contain every nonzero rational matrix row, every extremal
seed and the full rational nullspace. Exact zero rows are reconstructed by
the independent checker as well.

## Independent decisive calculation

[review.py](review.py) uses its own exterior signs,
dual-coordinate scalar action, bracket contraction, Weyl orbit and Freudenthal
character recursion. It imports none of the producer, `Colour`, `Harmonics`,
`Mixed`, or their seed and character routines. It reconstructs every allowed
output coordinate at two primes. It also evaluates each claimed kernel
vector through its independent contraction over the rationals.

| Degree | All allowed output rows | Rebuilt coefficients per prime | Minor modulo 1009 | Minor modulo 1013 | Exact rational kernel vectors |
|---:|---:|---:|---:|---:|---:|
| 3 | 1512 | 21168 | 507 | 647 | 1 |
| 4 | 7380 | 177120 | 51 | 732 | 1 |
| 5 | 30480 | 762000 | 197 | 70 | 2 |

The independent rational kernel evaluations vanish on every row. Thus the
lower and upper rank bounds agree over the rationals. Across the three new
blocks, the checker reconstructs `2*(21168+177120+762000)=1920576`
coefficients and checks `1512+7380+2*30480=69852` rational kernel coordinates.

The producer and reviewer share the pinned native mathematical conventions
and the extremal cyclicity argument, but have separate decisive coefficient
implementations. This is an internal independent implementation review,
not a claim of external human peer review. The [review note](INDEPENDENT_REVIEW.md)
records the exact scope, corruption controls and development failures.

## Effect on the complete seventh-power problem

The [complete scalar inventory](../f4_complete_source_20261124/seventh_ward_complete_inventory.json)
contains one copy of each new scalar type. The new types are disjoint from
the four previously resolved types, so their homogeneous ranks add. The three
independently accepted blocks give

$$
3547-13-23-23=3488.
$$

None of these homogeneous calculations solves the remaining
differentiated-scalar equations of shapes
`(3,2,1)` and `(2,2,1,1)`, the inhomogeneous extension, or the actual
scalar-bracket intersection. **L-D04 remains partial.**

## Reproduction

Use the current repository as `repository`. The public prerequisite downloader
authenticates every fetched file against the existing immutable manifest:

```sh
python -B algorithms/f4_complete_source_20261124/survival_inputs.py \
  --download --destination "$inputs"
```

Set `native` to its `c778cd7c3ceb72ad8082d791b2aee5f0df082164` directory.
The producer independently verifies the exact subset in `INPUTS.json` before
importing native routines. From this directory, run each complete block:

```sh
python -B construct.py --repository "$repository" --native "$native" \
  --degree 2 --verify data/degree2.json.gz
python -B construct.py --repository "$repository" --native "$native" \
  --degree 3 --verify data/degree3.json.gz
python -B construct.py --repository "$repository" --native "$native" \
  --degree 4 --verify data/degree4.json.gz
python -B construct.py --repository "$repository" --native "$native" \
  --degree 5 --verify data/degree5.json.gz
```

The standalone decisive reviews are:

```sh
python -B review.py --repository "$repository" --native "$native" \
  --packet data/degree2.json.gz --verify reviews/degree2.json
python -B review.py --repository "$repository" --native "$native" \
  --packet data/degree3.json.gz --verify reviews/degree3.json
python -B review.py --repository "$repository" --native "$native" \
  --packet data/degree4.json.gz --verify reviews/degree4.json
python -B review.py --repository "$repository" --native "$native" \
  --packet data/degree5.json.gz --verify reviews/degree5.json
```

The runs used Python 3.12.16, `python-flint` 0.9.0 and NumPy 2.3.5. Gzip
packets have a fixed zero timestamp, and replay compares the entire rational
payload byte for byte. Independent review receipts are deterministic; the
separate `degree*-run.json` files retain measured nanosecond runtimes and exit
statuses. The control rank eight was already known and receives no new credit.
