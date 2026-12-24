# Eight explicit classes in the mixed length-seven block

At full dotted-first weight `(6,5,1,0,0)` and letter length seven, there
are at least **eight** independent classical classes. Six are literal
closed products. Two are explicit descendants of the previously certified
finite-colour `(5,5)` primitive. Their exact Cartan coefficient determinant is

\[
369768517790072832\ne0.
\]

Together with the exact incoming classical rank **3551** and the complete
source dimension **7379**, this establishes the outgoing upper bound

\[
7379-3551-8=3820.
\]

An outgoing native minor of order 3820 would then prove the exact classical
dimension eight and zero Cartan kernel at this length. The construction by
itself does not assert that this outgoing minor has been obtained.

## Preserved failed product attempt and exact six-class certificate

The first registered attempt used all eight possible dotted-highest
couplings of two differentiated copies of `Tr(c_+ c_-)` and one
differentiated copy of `Tr(phi_1(c_+c_- - c_-c_+))`, with five added dotted
derivatives. All eight complete representatives are exactly classically
closed and dotted-highest in the free trace algebra. Their Cartan images
span only **six** dimensions. The original eight-class acceptance test
therefore exits nonzero, and its entire negative receipt remains in
`closed_seven.json`.

The row parameters below have the same complete pair-coupling definition
as `CLOSED_SIX.md`: couple the first two trace factors with `k` contractions,
then couple the resulting highest weight `m=a+b-2k` to the `n` plus
derivatives of the third trace, of highest weight `n`, with `j`
contractions. Sum every lowering term with coefficient
`(-1)^i binom(j,i) (m-i)! (n-j+i)!`. Divide the resulting integer polynomial
by the signed divisor listed below.

| Product representative | a | b | n | k | j | Signed divisor | Trace monomials | Cartan monomials |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 0 | 2 | 3 | 0 | 2 | -48 | 252 | 1152 |
| 2 | 0 | 3 | 2 | 0 | 2 | -48 | 188 | 1048 |
| 3 | 1 | 1 | 3 | 0 | 2 | -24 | 284 | 1116 |
| 4 | 1 | 2 | 2 | 0 | 2 | -16 | 408 | 1096 |
| 5 | 1 | 2 | 2 | 1 | 1 | 4 | 336 | 1108 |
| 6 | 1 | 3 | 1 | 1 | 1 | 4 | 228 | 870 |
| 7 | 2 | 2 | 1 | 2 | 0 | -8 | 90 | 694 |
| 8 | 2 | 3 | 0 | 2 | 0 | -4 | 84 | 586 |

A separate exact rational elimination over every Cartan coefficient gives
rank six and a nonzero minor for product representatives **1 through 6**,
with determinant **−429981696**. The two complete Cartan dependencies, in
product representative order 1 through 8, have integer coefficient rows

\[
(3,-3,0,1,4,-3,12,0),\qquad
(0,1,0,0,0,1,0,1).
\]

Every coefficient of both Cartan combinations is checked to vanish exactly.
These are Cartan dependencies; they are not promoted to native cohomology
dependencies. The complete unreduced trace combinations and the exact
six-column witness are retained in `review_seven_products.json`.

## The two additional representatives

The input primitive is the complete 229-term trace in
`algorithms/su_full_jet_census_20261206/data/su3-pure-dotted-primitive.json`,
SHA256 `9d3ac1f69bd434c4aff34db85f94cfb44fe241de75e8a9cec251129b65a9b40f`.
Its separate native antisymmetrizer review is pinned by
`closed_seven_primitive_registration.json`. All three original seed-input
hashes are additionally authenticated when the new packet is calculated.
The inherited review proves full three-colour closure and the `(5,5)`
classical module; it does not assert closure of the unreduced free trace.

For clarity, the following operators act on the original archived
primitive, including its original rational coefficients. On a ghost jet
with indices `(a,b)`, the odd scalar translation replaces it by the scalar
jet with the same indices. The odd operator `bar_minus` replaces it by the
scalar jet `(a,b-1)` when `b>0`; `bar_plus` replaces it by `(a-1,b)` when
`a>0`. They give zero on scalar letters and obey the odd Leibniz rule across
all preceding letters of the complete trace product. The ordinary dotted
translations retain the divided-Taylor factors `a+1` and `b+1`.

Representative **7** is **−540** times the plus translation of the scalar
translation of the original archived primitive. Representative **8** is
**+540** times the following complete sum applied to that same primitive:

\[
\partial_+\partial_-\,\mathrm{bar\_minus}
+\partial_+^2\,\mathrm{bar\_plus}.
\]

The plus sign is required: in these literal conventions the commutator of
dotted raising with `bar_plus` is `-bar_minus`, while its commutator with
`bar_minus` is zero. The raising contribution from the minus translation
therefore cancels exactly.

## Closure and highest-weight scope

The inherited primitive has **519** nonzero unreduced classical residual
terms and **526** unreduced dotted-raising terms. These are retained in full
in the new packet. Its classical residual is an exact three-colour trace
identity. Its raised class vanishes because the inherited classical module
is `(5,5)`. The actual archived trace is not asserted to be a strict
highest-weight representative before finite-colour reduction and classical
boundaries.

All operators above are matrix-coordinate derivations, so they preserve the
complete three-colour trace-identity ideal. The native splitting formula
also proves their action on boundaries: the anticommutator of the classical
action with the scalar translation is an infinitesimal gauge action; the
anticommutators with `bar_plus` and `bar_minus` are zero. The commutators
with ordinary dotted translations are infinitesimal gauge actions. Gauge
actions vanish on complete invariant trace products.

The new calculation goes beyond this structural argument. In two literal
coefficient engines it evaluates every term of both descendant formulas,
their full classical images, and the same descendant formulas applied to
the 519-term seed residual. It verifies that the classical image is the
negative of that descendant residual, coefficient by coefficient. It also
checks that dotted raising commutes with both complete descendant formulas
on the full seed, including its 526-term raising residual.

| New representative | Native trace terms | Unreduced classical residual terms | Unreduced raising terms | Classical intertwining residual | Raising intertwining residual | Cartan terms |
|---:|---:|---:|---:|---:|---:|---:|
| 7 | 9,267 | 22,902 | 19,044 | 0 | 0 | 210 |
| 8 | 35,223 | 76,267 | 54,208 | 0 | 0 | 792 |

Thus the two representatives are closed in the full native three-colour
algebra, and their **cohomology classes** are dotted-highest. The displayed
nonzero unreduced residual counts are not replaced by free-trace zeros.
The inherited seed module and exact intertwining also show that raising
maps them to boundaries. Complete rotation-module decomposition therefore
places both independent classes in the same highest-weight cohomology block
used by the native upper bound, without altering the complex or dropping
source coordinates. Complete reducibility of the finite-dimensional dotted rotation representations gives highest cocycle lifts of these highest classes; changing a representative by a boundary leaves every Cartan coefficient unchanged. This is the precise reason these coefficient witnesses apply to the complete highest-cochain native bounds.

## Complete coefficient minor

The first two Cartan diagonal entries, labelled 0 and 1, are independent;
the third is their negative sum. Every ghost factor is odd, and its order
in the following table is the order used for coefficient extraction.

| Minor row | Scalar jet and diagonal | Ordered ghost jets and diagonals |
|---:|---|---|
| 1 | `(3, 0)`, 1 | `(0, 1)`, 0; `(0, 1)`, 1; `(0, 2)`, 0; `(1, 0)`, 0; `(1, 0)`, 1; `(1, 1)`, 0 |
| 2 | `(2, 0)`, 1 | `(0, 1)`, 0; `(0, 2)`, 0; `(1, 0)`, 0; `(1, 0)`, 1; `(1, 1)`, 0; `(1, 1)`, 1 |
| 3 | `(2, 0)`, 1 | `(0, 1)`, 0; `(0, 1)`, 1; `(1, 0)`, 0; `(1, 0)`, 1; `(1, 1)`, 0; `(1, 2)`, 0 |
| 4 | `(1, 0)`, 1 | `(0, 1)`, 0; `(1, 0)`, 0; `(1, 0)`, 1; `(1, 1)`, 0; `(1, 1)`, 1; `(1, 2)`, 0 |
| 5 | `(2, 0)`, 1 | `(0, 1)`, 0; `(0, 2)`, 0; `(0, 2)`, 1; `(1, 0)`, 0; `(1, 0)`, 1; `(2, 0)`, 0 |
| 6 | `(1, 0)`, 1 | `(0, 2)`, 0; `(0, 2)`, 1; `(1, 0)`, 0; `(1, 0)`, 1; `(1, 1)`, 0; `(2, 0)`, 0 |
| 7 | `(1, 0)`, 0 | `(0, 1)`, 0; `(0, 3)`, 0; `(1, 0)`, 0; `(1, 0)`, 1; `(1, 1)`, 0; `(2, 0)`, 0 |
| 8 | `(0, 0)`, 1 | `(0, 1)`, 0; `(1, 0)`, 0; `(1, 1)`, 0; `(1, 1)`, 1; `(1, 2)`, 1; `(2, 0)`, 0 |

Columns 1 through 6 are the first six product representatives above;
columns 7 and 8 are the two fully normalized primitive descendants. Their
integer coefficient matrix is

\[
\begin{pmatrix}
0&0&72&0&0&0&-7776&15552\\
-36&0&120&12&24&0&-2592&10368\\
-30&0&0&-6&24&0&2592&-10368\\
0&-6&36&24&-6&6&0&5184\\
-48&0&288&-48&48&0&0&10368\\
0&0&384&-96&24&0&0&0\\
48&-48&-96&48&96&48&0&0\\
-8&8&16&4&-16&-20&0&2592
\end{pmatrix},
\qquad\det=369768517790072832.
\]

Every classical boundary has zero Cartan image. This determinant therefore
proves eight independent classes with every finite-colour relation already
respected. It is evaluated by integer Bareiss elimination and a separate
rational Gaussian elimination. The additional review in
`review_constructive_minors.py` uses a third direct-colour method: it
extracts each selected coefficient from all three-colour assignments to
every complete native trace term, without using either saved diagonal
routine or any saved Cartan polynomial. It reproduces the entire matrix and
computes its determinant by the exact permutation formula.

## Complete compressed packet and limits

`closed_seven_primitive.json.gz` is a deterministic gzip archive with zero
timestamp. It contains all **46,186** full native trace terms, **7,392**
Cartan entries, all seed residual coefficients, normalization factors,
selected coefficient labels and exact checks. The archive has **479,398**
bytes; decompression gives **30,866,676** bytes. Both hashes are in
`closed_seven_primitive_archive.json`. Reproduction writes an ordinary JSON
file and compares it byte-for-byte against archive decompression:

```sh
python -B algorithms/su3_native_continuation_20261213/closed_seven_primitive.py \
  --output /tmp/su3-closed-seven-primitive.json
python - <<'PYVERIFY'
import gzip
from pathlib import Path
saved = Path('algorithms/su3_native_continuation_20261213/closed_seven_primitive.json.gz')
assert gzip.decompress(saved.read_bytes()) == Path('/tmp/su3-closed-seven-primitive.json').read_bytes()
PYVERIFY
```

The primitive itself and its degree-eleven translations are prior work.
This packet supplies complete mixed degree-twelve witnesses and an
independent coefficient check; it does not claim a newly discovered seed.
All eight representatives omit the second and third scalar-flavour slots,
so higher bare native terms requiring those slots have no action. Any claim
excluding incoming higher-page boundaries additionally invokes the inherited
complete pagewise Cartan-descent theorem. No physical energy, instanton,
chaos, or global-census conclusion is made. The canonical score change is
**zero**.
