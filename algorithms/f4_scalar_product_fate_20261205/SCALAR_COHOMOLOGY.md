# The actual Albert scalar generates one-dimensional classical cohomology

The native classical differential of ordinary flavour type `(4,3,3,1)` maps 315 one-marked cochains to 67 scalar cochains. Over the rationals its rank is **66**. The degree-eleven Albert scalar occurring in the level-36 middle product generates its one-dimensional cokernel. The predecessor kernel has dimension **249**.

## Source and target

The [source basis](data/source-basis.json.gz) contains 298 one-marked trace products, 12 two-cubic graphs and five four-cubic graphs. Each has nine first jets and one oriented second jet. The scalar target has eleven first jets. The independent ordinary and Taylor character calculations give 315 and 67. [Character proof](README.md)

For a native assignment of the four first jets, a source is linear in the six marked pairs, each with all 52 original colour directions. Its coefficients against individual marked generators are rational evaluation functionals. The saved 315-column frame takes 253, 50, 7, 4 and 1 of these functionals at the first five assignments. Its original-coordinate determinant is **264 modulo 1009**. Testing only the first three assignments detects 310 directions. The [scalar frame](actual-scalar.json) uses 67 assignments and has determinant **953 modulo 1009**. These two minors and the character dimensions prove completeness over the rationals. [Source minor](data/source-minor.u16.gz)

## Exact action and obstruction

Replace the one oriented marked jet in each of the 315 basis cochains by its native ordered commutator. Evaluating on the 67 scalar frame assignments gives **21,105 rational numbers** in [action.json.gz](data/action.json.gz). Rows enumerate sources and columns enumerate scalar evaluations. The stored integer numerator of each entry is divided by the specified row denominator: 1 for a trace, 27 for a two-cubic graph, and 81 for a four-cubic graph. These factors come from writing the original inverse metric over the integers.

The 66 selected source rows give a minor with determinant **88 modulo 1009**. The packet stores a primitive integer covector on the 67 scalar evaluations. Its exact contraction with **every one of the 315 rows is zero**. Its contraction with the actual degree-eleven Albert scalar is **638 modulo 1009**. Therefore the scalar has no classical primitive. In the complete target frame a cochain has a primitive exactly when its 67 rational evaluations pair to zero with this covector.

The [solver](rational_solver.py) then inverts the selected 66-row minor over the rationals to return a particular native source. For each of the other 249 source coordinates, subtract the unique pivot-source combination with its same image. Each resulting vector has unit coefficient in its own free coordinate and zero in every other free coordinate. Their **249 × 67 = 16,683** image coordinates vanish exactly. This is the full homogeneous family. [Kernel rows](data/kernel.json.gz)

## Independent replay

The second evaluator keeps the ordered marked word and inserts the actual commutator matrix. It expands the spectator traces in forward order without trace reversal. For each cubic source it enumerates the signed flavour permutations, computes the full open-colour contraction and pairs it with the native commutator. All rational matrix entries and all **99,225** entries of the source minor agree with the first computation. The verifier also tests the 315 separating identities over the integers and the nonzero scalar pairing. [Independent calculation](verify_action.py) · [Receipt](data/independent-action.json)

From this directory run

```sh
python3 -B weight_check.py
python3 -B verify_native.py
python3 -B verify_action.py
python3 -B rational_solver.py
python3 -B exact_action.py --checkpoint /tmp/f4-scalar-columns.json --out /tmp/f4-scalar-action.json.gz
```

The degree-eleven scalar survives. Its product with a separately closed marked bilinear is a different cohomology question. The exact eleven-term decomposition of the middle product uses all 87 of its published coefficients. The historical incoming-rank alternatives remain 3016 and 3017. [Decomposition](factorization.json) · [Middle-kernel theorem](../f4_complete_source_20261124/D03_PROOF.md)
