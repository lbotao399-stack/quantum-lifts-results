# The degree-eleven scalar in the last level-36 middle cycle

Only the ordinary flavour type `(4,3,3,1)` contributes to the published 87-term middle polynomial. Its complete scalar space has a rational basis of 66 explicit classical boundaries and the actual scalar factor. The corresponding native evaluation minor has determinant **953 modulo 1009**. The complete 315-source rational action has rank **66**, so the actual scalar generates one-dimensional classical cohomology. [Full differential and separating covector](SCALAR_COHOMOLOGY.md)

## Which scalar occurs

The nine-scalar Albert polynomial carries ordinary four-coordinate weight `(3,3,3)`. Its three symmetric omitted labels each have the dual flavour transformation, with the three determinant factors supplied by the alternating triples. Multiplication by the symmetric scalar bilinear adds a horizontal two-strip. This gives `(5,3,3)`, `(4,3,3,1)` and `(3,3,3,2)`, each once. The marked bilinear is in the kernel of exterior multiplication from an alternating pair times a single flavour to an alternating triple. Its ordinary type is `(2,1)`.

The required total shape is `(4,4,4,2)`. The first scalar shape extends beyond its first row. From `(3,3,3,2)` the three added boxes form a single column, which couples only to `(1,1,1)`. From `(4,3,3,1)` they form a vertical pair and a disjoint singleton, with one copy of `(2,1)`. Frobenius character inner products give the respective multiplicities **0, 1, 0**. [Character calculation](characters.py)

In the original zero-based flavour coordinates, contract one of the three symmetric omitted labels of the Albert scalar with one label of the metric bilinear. The other omitted labels are both 3 and the free bilinear label is 0. The contraction uses all four possible shared labels, each with coefficient one. This is the highest scalar of type `(4,3,3,1)`. The code keeps both original colour corners and the crossed ordering of the upper corner. [Actual scalar](albert_scalar.py)

Successive elementary flavour lowerings generate a 36-dimensional module of formal scalar factors. Eleven of its basis vectors occur in the middle polynomial. Each multiplies a separately closed marked bilinear. Rational coefficient expansion reproduces all 87 published nonzero coefficients and gives zero in the other nine positions. Replacing the highest scalar by any classical primitive, then applying the same lowerings and multiplying by these marked bilinears, would give a primitive of the entire middle polynomial. [Exact eleven-term decomposition](factorization.json) · [Coefficient verifier](factorization.py)

## Complete scalar frames

| Ordinary scalar type | One-marked predecessors | Scalar targets | Trace boundaries | After two cubics | After four cubics | Boundary minor | Minor with actual scalar |
|---|---:|---:|---:|---:|---:|---:|---:|
| (4,3,3,1) | 315 | 67 | 59 | 64 | 66 | 463 | 953 |
| (3,3,3,2) | 138 | 36 | 32 | 34 | 35 | 899 | 688 |

Both minor columns use the prime 1009 and the original point coordinates. The second scalar uses two contractions of the metric bilinear with the omitted labels, leaving label 3 free. It provides a complete frame for the uncoupled sector. The ordinary-variable character and its transposed Taylor character give the same dimensions. A separate calculation constructs the 48 roots and the 1152 Weyl denominator terms in Euclidean coordinates, counts colour-singlet torus weights and takes the four-variable Weyl difference. [Dimensions](characters.json) · [Independent weight computation](weight_check.py) · [Actual scalar rows](actual-scalar.json)

Every trace product of total odd length contains an odd trace. Reversing that trace changes its sign by invariance of the native metric. Move its letters to the reversed order by adjacent swaps, replacing each swapped pair by the oriented second jet. The derivative of half this sum telescopes to the original trace product. Alternating the original flavour slots commutes with the classical differential. In every cubic graph the marked second jet differentiates to its oriented commutator. All cubic vertices and inverse metrics are the full native tensors. [Trace sources](trace_boundaries.py) · [Cubic sources](cubic_boundaries.py)

The integer verifier expands trace words in their forward cyclic order, applies the cubic matrices over every signed flavour permutation, and reconstructs both actual scalar rows with the archived corner coefficients. It checks **4824 + 1512 = 6336** native values and independently eliminates both the boundary and augmented minors. The nonzero determinants prove rational independence. The character dimensions give completeness of both augmented frames. The verified six-cubic trial, alternative mark locations and nested-bracket trial supply no further rank witness in their recorded frames. [Independent replay](verify_native.py) · [Receipt](independent-scalar.json)

## Reproduction

From this directory, with NumPy, SciPy and python-flint installed, run

```sh
python3 -B characters.py
python3 -B weight_check.py
python3 -B factorization.py
python3 -B verify_native.py
```

The trace and subsequent cubic recipes are stored with every selected point evaluation. To regenerate the exploratory banks, run `trace_boundaries.py` with 72 points for `4331` and 42 points for `3332`. Pass the corresponding trace file to `cubic_boundaries.py`, first with three arms and size 5, then with four arms and size 3 and the first extension passed to `--append`. The six-cubic run adds `--cross` and both earlier extensions. The prior [middle-kernel theorem](../f4_complete_source_20261124/D03_PROOF.md) gives 3016 independent middle boundaries and one further cycle. The full incoming rank is 3016 or 3017. L-C04 remains open.
