# Degree thirteen in the level-36 marked-product test

For ordinary flavour type `(4,3,3,3)`, the complete one-marked source has dimension 999 and the scalar target has dimension 174. The signed character and Weyl-denominator calculations give both dimensions. [Character and substitution calculation](../substitution.py)

| Native source cochains | Count | Cumulative rank |
|---|---:|---:|
| Trace products with one oriented marked jet | 853 | 853 |
| Two Albert cubic tensors | 88 | 941 |
| Four Albert cubic tensors | 55 | 996 |
| A closed marked bilinear times a ten-scalar graph | 1 | 997 |
| A scalar trace bilinear times a marked cochain of type `(3,3,3,2)` | 2 | 999 |

Each source is linear in the six marked pairs. At each of ten integral assignments of the four first jets, retain all 52 native colour coefficients of every pair. The 999 selected columns of this common evaluation frame satisfy

$$
\det M_{999}=518\pmod{1009}.
$$

All source denominators are units modulo 1009. The character dimension and the minor prove these 999 literal cochains form a rational basis. [Source recipes and column positions](data/source-basis.json.gz) · [Original-coordinate minor](data/source-minor.u16.gz)

The 997th source is closed since each scalar factor multiplies an alternation of the difference

$$
\operatorname{Tr}_{26}(Y_{ij}X_k)-\operatorname{Tr}_{26}(Y_{jk}X_i).
$$

Here the oriented second jet satisfies $Q_0Y_{ij}=[X_i,X_j]$, and the first jets satisfy $Q_0X_i=0$. Cyclicity gives $\operatorname{Tr}_{26}([X_i,X_j]X_k)=\operatorname{Tr}_{26}([X_j,X_k]X_i)$.

For the last two rows, the degree-eleven highest source of type `(3,3,3,2)` transforms as the third determinant power times the dual flavour representation. Exchange its omitted label 3 with each label of the first jet, carrying the determinant sign and the oriented-pair sign. Contract that dual label with the original trace bilinear, leaving flavour label 0 free. The resulting vectors have type `(4,3,3,3)`. [Native Gram construction](gram_source.py)

At 180 integral assignments the scalar trace boundaries have rank 139. Two-, four- and six-cubic graphs raise the certified boundary rank to 157, 171 and 172. The last boundary minor has determinant 157 modulo 1009. Adjoining the actual substituted scalar gives a minor of order 173 with determinant 532. [Scalar evaluations and recipes](scalar-frame.json.gz) · [Original substitution](../SUBSTITUTION.md)

The 34 terms of this actual scalar are exactly twice the symmetric nine-scalar Albert tensor contracted with the two original trace bilinears. One bilinear contracts two omitted labels. The other contracts the remaining omitted label and has free label 0. Direct integer expansion also reproduces the native evaluations of the two other scalar types. [Integer evaluation and coefficient identity](actual_integer.py)

Run `python -B verify_frames.py` here with NumPy and python-flint to replay the three determinants. The [complete rational differential](SCALAR_COHOMOLOGY.md) reaches rank 174 and gives a primitive of the actual substitution.
