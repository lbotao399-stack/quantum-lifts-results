# The rank-four scalar module at eight symplectic colours

[Question](../../DRESSING_TEST.md) · [Companion proof for $SO(9)$](orthogonal/README.md) · [Current and all-degree proof](CURRENT.md) · [Earlier support bound](../LOCUS.md) · [Replay](checks.txt)

In the ordered relative $\mathcal N=4$ theory of $Sp(4)=USp(8)$ take the ten components of the first primitive at level 30 and multiply by all scalar traces. Quotient by the linear span of products of protected traces and their translations, allowing Laurent coefficients in $\hbar$. The map to the [one-plane coefficient](../SERIES.md#one-plane) is injective on this module. There is no extra vector supported at the scalar origin. At scalar degree $2k$, hence level $30+4k$, its exact dimension is
$$
 \begin{cases}
 10 & k=0,\\
 3\binom{2k+4}{2} & k\ge1 .
 \end{cases}
$$
The first counts are $10,45,84,135,198,273$. These are components of products of **one** primitive multiplet. In particular the expression
$$
 P_4(v^3)\big((\operatorname{Tr}X_v^2)^2-2\operatorname{Tr}X_v^4\big)
$$
lies in the marked span for every scalar polarization $v$. This assertion concerns its class modulo marked expressions. The individual terms survive in the quotient. Their factor two follows from the defining trace on the one signed plane.

Here we prove the missing relation at degree four. The [current argument](CURRENT.md) shows that this one test suffices in all degrees. The test also distinguishes two operations with the same classical field content at the output. One comes from a product which must be divided once and the other comes from the primitive.

## The classical bound at level 38

Write $C$ for the universal trace complex, $I$ for the kernel of evaluation at eight symplectic colours and $Q_0$ for the classical split. Use $A,B,\ldots$ for transposed Taylor row lengths $1,2,\ldots$ and subscripts for the letter count. On the charge with highest triple $(11,4,4)$ of the three $R_i+J_L$, $2J_L=2$ and $J_R=0$, the possible lowest labels are
$$
 KDD_{17},\qquad JCCB_{16},\qquad IBBBB_{15}.
$$
Indeed with $p$ extra rows one needs $(11-p,4-p,4-p,2^p)_{17-p}$ with the third row at least two when $p>0$. The symplectic primitive starts on $EBBBB_{11}$. The two tested scalar multiples start on $IBBBB_{15}$ by adding four boxes to the first row. Here the letter count plus the order in $\hbar$ is homogeneous.

The universal group vanishes at odd letter count. The connecting homomorphism identifies
$$
 H^{15}(C/I)_{IBBBB}
 =\ker\big(H^{16}(I)_{IBBBB}\longrightarrow H^{16}(C)_{IBBBB}\big).
$$
The [independent character count](dimensions.py) gives
$$
 (\dim I^{15},\dim I^{16},\dim I^{17})=(49634,22238,3835),
 \qquad \dim H^{16}(C)=35.
$$
All 35 universal classes vanish on finite specialization. To check this, [cover.py](cover.py) takes the protected trace products and one simultaneous translation in [signed plane coordinates](../../../so9_sp4_marked_20261221/CURRENT.md#seven-and-four-planes), using eight planes for the universal columns. Start a lower relation with a four-plane kernel only when its rank is the known [finite classical stable rank](../../../so9_odd_20261222/symplectic/data/sp4.json.gz), which proves equality of the kernels by containment. Multiply these relations by one even row at a time or apply a simultaneous translation. These operations preserve classical relations. At the new vertices the numbers are

| Type and length | Universal dimension | Eight-plane rank | Propagated relations |
|---|---:|---:|---:|
| $HBBBB_{16}$ | 11 | 11 | 11 |
| $IBBBA_{16}$ | 8 | 8 | 8 |
| $IBBBB_{16}$ | 35 | 35 | 35 |

In the last row the four-plane rank alone would only say that the classes restrict to zero on commuting planes. The propagation proves vanishing on the entire finite complex.

## Four independent connecting columns

Use the [two-endpoint coordinates](../../../so9_sp4_marked_20261221/COLOUR.md). The small spaces furnishing our columns are as follows. The symbol rank is computed on closed identities by [commuting trace profiles](../../mixed/planes.hpp), which annihilate universal boundaries.

| Type | $I^{11},I^{12},I^{13}$ | Into 12 | Out of 12 | Symbol rank | Connecting dimension |
|---|---|---:|---:|---:|---:|
| $GBBB$ | 77, 69, 14 | 49 | 14 | 5 | 1 |
| $EBBBB$ | 87, 76, 16 | 55 | 16 | 4 | 1 |

They attain the known ranks in the [lower calculation](../../../sp4_window_20261221/README.md). Consequently the nonzero kernel column at $GBBB$ is the connecting class of the [first divided product](../../../sp4_product_20261221/RANKS.md). At $EBBBB$ it is that of the primitive. These lines lift over the rationals localized at either prime by the indicated unit minors. The same first divided product on every Taylor component is justified by [intertwining the two substitutions](../../../so7_sp3_window_20261221/MOMENTS.md#consequence-for-a-vanishing-leading-product).

The connecting map commutes with multiplication by universal closed scalar traces up to the grading sign. In [products.cpp](products.cpp) add two quadratic circles or [one quartic circle](quartic.hpp) to each of these columns. Keep the entire symmetric Taylor strip on each circle, moving its singles ahead of the double in both the colour and Taylor frames. Only ranks are used, so no independent scaling of the original lines or of the projections enters the comparison. The $GBBB$ column uses the full Taylor multiplets, including dotted slots, to reach the two extra rows of the final shape. The two $EBBBB$ products require only undifferentiated scalars. With the six columns in the order below the increments over the tested incoming split are

| Starting shape | Added rows | Intermediate shape | Cumulative extra rank |
|---|---|---|---:|
| $GBBB$ | $2,2$ | $GBBBB$ | 1 |
| $GBBB$ | $2,2$ | $HBBBA$ | 2 |
| $GBBB$ | $2,2$ | $IBBB$ | 2 |
| $EBBBB$ | $2,2$ | $GBBBB$ | 3 |
| $GBBB$ | $4$ | | 4 |
| $EBBBB$ | $4$ | | 4 |

The outgoing split from 16 has full row rank 3835. All six products are killed by it. For the preceding split take 18,428 linear combinations of its 49,634 columns by the [specified folding](../../mixed/narrow.hpp), retaining every target coordinate. The rank is 18,364. Solve the product equations on the pivot coordinates, expand the answers to all 49,634 input coordinates and apply the uncompressed split again to the answers. The residual matrix has rank four. The four columns starting from $GBBB$ alone have rank three.

Both 251 and 239 give these ranks over their respective residue fields. They prove characteristic-zero bounds by minors. Indeed the incoming image and all six products vanish in universal cohomology, while the 35 classes above are in the image there. Thus
$$
 22238-3835=18364+4+35 .
$$
This equality proves that the incoming bound is exact on the entire source, and the six products span the four-dimensional connecting space. The three independent columns from the divided product can be taken to be the first two and the fifth. Together with the fourth they attain four. Only those four independent columns are needed. The fourth column cannot be a combination of the marked lifts over the rationals, by the last step below and its nonzero one-plane projection.

## Excluding higher corrections

The three columns from $GBBB$ have marked lifts over the Laurent field. At order zero use the indicated Taylor projections on their leading vectors. These projections are linear combinations of actual products, each admitting a homogeneous lift by taking the earlier divided product and multiplying it by the appropriate protected traces. The same holds for the primitive times two quadratics. Therefore the leading term of the primitive times the quartic is a linear combination of these four leading classes. This argument in the full classical cohomology works even if a marked leading direction is subsequently hit by a state differential.

Subtract the corresponding lifted combination. Remove a leading boundary by subtracting its full differential. At any first remaining order in the regular quotient by the saturated marked span, the class is killed by all reverse substitutions. This is true for the two scalar multiples since the primitive is killed modulo marked and the substitutions kill scalar traces. Every other subtracted state is marked. The first remaining component would have to be lowest, with letter count at most 14. None of the three labels above permits this. Thus the two scalar multiples are dependent modulo marked to every order. Restriction to the [nonzero one-plane coefficient](../README.md#a-coefficient-that-detects-products-at-every-rank) fixes their ratio since the quadratic and quartic traces restrict there to $2x(v)^2$ and $2x(v)^4$.

## Replay

Use the [repository environment](../../../../README.md) with Python, python-flint, a C++20 compiler and BLAS. From this directory run

```sh
python3 -B dimensions.py
python3 -B relations.py
python3 -B cover.py
python3 -B endpoints.py
```

The final command builds in a temporary directory and removes each field's prefix frames before starting the next field. [Recorded checks](checks.txt) include the assembled endpoint source hashes.
