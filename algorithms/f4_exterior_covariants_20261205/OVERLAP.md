# The 649-dimensional determinant-flavour source and its exact third-jet intersection

In the level-36 $F_4$ complex the two-second-jet source of first-jet shape $(3,3,3,1)$ and alternating marked colour has dimension 649. Its classical differential is injective. Its image meets the full 904-dimensional third-jet image in exactly **118 dimensions**. The joint incoming rank of these two summands is **1435**.

## Native images

The 554 ordered trace products and 95 Albert contractions have a minor of order 649 with determinant 271 modulo 1009. The colour coefficients of both marks are alternating. The flavour coupling pairs the six complementary oriented mark pairs, with permutation signs $+,-,+,+,-,+$ in lexicographic order of the first pair. Evaluating on two ordered odd parameters gives two placements. The classical differential replaces the first marked variable by its commutator and adds the contribution from differentiating the second variable with the graded sign. [Native source](data/3331-alt.json.gz) · [Flavour equations](flavour.py) · [Rational action on a cochain](native_two.py)

At the twelve registered first-jet assignments, evaluate all 312 coefficients of the residual second jet. The two native calculations reconstruct $649\cdot12\cdot312=2429856$ entries. The original image minor has order 649 and determinant 270 modulo 1009. Since the source dimension is 649, the image rank over the rationals is 649. [Full modular images](data/determinant-images.u16.gz) · [Rows and columns](data/determinant-ranks.json)

For each assignment the third-jet Jacobi matrix has 208 rows, 312 columns and rank 208. Its right kernel has dimension 104. Lift each selected modular kernel vector by fixing its 104 free coordinates and solving the remaining 208 equations over the rationals. All 259584 equations vanish and every lift reduces to the specified vector modulo 1009. Every third-jet image vanishes on these evaluations. The resulting exterior minor has order 531 and determinant 701 modulo 1009. At most $649-531=118$ dimensions of the exterior image can belong to the third-jet image. [Rational lifts and native checks](data/overlap.json)

## The 118 common images

With four first jets $X_0,\ldots,X_3$, the space of native covariants of shape $(3,3,3,1)$ that are linear in one independent adjoint colour has dimension 118. The signed symmetric-group character and the independent four-variable weight calculation with the 1152-element $F_4$ Weyl denominator give the same integer. Substituting the Lie bracket of two test colours into this last argument is injective. The brackets of 52 selected pairs of original basis elements have determinant 784 modulo 1009. The resulting 118 covariants have alternating marked colour. [Character and native bracket calculation](overlap.py)

Write $Y_{ij}$ and $Z_{ijk}$ for the oriented second and third jets. In the native convention $Q_0Y_{ij}=[X_i,X_j]$ and $Q_0Z_{ijk}=[X_i,Y_{jk}]-[X_j,Y_{ik}]+[X_k,Y_{ij}]$. Jacobi expansion gives

$$
\begin{aligned}
 Q_0\bigl([X_0,Z_{123}]-[X_1,Z_{023}]+[X_2,Z_{013}]-[X_3,Z_{012}]\bigr)
 ={}& [[X_0,X_1],Y_{23}]-[[X_0,X_2],Y_{13}]+[[X_0,X_3],Y_{12}]\\
 &+[[X_1,X_2],Y_{03}]-[[X_1,X_3],Y_{02}]+[[X_2,X_3],Y_{01}].
\end{aligned}
$$

Apply each of the 118 first-jet functionals to twice this identity. The left side is a third-jet boundary. The right side is the differential of its two-marked colour-bracket cochain, including both ordered placements. Each cochain has ordinary weight $(3,3,3,1)+(1,1,1,1)=(4,4,4,2)$. The 649-dimensional source maps injectively, so these 118 common images are independent. Combining both bounds gives

$$
\dim\bigl(\text{determinant-flavour image}\cap\text{third-jet image}\bigr)=118,
\qquad 904+649-118=1435.
$$

The other seven two-second-jet families enter the full incoming differential. [Complete character inventory](../f4_third_jet_injection_20261205/SOURCE_TYPES.md)

## Reproduction

Run from this directory with NumPy, SciPy and python-flint. The full independent reconstruction uses the twelve fixed native quadruples.

```sh
python -B overlap.py
scratch=$(mktemp -d)
python -B determinant_image.py evaluate --packet data/3331-alt.json.gz \
    --checkpoint "$scratch/primary" --out "$scratch/primary.gz"
python -B determinant_image.py evaluate --independent --packet data/3331-alt.json.gz \
    --checkpoint "$scratch/review" --out "$scratch/review.gz"
python -B overlap.py --archive "$scratch/primary.gz" --independent "$scratch/review.gz"
```
