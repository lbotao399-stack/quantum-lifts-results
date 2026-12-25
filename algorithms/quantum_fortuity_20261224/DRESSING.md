# Which scalar bilinears make a quantum generator?

[Level-18 construction](BIRTH.md) · [All second pairs](MATCHING.md) · [Higher scalar powers](POWER.md) · [Every even colour dimension](SUPPORT.md) · [Lower pair](FERMAT.md) · [Linear identity test](birth.py)

Keep the $SU(4)$ sum-of-cubes theory and the same [trace phases](CUBIC.md#the-operator). Fix the lifting factor $O_0=-\operatorname{Tr}(X^2 A X A)$, where $A$ is the trace dual of the fermion paired with $X$. Multiply its classical class by **all six** scalar bilinears. Take the leading undotted projection of quantum cohomology. Divide by the projected images of all extendible classes, all proper marked products and spacetime derivatives. In this quotient the answer for a general bilinear is exact.

| Bilinear $J$ | Fate of the leading class $O_0 J$ |
|---|---|
| $\operatorname{Tr}(X^2),\operatorname{Tr}(XY),\operatorname{Tr}(XZ)$ | Each admits a quantum completion by a product of surviving factors. |
| $\operatorname{Tr}(Y^2),\operatorname{Tr}(YZ),\operatorname{Tr}(Z^2)$ | Three independent primitive fortuitous directions. Their leading terms first fail to extend at order two. |

Cycling the lifting factor gives exactly nine independent directions from eighteen independent classical products. This statement concerns the specified eighteen leading classes. Adding a higher-order finite state to one chosen completion is a different operation. The [completed secondary operations](massey/SECOND.md) fix the higher coefficients by two boundary equations. They give seven more directions after the product replacements are subtracted.

## The identity behind the first row

Write $R_X$ for the rational column `XXAXA` plus one quarter of `XX XAA`. Each word is a trace and spaces separate traces. In the original fields,
$$
 R_X=-\operatorname{Tr}\!\left[\left(X^2-\tfrac14\operatorname{Tr}(X^2)1\right)A X A\right].
$$
Indeed graded cyclicity gives $\operatorname{Tr}(A X A)=-\operatorname{Tr}(X A A)$. The column $R_X$ is nonzero at four colours by [the independent rank beyond products](MULTIPLETS.md#excluding-all-products-and-translations). Its second differential is the same as that of $O_0$, since `XX XAA` has a universal quantum completion.

Let $Y$ now be an arbitrary traceless even test matrix with vanishing tree variation modulo gauge action. Use $D_0$ for the rational split and $K$ for the following column, with each coefficient applying to every word on its row.

| Coefficient | Words |
|---:|---|
| 1 | `XY XAAA` |
| 4 | `XAXAYA`, `XAY XAA` |
| $-2$ | `XAYXAA`, `XYAXAA`, `XXYAAA`, `XXAAYA` |
| 2 | `XYAAXA`, `XAXAAY`, `XXAA YA` |

Direct splitting gives
$$
 D_0 K=3 R_X\operatorname{Tr}(XY)
 \quad\text{modulo four-colour trace identities}.
$$
The difference has four $X$'s, one $Y$ and two $A$'s. In that 46-word space the 31 identity columns have rank 11. Appending the difference gives rank 11 again, checked in `overlap()`. The coefficient matrix is linear in the test matrix and uses no field equation for $Y$. Nondegeneracy of the defining trace on traceless matrices therefore makes $X R_X$ a tree boundary in the corresponding adjoint-valued complex.

In cohomology the leading column `XXAXA` times any of these three bilinears can be replaced by $-1/4$ times `XX XAA` times that bilinear. The [universal completion of `XAA`](FERMAT.md#what-remains-at-three-colours) and the two scalar factors give an actual marked product. Thus the leading class has an ancestor even though the original $O_0$ factor lifts.

The same argument with an odd test matrix multiplied by an independent odd auxiliary coefficient applies to $L_+=\partial_{+\dot+}c$. In particular multiplying by $\operatorname{Tr}(X L_+)$ would fail to produce a new undotted-minus direction. This explains why showing that the obstruction of **one expression** disappears in the finite theory cannot settle the question.

## Why the first row contains nine nonzero classical classes

For different $X,Y$ set $X=Y=D=\operatorname{diag}(1,-1,1,-1)$ and $Z=0$. Let $E_{ij}$ be a matrix unit, and take $A=\xi E_{12}+\eta E_{21}$ and $B=-A$ for independent odd variables $\xi,\eta$. All other letters vanish. The projected squares vanish and $[X,A]+[Y,B]=0$, so this kills all tree boundaries. One finds
$$
 \operatorname{Tr}(XAA)=2\xi\eta,\qquad O_0=2\xi\eta,\qquad
 \operatorname{Tr}(X^2)=\operatorname{Tr}(XY)=4 .
$$
The six mixed overlaps have the six distinct phase characters obtained by permuting $(2,1,0)$. Each is nonzero by this test. For the three squares, make the same evaluation on each pair of flavours. After removing $8\xi\eta$ the three rows are $(1,1,0),(1,0,1),(0,1,1)$, with determinant $-2$. The three squares are neutral under the cube-root phases. This proves independence of the nine overlaps. The [nine duals](BIRTH.md#why-another-ancestor-cannot-work) separate the other nine modulo this entire span.

## Physical meaning

Multiplication by a scalar trace can remove information about finite rank. Here $R_X$ is killed by every invariant contraction with a factor of $X$ in the indicated tree test. In particular it vanishes after localization wherever $\operatorname{Tr}(XY)$ is invertible. The corresponding ordinary product can be reconstructed there from constituents that survive separately. The other three bilinears do not provide such a reconstruction. The paired operator $P$ of the [level-14 differential](FERMAT.md#a-two-loop-cancellation-in-a-surviving-state) survives to be hit by $d_2$, while $PJ$ has already been hit by $d_1$ at four colours. This removes the obstruction on $O_0J$ precisely where the [dual tests](BIRTH.md) still exclude all alternate ancestors. The factorization is visible in the classical limit and absent from the interacting formal cohomology.
