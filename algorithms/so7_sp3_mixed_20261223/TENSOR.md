# Cochain calculation of the four multiplicity columns

[Products](README.md) · [Projection and checks](REVIEW.md) · [Cochain construction](exact/exact.cpp) · [First coefficients](exact/reduce.py)

## Conventions and connecting map

Use the [ordered relative supercharge](../n4_d2_20261219/WARD.md), its coefficients $Q_0,Q_1,\ldots$ in the loop parameter $\hbar$, and the [matching convention](../so9_sp4_marked_20261221/COLOUR.md). At each end write $C$ for the universal trace complex, $I$ for the kernel of finite evaluation and $C/I$ for the finite complex. All operators act before specialization. The connecting map sends a finite classical class with universal representative $X$ to $[Q_0X]$ in $H(I)$. A differential in $I$ alone is a change of representative there.

Use transposed Taylor rows $A=1,B=2,\ldots$ and letter count $Y$ as subscript. Write $L$ for the defining quadratic trace with two scalar slots. In each column project the horizontal product on the indicated output, using the [strip embeddings and their duals](../g2_d2_20261219/FRAMES.md). The two cases below have input $DCCB$ before the shift and $CBBBB$ after it.

| Dimension | Before the shift $T$ | After the shift $V$ | Universal $H^{12}(T)$ | Finite $H^{12}(T)$ at either end | Finite $H^{11}(V)$ |
|---:|---|---|---:|---:|---:|
| 8 | EDCB | DCBBB | 69 | 13 | 1 |
| 10 | FCCB | EBBBB | 77 | 19 | 1 |

The [orthogonal](../so7_window_20261221/level30/RANKS.md) and [symplectic](../sp3_window_20261221/level30/README.md) ranks give $H^{11}(C)_V=0$. The connecting map at $V_{11}$ is injective with one-dimensional image at each end. The first images into or out of these two odd spaces vanish. This permits a comparison of the first coefficients **in the ideal**, modulo every incoming column of $Q_0:I^{11}_V\to I^{12}_V$.

The matching matrices suppress the common nonzero coefficient of each of $Q_0,Q_1$ as in the [colour calculation](../so9_sp4_marked_20261221/COLOUR.md#the-two-colour-operations). In the matrix equations below use the corresponding split and first matrices. A common factor cancels from the orthogonal first-order comparison. On the symplectic side we specify the scale of the new basis vector by a product in the original theory below. There is no rescaling of a marked trace or of $\hbar$.

## Orthogonal input

Take the nonpivot column $D$ of $I^9_{CCC}$ modulo $Q_0 I^8_{CCC}$. This quotient has dimension one. Solve $Q_0U=D$ in $C$. Insert the quadratic hook $BA$ through the intermediate shape $CCCA$. In [the actual slot order](hook.hpp),
$$
X_0=-BA\,U,\qquad d=(BA)D,\qquad Q_0X_0=d\in I^{11}_{DCCB}.
$$
Here $d$ is a nonboundary in the ideal. The [exported representative](exact/data/B/xt.gz) and [its differential](exact/data/B/d.gz) have respectively 5,631 and 393 ambient coordinates as specified by their headers. The modular [full split test](products.cpp) also verifies the equality and the nonboundary. At $DCCB_{10}$ the finite dimension is eight, seven are stable, one stable direction is hit, and the outgoing map vanishes. This leaves $8-1=7$ survivors, six marked. We use the lift of $X_0$ specified in [the higher-order argument](README.md#why-these-coefficients-determine-the-products).

Lift to universal cochains and write $QX=d+\hbar R+\cdots$ with coefficients in $I$, using the matrix factors just described. For the projection to $V$ one must compute the relevant components of $R$ **before** multiplying by $L$. The flavour determinant is removed from the three-row part, and a pair of dots is inserted. The [recoupling](routes.hpp) interchanges the determinant with the spectator $L$ and then interchanges the two pairs. Let $a$ be the shape after removing the determinant from the input and $b$ the shape after reinserting the dotted pair. Each entry below is the product of the two strip matrix entries. All omitted paths have zero coefficient or a forbidden strip.

| $T$ | $b$ | $a=CBBB$ | $a=CCBA$ | $a=DBBA$ |
|---|---|---:|---:|---:|
| EDCB | CBBBB | $3/4$ | | |
| | CCBBA | $-9/28$ | $9/28$ | |
| | DBBBA | $-3/40$ | | $-3/40$ |
| | DCBB | $3/140$ | $-15/896$ | $3/640$ |
| FCCB | CBBBB | $18/35$ | | |
| | DBBBA | $-9/40$ | | $-9/40$ |
| | EBBB | $3/280$ | | $3/280$ |

For each $b$ let $z_b,q_b$ be the indicated weighted projections of $Q_1X_0,Q_1d$. The equations for the weighted coefficient $R_b\in I^{10}_b$ are
$$
Q_0R_b=-q_b,\qquad R_b-z_b\in Q_0C^9_b .
$$
The second condition comes from the first correction to $X$. In characteristic zero the code checks $Q_0z_b=-q_b$, then tests the closed difference by the [commuting trace rows](REVIEW.md#testing-the-commuting-symbol). The universal dimensions in degree ten are one for CBBBB and CCBBA, four for DBBBA, DCBB and EBBB. The rows attain these ranks on ideal cycles except at DBBBA. There the rank on ideal cycles is three and **the entire universal kernel** gives rank four. Thus zero on the tests is equivalent to the second equation. The homogeneous kernel of the stacked system is exactly $Q_0 I^9_b$, checked by inclusion and dimension. The second computation [uses the whole universal incoming annihilator](routes.hpp). It also checks that $Q_0$ of the sum of $LR_b$ is $-Q_1(Ld)$ in the projected block.

There is a potential first contact of $L$ with $d$. Use the [ordered product with $L$ on the left](../quantum_ring_strict_audit_20261204/DIRECT_PRODUCT_REVIEW.md#3-spacetime-derivatives-and-iterated-products). The contact uses three odd derivatives. A scalar in $L$ can supply only one. In $d$ the only letter that can supply two belongs to $BA$, since every letter of $D$ is a singleton. It then has no dotted slot. The ordinary derivatives of the contact act on the new field and the remaining left letters. The entire $CCC$ factor is untouched. Neither $V$ contains $CCC$, since its third row is two. The contact on $L,d$ has zero projection. The contact on $L,X_0$ is included by the chain identity and need not vanish.

## Orthogonal output

[The low solves](exact/exact.cpp) give $Q_0V_s=LD$ in the ideal through $s=CCCB,DCCA,ECC$. Recouple and append $-BA$ to obtain $W_0\in I^{12}_T$. The code then checks $Q_0W_0=Ld$ directly on all rows. To produce a second column use hooks, the cubic variation of the field and products with $L$ on the earlier ideal preimages. The following lists use the order in `synergy`. A hook entry gives the intervening shape, variation acts on $V_s$, and a product entry names its lower preimage.

| $T$ | Ordered trials | Kernel coefficients |
|---|---|---|
| EDCB | CCCB via DCCB, DCCA via DCCB, DDCA, ECCA, ECC via ECCA, product EDC | $(14/5,-4/5,4/5,4/7,-1/14,1)$ |
| FCCB | variation CCCB, DCCA via ECCA, variation DCCA, ECC via ECCA, variation ECC, products DCCB and FCC | $(21/8,27/98,0,135/196,7/4,27/8,1)$ |

These are one-dimensional nullspaces on the stated trials. Write $W$ for each resulting closed column. No spanning assumption on trial cochains is needed. Subtract $W_0-\alpha W$ from $LX_0$. This gives a universal cycle at leading order. Compare the finite mixed product with the closed marked lift of that cycle. Their first difference has connecting image
$$
\left[\sum_{\substack{b\\\text{intermediate shapes}}} LR_b-Q_1W_0+\alpha Q_1W\right].
$$
Indeed subtract a full universal boundary to align the leading representatives. Apply $Q$ to the remaining difference before taking its order-one coefficient. The chain identity gives the first term and the contact just proved zero. The leading ideal difference gives the last two terms with the displayed signs. A different alignment adds a universal closed leading term whose first map vanishes.

Solving on the entire incoming image gives the following values. The last column counts all rows checked **in addition** to the nonsingular square of size equal to the incoming rank plus one.

| $T$ | Incoming matrix | Rank | $\alpha$ | Extra rows |
|---|---:|---:|---:|---:|
| EDCB | $1963\times3786$ | 1573 | $-1/8$ | 389 |
| FCCB | $1085\times2157$ | 899 | $-4/39$ | 185 |

Hence the orthogonal marked expression is given by the universal classical coordinates of
$$
LX_0-W_0+\alpha W.
$$
The direct checks of the incoming coefficients are in [the EDCB](exact/data/B/EDCB.certificate.gz) and [FCCB](exact/data/B/FCCB.certificate.gz) columns. In each file the initial rows give the actual incoming preimage. The tail multiplies the ordered first columns, with zero on the inhomogeneous column.

## Symplectic input and output

At $CBBBB$ the dimension of $H^{10}(I)$ is two and the map to universal cohomology has rank one. [The chosen ideal cycle](exact/data/C/source.gz), denoted $R_C$, spans its kernel modulo boundaries. With $H^9(C)=0$ the finite odd class is determined uniquely by its connecting image.

Choose the $FCC_{10}$ ideal cycle detected by its first image in $EBBB_{10}$. Apply the five [variations](exact/variation.hpp) through $ECC$ with coefficients $(8,9,4,3,-6)$. Denote the resulting column by $W_C$ in each output. Direct splitting gives $Q_0W_C=0$ on 14,540 rows for EDCB and 10,197 for FCCB. Write `cup` for the quadratic matching insertion with the exact orientation of [append.hpp](append.hpp). Solve
$$
\beta Q_1W_C=-\operatorname{cup}(R_C)\pmod{Q_0I^{11}_V}.
$$

| $T$ | Incoming matrix | Rank | $\beta$ | Extra rows |
|---|---:|---:|---:|---:|
| EDCB | $2173\times4316$ | 1753 | $-237392/24310125$ | 419 |
| FCCB | $1179\times2366$ | 981 | $-29674/2083725$ | 197 |

The right side is nonzero in both quotients. The exact preimages are in [EDCB](exact/data/C/EDCB.certificate.gz) and [FCCB](exact/data/C/FCCB.certificate.gz). The [first remainder identity](../so7_window_20261221/level30/RING.md#first-coefficients-at-length-twelve) identifies the connecting image of a marked expression vanishing at leading order with the negative first map of its leading ideal cycle.

Fix the scale of the new symplectic vector as follows. In the native complex let multiplication by $L$ in the DCBBB channel send it to the reduction of the marked lift of $\beta W_C$ divided by $\hbar$, in the corresponding dotted-pair frame. This determines it uniquely. Indeed both spaces are lines and the matching insertion just tested is nonzero. The conversion from `cup` to $L$ is a fixed nonzero scalar from the same two endpoint pairs. Likewise the first matrix differs from the native relative coefficient by a fixed factor. Neither conversion depends on $T$. Thus the same vector gives the indicated reduction in EBBBB. This prescription fixes only the scale of an **unmarked** vector by one channel.

To express these maps on the same compact input as the orthogonal calculation, commute the input determinant removal and dotted-pair insertion past the quadratic spectator. The unique path with the shifted input $CBBBB$ has $a=CBBB$. In the order EDCB, FCCB its coefficients are
$$
\frac{3}{8}\,2=\frac34,\qquad
\frac3{10}\frac{12}{7}=\frac{18}{35},\qquad
\frac34\frac{-237392}{24310125}
=\frac{18}{35}\frac{-29674}{2083725}
=-\frac{59348}{8103375}.
$$
This gives the symplectic marked column in each common frame by taking the universal coordinates of the corresponding weighted $\beta W_C$ and dividing its marked expression once by $\hbar$. [The simultaneous equation](README.md#one-map-and-its-inverse) uses the two columns together.
