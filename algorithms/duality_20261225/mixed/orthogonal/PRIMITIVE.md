# The surviving input and the lower pairing

[Line proof](README.md) · [Source construction](../line/source.cpp) · [Physical first projection](first.cpp) · [Matching conventions](../../../so9_sp4_marked_20261221/COLOUR.md) · [Source checks](primitive.txt)

## Isolating the one surviving direction

Let $C$ be the universal trace complex and $I$ the kernel of evaluation at nine colours. The splitting differential $Q_0$ raises letter number by one. The first quantum coefficient $Q_1$ preserves it. Write $A,B,\ldots$ for transposed Taylor row lengths $1,2,\ldots$, with the letter count as subscript. At $FCCB_{12}$ there are 73 classical finite copies, of which 69 are universal images. The [first rank theorem](../../../so9_sp4_33_20261221/FIRST.md#upper-bounds) and [full table](../../../so9_sp4_33_20261221/data/comparison.csv) give four incoming hits in the universal image. Of the other four copies, three map to $EBBBB_{12}$. The surviving dimension is $73-4-3=66$, with $69-4=65$ leading marked. No higher outgoing is possible because the third row has length three.

Take the remaining column at $ECC_{11}$ modulo $Q_0I^{10}$, denoting it here by $D_{\rm low}$. Its three coordinates have incoming rank two. Solve $Q_0U_0=D_{\rm low}$ in $C$. On the column apply the [cubic variation](../../../so7_sp3_mixed_20261223/exact/variation.hpp) and the [quadratic hook](../../../so7_sp3_mixed_20261223/hook.hpp) through $ECCA$, taking their $FCCB$ projections. The first operation replaces a singleton by two singles and one exterior pair, summing over the three positions of the pair on the inserted chain of letters. The second multiplies by a separate length-two trace with one exterior pair. Use their difference with coefficient $9/7$ on the hook. Subtract an ideal split to set the entire $ECBB$ singleton prefix to zero. Denote the result by $d$.

[primitive.py](primitive.py) makes the same linear combination with opposite sign on $U_0$ and subtracts the ideal preimage. The resulting $X_0$ satisfies $Q_0X_0=d$ on all 9,884 rows of the ambient frame. Splitting inserts an edge and cannot shorten the first colour row, so the frame with first row at least eight contains the full result. In the ideal at $FCCB$ the three dimensions at lengths $12,13,14$ are $1267,952,247$. The outgoing rank from 13 reaches 247. The incoming rank reaches 701, which is exact since the independent cohomology dimension is four. Adjoining $d$ gives rank at least 702. Thus $d$ is a nonboundary. The deleted prefix has 232 rows, with a minor of size 231 in the incoming split. The gauge equation and closedness of $d$ are checked on all rows over $\mathbb Q$.

To test the first differential take **only** the unweighted physical projection $FCCB\to EBBB\to EBBBB$. This is the unique possible map on the lowest classical cohomology, by the [Taylor shift rule](../../../so9_sp4_33_20261221/FIRST.md). Put $z=Q_1 X_0$, $q_1=Q_1d$ in that projection. The output uses first colour row at least six since two endpoints can be removed in a contraction. Let $A$ be the universal split from 12 to 13 on that frame and let $S$ be the four [commuting symbol rows](../../../so7_sp3_mixed_20261223/REVIEW.md#testing-the-commuting-symbol). The first check is
$$
 Az=-q_1,\qquad
 \operatorname{rank}\begin{pmatrix}A\\ S\end{pmatrix}
 =453+4=457 .
$$
Here all 457 rows have a unit minor. Hence $S$ has rank four on rational cycles, attaining the **whole** universal cohomology dimension at this type. The same symbol rows on universal cochains kill all split boundaries. Thus vanishing on a cycle implies exactness in $C$.

In the 36-column ideal frame the code finds $R$ with
$$
 Q_0R=-q_1,\qquad S(R-z)=0.
$$
It checks every entry of both equations in characteristic zero. Consequently $R-z$ is a universal split and the class of $X_0$ has zero first differential at finite colour. This identifies its connecting column with the unique surviving outside line. The matching routines use arithmetic at 251 to select minors. All inverses, preimages and null equations used to prove vanishing are checked by rational substitution.

## The product in the ideal

Take the defining quadratic $L$ on the left, and the $FECB_{14}$ channel of the product. Work before specialization, lifting a regular closed finite representative to $X_0+\hbar X_1+\cdots$ in $C$. Its differential has the form $d+\hbar R+\cdots$ with coefficients in $I$, now retaining **all** Taylor components. Thus
$$
 Q_0 R=-Q_1d,\qquad R-Q_1X_0=Q_0 X_1 .
$$
Existence here follows from survival on the full finite complex. A different lift of the connecting class at order zero differs by a universal class and a finite boundary. Universal classes lift by the closed products, so one can arrange the stated initial term.

The product has zero connecting class at leading order. Indeed the only nonstable copy at $FECB_{14}$ has [injective outgoing first map](../../../so9_odd_20261222/RANKS.md#completing-the-first-ranks), whereas this product survives the first differential by the derivation identity. Hence $Q_0W=Ld$ for some $W\in I^{14}$. At order one use the [ordered product identity](../../../quantum_ring_strict_audit_20261204/DIRECT_PRODUCT_REVIEW.md#3-spacetime-derivatives-and-iterated-products). A contact on $L,d$ needs one odd derivative on one scalar and two on the sole double of $d$. All twelve singletons of $d$ are untouched. Their diagram is obtained by removing a vertical pair from $FCCB$ and must fit in $EDBBB$. Only $ECBB$ does. The contact is zero by the gauge test. The contact on $L,X_0$ remains included in the coefficient of the product.

When projecting to $EDBBB$, first interchange the spectator quadratic with the removed flavour triple, then with the dotted pair. For each final intermediate diagram $b$ let $R_b$ denote the corresponding weighted projection of $R$, and $q_b(d)$ that of $Q_1d$. The [strip exchanges](../line/routes.cpp) have the following coefficients, with zero in an empty position.

| Diagram after the triple | $EBBBB$ | $ECBBA$ | $EDBB$ |
|---|---:|---:|---:|
| $EBBB$ | $7/5$ | $-7/9$ | $2/45$ |
| $ECBA$ | | $7/9$ | $-2/45$ |

These are changes of order in a single tensor. The proof can equally retain $L$ and the active sites separately until the last projection. It uses $Q_0R_b=-q_b(d)$ for the actual correction, with no assertion that the physical test above suffices to compute the other components.

Subtract a closed marked lift of the universal cycle $LX_0-W$ from the product and align its leading term by a universal boundary. At order zero the difference is $W$. At order one apply the differential. This gives
$$
 \sum_{\substack{b\\\text{intermediate diagrams}}}LR_b-Q_1W
 \quad\text{in}\quad I^{14}_{EDBBB}\cap Q_0 C^{13}_{EDBBB}.
$$
The kernel of $H^{14}(I)\to H^{14}(C)$ there has dimension $5743-1230-4499-13=1$. The [first action on closed ideal columns](../README.md#independent-first-order-checks) fills it, since the augmented rank is 4500. Adjust $W$ by a closed identity at $FECB_{14}$ to make the difference an ideal split. This argument imposes no auxiliary choice of homogeneous correction. Since $H^{13}(C)=0$, the first difference of the two finite products is now a boundary.

Subtract the marked product of $L$ with the [lower Cartan value](../../support/README.md#vanishing-at-every-order). At the lowest labels the remaining marked expression has exactly the [two coordinates](../RIGID.md) at $FECB$. Its two orders are zero and one by the [marked calculation](../../level34/MARKED.md#direct-and-translated-gains). Agreement through the first coefficient suffices in the homogeneous grading. Equivalently, any later first discrepancy would require third row at least four in a horizontal two-strip extension of $FCCB$, impossible by interlacing. See the [rank-three argument](../../../so7_sp3_mixed_20261223/README.md#why-these-coefficients-determine-the-products) for the shift on the entire Taylor module. The test $\varphi$ kills the subtracted product on cochains.

## The lower term

In the [dual proof](README.md#returning-to-ordinary-cochains) put $P'=L^*Z$ after coupling to $FCCB$. This is a polynomial of fourteen singles with ten even-ended paths. It need not be a cut cycle. But $\delta P'$ is represented by symmetric words, so $\mu P'$ is an ordinary identity functional and is join closed. It therefore pairs to zero with the gauge split in $d$.

In the hook term a separate length-two circle with a double must be extracted from $\mu P'$. The double can only come from joining on that circle, since $D_{\rm low}$ consists of singles. This pairs the original length-three circle with the split of the quadratic hook, which is zero.

For the variation use three equal new Taylor covectors $r$, sufficient by polarization of the horizontal strip. The two inserted edges must be unmarked in the dual. Indeed the transpose deletes the two prescribed edges, and this operation commutes with marking the remaining ten edges. This follows first on labelled matchings and then by the letter and slot projectors. Thus in $\mu P'$ three consecutive letters are selected. They include the double, in any of the three positions with the same coefficient. Before the join these are four consecutive singles $u,v,w,x$. Contracting the exterior pair with one new slot gives the difference of its two orders. Up to the common insertion factor the contribution is
$$
\begin{aligned}
 &(u r(v)-v r(u))r(w)r(x)
 +r(u)(v r(w)-w r(v))r(x)\\
 &\hspace{15mm}{}+r(u)r(v)(w r(x)-x r(w))\\
 &=u r(v)r(w)r(x)-r(u)r(v)r(w)x .
\end{aligned}
$$
The two terms remove the last or first three slots of the window. Consecutive windows cancel in the interior. The cyclic sum is zero. On an open path only removal of the final three minus removal of the initial three remains.

This difference is exactly the coefficient of the alternating mixed three-slot path in $\delta P'$, paired with $r$ in each slot. In the [endpoint coordinates](SECTION.md), an initial three-slot cut with left end $i=0,1$ uses inner label $3-i$ and has sign $(-1)^{3-i+i}=-1$. At the final cut with right end $j=0,1$ the sign is $(-1)^{j+j}=1$. A circle cut to a single length-three path vanishes on the equal slots by odd reversal. The extraction kills $U$ on even ends because the fully polarized length-three path has symmetric ends. Thus it is well-defined on the quotient. [local.py](local.py) also verifies the windows and signs for every allowed length. There are at most five letters on a path and at most four on a circle. Finally [the certificate](checks.txt) has zero such coefficient in $L^*V$. This proves $\langle\mu L^*Z,d\rangle=0$ on the entire input.
