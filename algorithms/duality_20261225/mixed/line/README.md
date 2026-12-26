# The first mixed product in the two-dimensional space

[Algebra criterion](../RIGID.md) · [Prior calculation](../../../so7_sp3_mixed_20261223/TENSOR.md) · [Test](../../LINE_TEST.md) · [Exact projection](rational.txt) · [Seven comparisons](residues.txt)

In the ordered relative complex, take the fifteen-dimensional channel of the first primitive times the defining quadratic scalar $L$. Use the [common marked algebra](../../level34/MARKED.md), allowing Laurent series in the loop parameter. The table records the two coordinates of the product up to an overall factor at each end. Here $Sp(4)=USp(8)$. The two axes are [rational combinations](basis.txt) of the 322 universal columns at $FECB_{14}$. As in the [rank calculation](../README.md), letters $A,B,\ldots$ encode transposed Taylor rows of sizes $1,2,\ldots$, and the subscript counts letters.

| Prime | $SO(9)$ | $Sp(4)$ | Determinant in the field |
|---:|---:|---:|---:|
| 251 | (198,182) | (146,48) | 0 |
| 239 | (23,24) | (35,182) | 0 |
| 233 | (21,178) | (154,218) | 0 |
| 229 | (144,10) | (103,163) | 0 |
| 227 | (129,120) | (56,126) | 0 |
| 223 | (1,57) | (161,34) | 0 |
| 211 | (26,112) | (59,173) | 0 |

Every displayed column $(x,y)$ is nonzero and satisfies $609x+940y=0$ in the given field. These computations suggest the rational line $(940,-609)$. Their product of primes is $34\,188\,197\,278\,538\,263$. There is no height bound here to turn these congruences into a proof of equality over the rationals. Independent rational calculations prove the line for [both the orthogonal](../orthogonal/README.md) and [the symplectic group](../symplectic/README.md).

## Two tests on universal traces

At $FECB_{14}$ the four-plane evaluation has kernel of dimension $322-189=133$. In [chart.py](chart.py) generate the 131 common relations by products, translations and the quartic current from the earlier kernels. Use the [two-double projection](../../../so7_sp3_mixed_20261223/REVIEW.md#testing-the-commuting-symbol) on three quadratic and two quartic traces. Each of the [69 rows](paths.txt) specifies a Taylor path through the two doubles, the corresponding scalar path, then the order of the two quartic additions. This commuting evaluation vanishes on every universal split boundary.

Stack the constraints of vanishing on the common relations and on the products of **all** lower commuting cochains of type $FCCB_{12}$ with $L$. This last condition includes the effect of subtracting the lower diagonal value of the orthogonal representative. The constraint matrix has 69 rows and 514 columns. The [two left kernel vectors](projection.txt) and a minor of size 67 establish its exact rank. On kernel columns 51 and 73 of the four-plane calculation, in the zero-based order of the script, the resulting two rows give the [invertible matrix](frame.py)
$$
\begin{pmatrix}
 -24729705/26519 & -15497539200/5383357\\
 -409058936/397785 & -583102693888/48450213
\end{pmatrix}.
$$
The independent dimension check adds these columns to the 131 propagated relations before projection. The matrix, its inverse and the kernel checks are rational. The [lower-rank conversion](../../../so7_sp3_mixed_20261223/REVIEW.md) drops a common factor $2^{14}14!$ here, which cancels on lines.

## The two linear systems

Let $I$ be the ideal of finite trace identities in the universal complex $C$. Use the [split and first-action matrices](../../../so9_sp4_marked_20261221/COLOUR.md) for $Q_0,Q_1$. All statements about coefficients use their common input and output conventions. An overall nonzero factor on an entire mixed column does not affect its line.

* For $Sp(4)$ the connecting image of the primitive is the kernel of $H^{12}(I)\to H^{12}(C)$ at $EBBBB$, of dimension $5-4=1$. Take its generator $R$. Find $W\in I^{14}$ at $FECB$ with $Q_0W=0$ and $Q_1W=LR$ modulo $Q_0 I^{13}$ at $EDBBB$. The connecting identity gives the marked expression up to sign for the mixed product multiplied by the loop parameter. The [two simple zeros](../../../so9_odd_20261222/symplectic/README.md#two-simple-zeros) exhaust this target.
* For $SO(9)$ start with the class of $D$ at $ECC_{11}$ in $I$ and solve $Q_0U=D$ in $C$. Apply the cubic variation and subtract $9/7$ times multiplication by the quadratic hook through $ECCA$. The [result](source.cpp) at $FCCB_{13}$ raises the incoming rank from 701 to 702. Change it by a split to remove all 232 entries with singleton prefix $ECBB$. This uses a submatrix of rank 231. Call the result $d$ and use the corresponding preimage $X$ with $Q_0X=d$.

  With $L$ on the left the first contact on $L,d$ requires one odd derivative on a scalar and two on the unique double of $d$. The untouched twelve singletons must have a diagram contained in $EDBBB$. Of the vertical two-strip removals from $FCCB$ only $ECBB$ fits. Thus the indicated contact vanishes. The contact on $L,X$ is included through the chain identity.

  For the order-one correction before multiplying, take the weighted components $z_b,q_b$ of $Q_1X,Q_1d$ in [routes.cpp](routes.cpp). After removing the flavour determinant, the intermediate diagram is $EBBB$ or $ECBA$. Inserting the dotted pair gives $b=EBBBB,ECBBA,EDBB$. Solve
  $$
  Q_0R_b=-q_b,\qquad R_b-z_b\in Q_0 C^{11}.
  $$
  For the second equation the commuting tests attain the full universal ranks $4,10,14$ on cycles. The stacked ranks on the ideal are $8,76,54$ and the incoming ranks $28,137,101$, adding to $36,213,155$. The freedom is exactly the split image. The computation checks $Q_0(\sum_{b\;\mathrm{intermediate}} LR_b)=-Q_1(Ld)$.

  Finally solve
  $$
  Q_0W=Ld,\qquad Q_1 W=\sum_{b\;\mathrm{intermediate}} LR_b\pmod{Q_0 I^{13}} .
  $$
  The universal cycle $LX-W$ gives the marked coordinates by the [connecting argument](../../../so7_sp3_mixed_20261223/TENSOR.md#orthogonal-output). The two tests kill the first term already on cochains. Subtracting the [lower marked lift](../../support/README.md) therefore leaves the same two readings up to sign.

[product.cpp](product.cpp) attains the two full source split ranks $33\,045$ and $37\,560$ by column combinations. The uncompressed split is evaluated again on the answer. The entire incoming matrix at the target has ranks $4\,499$ and $6\,248$. Appending homogeneous first images gives $4\,500$ and $6\,250$, reaching the [independent upper bounds](../README.md#independent-first-order-checks). The code checks every coordinate of the resulting preimage. Further homogeneous changes are invisible modulo the common relations by exhaustion of the leading and simple gains. [compare.py](compare.py) applies the rational change of basis last.

## Reproduction

Use the [window dependencies](../../window/CHECKS.md) and run in this directory with assertions enabled.

~~~sh
set -eo pipefail
python3 -Bu chart.py | diff -u rational.txt -
python3 -Bu compare.py | diff -u residues.txt -
~~~

The calculation builds in temporary directories. The comparison records SHA-256 digests of the two source files where used, the right hand side, the ideal columns, their incoming preimage and the 69 readings. The data digests use signed bytes in row order. The random choices supply trial columns only. The ranks and full equations are verified separately. The [open-path test](../../OPEN_TEST.md) concerns a separate calculation in characteristic zero.
