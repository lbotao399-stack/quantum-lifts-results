# The orthogonal product and the level-34 isomorphism

[Two coordinates](../line/README.md) · [Input](PRIMITIVE.md) · [First action](ACTION.md) · [Trace calculation](TRACE.md) · [Polynomial coordinates](SECTION.md) · [Checks](checks.txt)

The $SO(9)$ product has line $\mathbb Q(940,-609)$ in the [rational chart](../line/basis.txt). This is also the [independent symplectic answer](../symplectic/README.md). The identification of the marked trace expressions extends to a charge-preserving **algebra isomorphism through level 34** over the Laurent field in the formal loop parameter $\hbar$, for the [ordered relative complex](../../../n4_d2_20261219/WARD.md) of $SO(9)$ and $Sp(4)=USp(8)$.

Here is the map. At each end take the [zero-Cartan primitive](../../support/README.md) at level 30. Use its product with the defining scalar quadratic $L$ in the fifteen-dimensional channel to fix its scale, by giving the product the common coordinates $(940,-609)$. Match the resulting ten primitive components, and match their remaining 45 independent quotient products by multiplication. Extend on complementary bases charge by charge, taking the reverse choices for the inverse. The [mixed kernel and sufficiency proof](../RIGID.md#sufficiency) shows why this tests every product. There are no unmarked positive-level products to test below 34. The [regular lattices](../../level34/MARKED.md#relative-elementary-divisors) remain different. The map on the ten-dimensional primitive quotient has a [forced simple zero](../../finite/line/ORDERS.md). This calculation does not construct the physical map at inverse couplings.

## The functional to be evaluated

Use $C$ for the universal trace complex, $I$ for the ideal of finite identities, and $Q_0,Q_1$ for the split and first quantum coefficient. In diagrams $A,B,\ldots$ mean transposed Taylor rows of lengths $1,2,\ldots$. The subscript gives the letter number. At $FECB_{14}$ the kernel of the four-plane evaluation has dimension $322-189=133$. The common relations have dimension 131. For the two remaining coordinates $x,y$ take
$$
 \varphi(x,y)=609x+940y .
$$
The [universal representative](../symplectic/TRACE.md#the-stable-functional) is a split cocycle on cochains. It is zero on the entire product of $L$ with the lower $FCCB_{12}$ cochains, as checked by [deletion](SECTION.md#deleting-the-quadratic).

Take the [orthogonal input](PRIMITIVE.md) $X_0$ with $Q_0X_0=d$ in $I$ at $FCCB_{13}$. The product is measured by the universal cycle $LX_0-W$, up to subtracting a lower marked product. The required identities in $I$ are
$$
 Q_0W=Ld,\qquad Q_1 W=\sum_{\substack{b\\\text{intermediate diagrams}}} LR_b
          \pmod{Q_0 I},\qquad Q_0R_b=-q_b(d).
$$
Here $q_b(d)$ is the indicated projection of $Q_1d$ with the spectator recoupling included. The input proof gives existence over the rationals without choosing a section of the 33,045-dimensional incoming space. We will show $\langle\varphi,W\rangle=0$.

## An identity of dual cochains

Resolve $I^*$ by [opening ten edges](../../../so11_window_20261220/RESOLUTION.md#exact-resolution-by-opening-edges). The star denotes algebraic dual. In resolution degree $p$ there are $10+p$ open paths with $p$ odd ends. Write $\mu$ for joining neighbouring packets, representing $Q_0^*$, and $\delta$ for cutting an ordinary edge. Write $D=\mu+\delta$ on the quotient by the odd substitution $U$. Ordinary identity functionals are exactly the $\delta$-closed terms at $p=0$. Positive degrees are exact for $\delta$ since at most 16 letters occur and $16-10<10$. We use the [same nine-colour resolution](../../../so9_odd_20261222/RANKS.md). Marking a stable functional means taking its ten-edge restriction to $I^*$.

Let $X$ be the [first certificate](SECTION.md) of type $EDBBB$ at $p=1$, represented by symmetric words of singles without circles. It satisfies $\mu X=\delta X=0$. Choose $P$ of that highest type at $p=0$ with $\delta P=X$. Then $\mu P$ is an ordinary identity cocycle. Write $q$ for the lifted transpose of $Q_1$. The [first-action computation](ACTION.md) gives
$$
 q\mu P=JY+D(H_0-qP-HY),\qquad Y=qX+\delta H_0 .
$$
Neither $H_0$ nor $HY$ contains a circle. The first has $p=0$, the second $p=1$. The [trace computation](TRACE.md) gives the other side. Write $T$ for the corrected one-hook factor, $W_{\rm hook}T$ for the second certificate with that factor inserted, and $V$ for the third. Then
$$
\begin{aligned}
 \operatorname{mark}\varphi
 &= D B_{\rm mark}+\frac{16}{9}
    \left(D(W_{\rm hook}T+V)+\frac{21242325}{22}JY\right)\\
 &=\frac{56646200}{33}\,q\mu P+D B ,\\
 B&=B_{\rm mark}+\frac{16}{9}(W_{\rm hook}T+V)
          -\frac{56646200}{33}(H_0-qP-HY).
\end{aligned}
$$
Here $\varphi$ in a cochain equality uses the common integral multiple of the rational row specified in the trace calculation. This scale cancels from the zero test. The verifier checks the polynomial equality over $\mathbb Q$.

## Returning to ordinary cochains

Write $B=B_0+B_1$ according to $p$. Since both terms being compared are ordinary, $\delta B_1=0$. Choose $Z$ of degree zero with $\delta Z=B_1$. Then $B-DZ=B_0-\mu Z$ is ordinary and
$$
 \operatorname{mark}\varphi=\frac{56646200}{33}q\mu P+\mu(B_0-\mu Z).
$$
The correction $-\mu Z$ matters because $W$ need not be a cycle. Write $L^*$ for deleting the scalar quadratic, with the dual Taylor coupling understood. The normalized circle deletion is used on both sides of every pairing. Any common nonzero conversion to the defining trace multiplies both sides. The trace primitive and the coefficient of $T$ have vanishing deletion in the required projection. Deleting from the open correction to $T$ gives zero as well. Thus at $FCCB$
$$
 L^* B_0=\frac{56646200}{33}L^* qP,\qquad
 \delta L^* Z=\frac{16}{9}L^* V .
$$

Before coupling to $FCCB$, every component of $L^*P$ is ordinary since $\delta L^*P=L^*X=0$. Hence
$$
\begin{aligned}
 \langle q\mu P,W\rangle
 &=\langle \mu P,Q_1 W\rangle\\
 &=\sum_{\substack{b\\\text{intermediate diagrams}}}
          \langle L^*P,Q_0R_b\rangle\\
 &=-\sum_{\substack{b\\\text{intermediate diagrams}}}
          \langle L^*P,q_b(d)\rangle
 =-\langle L^*qP,d\rangle .
\end{aligned}
$$
For the last equality, deleting an unchanged circle commutes with acting on the other letters. This is precisely the [recoupling of the two strips](PRIMITIVE.md#the-product-in-the-ideal). In the lifted colour exchanges every changed edge still has an end on a selected letter. A new scalar circle must contain the selected single, leaving the other selected site as the double. The twelve untouched singles would have to be of type $ECBB$, removed from $d$. The potentially nonordinary terms are therefore zero already before pairing. Equivalently these identities can be read on individual polarized slots before taking the strip components, so no separately normalized lower first matrix enters this cancellation.

It remains to test $\mu L^*Z$ on $d$. The projected $L^*V$ has **985 nonzero terms**. None contains the alternating mixed path of length three. The [local calculation](PRIMITIVE.md#the-lower-term) proves
$$
 \langle\mu L^*Z,d\rangle=0 .
$$
Combining the two pairings with $Q_0W=Ld$ gives
$$
 \langle\varphi,W\rangle
   =-\frac{56646200}{33}\langle L^*qP,d\rangle
     +\langle L^*(B_0-\mu Z),d\rangle=0 .
$$
The [three-plane restriction](../README.md#the-remaining-fifteen-products-are-nonzero) proves the product nonzero. Thus this annihilator determines its line.

## Replay

Use the [window dependencies](../../window/CHECKS.md), NumPy and GMP with the C++ interface. The source builder uses `GMP_PREFIX` if set. Run from this directory, with assertions enabled.

~~~sh
set -eo pipefail
python3 -Bu primitive.py | diff -u primitive.txt -
python3 -Bu verify.py | diff -u checks.txt -
~~~

The first command reconstructs the source from matching tensors. It is the longer computation. The second rebuilds the chart and the trace polynomial, checks the three [exact vectors](vectors.txt.gz) and verifies the two sides of the identity. Both build in temporary directories. The [seven direct solves](../line/README.md) use different coordinates on the identity complex and provide independent checks.
