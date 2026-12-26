# The mixed line cannot be moved by changing the ten generators

[Questions](../LINE_TEST.md) · [Input changes](../MIXED_LIFT_TEST.md) · [Products](README.md) · [Common algebra](../level34/MARKED.md) · [Checks](rigid.txt) · [Direct coefficient tests](line/README.md)

Work through level 34 with the defining traces and all their translations fixed, over the Laurent field in the formal loop parameter $\hbar$. At rank four take the [zero-Cartan lifts](../support/README.md) of the two first primitive multiplets. In the three-dimensional flavour space $V$ these are copies of $S^3V$, with the common determinant factor suppressed. Write $L$ for the quadratic in $S^2 V$ and use the [mixed map](README.md#the-three-tests) modulo the marked span. Its kernel is the fifteen-dimensional representation with rows $(3,2)$.

On this kernel the **actual** product lands in the common marked algebra. In the transposed Taylor notation $A=1,B=2,\ldots$ with the number of letters as subscript, it lies in the two-dimensional space of zero Cartan value in the multiplicities at $FECB_{14}$. Each theory specifies a nonzero line there. The truncated marked identification extends to a charge-preserving algebra isomorphism **if and only if these two lines coincide**. This criterion allows arbitrary linear changes of lifts at each physical charge. No equivariance of the proposed isomorphism is assumed.

To locate the two columns, the reverse Taylor operations annihilate the native lowest representatives on the first nonzero page. For their regular lifts the first discrepancy would have zero Cartan value in one of the [injective lower spaces](../support/README.md#vanishing-at-every-order), so it vanishes. The operations also kill $L$ and are derivations. The marked algebra is the free recipe algebra modulo the [constant Taylor kernel](../level34/MARKED.md#exhaustion-and-constancy). Thus at the conserved top $(7,6,4)$, excess $2J_L=2$ and right spin zero, its only possible lowest inputs have types
$$
 GFD_{15},\qquad FECB_{14},\qquad EDBBB_{13}.
$$
All marked inputs have even length, leaving just the middle type. The rank there is 191 and the Cartan rank is 189. The products are nonzero by the [three-plane measurement](README.md#the-remaining-fifteen-products-are-nonzero). Compact equivariance of the two native maps makes each a single multiplicity column.

## The quotient forces a common scalar

At level 30 any isomorphism as above induces an invertible map $T$ on the ten-dimensional quotient. At level 34 it must preserve the mixed kernel via $T\otimes1$. On the pure tensor $v^3\otimes q$ the quotient detector is $v\otimes v^2 q$ in $V\otimes S^4V$. Fix a nonzero linear functional $\ell$ on $V$ and evaluate the quadratic factor of the kernel at $\ell^2$. The resulting cubics fill
$$
 V\, S^2(\ker\ell)\ \subset S^3V .
$$
Indeed, contraction of the four symmetric detector slots with $\ell$ shows that the cubics vanish after contracting any two slots with $\ell$. This gives the inclusion. Conversely polarize the two-row tensor $u(x\wedge y)^2$, meaning the first factor $u$ followed by two antisymmetrized pairs distributed between the cubic and quadratic. Choose $\ell(x)=0,\ell(y)=1$. This gives $u x^2$ after evaluation, spanning the claimed seven dimensions.

It follows that $T^*$ preserves $\ell^2 V^*$ for every $\ell$, where the star denotes the algebraic dual. For each $w\in V^*$,
$$
 T^*(\ell^2w)=\ell^2 A(w)
$$
with $A$ independent of $\ell$. In fact the cubic evaluated at an indeterminate vector $z$ is divisible by $\ell(z)^2$ over the rational functions in $\ell$. The divisor is primitive as a polynomial in $z$, so polynomial division holds over the polynomial ring in $\ell$ as well. Both sides have degree two in $\ell$. Polarizing the first two slots and exchanging the second and third now gives $\ell\,A(w)=w\,A(\ell)$ in the symmetric algebra. This forces $A$, and hence $T$, to be scalar. [rigid.py](rigid.py) separately obtains 99 independent linear equations for all 100 matrix entries.

## Every compatible marked addition has zero projection here

Let the ten additions to the primitive be arbitrary marked elements at their charges. Project them to polynomial Cartan jets. Their products with $L$ must vanish simultaneously on the $(3,2)$ kernel because both native products have zero Cartan value there. On four planes the scalar trace gives a generically nondegenerate form on the flavour triplet. Apply the [two-pair contraction](../finite/TWO.md#the-direct-term-on-the-last-two-channels) with $a=3$ to the cubic of added values. Its ten components all vanish. This applies separately in every remaining jet monomial and at each Laurent order, since the multiplying quadratic contains only undifferentiated scalars. Polynomiality gives vanishing before inverting the Gram determinant.

On marked expressions restriction is just evaluation of the trace recipes. Its kernel splits by Taylor type and length. In multiplication by $L$ the **only** possible input diagrams contributing to $FECB_{14}$ have length twelve and differ from $FECB$ by a horizontal pair. [The complete list](rigid.txt) is

| Input | EDCB | EEBB | EECA | FCCB | FDBB | FDCA | FEBA | FEC |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Free | 69 | 50 | 67 | 77 | 86 | 161 | 162 | 86 |
| Marked | 54 | 42 | 58 | 65 | 73 | 141 | 145 | 73 |
| Cartan | 54 | 42 | 58 | 65 | 73 | 141 | 145 | 73 |

Every one injects on the Cartan. Thus no arbitrary shift contributes to this projection. At the same compact weight other marked inputs need not inject. For instance $HCC_{12}$ has ranks 85 and 84 but its first row is too long.

[relations34.py](../level34/relations34.py) also checks the actual multiplication on all 77 free $FCCB$ columns. The universal rank is 77, the rank modulo the target relations is 65, and the diagonal product rank is 65. These lower bounds reach the source bounds. The [two-field transcript](../level34/relations34.txt) gives all five horizontal deletions at $FCCB$ and all eight at $FECB$. The joint latter rank on the diagonal kernel modulo the rank-three relations is one in both fields. This last observation alone gives no rational upper bound.

## Sufficiency

If the columns span the same line, rescale the level-30 primitive by the common nonzero ratio. Identify its 45 independent quotient products at 34 by the actual products on the other side. The fifteen remaining products now agree in the marked algebra. Choose arbitrary matching bases of the complementary spaces charge by charge. This gives the required map and its inverse by reversing the choices. The [full spectrum](../level34/README.md) gives equal dimensions. The first positive level is four, with only the six quadratics, and there is no unmarked component below 30. Consequently the construction accounts for every product in this truncation. If the lines differ, the preceding two tests rule out an extension fixing the marked expressions.

Run `python3 -BS rigid.py` in this directory and `python3 -Bu verify.py` in [level34](../level34/). The [orthogonal](orthogonal/README.md) and [symplectic](symplectic/README.md) rational proofs give the same line $(940,-609)$. Thus the criterion is satisfied.
