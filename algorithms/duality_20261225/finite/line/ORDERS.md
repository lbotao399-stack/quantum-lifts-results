# A simple zero forced by mixed multiplication

[Finite subgroups](README.md) · [Rational product](../../mixed/orthogonal/README.md) · [Marked orders](../../level34/MARKED.md#relative-elementary-divisors) · [Determinants](kernel.txt)

Work through level 34 from $SO(9)$ to $Sp(4)=USp(8)$ with the same trace recipes and loop parameter $\hbar$. A regular lattice is the intersection of the subspace over Laurent series with the power-series cohomology modulo torsion. On a quotient use the image of that lattice. An order is the exponent of the first nonzero coefficient. All claims concern the formal ordered relative complex.

## Which marked direction vanishes

In the two-dimensional space of zero Cartan value at $FECB_{14}$ the orthogonal theory has one line of order one. All transverse constant directions have order zero. The symplectic theory has order one on the entire plane. These are the [first image ranks](../../mixed/README.md#independent-first-order-checks). The letters $A,B,\ldots$ indicate transposed Taylor row lengths $1,2,\ldots$, and the subscript counts letters.

Take the **second** orthogonal column in [product.cpp](../../mixed/line/product.cpp). It is a closed element of the ideal of finite identities for the splitting differential $Q_0$. Its universal cohomology class is a marked expression vanishing at leading order at nine colours. Modulo 251 it gives $(154,0)$ in the [same chart](../../mixed/line/README.md). The split rank $33\,045$ is the rational rank. Thus the column lifts to a rational cycle over the ring localized at 251, by a unit minor. The endpoint and symbol denominators are units and the two chart rows have invertible frame there. Equivalently apply the two fixed rational functionals directly to any such lift. Its value on four diagonal planes is zero since the class is represented by a finite identity. The two readings determine its image modulo the common relations. In the residue field,
$$
 \det\begin{pmatrix}940&154\\-609&0\end{pmatrix}=163\ne0 .
$$
This single minor proves **independence** over the rationals. [kernel.py](kernel.py) checks the same lower bound at seven primes using [the direct measurements](../../mixed/line/residues.txt). Thus this cycle spans the orthogonal vanishing line, and the mixed direction $(940,-609)$ has orthogonal order zero. No reconstruction of that vanishing line from residues is needed.

## The scalar on the first primitive

The [orthogonal product](../../mixed/orthogonal/PRIMITIVE.md#the-product-in-the-ideal) of the regular zero-Cartan primitive with the quadratic on the mixed kernel is a nonzero constant multiple of the common marked direction. The [symplectic product](../../mixed/symplectic/README.md) for the regular input is a nonzero constant times that expression divided by $\hbar$. The two homogeneous starting lengths of the primitive are twelve and eleven. The connecting equation on the symplectic side identifies the first divided reduction. Thus these statements use the native regular primitive at each end, without any choice of basis singular at the cusp.

For any algebra identification fixing the marked expressions the induced map on the level-30 primitive quotient acts by a common scalar on the [ten parent components](../../mixed/RIGID.md#the-quotient-forces-a-common-scalar) or on the [three components in the involution relation](README.md#invariant-factors). Compatible marked additions have zero contribution in the indicated projection. Comparing actual products forces this scalar to be $\hbar$ times a unit. The inverse has a simple pole. The six parent quadratics or four invariant quadratics are fixed. The same order follows on the induced quotient of their products with this part of the primitive. The ranks are
$$
 10\cdot6-15=45,\qquad 3\cdot4-1=11.
$$
Indeed the [first two channels](../../level34/WEAK.md#mixed-products-at-the-physical-ends) are independent in the **reduction** modulo the saturated marked span already by the unit [rank descent](../../descent/README.md). The factors $1$ and $1/3$ in that calculation are nonzero. Restricting this detector to the three-component support gives the second rank by rational elimination. Thus the product vectors used on the quotient give regular bases there. Counting just the dimension over Laurent series would not establish the order.

## Determinant on the generated subalgebra

Take the algebra generated through 34 by the full marked subalgebra and the primitive components forced above. In the involution theory the marked subalgebra contains **all invariant marked expressions**, including sums of products of charged traces. Filter first by the marked subalgebra and then use the two quotient levels 30 and 34. Each piece has its intersection or induced lattice. Their determinant orders add since a basis of the saturated submodule can be extended to a regular basis.

On the marked part use the [relative orders](../../level34/MARKED.md#relative-elementary-divisors). The orthogonal simple line is contained in the symplectic vanishing plane, equivariantly. The orthogonal double lines are transverse to the symplectic vanishing lines, also after taking invariants. From the [character table](../data/overview.csv) the determinant orders are therefore
$$
\begin{aligned}
 \text{parent:}\quad &(14\,561-15)-2\cdot89+10+45=14\,423,\\
 \text{involution:}\quad &(7\,267-7)-2\cdot45+3+11=7\,184 .
\end{aligned}
$$
The positive powers on the two quotients are forced, even allowing arbitrary compatible additions of marked classes. Off-diagonal terms can change elementary divisors of the combined lattice. There is no determinant claim on arbitrary complementary states. For instance the invariant $P_{333}$ can be rescaled with all its independent products modulo the subalgebra. The comparison neither transports radial norms nor identifies a physical instanton correction.
