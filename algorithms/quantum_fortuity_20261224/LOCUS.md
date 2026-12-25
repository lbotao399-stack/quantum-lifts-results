# Which Higgs backgrounds detect the leading class?

[Quantum fortuity](README.md) · [Eight-colour calculation](EIGHT.md) · [The last scalar power](SUPPORT.md) · [Proof at zero scalar](VACUA.md) · [Exact checks](locus.py)

In the $\mathcal N=1$ sum-of-cubes theory, the two [six-colour primitive directions](SIX.md) have different behaviour on the Higgs branch. One needs unbroken gauge rank at least two. The other has a nonzero class near a vacuum with **only the centre left**. At [eight colours](EIGHT.md) two contributions on that same type of vacuum cancel. The resulting class needs unbroken rank at least three.

These statements concern the specified undotted tree representatives after deleting an extending product. A local test allows scalar denominators nonzero at the background, before taking gauge invariants. The support is the set of points where this localized class is nonzero. Evaluation at the point alone would give zero throughout. No scalar is inverted in defining the quantum fortuitous quotient.

## Support at every even colour dimension

For $N=2q\ge4$, write $t_X=\operatorname{Tr}X^2$, $a=t_X/N$. With $A$ the trace dual of $X$ put
$$
 \begin{aligned}
 O_X&=-\operatorname{Tr}(X^2AXA),\qquad U_X=-\operatorname{Tr}(XAA),\\
 R_X&=O_X+aU_X=-\operatorname{Tr}\big((X^2-a1)AXA\big).
 \end{aligned}
$$
Use the same definitions after exchanging flavours. The [completion of $U_X$](POWER.md) and its marked products with scalar traces allow $O_X$ to be replaced by $R_X$ in the comparison of leading terms.

For any integer $m\ge0$, among ordinary solutions of the three scalar F equations the exact support is
$$
 \boxed{\quad
 \operatorname{Supp}[t_X^m R_X]
 =\{X^2=0,\quad \operatorname{rank}X\le q-2-m\}.
 \quad}
$$
A negative upper bound gives the empty set. In particular multiplication by $t_X$ removes a whole rank stratum at each step. At $m=q-2$ every entry of $X$ annihilates the class by the [free-slot identity](SUPPORT.md). The support then consists of **all** solutions with $X=0$. On D-flat configurations there the unbroken rank is at least $q-1$, and [the bound is attained](VACUA.md#sharpness). These are statements about cohomology of the tree differential. They make no identification of a scalar multiple with a power of the loop parameter.

## Eliminating a square-zero block

Use the [rational split](CUBIC.md#the-operator) $D_0A=X^2-a1$. In these columns the two factors of $i$ on the matter duals implement the minus signs above. First keep just $X,A$ without taking gauge invariants. The differential acts on the polynomial entries of $X$ and exterior entries of $A$. Each component of the traceless square kills cohomology. The [power identity](POWER.md) kills $[t_X^{q-1}R_X]$, so the support requires $X^2=0$.

At a square-zero point of rank $r>0$, take $r$ independent two-step chains and set $n=N-2r$. The block sizes below are $r,r,n$. Work where the top block of the second block column of $X$ is invertible. Replace the first group of basis vectors by the images under $X$ of the second group. The second block column is now $(1,0,0)^t$. Subtract multiples of the second group from the third to zero the top-right block. In this basis
$$
 X=\begin{pmatrix}P&1&0\\ T&0&W\\ H&0&x\end{pmatrix},
 \qquad \operatorname{Tr}P+\operatorname{Tr}x=0,
 \qquad Na=\operatorname{Tr}P^2+2\operatorname{Tr}T+\operatorname{Tr}x^2 .
$$
This is an invertible local change of coordinates. Retain as free parameters the original images of the second group and the coefficients subtracted from the third. Conjugating the displayed matrix back recovers all original entries. The basis depends only on $X$, so the split commutes with this change.

Suppose $n>0$. In the positions $(1,2),(1,3),(3,2),(2,2)$ the traceless square gives respectively
$$
 P,\quad W,\quad H,\quad T-a1 .
$$
These are independent polynomial coordinates together with the traceless part of $x$ and the free parameters. Indeed
$$
 na=\operatorname{Tr}P^2+2\operatorname{Tr}(T-a1)+\operatorname{Tr}x^2 .
$$
Each displayed coordinate is paired with its odd primitive in $A$. Quotienting by the coordinate and its primitive preserves cohomology. One can first take the differential on these pairs, whose cohomology consists of constants in the paired variables, filtering by the number of remaining odd variables. The remaining complex has
$$
 \begin{aligned}
 X&=\begin{pmatrix}0&1&0\\ a1&0&0\\0&0&x\end{pmatrix},
 &\operatorname{Tr}x&=0,\qquad a=\frac{\operatorname{Tr}x^2}{n},\\
 D_0 A'&=x^2-a1,
 &A'&= A_{33}-\frac{\operatorname{Tr}A_{33}}n1 .
 \end{aligned}
$$
Subscripts on matrices label blocks. All other remaining odd variables are closed. For $n=0$ pair the traceless $P$ and the traceless part of $T$ instead. Then $X^2=a1$ identically and the class is zero.

In the reduced expression for $R_X$ the contribution through the first two blocks is a trace of $(x^2-a1)$ times a closed word in the off-diagonal odd blocks and the first two blocks of $X$. Replacing the first factor by $A'$ gives a primitive. The scalar odd part of $A_{33}$ drops out because $x$ commutes with $x^2-a1$. With $t_x=\operatorname{Tr}x^2$ and $R_x$ the same expression in $n$ colours, this gives
$$
 [t_X^mR_X]\longmapsto
 \left(\frac{N}{n}\right)^m [t_x^m R_x] .
$$
The point under test is now $x=0$. By the [power theorem](POWER.md#excluding-earlier-relations) the last class is nonzero exactly for $m\le n/2-2$. At $n=2$ the traceless square is identically zero. Nonvanishing in invariant cohomology gives nonvanishing without invariants, since a primitive could be averaged. A nonzero homogeneous class stays nonzero at the origin by taking the lowest-degree coefficient of any proposed denominator. This proves the support upper bound for the full theory, since every primitive using only $X,A$ is still a primitive there.

## Restoring the other flavours

In rational columns the other duals $B,C$ have variations the traceless squares of $Y,Z$. The gauge antifield $b$ has
$$
 D_0b=[X,A]+[Y,B]+[Z,C].
$$
At a point with trivial common traceless centralizer of $X,Y,Z$, the sum of the three commutator maps is onto the traceless matrices by the trace pairing.

Fix $Y,Z$ at that point and substitute the reduced $X$ above, with $x$ still variable. Start with $A'$ on the last block, zero elsewhere. Add to $A$ a traceless odd matrix whose last diagonal block is zero. Choose this addition and $B,C$ so that the sum of commutators vanishes. At $x=0$ the omitted last diagonal block commutes with $X$, so the restricted map is still onto. An invertible minor gives a solution regular at zero, linear in $[x,A']$. All added entries are closed since $[x,x^2-a1]=0$. Setting $b=0$ therefore gives a chain map to the smaller one-flavour complex. The same argument about the off-diagonal blocks proves the displayed reduction with these additions. A primitive regular at the original point would give one at $x=0$.

For $r>0$, triples with trivial common traceless centralizer occur on a dense open set of the indicated stratum. To see existence choose $Y,Z$ as [two inequivalent involutions on each two-plane](VACUA.md#sharpness), so their common centralizer is scalar on each plane. A generic conjugate of any nonzero square-zero matrix has nonzero blocks between every pair of planes. Each nonvanishing is a nonempty open condition on the same conjugacy orbit. Commutation then equates all the scalars.

The rank-$r$ orbit is irreducible and contains all lower ranks in its closure by scaling individual arrows to zero. The even-dimensional traceless scalar-square locus for each spectator is also irreducible. Its nonzero-square part consists of rescalings of the involution with equal multiplicities. A square-zero matrix is a limit of such matrices by completing every arrow to a block with off-diagonal entries $1,s^2$ and using pairs of eigenvalues $s,-s$ on the unused space. Finally, the support of a class over the scalar polynomial ring is closed, being the zero set of its annihilator. These facts give the whole claimed support when its largest rank is positive. The [argument with the residual gauge antifields](VACUA.md) proves the remaining case of largest rank zero.


## Two quantum tests on the same background

For any even $N\ge6$, let $e_i$ be the ordered basis vectors and $E_{ij}$ the matrix units. Use $q$ successive two-planes. Take
$$
 X=E_{12},\qquad
 Y=\frac1{12}
 \begin{pmatrix}0&5\\13&0\end{pmatrix}
 \oplus
 \left(\frac1{12}\begin{pmatrix}1&8\\8&-1\end{pmatrix}\right)^{\oplus(q-1)}.
$$
Let $J$ swap $e_{2i}$ with $e_{2i+1}$ for $1\le i\le q$, wrapping $e_{N+1}$ to $e_1$. Let $S$ be the identity except on $e_1,e_3$, where its matrix is $\tfrac1{13}\left(\begin{smallmatrix}5&-12\\12&5\end{smallmatrix}\right)$. Put $Z=S^t J S$. Direct multiplication gives
$$
 \begin{aligned}
 X^2&=0,\qquad Y^2=\tfrac{65}{144}1,\qquad Z^2=1,\\
 [X,X^\dagger]&=E_{11}-E_{22}=-[Y,Y^\dagger],\qquad [Z,Z^\dagger]=0,\\
 \operatorname{Tr}(XY)&=\tfrac{13}{12},\qquad
 \operatorname{Tr}(XZ)=\tfrac{12}{13},\qquad
 \operatorname{Tr}(XYXZ)=\operatorname{Tr}(XY)\operatorname{Tr}(XZ)=1 .
 \end{aligned}
$$
The algebra contains $E_{11},E_{22}$ from $XY,YX$ and both directions on the first edge. Since $Ze_2=(12e_1+5e_3)/13$, it also contains both directions on the next edge and $E_{33}$. The nonzero off-diagonal entries of $Y$ and the successive swaps of $Z$ give all subsequent edges. Thus the common centralizer in $SU(N)$ is the centre.

At six colours the [second generator](SIX.md) with extending products removed is
$$
 2R_X t_Y\operatorname{Tr}(XY)+
 3R_Y\big(\operatorname{Tr}(XYXY)-(\operatorname{Tr}(XY))^2\big).
$$
The preceding chain map has $n=4$. Since $Y^2$ is scalar the second term is zero under this map. Every entry of $x$ kills $[R_x]$ in four colours. The result is
$$
 2\cdot\frac{65\cdot6}{144}\cdot\frac{13}{12}[R_x]
 =\frac{845}{144}[R_x]\ne0 .
$$
By contrast the first generator $t_Xt_Y R_Y$ is supported at $Y=0$. It has unbroken gauge rank at least two there. These are two primitive classes at the same energy in the same theory.

At eight colours $n=6$. Each of the two terms of the [trace difference](EIGHT.md), with $R_X$ in place of $O_X$, maps to
$$
 \frac86[t_x R_x]=\frac43[t_x R_x]\ne0 .
$$
The same common factor multiplies the two scalar traces at **every** rank-one point in the local calculation of the upper bound. Each scalar difference vanishes upon setting the residual $x=0$ since $X$ then has rank one. All terms containing $x$ vanish on $[t_xR_x]$ by [the free-slot identity](SUPPORT.md). This argument does not require the triple to break the gauge group completely. The other term, with $t_X^2R_X$, was already supported at rank zero.

Consequently, on the three leading words of the eight-colour example, after the stated product subtraction, the kernel of restriction to all rank-one backgrounds is exactly the span of the trace difference and the $t_X^2$ term. This equals the kernel of the finite second differential on the original three words. Both reduced terms, and their surviving combination, have [support equal to the entire $X=0$ locus](VACUA.md#the-two-spectator-traces). On the two original leading terms the third differential has rank one in the global complex. The localization concerns only tree cohomology. No localization of the quantum differential is used.

The [matrix checks](locus.py) test the two vacua, the change of coordinates off the critical locus, and the two-fermion reduction by polarizing the odd slots. Run `python3 -B locus.py` here for the [recorded checks](locus.txt). The argument for all $q$ uses the displayed identities.
