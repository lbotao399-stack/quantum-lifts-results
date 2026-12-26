# Which open classes are polynomials?

[Question](ENDPOINT_TEST.md) · [Level 70](README.md) · [Products](PRODUCTS.md) · [Finite ranks](origin.py)

Use the ordered $SU(3)$ complex with **classical** split $Q_0$. At the undotted weights
$$
 (10+k,8,8;0,0)_{13+k},\qquad C=(-1)^k
$$
ordinary restriction $\rho$ to the two-colour block and centre is injective for $k=8,9$. The block space has dimension 125. At nine the image is everything. At eight it is a hyperplane, and the following is an explicit complementary vector:
$$
 t^2(\rho D_3)^4 O_0,\qquad
 D_3=L_3L_2q,\qquad q=\tfrac13\operatorname{Tr}x_1^3 .
$$
Here $L_i$ appends flavour $i$, $t$ is the central component of $x_1$ along $\operatorname{diag}(1,1,-2)$, and $O_0$ is the threshold primary. Thus the ambiguity allowed by [polynomial extension](../../su3_edge_20261224/EXTENSION.md) at eight corresponds to a **unique** coefficient for each requested block class.

## Four units of each residual flavour

Use the [polynomial comparison](../../su3_collision_20261224/POLYNOMIAL.md) for residual counts $(B,B;0,0)$, with $d=\theta_1$ and cochain degree $h=Y-d$ at length $Y$. Write $G_B$ for the three-colour complex, $L$ for the block complex, $H$ for diagonal words and $F$ for the comparison cone. Work over $p=\frac12\operatorname{Tr}x_1^2,q$ of degrees two and three. The subscript “open” denotes the union of the two principal opens. For $\mathcal L G=G_{pq}/(G_p+G_q)$ the exact sequence contains
$$
 H^3(G_B)\longrightarrow H^3_{\rm open}(G_B)
 \longrightarrow H^2(\mathcal L G_B).
$$
The last map here takes the residue. The open comparison identifies the middle term with $H^3_{\rm open}(F)$. At $h=3$ and sign $(-1)^d$, $H^3(G_B)$ injects into this middle term. Indeed the possible kernel comes from column one of $\mathcal L G_B$. Every reduced shift there has ordinary sign by the [principal centralizer calculation](../../su3_lower_20261224/ORIGIN.md#computing-the-linear-split-first), and Laurent powers preserve this sign relative to $d+h$.

We also need injection of $H^3(F)$ into its open version at $B=4$ and $d=6,7$. In column one of $F$ the diagonal terms have shifts at most nine. In fact for $h=0,1$ the number $n$ of slots other than $x_1$ satisfies $2n\le8+h+4$ by the four exterior slots with index one. Their first degree is $n-h$ and the diagonal scalar algebra contributes at most three more.

For $L$ reduce first over the central variable $t$ and the simple scalar square $s=\operatorname{tr}((\phi')^2)/2$, where $\phi'$ is the traceless two-colour first scalar. Evaluate the simple covariants at $E_{12}$. This gives all invariants of its one-dimensional principal centralizer by the [normal nilpotent fibre argument](../../su3_lower_20261224/ORIGIN.md#the-reduced-differential), here on the quadratic cone. In the linear split, the simple kernel has weight one, the simple cokernel weight minus one. Minus transpose acts by an inner automorphism on the simple factor. After undoing this automorphism, every surviving simple slot has sign plus and even internal degree plus cochain degree. The centralizer dual also has sign plus and degrees $(-1,1)$. A central slot has sign minus and odd sum of degrees. Thus the total sign is ordinary. No higher arrow can enter column one in Lie degree zero, so this sign conclusion holds for the reduced shifts there. Lifting back over $t,s$, then using the free basis $1,t,t^2$ over $p,q$, preserves the ordinary sign. This proves the claim for the $L$ term. Equivalently apply the long exact sequence of the cone after $\mathcal L$ to its two diagonal terms and $L$. At $d=6,7$ the diagonal shifts are too small for a loss of five and the $L$ term has the wrong sign.

Write $W=S_3,\ W'=S_2$ for the full Weyl group and the reflection in the block. The kernel of $H^3(F)\to H^3(L)$ is the preceding quotient of $(H^{W'})^2$ by $(H^W)^2$ and the diagonal restriction of $H^2(L)$. All three spaces there have sign $(-1)^d$. [The short calculation](origin.py) gives

| $d$ | Three diagonal traces | Reflected | Weyl | Block image | Intersection at least | Quotient at least |
|---:|---|---:|---:|---:|---:|---:|
| 6 | $616,-4,1$ | 306 | 101 | 209 | 18 | 14 |
| 7 | $798,0,3$ | 399 | 134 | 302 | 41 | 4 |

The traces use the identity, a transposition and a three-cycle. The block image uses the [even diagonal chart](../../su3_residue_20261224/SOURCE.md#a-nonzero-residue-at-four-units-of-each-remaining-flavour). The intersection contains the [certified Cartan minors](../../su3_edge_20261224/extension.py). In the chosen signs $H^3(G_4)$ has dimension zero at six and one at seven. The line at seven restricts to a nonzero multiple of $t^3 O_0$. The preceding quotient therefore injects under the residue map in both cases. At six the compatible block class $t^2 O_0$ has an open lift in the cone and supplies one more independent residue.

## Transporting the residues

Take the [multiplication cone](../../su3_residue_20261224/SOURCE.md#transport-by-the-cubic) $K$ of $D_3^4:G_4\to G_8$. The old term gets a shift of twelve in $d$ and its column zero is in column minus one. The map is even under $C$. We need $H^1(\mathcal L K)$ to vanish only in sign $(-1)^d$ at $d=18,19$. In the linear split at $e=E_{12}+E_{23}$, multiplication by the fourth power of the free degree-three field strength is injective. Its cokernel lies on the new side. Thus every term computed by taking the linear split before Lie cohomology has sign $(-1)^{d+1}$ at total degree one, including at the old upper bound of 24.

In the other order, the only remaining possible contribution to column one and Lie degree zero is the incoming arrow from column minus one in Lie degree one. It comes from old column zero. Its internal degree before shifting must be at least $d+5-12$. The [slot bound](../../su3_edge_20261224/EXTENSION.md#the-exceptional-middle-column) is eleven. This finishes $d=19$. For $d=18$ only equality at eleven needs inspection.

Use the involution given by minus transpose followed by conjugation with the antidiagonal matrix of entries $1,-1,1$. It exchanges $E_{12},E_{23}$, negates $E_{13}$ and fixes $e$. In the [highest-weight model](../../su3_edge_20261224/EXTENSION.md#the-exceptional-middle-column) of the representation with Dynkin labels $(m,m)$ the top first Lie cohomology is the cochain $(P^m,0)$, with $P$ representing $e$. Its involution eigenvalue is that of the embedded highest vector times $(-1)^m$. Indeed in the Cartan product of $m$ adjoints the highest vector $E_{13}^m$ has eigenvalue $(-1)^m$, while $P^m$ is fixed. Twisting the embedding by an eigenvalue on the multiplicity multiplies both eigenvalues by that same number. The cochain dual to $e$ is fixed.

There are just two old lists attaining eleven. Put $J=E_{13}\wedge E_{12}\wedge E_{23}$, fixed by the involution.

* Three copies of each of $x_{12},x_{13}$ and one field strength give the unique top vector $J\otimes J\otimes E_{13}$ at $m=5$. Its eigenvalue is minus, so the cochain has sign plus.
* Four copies of each give the four top vectors $(J\wedge H)\otimes(J\wedge H')$ at $m=4$, with $H,H'$ traceless diagonal. The outgoing split in Lie degree one is the pair of linear forms $H_{33}-H_{11}$ on the two factors, as in the [four-by-four calculation](../../su3_edge_20261224/EXTENSION.md#the-exceptional-middle-column). Its kernel is the tensor square of the line $\operatorname{diag}(1,-2,1)$. The line is negated. Its tensor square and the surviving cochain have sign plus.

Passing to the cone can only reduce this kernel, since column minus one has just the old term. In either case the required sign at internal degree eleven is minus. The reduced column-one shifts of $K$ therefore give no Laurent error in the requested signs. This proves injectivity on the old residues by the cone sequence.

## Back at eight units

Now the comparison cone agrees with its open version at $h=3$ by the shift bound $2B+4=20$. Its preceding quotient is bounded above by the [twelve Weyl matrices](../../su3_lower_20261224/WALLS.md#weyl-matrices), with both the cyclic and integer rotation constructions checked.

| $d$ | Length in the preceding row | Unmatched rows | Nonzero deficits in the lists | Total |
|---:|---:|---:|---|---:|
| 18 | 20 | 691 | $1,4,4,2,3$ | 14 |
| 19 | 21 | 691 | $1,1,1,1$ | 4 |

The preceding classes from four units keep zero block projection under multiplication. Their independent transported residues use the full upper bounds. Hence none of this kernel lies in polynomial cohomology. At 18 the additional residue remains independent of them. No polynomial can have the indicated complementary block value, since subtracting its open preimage would place that residue in their span. The [extension theorem](../../su3_edge_20261224/EXTENSION.md) gives the reverse dimension inequalities. The resulting classical source dimensions are **124 at level 68 and 125 at level 70**.
