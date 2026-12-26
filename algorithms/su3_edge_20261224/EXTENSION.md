# Polynomial inputs at two lower scalar degrees

[Product](README.md) · [Finite tests](extension.py) · [Preceding comparison](../su3_residue_20261224/SOURCE.md)

Fix $B\ge6$ and the residual counts $(B,B;0,0)$ after the first flavour. Use $h=Y-\theta_1=3$ with length $Y$, and sign $C=(-1)^{\theta_1}$ under minus transpose. Let $D_3=L_3L_2 q$ be the twice-translated cubic in the first scalar, and let $\rho$ denote restriction to the two-colour block and its free centre.

At the following first counts a block class with zero diagonal in this sign extends to a three-colour polynomial, with the indicated possible addition to its restriction.

| $\theta_1$ | Possible additional term |
|---:|---|
| $3B-5$ | none |
| $3B-6$ | a scalar multiple of $(\rho D_3)^{B-4}t^2 O_0$ |

The coordinate $t$ multiplies $\operatorname{diag}(1,1,-2)$ in the first scalar. The [threshold primary](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/80e37571ef9e3e5f15d2292c3cfa5f3610c4165a/subject/physics/bps/tower/README.md#the-primary) is $O_0$. The possible addition is harmless for the two-graviton test. The proof permits a vanishing coefficient. For $B=8$ the [later residue test](../duality_20261225/diagonal/ORIGIN.md) proves uniqueness of the coefficient for every block input.

## Reduction to four residual units

Keep the [polynomial, block and comparison complexes](../su3_collision_20261224/POLYNOMIAL.md) $G_B,L,F$ over $A=\mathbb Q[p,q]$. The two invariant degrees in the first scalar are two and three. For a complex $G$ of free modules set $\mathcal L G=G_{pq}/(G_p+G_q)$. The sequence on the union of the two opens contains
$$
 H^3(G_B)\longrightarrow H^3_{\rm open}(G_B)
 \longrightarrow H^2(\mathcal L G_B)
 \longrightarrow H^4(G_B)\longrightarrow H^4_{\rm open}(G_B).
$$
At both requested degrees the polynomial and open versions of $H^3(F)$ and $H^3(L)$ agree by the [bound on shifts](../collision_multiplets_20261224/ORIGIN.md#the-comparisons-required) $2B+4\le3B-2$. Thus the desired Levi class gives an open class. Only its image in $H^2(\mathcal L G_B)$ needs to be removed.

We prove below that at both degrees the map
$$
 D_3^{B-4}:H^2(\mathcal L G_4)_{\theta_1-3(B-4)}
 \longrightarrow H^2(\mathcal L G_B)_{\theta_1}
$$
is onto. The old first counts are seven and six. At these counts $H^4(G_4)$ in the old sign has respective dimensions 242 and 193. The [three-colour Cartan minors](../su3_window_20261221/level36/RANKS.md) give the same lower bounds for the diagonal ranks by weight extraction. Diagonal polynomials have no torsion in $p$. Thus $H^4(G_4)$ injects on the open set in these signs. It follows from the sequence that **every required old residue is represented by an open class**. We need no comparison bound for $F$ at $B=4$.

On $p\ne0$, restriction of that old open class to the Levi has odd simple length. Indeed minus transpose is inner on the simple factor, changes sign on the centre and fixes $p$. The [odd spectrum](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/80e37571ef9e3e5f15d2292c3cfa5f3610c4165a/subject/physics/bps/tower/spectrum.md) at the two remaining counts four allows only $O_0$ and $L_1 O_0$. The second has $h=2$ and cannot reach three since only the first scalar can be added. Also $sO_0=0$ for the simple scalar square $s$, so $p=3t^2+s$ acts as $3t^2$. Thus the restriction on this open is a multiple of $t^3 O_0$ or $t^2 O_0$, respectively. At seven subtract the [known polynomial input](../su3_residue_20261224/SOURCE.md#a-nonzero-residue-at-four-units-of-each-remaining-flavour) with that restriction, leaving the residue unchanged. At six allow the stated term.

Multiply the old open class by $D_3^{B-4}$ and subtract from the desired open class. The new residue is zero, giving a polynomial lift. Restriction to the Levi now agrees globally with the asserted value because multiplication by $p=3t^2+s$ on its cohomology is injective. Indeed it has a nonzero scalar leading coefficient in the free variable $t$. This proves the two claims conditional on the surjectivity.

## The cone bound for surjectivity

Use the [multiplication cone](../su3_residue_20261224/SOURCE.md#transport-by-the-cubic) $K$ of $D_3^{B-4}:G_4\to G_B$, with the old internal degrees increased by $3(B-4)$ and the old cochain column zero placed in column $-1$. To prove surjectivity it suffices that $H^2(\mathcal L K)$ vanish at the desired degrees. We show that the reduced free shifts of $K$ in column two are at most $3B-2$. A Laurent error needs a loss of at least five.

As before evaluate at the principal nilpotent $e=E_{12}+E_{23}$, where $E_{ij}$ is a matrix unit. Filter by the number of letters other than $\Phi=x_1$ with an extra $B-4$ in the old term. Use the [two orders of the centralizer calculation](../su3_lower_20261224/ORIGIN.md#the-reduced-differential) with the abelian Lie algebra $\mathfrak z=\langle e,e^2\rangle$. Computing the linear split first gives the cokernel of multiplication by the $(B-4)$-th power of the free field-strength variable of degree three. The maximum in cochain degree zero is at most
$$
 2B+6+(B-5)=3B+1.
$$
Here each residual index contributes one, the two exterior species have total excess at most six, and at most $B-5$ field strengths have degree three. Each letter without index one loses at least two. The two centralizer duals have degrees $-1,-2$. In total degree two the bound is consequently $3B-2$.

For the opposite order of the calculation row zero in column two may receive only the following arrows.

* From Lie degree two in column $-1$, the old bound $8-3=5$ gives $5+3(B-4)$.
* From Lie degree one in column zero on the new side the [uniform bound](../collision_multiplets_20261224/ORIGIN.md#a-uniform-bound-for-the-incoming-lie-cohomology) gives $\lfloor(5B+5)/2\rfloor-1\le3B-2$.
* From the old cochain degree one in that column we need a bound of ten before shifting. For a term with $n$ remaining slots and maximum principal weight $\omega$, the bound is $n-1+\lfloor\omega/2\rfloor-1$. The [slot enumeration](extension.py) gives at most eleven. Equality occurs only at $n=8$ with one $x_2$ and three $x_{12}$ and four $x_{13}$, or the interchange of flavours two and three. Both have $\omega=10$.

We exclude this last possibility on the second page, before any incoming arrow.

## The exceptional middle column

At eight slots each of the flavours two and three supplies four letters, each with just one residual index. With $\mathfrak g=\mathfrak{sl}_3$, each flavour separately starts the linear split with
$$
 \Lambda^4\mathfrak g\longrightarrow
 \Lambda^3\mathfrak g\otimes\mathfrak g
 \longrightarrow
 \Lambda^2\mathfrak g\otimes\operatorname{Sym}^2\mathfrak g .
$$
The split extracts one exterior slot and applies $\operatorname{ad}e$ to it up to a nonzero sign. The two factors use the graded product differential. Work in Lie degree one at internal degree eleven. For old cochain columns $c=0,1,2$ the requisite Lie weights are $11-8+c=3+c$.

The first two spaces for one flavour have maximum principal weights four and six. Their top vectors are respectively
$$
 E_{13}\wedge E_{12}\wedge E_{23}\wedge H,\qquad
 (E_{13}\wedge E_{12}\wedge E_{23})\otimes E_{13}
$$
with $H$ traceless diagonal. They have Dynkin labels $(2,2)$ and $(3,3)$, with multiplicities two and one. The third space has maximum at most seven and cannot contribute at the required weight when paired with the first. Indeed [the first Lie cohomology bound](../su3_lower_20261224/ORIGIN.md#computing-lie-algebra-cohomology-first) for labels $(i,j)$ is $\min(i,j)-1$. Equality at the top available weight of the two factors requires labels $(4+c,4+c)$. Only the products of the displayed highest vectors supply these labels. The first cohomology at that weight has multiplicity one per copy by the same character formula.

To check the induced split on these lines, realize the representation of labels $(n,n)$ as polynomials of bidegree $(n,n)$ on a defining and a dual generator modulo the contraction. Denote the two triples of generators by $X,Z$, and put $P=X_1 Z_2+X_2 Z_3$, the element $e$ in the adjoint copy. The top Lie degree-one class is represented by the cochain taking values $(P^n,0)$ on $e,e^2$. Both operators kill $P$. For $n=4,5,6$ the [exact rank check](extension.py) on the full bidegree tests the map $v\mapsto(ev,e^2 v)$ from principal weight $n-1$.

| $n$ | Domain | Range | Rank | With $(P^n,0)$ |
|---:|---:|---:|---:|---:|
| 4 | 18 | 22 | 16 | 17 |
| 5 | 28 | 34 | 25 | 26 |
| 6 | 38 | 50 | 35 | 36 |

All lower trace summands have first Lie cohomology strictly below weight $n-1$. Hence the cochain stays nonzero on the stated irreducible.

With a variable replacing $e$, the split followed by projection onto the next top representation is the highest-weight product with that adjoint variable, times a linear form on the multiplicities. This product is unique since the sum of the highest weights occurs once. Evaluating the variable at $E_{13}$ on the first displayed vector leaves just $[E_{13},H]$ in the extracted slot. Thus the linear form is a nonzero multiple of $H_{33}-H_{11}$. Setting the variable back to $e$ multiplies $P^n$ by $P$. This proves the same nonzero functional on the Lie cohomology lines, also with the other flavour tensored in.

The complex on this row has dimensions $4,4,1$. It is the product of two maps from a plane to a line by the indicated functional, up to nonzero choices of basis. The first rank is three and the second is one. Its middle cohomology is zero. At the shifted degree the new column zero in Lie degree one is absent by the stricter bound above. Thus an incoming old boundary remains a boundary in the cone, and no extra cycle can be created by projection to the old complex.

This removes the exceptional term. The finite filtration, equivariant cancellation of constant pivots and the two-open sequence now give the required surjectivity.
