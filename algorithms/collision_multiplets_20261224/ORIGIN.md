# Extending all excitations at rank two

[Results](README.md) · [Interpolation](WALLS.md) · [Products](PRODUCT.md) · [Weight checks](origin.py)

Use Coxeter number $g=3,4,6$ respectively for $SU(3)$, $SO(5)$ or $Sp(2)$, and $G_2$. Write $m\ge1$ for the excitation and $b=6+2m$. The two-graviton block class $v_m=((w_2)^1)^2O_m$ has charges $(b+2,b,b;0,0)_{b+5}$. The reference wall has one central scalar coordinate $t$ in the first flavour. Use the [three-colour frame](../su3_lower_20261224/README.md#lifting-the-source-directly) or the [two wall frames](../root_collision_20261224/RANK_TWO.md#explicit-product-directions).

The following assertions are on ordinary polynomial classes. For $g=4,6$ use even $k$. For $g=3$ keep charge conjugation $C=(-1)^k$.

| $g$ | $t^k v_m$ extends and survives $d_1$ from $k=$ | Product with the same two-graviton coefficient up to a nonzero constant from $k=$ |
|---:|---:|---:|
| 3 | $2b-5$ | $2b-1$ |
| 4 | $3b-4$ | $3b-4$ |
| 6 | $5b-4$ | $5b-4$ |

One may specify zero on the other wall type. The product uses two dressings of length $l=5,4,6$ respectively. Its undressed input is $t^{k-2(l-2)}O_m$. The first column constructs a class with exactly the specified restriction in classical cohomology. The second construction only needs a specified coefficient.

## The comparisons required

Keep the [rank-two cone](../root_collision_20261224/RANK_TWO.md#two-branches-at-the-origin) with one summand for each wall type. For $g=3$ use the [single wall version](../su3_collision_20261224/POLYNOMIAL.md#restriction-and-the-three-eigenvalue-choices). In cochain degree $h=Y-\theta_1$, the comparison from polynomial to punctured-base cohomology is surjective if the free shifts in column $h-1$ are at most $\theta_1+g+1$, injective if this holds in column $h-2$. The reason is that the two invariant degrees are $2,g$ and a Laurent monomial contributing to the error uses negative powers of both. Use the [equivariant cancellation of constant entries](../su3_lower_20261224/ORIGIN.md#cancel-first).

We need only column **two** of the original gauge complex. The table gives the three uses. The residual charges are $(B-u,B-u;u,u)$.

| Class | $B$ | $u$ | $h$ | $\theta_1$ | Needed |
|---|---:|---:|---:|---:|---|
| Undressed source | $b-2$ | 0 | 3 | $k+b-2-2(l-2)$ | surjection |
| Two-graviton source | $b$ | 0 | 3 | $k+b+2$ | surjection |
| First image | $b$ | 1 | 4 | $k+b+1$ | injection |

On the cone side all shifts are at most $2B+2+2u+g-1$. Indeed in the Levi the weight of each non-first slot is at most one before adding one for a first index. A surplus over the cost in the four residual charges requires a cost-one slot carrying index one and weight one. The only possibilities are the two odd species $x_{12},x_{13}$, with a single weight-one component each, and at most $2u$ first derivatives of $x_1$. Add $g-1$ for the free scalar ring of degrees $1,2$ over the degrees $2,g$. Diagonal shifts are bounded by $2B+g$ by the coinvariant polynomial. Thus the cone side meets all the required bounds in both directions.

## A uniform bound for the incoming Lie cohomology

Use the [regular nilpotent reduction](../root_collision_20261224/DEGREES.md#reduced-three-term-calculation), including its [character and Euler identities](../root_collision_20261224/DEGREES.md#independent-bound-on-the-incoming-arrow). We give an all-weight argument in place of the earlier finite height cut. For a dominant root-lattice highest weight with simple-root coordinates $(a,c)$, short root first, the first cohomology of the principal centralizer has principal weights at most $c-1$. In type $A_2$ order the roots so $c\le a$. In the other two cases this follows already from dominance.

Indeed, let $d\ge c$. In a term of the alternating Weyl sum use $(x,y)=w(\lambda+\rho)-\rho$, with $\rho$ half the sum of positive roots. All $y\le c$, since a dominant weight minus any Weyl transform is a nonnegative combination of simple roots. The invariant term counts decompositions into $d$ positive roots. The Euler term, at the same shifted weight, counts arbitrary multiplicities of nonsimple roots $(p,q)$ with
$$
 \sum_{\substack{(p,q)\\\mathrm{nonsimple\ roots}}}
 (p+q-1)n_{p,q}=x+y-d .
$$
This follows by cancelling the factors $1-z,1-z^{g-1}$ in the principal character. The heights of nonsimple roots are $2,\ldots,g-1$, once each. The difference is precisely the nonnegativity constraints on the two remaining simple-root multiplicities. The second cohomology has negative weights.

The first simple-root multiplicity is automatically nonnegative since $p\le p+q-1$ and $y\le d$. For the second to be negative one needs
$$
 L=x-d>0,\qquad
 z=\sum_{\substack{(p,q)\\p\ge2,\ \mathrm{nonsimple}}}(p-1)n_{p,q}<L .
$$
The only nonsimple root with $p=1$ is $(1,1)$. Its multiplicity is determined by the displayed degree constraint. It is nonnegative for **every** choice with $z<L$. In fact, the reflection in the second simple root takes $(x,y)$ in the shifted orbit to $(x,x-y-1)$, so $y\ge L-1$. Each other nonsimple root satisfies $q\le p-1$. Their total cost is at most $2z\le2L-2\le L+y$. Thus the number of excluded choices depends only on $x,d$ and is identical at the reflected term, of opposite sign. This proves the bound. It includes both root lengths of $G_2$.

Column zero of the linear complex is the sole possible source of an incoming arrow to column two in Lie cohomology degree zero. For an $n$-slot tensor with maximal principal weight $\omega$, the incoming shift is bounded by $n+\lfloor\omega/2\rfloor-1$, since $c\le(a+c)/2$. All its slots contain the first flavour. Counting $g/2$ per unit of residual cost gives
$$
 n+\omega\le gB+g u+
 \begin{cases}5&g=3,\\6&g=4,\\12&g=6.\end{cases}
$$
In fact a slot costs at most $g$ in shift. For cost-one slots the dotted first scalars add at most $g u$ in excess. Sum the positive excesses of weight plus one over $g/2$ in the two odd species. The adjoint has positive weights $1,1,2,\ldots,g-1$, giving the three constants. Use $n\le2B$ to obtain the incoming bound by taking half the sum of this estimate and $2B$, rounding down and subtracting one.

## The other column-two terms

In right-spin zero let $u_0,u_1,u_2$ be the maximal internal degrees after the linear split, before adjoining the two dual centralizer generators. Their weights are $-1,1-g$. The total bound at column two is
$$
 \max(u_2,u_1-1,u_0-g).
$$
For $u=0$ the starting value of $B$ is 6, for $u=1$ it is 8. The [finite characters](origin.py) are as follows.

| $g$ | $B=6,u=0$ | $B=8,u=1$ |
|---|---|---|
| 3 | $22,19,17$ | $30,27,25$ |
| 4 | $28,25,22$ | $38,35,32$ |
| 6 | $42,37,34$ | $56,53,48$ |

Increasing $B$ by one increases each upper bound by at most $g$. Above the starting value there is always an ordinary field strength $x_{123}$ in these linear cohomology terms. Otherwise the second charge is at most two from the exterior kernel of $x_{12}$, two from the slots without the first index and $2u$ from dotted slots. This is less than $B-u$. Removing one $x_{123}$ loses at most $g$ and preserves the right spin. Equivalently decompose by the two multiplicities of the undotted field strength before extracting the spin singlet.

For $g=3$ the first image is in the sign opposite to $(-1)^{\theta_1+2}$. Hence only the incoming bound applies in that row, by the [sign calculation](../su3_lower_20261224/ORIGIN.md#computing-the-linear-split-first). In all three cases the largest required shift is at most $\theta_1+g+1$ as in the first table. This can be checked at $m=1$ since the permitted bound increases by $2g$ per excitation, the total bound by at most $2g$ and the incoming bound by at most $g+2$.

The two source classes have zero diagonal by odd simple length. They are compatible with the stabilizer and therefore lift by the cone sequence and surjectivity. In the first image, the remaining kernel before restriction to the Levi is a quotient of the preceding diagonal row. [Simultaneous interpolation](WALLS.md) removes it. Thus vanishing of the restricted first image proves vanishing of the polynomial first image. This gives the first assertion by the published two-graviton theorem and the second by the [product calculation](PRODUCT.md).
