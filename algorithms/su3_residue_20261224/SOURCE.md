# Removing the last source obstruction

[Examples](README.md) · [First image](FIRST.md) · [Finite checks](source.py)

Use the [three-colour comparison](../su3_collision_20261224/POLYNOMIAL.md). Fix the two remaining flavour counts at $b,b$ with $b\ge4$ and take zero dotted orders. Write $\theta_1$ for the first flavour count, $Y$ for the length and $h=Y-\theta_1$. The scalar invariant ring of $\Phi=x_1$ is $A=\mathbb Q[p,q]$ with $p=\operatorname{Tr}\Phi^2/2$ and $q=\operatorname{Tr}\Phi^3/3$.

**Claim.** At $\theta_1=3b-4,\ h=3$, every classical Levi class with Weyl-invariant diagonal is the restriction of an ordinary polynomial class of $SU(3)$. The assertion holds in each charge-conjugation eigenspace.

## A possible one-dimensional obstruction

Write $G_b$ for the polynomial gauge complex, $L$ for the block complex and $H$ for the diagonal polynomials. On the diagonal plane write the entries as $t+a,t-a,-2t$. The group $W=S_3$ permutes the entries and $W'=S_2$ exchanges the first two. Use $\rho$ for block restriction and $\delta$ for diagonal restriction. The comparison cone $F$ gives
$$
 0\longrightarrow
 \frac{(H^{W'})^{h-1}}{(H^W)^{h-1}+\delta H^{h-1}(L)}
 \longrightarrow H^h(F)\longrightarrow
 \{\alpha\in H^h(L):\delta\alpha\in H^W\}\longrightarrow 0 .
$$
Here the superscripts on the diagonal polynomials denote cochain degree. All cohomology in this proof uses the classical split $Q_0$.

On the union of the two opens $p\ne0$ and $q\ne0$, the map $G_b\to F$ induces an isomorphism. For a termwise free complex $G$ put
$$
 \mathcal L G=G_{pq}/(G_p+G_q).
$$
The [two-open sequence](../su3_collision_20261224/POLYNOMIAL.md#returning-to-the-origin) gives
$$
 H^3(G_b)\longrightarrow H^3_{\rm open}(G_b)
 \longrightarrow H^2(\mathcal L G_b).
$$
On $F$ all shifts are at most $2b+4\le\theta_1+4$ by the [block and diagonal estimate](../collision_multiplets_20261224/ORIGIN.md#the-comparisons-required). Thus $H^3(F)$ agrees with its open version at this weight. It suffices to remove the last arrow on a preimage of the desired Levi class by adjusting the preceding diagonal term.

[Cancel constant pivots](../su3_lower_20261224/ORIGIN.md#cancel-first) before bounding the shifts of $G_b$. A free summand of shift $d$ contributes to the Laurent quotient only up to degree $d-5$, with only $1/(pq)$ at equality. We show that column two has shifts at most $3b+1$ with multiplicity at most one at equality. Consequently
$$
 \dim H^2(\mathcal L G_b)_{3b-4}\le1 .
$$

### Column two at the origin

Use the [reduced split](../su3_lower_20261224/ORIGIN.md#the-reduced-differential) at $e=E_{12}+E_{23}$, with $E_{ij}$ the matrix unit. Filter by the number of slots other than $\Phi$. At fixed number the linear differential acts by $\operatorname{ad}e$ from the slot with index one to the slot without. Take the Lie cochains of the centralizer $\langle e,e^2\rangle$ with dual degrees $-1,-2$.

Computing the linear split first leaves two exterior components of each of $x_{12},x_{13}$ of internal degrees $2,3$, and two polynomial components of $f=x_{123}$ of degrees $2,3$. Each slot without index one has degree at most $-1$. Before adjoining the duals the three maxima at cochain degrees zero, one and two are
$$
 3b+4,\qquad 3b+1,\qquad 3b-1 .
$$
Indeed take $x,y,z$ slots of types $x_2,x_3,x_{23}$ and $i,j$ of types $x_{12},x_{13}$. With $l$ copies of $f$ one needs
$$
 i+x=j+y,\qquad l=b-z-x-i,\qquad
 d\le 3l+3i+3j-\mathbf1_{i=2}-\mathbf1_{j=2}-x-y-z .
$$
Maximize at $x+y+z=0,1,2$ and $0\le i,j\le2$. The first bound is attained only for both exterior pairs filled and all $b-2$ field strengths of degree three. Total degree two has bound
$$
 \max(3b-1,3b+1-1,3b+4-3)=3b+1
$$
with multiplicity at most one. Computing Lie cohomology first gives the desired invariants on row zero. The only possible incoming differential there is from column zero in row one. Its [independent bound](../collision_multiplets_20261224/ORIGIN.md#a-uniform-bound-for-the-incoming-lie-cohomology) is
$\lfloor(5b+5)/2\rfloor-1\le3b$.
There is no outgoing differential from this row after the second page. Further filtration pages only take subquotients. This proves the shift estimate including multiplicity.

## A nonzero residue at four units of each remaining flavour

At $b=4$ the source has $(\theta_1,\theta_2,\theta_3)=(8,4,4)$ and $Y=11$. On the preceding diagonal row $Y=10$, every polynomial has charge conjugation $C=+1$. The identity, transposition and three-cycle traces on the diagonal polynomials are $980,-4,-4$. Hence
$$
 \dim H^{W'}=488,\qquad \dim H^W=160 .
$$
Here and in the next count take the indicated weight and length. The [even block chart](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/80e37571ef9e3e5f15d2292c3cfa5f3610c4165a/subject/physics/bps/tower/chart.md#leading-cartan-monomials) gives $\dim\delta H^2(L)=391$. In detail, leave the central letters free. In the simple diagonal component require even length and scalar count at least the number of two-index fermions plus field strengths. At one scalar and one fermion remove one of the three diagonal pairings at weight $(1,1,1)$. Odd simple length restricts to zero.

The [three-colour Cartan minors](../su3_window_20261221/level36/RANKS.md) give at least 64 dimensions in the intersection of these two images. Every global Cartan restriction belongs to both. In the order of highest weights
$(8,4,4),(8,5,3),(8,6,2),(9,4,3),(9,5,2),(10,3,3),(10,4,2)$
the weight multiplicities give
$$
 7+16+1+2\cdot13+2\cdot2+7+3=64 .
$$
Thus the preceding quotient has dimension at least $488-160-391+64=1$.

We need one more fact. The entire sign-positive polynomial cohomology at $Y=11$ has dimension one and restricts nontrivially. Its dimension is the [recorded rank difference](../su3_window_20261221/level36/README.md)
$$
 31748-10180-21567=1 .
$$
For the restriction start with the published [level-30 classical cycle R-007](../../nonperturbative-lift/contributions/dot-r007-exact-input/README.md). Its coefficient of $t^3$ in the simple block pairs to $31104\,i$ in the [saved coordinates](../../nonperturbative-lift/contributions/dot-r007-exact-input/block-witness-receipt.json). Take its negative-sign part. On the simple factor minus transpose is inner, and on the centre it changes sign. Thus simple length is odd. The [complete odd block basis](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/80e37571ef9e3e5f15d2292c3cfa5f3610c4165a/subject/physics/bps/tower/spectrum.md) forces the full restriction to be a nonzero multiple of $t^3 O_0$. At these two remaining counts only $O_0$ and possibly its first translation fit. The translation leaves three first indices for two central letters and is excluded.

To raise the first charge by one split the undotted superfield into $\Psi_{\emptyset}+\theta_1 X$ in the first odd coordinate. Here $\Psi_{\emptyset}$ is independent of that coordinate and $X$ is even. The infinitesimal substitution
$$
 \delta X=X^2-\tfrac13\operatorname{Tr}(X^2)\mathbf1,\qquad
 \delta\Psi_{\emptyset}=0
$$
in this paragraph denotes a variation, distinct from diagonal restriction. It commutes with $Q_0$ since the coefficient of the first coordinate transforms by the adjoint action of $\Psi_{\emptyset}$. It flips $C$ and increases length and first count by one. This variation restricts to the block since traceless projection preserves block form. Write $X=t\,\operatorname{diag}(1,1,-2)+\phi'$ there, now as a series in the remaining two odd coordinates. With $s=\operatorname{tr}((\phi')^2)/2$ on the traceless two by two block, the variation is
$$
 \delta t=-t^2+s/3,\qquad \delta\phi'=2t\phi'.
$$
Retaining just the undifferentiated central scalar gives
$$
 \delta(t^3 O_0)=(2\cdot4-3)t^4 O_0+t^2s O_0=5t^4 O_0 .
$$
The multiplier counts the four first indices of $O_0$. The class $sO_0$ vanishes by the same odd basis at length nine and total flavour count fourteen. This proves nonzero restriction. Projection to a power of the undifferentiated central scalar commutes with $Q_0$.

In particular a nonzero sign-positive class from the preceding diagonal quotient cannot come from polynomial cohomology, since its Levi projection is zero. Its residue in $H^2(\mathcal L G_4)_8$ is therefore nonzero. It spans that line.

## Transport by the cubic

Let $L_i$ append flavour $i$ as an odd translation. Multiplication by $D_3=L_3L_2q$ raises the three counts by $(3,1,1)$ and the length by three. It is an even classical chain map. Its restrictions multiply all entries of the comparison cone, so a class from the preceding diagonal quotient continues to have zero Levi projection.

For $b>4$ take the mapping cone of $D_3^{b-4}:G_4\to G_b$, shifting the first degree of the source by $3(b-4)$. Denote the cone by $K$ with the old column zero in column $-1$. It suffices to prove
$$
 H^1(\mathcal L K)_{3b-4}=0 .
$$
Indeed the termwise Laurent functor preserves the split underlying cone sequence. Its long exact sequence then injects the line for $G_4$ into the degree in question for $G_b$.

Reduce at $p=q=0$ again. In the nonscalar filtration increase the old slot count by $b-4$. The one-slot term of $D_3$ at the regular nilpotent is $\operatorname{Tr}(e^2 f)$, the polynomial generator of degree three. All other terms have two nonscalar slots. Compute the linear split on both columns before Lie cohomology. Multiplication by the indicated power of this free variable is injective at each degree. Its cokernel deletes all monomials with at least $b-4$ copies of the degree-three field strength.

The remaining cochain degree zero has internal degree at most
$$
 2b+(b-5)+6=3b+1 .
$$
Count one per residual index, add one per degree-three field strength, and add at most $1+2$ for each of the two exterior species. A slot without index one loses at least two against this estimate. A centralizer dual loses at least one. Thus total degree one is at most $3b$. In the opposite order of the double complex the only incoming differential to column one in row zero comes from the old column zero in Lie degree one. Its bound is $11+3(b-4)=3b-1$ by the same incoming estimate at $b=4$. The reduced shifts of $K$ in column one are therefore at most $3b$, giving the asserted vanishing.

The cone class from $b=4$ now supplies the entire one-dimensional obstruction at every $b$. Subtracting the required multiple from any open lift leaves its Levi class untouched and gives a polynomial lift. The calculation is equivariant for the sign, since $D_3$ has sign minus. This proves the claim.
