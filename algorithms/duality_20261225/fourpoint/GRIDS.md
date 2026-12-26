# Localizing at the second massless line

[All charges](ALL.md) · [Analytic restrictions](REGULAR.md) · [Local calculation](STRIP.md) · [Simultaneous specialization](CURVATURE.md)

Put $E=\epsilon_1=1+e,\ F=\epsilon_2=1-e$ at generic $e$. Write the other labels as $\epsilon_4=-E+a,\ \epsilon_3=-F+b$. The letter $b$ here is the displacement of the third label. The mass factor denoted by $b$ in [the two-variable calculation](PINCH.md) is now $a(2e+b)$, equal to $e^2-\mu^2$ when $b=-a,\ \mu=e-a$.

We seek the first homogeneous order with $a,b$ both small. At fixed generic $e$ the [character proof](REGULAR.md) justifies restriction to $a+b=0$ at generic $a$. A rational function has a single overall homogeneous expansion under $(a,b)\mapsto(ta,tb)$. When it is regular along $a+b=0$ as a divisor, reduce that factor out of its denominator first. The lowest homogeneous part of the reduced denominator cannot vanish identically there, since all possible poles are affine linear by [the vertex formula](CHAMBERS.md). Thus this restriction commutes with extraction of the homogeneous order. Individual residues need not have this property. Below we sum at independent displacements first.

## Orders of the linear factors

The prefactor before summing the signed orbits is
$$
\frac{[-a(2e+b)]^{K+\nu}}{2^\nu K!(EF)^{K+\nu}(\epsilon_3\epsilon_4)^K}
\left[\frac{P((\epsilon_3-\epsilon_4)/2)}{P(1)}\right]^\nu ,
\qquad P(x)=\prod_j(x^2-u_j^2).
$$
Here $K=k,\nu=0$ for $B,D$, and $k=2K+\nu$ with $\nu=0,1$ for $C$. The volume adds one order per variable. The interaction between two sites has the following orders, directly from [its four quadratic factors](PINCH.md).

| Separation up to sign | $0$ | $E,F$ | $E+F,E-F$ | other |
|---|---:|---:|---:|---:|
| Order | 4 | $-2$ | 1 | 0 |

As in [the chamber calculation](CHAMBERS.md), a vertex is obtained by trees attached to single poles or by signed cycles with trees. At $a=b=0$ each site moving with a colour can be signed so it has the form $u+(i+1/2)E+(j+1/2)F$ with integer $i,j$. A fixed site is an integer or half-integer combination of $E,F$, giving four cosets modulo the integer lattice. Different colours and different cosets have no singular interactions, and none occur between fixed and moving sites. The extra zero of odd $C$ belongs to the integer coset.

The orders below are lower bounds before possible residue cancellations. Indeed near a limiting vertex rescale each displacement by $t$. Order is then counted on the volume form and on **every** vanishing linear factor. At fixed generic $a,b$ the further residue operation in the scaled variables leaves the common power unchanged, including at multiple poles. Equivalently, split the poles by further independent displacements of order $t$ and sum before undoing the splitting. The scaled consistent intersections are pointed since a positive dependence valid for the independent four labels would also hold on the original positive imaginary contours. Taylor coefficients of the regular factors therefore give the lower bounds also at coincidence.

## Moving rectangles

For the integer array of occupancies $n_{ij}$ define its mixed difference
$$
c_{ij}=n_{ij}-n_{i-1,j}-n_{i,j-1}+n_{i-1,j-1}.
$$
Row and column sums of $c$ are zero. The Gram matrix of this difference has diagonal four, axial entries $-2$ and diagonal-neighbour entries one. Thus the order including the characteristic poles at offsets $\pm1$ and zeros at $\pm e$ is
$$
\frac12\sum_{\substack{i,j\in\mathbb Z\\\text{moving grid}}} c_{ij}^2-c_{00}
=\frac12\left(\sum_{\substack{i,j\in\mathbb Z\\\text{moving grid}}}
(c_{ij}-\delta_{i0}\delta_{j0})^2-1\right).
$$
Norm squared one on the right would force the subtracted array to have just $-1$ at the origin, giving the empty configuration. Norm squared three forces two entries $-1$ and one $+1$. The prescribed row and column sums force the negatives at $(p,0),(0,q)$ and the positive at $(p,q)$ with $p,q$ nonzero. Summing back twice gives the indicator of a rectangle for equal signs of $p,q$, and negative occupation for opposite signs. Thus a nonempty moving group has order at least one, with equality only on rectangles in the two equal-sign quadrants. After signed reflection we take $p,q>0$ and both choices $v=\pm u_i$ for the reference colour. The sites are $v+1+iE+jF$ for $0\le i<p,\ 0\le j<q$.

## Fixed rectangles

On each coset count both a site and its negative, counting a variable at zero twice. Add the single zero of odd $C$ once. Take the same mixed difference on this array. In the half-half coset put the origin for $c_{00}$ at the square of sites $\pm E/2\pm F/2$, with $(0,0)$ the upper right. Write $\sigma=1$ for $B,C$ and $\sigma=-1$ for $D$. The order on a coset is
$$
\frac14\sum_{\substack{i,j\in\mathbb Z\\\text{one fixed coset}}} c_{ij}^2
-\begin{cases}
\sigma c_{00}/4 & \text{half-half coset},\\
0 & \text{otherwise}.
\end{cases}
$$
To check the fixed factors, interaction with one's reflected copy gives half the order at twice the site. This gives two at zero, $-1$ at $\pm E/2,\pm F/2$ and $1/2$ at $\pm1,\pm e$. The correction removes $1/2$ at $\pm1$ and adds $1/2$ at $\pm e$ for $B,C$, with the reverse change for $D$. The result agrees with the single factors. The extra zero supplies its own prefactor order one and the single interaction with each independent site.

For a nonempty array, the zero sums force norm squared at least four, with equality only for the four alternating corners of a rectangle. In the exceptional coset $c_{00}$ is even by reflection. If $|c_{00}|=m\ge2$, the row and column away from the origin have sums of magnitude $m$ each, and the complement has sum of magnitude $m$ also. The squared norm is at least $m^2+3m$. Even after the correction this gives order at least two. In every coset equality at order one therefore requires a rectangle. Summing the difference back gives unit occupancy, and reflection centres it at zero. A rectangle with both sides odd has a single central site, possible only with the odd symplectic zero. In this case the extra zero can be the whole rectangle.

## Orbit count and specialization

Every nonempty group costs at least one order, so **only one group** occurs at first order. A moving rectangle has area $K$ and requires $\nu=0$. A fixed rectangle has area $2K+\nu$. Each shape here is ordered by the two independent rotation labels. At generic $e$ the surviving independent variables are distinct up to sign and nonzero. Thus the signed multiplicity is $2^K K!$. For the moving group there is one orbit for each signed reference colour, already accounting for the negative quadrant by reflection. Its corner pole has the half weight explained in [the local calculation](STRIP.md).

There is no constant in $Z_k$ for $k>0$ on $\mu=e$. Interchanging the labels $\epsilon_3,\epsilon_4$ gives the other zero at $\mu=-e$. By [joint regularity](REGULAR.md) the restricted $Z_k$ is divisible by $e^2-\mu^2$ near the origin. Thus
$$
\left.\partial_m^2 Z_k\right|_{e=m=0}
=\lim_{e\to0}\left.\frac{2 Z_k}{e^2-\mu^2}\right|_{\mu=e},
\qquad \mu=i m ,
$$
where evaluation of the quotient uses its removable value. The same divisibility ensures that products of positive charges cannot affect the order-two term in the logarithm. These statements do not require an analytic continuation of a separate Young-diagram ansatz for the signed groups.
