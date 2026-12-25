# A nonzero second differential with two independent flavour polarizations

[Question](../POLARIZATION_TEST.md) · [Finite test](../FINITE_LIFT_TEST.md) · [Initial product](../../su3_edge_20261224/README.md) · [Orbit checks](fan.txt) · [Finite theories](README.md) · [Two root types](#both-root-types)

In the [ordered relative complex](../../n4_d2_20261219/WARD.md) of undeformed $\mathcal N=4$ $SU(3)$ Yang–Mills, write $Q_0,Q_1,Q_2$ for the first three coefficients of the supercharge and $d_1,d_2$ for the first and second induced differentials. Here $E_2$ denotes the cohomology of $d_1$ on the classical cohomology. Take excitation $m\ge1$, $B=4+2m$, scalar spectator degree $k\ge2B-2$ and $j=40+12m+2k$. The three flavour counts are followed by the two dotted orders and the subscript counts letters.

| $k$ | Chosen products | Dimension of the subspace |
|---|---|---:|
| $2B-2,2B-1$ | All polarizations of the [degree-eight construction](../../su3_edge_20261224/README.md#the-input-and-the-two-images) | $\binom{k+4}{2}$ |
| $k\ge2B$ | That construction at $k-2$ times an independently polarized quadratic scalar | $6\binom{k+2}{2}$ |

Take the undressed input highest on **cochains**, possible by splitting the compact restriction and cycle maps. In each row every nonzero linear combination $U$ of the specified products and every solution of the first equation satisfy
$$
 \begin{aligned}
 Q_0U&=0,\qquad Q_0X=-Q_1U,\\
 Q_0Q_2U&=-Q_1^2U\ne0,\\
 Q_0(Q_2U+Q_1X)&=0,\qquad
 d_2[U]=[Q_2U+Q_1X]\ne0\quad\text{in }E_2 .
 \end{aligned}
$$
The direct term is necessary on this entire space of representatives. The nonzero **induced** obstruction is independent of adding arbitrary classical boundaries. The assertion on the **direct** term fixes the leading products. The [earlier count](../../su3_residue_20261224/README.md#every-positive-excitation) gave the ranks of $d_2$. Here the additional test of $Q_0Q_2$ includes the two nonsymmetric flavour channels.

For $m=1$ the first row starts at 72. The second starts at 76, with $120+195+231=546$ independent directions. The weight
$$
 (13,13,12;0,0)_{25}\ \longrightarrow\ (11,11,10;2,2)_{24}
$$
has six. On the initial highest product at 72 the [native coefficient](../../quantum_fortuity_20261224/PAIR.md#the-sign-opposite-to-length) gives $\Lambda Q_2U=0$ and $\Lambda Q_1X=17\,836\,277\,760$ modulo the entire first image. A detector that sees only the iterated part can therefore give a nonzero answer while dropping the direct part spoils closure.

## The two different linear tests

Let $F$ be the three-dimensional space of flavour polarizations. Strip off the common determinant power $B+2$. At spectator degree $l\ge2B-2$ the highest product $F_8 V$ has counts $(l+B+4,B+2,B+2;0,0)_{l+B+7}$. Its orbit is $S^a F$ with $a=l+2$. Under [restriction to the two-colour block](../../su3_edge_20261224/README.md#the-input-and-the-two-images), at the indicated central degree $l$ its leading simple coefficient is $9w^2 O_m$ times the central scalar power. Here $O_m$ is the excited primary and $w$ is the graviton in the same flavour. The additional threshold term at the endpoint has smaller central power. The [full second-page detector](../../collision_multiplets_20261224/PRODUCT.md#direct-contribution-and-numerical-detector) and the [isolated cubic](../../su3_edge_20261224/CUBIC.md) are both nonzero at this highest vector. Both tests are equivariant on the flavour orbit, hence injective there.

For the second row set $l=k-2$, so $a=k$. The domain for the extra scalar is
$$
 S^a F\otimes S^2F =
 S_{(a+2)}F\oplus S_{(a+1,1)}F\oplus S_{(a,2)}F ,
$$
where $S_{(i,j)}$ denotes the representation with the indicated two rows. The channels have multiplicity one.

For $d_2$ retain the maximum central scalar term just described. No smaller odd simple length has a nonzero second image by the [length argument](../../collision_multiplets_20261224/TRANSFER.md#extra-scalar-products). Even lengths have closed completions. Thus the extra quadratic acts by its nonzero central part only in this test. The common-direction map sends $v^a$ to $v^2\otimes v^{a-2}$, with the first two factors on the simple block. Insert the independent quadratic on the central side. In polynomial variables $x,y$ for the two tensor factors, extracting the coefficient of $t^{a-2}$ under $x\mapsto x+ty$ computes $\binom a2$ times this polarization. Exchange the two factors afterwards. On the highest polynomials
$$
 x_1^{a-i}y_1^{2-i}(x_1y_2-x_2y_1)^i,\qquad i=0,1,2 ,
$$
the three coefficients for this integer calculation are
$$
 \binom a2,\qquad -(a-1),\qquad 1 .
$$
All are nonzero. [fan.py](fan.py) chooses every pair of labelled slots directly and computes the three eigenspace dimensions on every weight. At $(5,5,4)$ after removing the determinant, the determinant of the six-column matrix is $66(-11)^2=7\,986$. This argument concerns the rank and does not change the physical trace normalization.

## The direct term on the last two channels

For $Q_0Q_2$ keep two first plus derivatives of the ghost and the divided second minus derivative of the field strength $f=x_{123}$, with the remaining letters undotted. In this coefficient all three active letters had to be $f$. The [symbol in the trace form](../../su3_lower_20261224/DIRECT.md#an-isolated-component) is $-2R_H^3/3$ evaluated on brackets, where $R_H A=[A,H]$. The isolated operation commutes with multiplication by any polynomial of undifferentiated scalars.

Use scalar matrices $x(v)$ linear in $v\in F$ and the symmetric form $q(v,w)=\operatorname{Tr}(x(v)x(w))/2$. It is nondegenerate on an open dense set, since three independent Hermitian traceless matrices may be used. In a fixed coefficient of the remaining letters let $H(v^a)$ be the polynomial from the isolated test on the initial orbit. Repeated arguments indicate its symmetric polarization. The extra quadratic now gives $H(v^a)q(w,w)$ with the common trace factor understood. Choose a nonzero coefficient from the highest remaining $f$ degree. The fully symmetric channel is nonzero at $v=w$.

**Third channel.** Vanishing on the diagram $(a,2)$ would give, for every $v,w$,
$$
 H(v^a)q(w,w)-2H(v^{a-1}w)q(v,w)
       +H(v^{a-2}w^2)q(v,v)=0 .
$$
This is evaluation on the two antisymmetrized pairs of the highest tensor and their orbit. Pass to coordinates with $q$ the identity. Trace the two $w$ slots using the trace form just fixed. The three terms give
$$
 H(v^a)+\frac{q(v,v)}{a(a-1)}\,\Delta_v H(v^a)=0 ,
$$
where $\Delta_v$ is the usual polynomial Laplacian in these coordinates. In the positive inner product of polynomials with orthogonal monomials of squared norms the products of their factorials, multiplication by $q(v,v)$ is adjoint to $\Delta_v$. Pairing with $H$ forces $H=0$. This is impossible. The argument also applies to $a=3$ in the [rank-four product comparison](../mixed/README.md).

**Middle channel.** Vanishing on $(a+1,1)$ gives
$$
 H(v^a)q(v,w)=H(v^{a-1}w)q(v,v).
$$
Consequently $H(v^a)^2/q(v,v)^a$ has zero derivative in every direction. For odd $a$ this is impossible by the irreducibility of a nondegenerate ternary quadratic. For even $a$ it gives $H(v^a)=c\,q(v,v)^{a/2}$ over the field of rational functions of scalar entries. Evaluation on the first two basis vectors shows that the two resulting pure scalar powers are relatively prime, so $c$ is polynomial. In particular the highest coefficient for first polarization must be divisible by $p^{a/2}$ where $p=\operatorname{Tr}\Phi^2/2$ and $\Phi=x_1$.

Take $\Phi$ diagonal, retaining all the other colours. The [top field-strength calculation](../../su3_edge_20261224/CUBIC.md#highest-field-strength-degree) gives a nonzero coefficient on these diagonals. The quadratic part of $F_8$ in $f$ is
$$
 \frac{4p^3-27(\operatorname{Tr}\Phi^3/3)^2}{18}
 \operatorname{Tr}(f_{\rm diag}^2).
$$
On traceless diagonals the discriminant is relatively prime to $p$. The isolated cubic differentiates only in $f$. After removing the discriminant the scalar degree in $\Phi$ is at most $(B+l-1)-B=l-1$ because $V$ has length $B+l-1$ and at least $B$ of its letters contain the second flavour. Divisibility by $p^{a/2}$ would require degree $a=l+2$. This contradiction proves nonvanishing on the middle channel.

All arguments apply coefficientwise in the exterior variables. The compact irreducibles are inequivalent, so their nonzero equivariant maps have independent images. [fan.py](fan.py) also builds the two polarization tests on individual monomials over the rationals. At $a=12$ their ranks for a fixed identity form are 90 and 91. The divisibility argument is needed precisely because the first rank is 90.

## Finite subgroups

Use the [ordinary finite gauging](README.md#the-local-comparison) on the three-colour theory. Its adjoint dimension is eight. The projector commutes with the ordered differentials and with the displayed direct test. On the indicated family the following are the exact ranks of **each** of the two tests on the chosen span. The three central columns at level 76 correspond to the three diagrams in order.

| Flavour group | 72 | Symmetric | Second row one | Second row two | Total at 76 |
|---|---:|---:|---:|---:|---:|
| Trivial | 91 | 120 | 195 | 231 | 546 |
| Involution | 49 | 64 | 97 | 119 | 280 |
| Tetrahedral | 10 | 12 | 16 | 21 | 49 |
| Octahedral | 7 | 8 | 8 | 12 | 28 |
| Icosahedral | 4 | 4 | 3 | 6 | 13 |
| Binary tetrahedral | 5 | 6 | 9 | 9 | 24 |
| Binary octahedral | 3 | 3 | 5 | 5 | 13 |
| Binary icosahedral | 2 | 2 | 3 | 2 | 7 |

In particular the invariant $(x^2+y^2+z^2)^6$ in the degree-twelve polarization variables selects a nonzero example in **every** real rotation subgroup even when no flavour axis is fixed. At every positive excitation the endpoint has even $a$ and the corresponding power of the invariant quadratic works. A fixed line gives an invariant in every symmetric degree for the doublet embedding. This proves unbounded families of state lifts in theories with four and eight real supercharges. The ranks do not include other states at the same levels.

## Both root types

For each signed rank $r\ge3$ use the [polynomial wall transfers](../../root_collision_20261224/TRANSFER.md#explicit-origins-of-the-polynomial-images) for excitation one. At scalar degree $k$ the first and second wall types allow arbitrary invariant scalar polynomials of degrees
$$
 k-46(r^2-1)-4(r-1),\qquad
 k-46(r^2-1)-4(r(r-1)-1)
$$
respectively in the two [wall rings](../../root_collision_20261224/TWO_STRATA.md#wall-terms-and-lower-dimensional-errors). A negative degree contributes nothing. The selected coefficients are independent since on each wall they are multiplied by a fixed nonzero polynomial. One can project the wall images equivariantly to simple length twelve with no central nonscalar letters, retaining arbitrary central flavours. On the original weight the central first-scalar term uses all $k$ spectators. For the following lower bound it suffices to retain the simple flavour representation of the two-graviton image and then its first component. No other central flavours contribute at this weight in that representation. Its simple first-flavour excess over the determinant is at most two.

More explicitly, contract the simple $S^2 F$ with two copies of a common flavour covector, and the $k$ central slots with $k$ copies of the same covector. This is the equivariant symmetric projection to $S^{k+2}F$ with the other indices in the polynomial ring of the wall. The highest coefficient is exactly the wall measurement above, since it demands first flavour in every remaining position. One may first project the simple cohomology onto the specified irreducible by a compact splitting. This gives independent copies of $S^{k+2}F$ in the second image, one for every independent wall polynomial and wall type. Projection is used only on the image. It does not require highest polynomial choices on the original cochains.

[Two character calculations](walls.py) give these lower bounds on the **total** second rank at each end, across flavour components, at $j=52+2k$.

| Signed rank | $k$ | Independent copies | Trivial | Octahedral | Icosahedral |
|---|---:|---:|---:|---:|---:|
| 3 | 388 | $4+1$ | 383,180 | 16,335 | 6,635 |
| 4 | 734 | $30+1$ | 8,430,543 | 355,570 | 143,375 |

In the last row the number 30 counts partitions of 16 in parts $1,2,3$. The character degrees are 390 and 736. The [remaining projections](walls.txt) include formal doublet projections at odd rank where the continuous doublet anomaly test does not suffice to justify gauging. These are common lower bounds at the two cusps. They do not show equality of the full second ranks or a physical recombination at a finite coupling.
