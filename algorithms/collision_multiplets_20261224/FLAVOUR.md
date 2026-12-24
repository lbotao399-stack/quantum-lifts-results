# Separating the two graviton flavours

[Results](README.md) · [Extension](ORIGIN.md) · [Exact weight matrices](flavour.py) · [Level count](levels.py)

Fix one wall type at rank two, excitation $m$ and allowed spectator degree $k$. Write $\kappa$ for the smallest degree in the **first** column of the [extension result](ORIGIN.md) for this $m$. In the Levi projection keep only the $k$ undifferentiated central scalars, now with arbitrary flavours, and no other central letters. The simple part has length $11+2m$ on the source. The block maps act by the identity on the free central polynomial factor, so the same projection applies to the second image with simple length $10+2m$.

## The common flavour direction

Use the complexified flavour group $SL(3)$, independently of the gauge algebra. Let $F$ be its defining triplet. Both the undifferentiated scalar and the graviton transform in $F$, and $O_m$ is a singlet. A common determinant power restores the absolute flavour counts. These assertions also follow from the ordered trace formulas. The Berezin measure and the colour operations preserve $SL(3)$, so the page maps are equivariant.

The extension gives a class whose retained coefficient at the selected wall is exactly $t_1^k((w_2)^1)^2 O_m$, with $t_i$ the three central scalar components. All other wall types have zero restriction. On rotation by the flavour group the projected source thus spans
$$
 \operatorname{Sym}^{k+2} F
 \ \longrightarrow\ \operatorname{Sym}^2 F\otimes\operatorname{Sym}^k F,
 \qquad v^{k+2}\longmapsto v^2\otimes v^k .
$$
Here $v$ is the common flavour direction. Multiplying the factors after identifying the two triplets gives the identity on pure powers, which span. The [two-graviton theorem](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/80e37571ef9e3e5f15d2292c3cfa5f3610c4165a/subject/physics/bps/tower/second.md#multiplets-and-survival) is injective on the six simple-block components. Tensoring with the free spectators preserves injectivity. Therefore at least $\binom{k+4}{2}$ independent second images occur on this wall. Each flavour triple with nonnegative entries of sum $k+2$ occurs once in this projected space. One may choose an equivariant section on the image by complete reducibility in these finite-dimensional spaces.

For $SU(3)$ at $m=1,k=11$ all 105 arrows have the form
$$
 (8+i_1,8+i_2,8+i_3;0,0)_{24}
 \longrightarrow (6+i_1,6+i_2,6+i_3;2,2)_{23},
 \qquad i_1+i_2+i_3=13,\quad i_1,i_2,i_3\ge0 .
$$
For instance the weight $(13,12,12;0,0)_{24}$ maps nontrivially to $(11,10,10;2,2)_{23}$. This balanced triple cannot be obtained by permuting $(21,8,8)$.

## Independent spectator flavours

Start at $\kappa$ and let $d=k-\kappa\ge2$. Every polynomial of degree $d$ in the three central scalars is the pure central part of a linear combination of completed scalar products. Indeed the polarized quadratic gives every quadratic monomial. For $SU(3)$ the cubic also restricts with nonzero coefficient, so all degrees from two occur. For the two-orbit cases $d$ is even. These products act on $d_2$ by their leading multiplication. When taking the specified coefficient, any term with a simple scalar in the additional product misses the required central degree because the starting restriction is pure.

Represent the two copies of $F$ by commuting polynomial triplets $x,y$. Products just constructed have projected span equal to the image of
$$
 \operatorname{Sym}^{\kappa+2}F\otimes\operatorname{Sym}^d F
 \longrightarrow
 \operatorname{Sym}^2 F\otimes\operatorname{Sym}^{\kappa+d} F,\qquad
 P(x)R(y)\longmapsto
 \left(\sum_{\substack{i=1,2,3\\\mathrm{flavours}}}
 y_i\,\frac{\partial}{\partial x_i}\right)^\kappa P(x)R(y)
$$
up to a nonzero overall factor. For $d=2$ the operator exchanges weights $\kappa$ and $-\kappa$ of the $\mathfrak{sl}_2$ acting on the two copies. The weight is the $x$ degree minus the $y$ degree. The lowering operator shown, its reverse and this degree difference have the standard commutators. On every irreducible containing the first weight the indicated power is an isomorphism to the second. Thus the map is onto. For larger $d$, factor ordinary monomials of degree $d$ as degree two times degree $d-2$. The second factor commutes with the differential operator. This argument in the polynomial space requires an invariant lift only of the **whole** monomial of degree $d$.

There are consequently at least $6\binom{k+2}{2}$ independent images per wall. At the three initial degrees $11,20,36$ the first surjective maps are square of sizes $630,1656,4680$. The [second check](flavour.py) splits by total flavour weight, builds the integer matrices directly by binomial expansion and checks their nonzero determinants. For instance at $SU(3)$ level 78, six independent images occur already in
$$
 (13,13,13;0,0)_{26}\longrightarrow (11,11,11;2,2)_{25}.
$$
The remaining flavour counts after subtracting $(8,8,8)$ are $(5,5,5)$, so all six graviton choices leave nonnegative scalar powers of total degree 13.

For a direct witness, order both the two-graviton indices and the added quadratic indices by
$$
 (0,0,2),\ (0,1,1),\ (0,2,0),\ (1,0,1),\ (1,1,0),\ (2,0,0).
$$
For row $\mu$ and column $\nu$ take the coefficient of the indicated graviton pair in the expansion of the common-direction term of weight $(5,5,5)-\nu$, times the scalar quadratic of weight $\nu$. After removing nonzero multinomial factors on columns the entries are $\prod_{i=1}^3\binom{5-\nu_i}{\mu_i}$, with $i$ indexing flavours. Their matrix and determinant are
$$
 \begin{pmatrix}
 3&6&10&6&10&10\\
 15&16&15&20&20&25\\
 10&6&3&10&6&10\\
 15&20&25&16&20&15\\
 25&20&15&20&16&15\\
 10&10&10&6&6&3
 \end{pmatrix},
 \qquad \det=11232 .
$$
This is a coefficient matrix in the projected basis of already independent second images. Its determinant is not a physical matrix element of $Q_2$.

## Translations and addition at one level

Each of the odd translations $L_i$ raises flavour $i$ by one, preserves length and raises $j$ by two. They anticommute with one another and with the ordered supercharge. These statements use [simultaneous translation of the kernels](../su_quantum_20261221/SATURATION.md#lowering-on-the-ordered-kernels). On the pure central scalar projection every term where a translation hits a central letter disappears. A central letter with more than one index cannot become a scalar. Hence on this projection the translations act on the simple part only. The triple translate remains injective by the published theorem tensored with the spectator space. In a relation among images with $i$ translations apply the complement of one $i$-element set. Exterior anticommutation kills every other set of size $i$ and gives the triple translate on the selected set up to sign. Thus the factors are $1,3,3,1$ at the four respective levels.

Write $J=j/2$. For these images,
$$
 J=20+6m+k+i,\qquad Y=11+2m+k,\qquad J-Y=9+4m+i .
$$
At fixed $J,Y$ the last identity uniquely determines $m$ and $i$ because $0\le i\le3$, and hence also $k$. Images with different $Y$ have different output lengths $Y-1$, preserved in the quotient by first images. Different wall types are separated by restriction. This proves additivity of all these lower bounds at each level.

## Cubic growth of the constructed count

Let $H=2g+4$. Increasing $m$ by one increases the first allowed $J$ by $H$. For each $i$ sum the preceding counts from $m=1$ to
$$
 1+\left\lfloor \frac{J-26-\kappa(1)-i}{H}\right\rfloor ,
$$
where $\kappa(1)$ denotes the starting spectator degree at $m=1$. Keep only allowed parities. On each residue class of $J$ modulo $H$ this is eventually a cubic polynomial. The one or two starting degrees where the common-direction bound applies affect only degree at most two. For the cubic coefficient sum $3(J-20-6m-i)^2$ by the first two power sums. The coefficient before translation and orbit multiplicities is
$$
 \frac{3}{H}-\frac{18}{H^2}+\frac{36}{H^3}
 =\frac{1-(1-6/H)^3}{6}.
$$
For $g=3$ the translation multiplicities sum to eight. For $g=4,6$ they sum to four at each parity and there are two independent walls. Thus the constructed counts have leading coefficients $156/125,7/6,129/128$ respectively in $J^3$. [Interpolation of the exact level counts](levels.py) checks all residue classes separately. These are cubic **lower bounds** on the level ranks and do not bound the other sectors from above.
