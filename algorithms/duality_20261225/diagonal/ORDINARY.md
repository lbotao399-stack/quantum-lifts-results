# Both charge-conjugation signs at levels 68 and 70

[Signed calculation](PRODUCTS.md) · [Scalar origin](ORIGIN.md) · [Previous bound at 72](../../quantum_fortuity_20261224/PAIR.md) · [Upper ranks at 38](ordinary38.txt) · [Product and cone checks](ordinary.txt)

Use the [ordered relative complex](../../su3_window_20261221/RANKS.md#formal-differentials) and the undotted source $(d,8,8;0,0)_{d+3}$. For length $Y$ call $C=(-1)^Y$ the ordinary sign under minus transpose. The entire ordinary sign consists of stable projections and survives every formal differential.

| Level | $d$ | $C$ | $E_1$ | $E_2$ | $E_3=E_\infty$ | Projected stable |
|---:|---:|---|---:|---:|---:|---:|
| 70 | 19 | $+$ | 719 | 719 | 719 | 719 |
| 70 | 19 | $-$ | 125 | 91 | 90 | 0 |
| 70 | 19 | Both | 844 | 810 | 809 | 719 |
| 68 | 18 | $-$ | 592 | 592 | 592 | 592 |
| 68 | 18 | $+$ | 124 | 89 or 90 | 89 | 0 |
| 68 | 18 | Both | 716 | 681 or 682 | 681 | 592 |

The [projection](../../quantum_fortuity_20261224/THRESHOLD.md#what-the-projection-measures) keeps the zero-dot leading terms. Higher dotted leading terms at the same physical charges are outside this count. In particular the 89 and 90 are dimensions modulo stable products, including products of lower fortuitous classes and their translates.

## An input at level 38

Use the [classical polynomial complex](../../su3_collision_20261224/POLYNOMIAL.md) $G_B$ with residual charges $(B,B;0,0)$, scalar degree $d=\theta_1$ and cochain degree $h=Y-d$. First we need injectivity of $H^3(G_5)$ on the punctured scalar base at $d=9$ in the positive sign. This has the same weight as the [negative fifteen-plet](FIFTEEN.md) but needs the other sign and all flavour components at that weight.

At $(9,5,5)_{12}$ use all flavour diagrams $(i,j,k)$ with $i+j+k=19$, $12\ge i\ge9$, $k\le5$. Each letter contributes at most one first index. For each top the interlacing middle row is $(r,14-r)$, with bottom entry nine. Count all
$$
 i\ge r\ge j\ge14-r\ge k,\qquad r\ge9\ge14-r.
$$
There are 19 contributing diagrams. The [full incident split minors](old38.py) at 251 and 239, using the [signed path construction](../../su3_window_20261221/level36/RANKS.md#minors-and-upper-bounds), give the same upper bound on positive cohomology,
$$
 157120-38691-118241=188 .
$$
The [188 products](ordinary.json.gz) restrict independently to the Cartan. Thus both ranks are exact over the rationals. Since the scalar quadratic is injective on diagonal polynomials, this entire sign injects on the open set. For $G_4$ the [earlier Cartan minors](../../quantum_fortuity_20261224/THRESHOLD.md#exhausting-the-even-block-by-products) give the same injectivity for the ordinary sign at $d=7,10$.

## Two multipliers and their overlap

Write $p,q$ for the first scalar invariants of degrees two and three, and $D_2=L_3L_2p$, $D_3=L_3L_2q$ for their two odd translations. Use the termwise Laurent quotient $\mathcal L G=G_{pq}/(G_p+G_q)$. The [two-open sequence](../../su3_collision_20261224/POLYNOMIAL.md#returning-to-the-origin) identifies the kernel in $H^3(G)$ with the image of $H^1(\mathcal L G)$.

First at $G_5,d=13$ use the [single cubic cone](../../su3_residue_20261224/SOURCE.md#transport-by-the-cubic) for $D_3:G_4\to G_5$. The reduced shifts in column one are at most $\max(2\cdot5+6-1,11+3)=15$. Both negative scalar powers cost at least five. Therefore the degree-one Laurent cohomology is covered by $D_3$ from first degree ten. The ordinary sign remains ordinary since the length and first count both increase by three and $D_3$ has negative sign. Naturality gives the required injectivity at 13.

Now use the ordinary mapping cone $K$ with target $G_8$ and map
$$
 G_{8-a}\oplus G_{8-b}\ \longrightarrow\ G_8,\qquad
 (v,u)\longmapsto D_3^a v+D_2^b u .
$$
The first degrees of the sources increase by $3a,2b$ respectively. The old cochain columns start at $-1$ in $K$. Use these choices:

| $d$ | $a,b$ | Cubic input $(B,d-3a)$ | Quadratic input $(B,d-2b)$ |
|---:|---|---|---|
| 18 | $3,4$ | $(5,9)$ | $(4,10)$ |
| 19 | $4,3$ | $(4,7)$ | $(5,13)$ |

We prove $H^1(\mathcal L K)_d=0$. Use the [two orders of the nilpotent-fibre calculation](../../su3_lower_20261224/ORIGIN.md#the-reduced-differential) and shift the nonscalar slot filtration on the two old terms by $a,b$. On the associated graded at the principal nilpotent, compute the linear split first. The two leading multipliers on this cohomology are powers of the two independent polynomial components of the field strength, with degrees three and two, respectively. One can compute on the two source and target complexes first, since the linear part is a mapping cone. Its cohomology has the following subquotients.

* The cokernel on the new side retains at most $a-1$ cubic and $b-1$ quadratic field strengths. The total is at most five. Cochain degree zero requires at least six because the two exterior species each have only two surviving components. In degree one only a slot $x_{23}$ can reduce this requirement to five. It carries degree at most $-1$. Both pairs of exterior components must be filled, giving degree ten. Thus at total degree one this part has maximum $10+3(a-1)+2(b-1)-1$.
* The kernel on the old side is generated by the relation between the two powers, since they are relatively prime polynomial variables and every remaining sector is free over them. The residual counts are $8-a-b=1$ each. This term is shifted by $3a+2b$ in first degree and by minus one in cochain degree. Including the two centralizer duals of degrees $-1,-2$, the largest degree at total degree two for one residual unit is three. The contribution at total degree one in the cone is thus at most $3a+2b+3$.

In the Lie-first calculation the only possible incoming arrow to column one in row zero starts at column minus one in Lie degree one. The [old column-zero bounds](../../su3_lower_20261224/ORIGIN.md#computing-lie-algebra-cohomology-first) at $B=4,5$ are $11,13$ before shifting. This gives the following check.

| $d$ | Cokernel | Overlap | Incoming from cubic input | Incoming from quadratic input | First shift permitting a Laurent error |
|---:|---:|---:|---:|---:|---:|
| 18 | 21 | 20 | 22 | 19 | 23 |
| 19 | 22 | 21 | 23 | 19 | 24 |

All four bounds are strictly below the final column. Thus the two multipliers jointly cover $H^1(\mathcal L G_8)_d$. By the table of inputs their images in polynomial $H^3(G_8)$ vanish in the ordinary sign. This excludes an extra class supported at $p=q=0$.

## Products in the ordinary sign

By the [punctured comparison](../../su3_collision_20261224/POLYNOMIAL.md#restriction-and-the-three-eigenvalue-choices) the polynomial classes now inject into the comparison cone. The preceding diagonal term has the opposite sign. The simple block has even length and its [diagonal restriction is injective](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/80e37571ef9e3e5f15d2292c3cfa5f3610c4165a/subject/physics/bps/tower/chart.md).

As in the [count at 72](../../quantum_fortuity_20261224/PAIR.md#every-compatible-even-component-is-already-stable), the block image has codimension $910+4$ among reflected monomials. In each of the thirteen species lists the remaining reflected rows are spanned after adjoining Weyl invariants. The two implementations check all 928 rows both by rotation eigenvectors and by an integer rotation with rational rank. For the three traces of the identity, reflection and three-cycle, Weyl averaging gives
$$
 \frac{9040+3\cdot0+2(-2)}{6}-914=592,\qquad
 \frac{9800+3\cdot0+2(-1)}{6}-914=719 .
$$
Both dimensions are attained by the [listed products](ordinary.json.gz) of translated polarized quadratic and cubic traces. The [replay](ordinary.py) constructs their exterior polynomials in the cyclic frame over $1\,000\,003$ and reverses the order and uses both split coordinates over $1\,000\,033$. A full modular minor suffices in either calculation. Every product has a closed marked lift, with no incoming differential at zero dots.

The other sign at 70 follows from the [threshold construction](PRODUCTS.md). At 68 the [polynomial source](ORIGIN.md) has dimension 124 with 89 [completed threshold directions](FIFTEEN.md). The 34 first images remain independent under restriction, and the last possible class restricts to $t^8 w^2 O_1$ up to threshold terms. If this class survives the first differential, the [two-graviton detector](../../collision_multiplets_20261224/PRODUCT.md#direct-contribution-and-numerical-detector) on its pure spectator coefficient gives a nonzero second differential. The added term $t^2(\rho D_3)^4 O_0$ has pure scalar degree at most six. This proves the final counts even before deciding the order of the last image.

## Reproduction

Use the [level-36 build dependencies](../../su3_window_20261221/level36/README.md#reproduce), a C++20 compiler and assertions. Run from this directory.

~~~sh
set -eo pipefail
python3 -Bu old38.py | diff -u ordinary38.txt -
python3 -Bu ordinary.py | diff -u ordinary.txt -
~~~
