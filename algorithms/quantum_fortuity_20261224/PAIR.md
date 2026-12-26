# A second differential on the part outside stable products

[Extension criterion](RANK.md) · [A survivor requiring the direct term](CLOSURE.md) · [The product zero at 32](ONE_STEP.md#the-double-zero) · [Radial energy](PHYSICAL.md) · [Scalar actions](pairs.py) · [Cartan tests](cartans.py) · [Run record](receipt.txt)

The [later calculation at levels 68 and 70](../duality_20261225/diagonal/ORDINARY.md) extends the rank-one result to 70, with $844\to810\to809$ including both signs.

## Both signs at level 72

In the full three-colour complex consider the first nonzero terms with **zero dotted orders** at the following charges. Use $k\ge10$, level $j=52+2k$, and letter count as subscript. The two-loop arrow is
$$
 (10+k,8,8;0,0)_{13+k}\ \xrightarrow{\ d_2\ }\ (8+k,6,6;2,2)_{12+k}.
$$
Its rank is one including both charge-conjugation signs already at $k=10$. The [previous both-sign bound](../su3_lower_20261224/README.md) required $k\ge17$. At $k=10$ the source has $(E;R_1,R_2,R_3;J_L,J_R)=(59/2;27/2,3/2,3/2;13/2,0)$. The pages $E_1,E_2,E_3$ count classical classes and the classes after the first and second differentials. In this row $E_3$ is final.

| At $j=72$ | $E_1$ | $E_2$ | $E_3=E_\infty$ | In the projected stable image | Outside |
|---|---:|---:|---:|---:|---:|
| $C=+1$ | 125 | 91 | 90 | 0 | 90 |
| $C=-1$ | 847 | 847 | 847 | 847 | 0 |
| Both | 972 | 938 | 937 | 847 | 90 |

Here $C$ acts by minus transpose on the letters. The last columns refer to the [zero-dotted projection](THRESHOLD.md#what-the-projection-measures) of generic cohomology. In particular **90** counts independent cosets, including descendants and products. Other dotted components at the same physical charges have not been counted by this projection.

For all $k\ge10$ replace the first sign by $(-1)^k$ and the other by its negative. Only the $847$ changes, to
$$
 \frac{21200+760(k-24)+2(-1,3,-2)_{k\bmod 3}}6-914 ,
$$
where the periodic triple starts at residue zero. In this projected family let $p=\operatorname{Tr}x_1^2/2$ and $q=\operatorname{Tr}x_1^3/3$ for the first scalar $x_1$. Their discriminant $\Delta=4p^3-27q^2$ detects a further structure. As maps out of the 90-dimensional quotient to the indicated higher charges,
$$
 \operatorname{rank}p=\operatorname{rank}q=90,\qquad
 \operatorname{rank}\Delta=22,\qquad
 \operatorname{rank}\Delta^2=0 .
$$
These powers are in the scalar ring. They are independent of the order of a supercharge correction or a product zero in $\hbar$.

## The sign opposite to length

The [source calculation](../su3_residue_20261224/RANK.md) gives 125 classes with $C=(-1)^k$. At zero dots a protected polarized trace of length $Y$ has sign $(-1)^Y$ by symmetrization and charge conjugation. Translation preserves the sign and length. Thus every projected stable recipe has the other sign. The statement still holds for a Laurent combination, since a positive marked correction adds both dots. No positive incoming differential reaches this row.

Of the 125, the block decomposition gives 34 first images, one further second image and 90 classes built out of the lowest threshold $O_0$. For the [factored representative](../su3_edge_20261224/README.md) at $k=10$, write $U$ for its leading term and $X$ for any solution of $Q_0X=-Q_1U$. In the native fundamental trace the two tests are
$$
 \begin{aligned}
 Q_0Q_2U&=-Q_1^2U\ne0,\qquad Q_0(Q_2U+Q_1X)=0,\\
 \Lambda Q_2U&=0,\qquad
 \Lambda Q_1X=9\cdot1\,981\,808\,640=17\,836\,277\,760 .
 \end{aligned}
$$
The [cubic test](../su3_edge_20261224/CUBIC.md) gives the first inequality on cochains. The [functional $\Lambda$](../su3_collision_20261224/REVIEW.md#two-equations-in-three-colours) kills boundaries and the entire first image. Keeping only $Q_1X$ would leave a nonclosed cochain. Thus this is an example in which $Q_2$ is necessary for the given representative and a state is actually removed at the second step. The removed state does not itself define a quantum fortuitous survivor.

The triangular construction of the [90 restrictions](../su3_residue_20261224/RANK.md#leading-products) uses only the two inputs at levels 30 and 32, flavour rotations, translations and protected multipliers. Both inputs have **all-order** closed lifts by the [complete calculation through 36](../su3_window_20261221/level36/README.md). The operations act on full cohomology. Hence all 90 lift to all orders. Independence follows on projecting to zero dots and taking the odd simple length in the block. This proves the finality assertion and excludes every divided product in this sign.

## Removing a possible kernel at the origin

For the other sign the open-set estimate previously allowed extra classes at $k=10,11,12$. We eliminate them before counting Cartan values.

Use the polynomial classical complexes $G_b$ with residual counts $(b,b;0,0)$ and cochain degree $h=Y-\theta_1$ as in the [comparison proof](../su3_collision_20261224/POLYNOMIAL.md). The first count $d=\theta_1$ is the internal degree. For any such free complex write $\mathcal L G=G_{pq}/(G_p+G_q)$ termwise, where a subscript inverts that scalar. The [two-open sequence](../su3_collision_20261224/POLYNOMIAL.md#returning-to-the-origin) is natural and contains
$$
 H^1(\mathcal L G)\ \xrightarrow{\ \partial\ }\ H^3(G)
       \longrightarrow H^3_{\rm open}(G).
$$
The open set is the complement of $p=q=0$. Let $L_i$ denote the odd translation appending flavour $i$ and $D_3=L_3L_2q$. Take the cone $K$ of multiplication by $D_3^4:G_4\to G_8$ with the internal degree shifted by twelve. The [cubic cone calculation](../su3_residue_20261224/SOURCE.md#transport-by-the-cubic) bounds the reduced shifts of $K$ in column one by $24$. Explicitly the cokernel of the fourth power of the degree-three field strength retains at most three such factors. In column zero the bound is $16+6+3=25$, and a dual generator loses at least one or a slot without the first index loses at least two. The possible incoming Lie cohomology has bound $11+12=23$. The two negative scalar exponents subtract at least five. Thus
$$
 H^1(\mathcal L K)_d=0\quad(d\ge20),\qquad
 D_3^4:H^1(\mathcal L G_4)_{d-12}\twoheadrightarrow H^1(\mathcal L G_8)_d .
$$
This uses the **surjection in degree one** of the cone sequence. Naturality now gives
$$
 \operatorname{im}\partial_{8,d}=D_3^4\,\operatorname{im}\partial_{4,d-12}=0 .
$$
Indeed the [four-unit calculation](THRESHOLD.md#exhausting-the-even-block-by-products) injects $H^3(G_4)$ on the open set at every first count at least eight. At counts $8,9,10$ its ordinary sign is detected by the full Cartan minors, and the remaining line by $t^{d-16}O_0$ for old degree $d-12$. The first scalar quadratic is injective on both tests. At larger counts the origin bound already suffices.

By the [punctured comparison](../su3_collision_20261224/POLYNOMIAL.md#restriction-and-the-three-eigenvalue-choices), this injects the polynomial source into the comparison cone. The preceding diagonal quotient has sign $(-1)^{d+2}$, opposite to the sign $(-1)^{d+3}$ now being bounded. Thus in the latter sign restriction to the polynomial Levi cohomology is injective. The simple factor has even length, since minus transpose is inner there and changes sign on each central letter. Its [even diagonal restriction is injective](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/80e37571ef9e3e5f15d2292c3cfa5f3610c4165a/subject/physics/bps/tower/chart.md). Only the dimension of the compatible diagonal space remains.

## Every compatible even component is already stable

Intersect the three-colour Weyl-invariant polynomials with the even block diagonal image inside the polynomials invariant under exchange of the first two colours. By the [two diagonal counts](../su3_collision_20261224/DIMENSIONS.md#the-two-diagonal-counts) the latter block image has codimension $910+4=914$. The Weyl space has the dimension given by the three traces in the first formula, before subtraction of $914$. Their **sum** spans the ambient space. At $d=20,21$, [pairs.py](pairs.py) verifies 928 remaining rows from 13 species lists by both cyclic projection and rational matrices in the original coordinates. This extends in steps of two by the [quadratic triangular argument](../su3_lower_20261224/WALLS.md#higher-degrees). Thus the difference of dimensions is the required upper bound.

For the lower bound [products.json.gz](products.json.gz) lists actual products of 48 translated polarized quadratic and cubic traces. In its inputs the bits $1,2,4$ represent the three original scalar slots. The three binary entries select the translations, in increasing flavour order. Each subsequent list gives zero-based indices of inputs in multiplication order. At the five first degrees we get

| First count $d$ | 20 | 21 | 22 | 23 | 24 |
|---|---:|---:|---:|---:|---:|
| Compatible dimension | 847 | 972 | 1,099 | 1,227 | 1,352 |
| Product rank in cyclic coordinates | 847 | 972 | 1,099 | 1,227 | 1,352 |
| Product rank in split coordinates | 847 | 972 | 1,099 | 1,227 | 1,352 |

[cartans.py](cartans.py) rebuilds the translated words and multiplies their diagonal polynomials with the exterior signs. First use diagonal entries $x+y,\omega x+\omega^2y,\omega^2 x+\omega y$ for a primitive cube root $\omega$. Each component trace is zero unless the two exponents agree modulo three, in which case its coefficient before collecting equals three. Retain one of each pair exchanged by reflection and test rank modulo $1,000,003$. Independently use $t+a,t-a,-2t$, retain both directions, reverse the product order and use $1,000,033$. The reversal of odd factors changes only an overall column sign. The two lower bounds saturate the characteristic-zero upper bound.

For $d\ge25$ the same [free-module intersection](THRESHOLD.md#exhausting-the-even-block-by-products) applies. If $U_d$ is the compatible space,
$$
 pU_{d-2}\cap qU_{d-3}=pqU_{d-5},\qquad
 \dim U_d=\dim U_{d-2}+\dim U_{d-3}-\dim U_{d-5}.
$$
The second equality is the affine plus period-three formula. Induction gives every compatible polynomial by stable products. Each has a closed marked lift, and no positive-order differential has a zero-dot target. This establishes the count on both signs. For example the full source at level 80 has dimensions $1477,1443,1442$ with $1352$ stable.

## A nonzero discriminant action with square zero

In the block with scalar centre $\operatorname{diag}(t,t,-2t)$ write $s$ for half the trace of the square on the simple factor and $w=L_3L_2s$ for its first graviton. The restriction of the three scalar invariants reads
$$
 p=3t^2+s,\qquad q=-2t^3+2ts,\qquad
 \Delta=4s(9t^2-s)^2 .
$$
At zero dotted orders these are exact actions on the projected quotient, since all positive product terms add dots. The [published odd basis](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/80e37571ef9e3e5f15d2292c3cfa5f3610c4165a/subject/physics/bps/tower/spectrum.md) gives
$$
 sO_0=(L_2s)O_0=(L_3s)O_0=0,\qquad L_1s=0 .
$$
Indeed the possible length-nine terms have total slot degree at least sixteen and the three displayed products have degrees fourteen or fifteen. Apply the odd Leibniz rule twice,
$$
 \begin{aligned}
 sL_3L_2O_0
 &=L_3(sL_2O_0)-(L_3s)L_2O_0\\
 &=-(L_2L_3s)O_0=wO_0 .
 \end{aligned}
$$
The same formula holds after $L_1$ since $L_1w=0$. On a translated threshold lacking either $2$ or $3$ the result is zero. The graviton factors are even and the central letters commute with $s$. Consequently $s^2=0$ on the threshold sector even though $s$ does not act by zero there.

The count of the 90 block terms by the subset of translations on the primary is

| Subset | None | $1$ | $2$ | $3$ | $1,2$ | $1,3$ | $2,3$ | $1,2,3$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Terms | 9 | 21 | 4 | 4 | 15 | 15 | 7 | 15 |

The last two columns map to distinct basis terms by deleting $2,3$ and adding one graviton $w$. The remaining columns vanish. Thus multiplication by $\Delta$ has precisely $7+15=22$ nonzero entries, each $324$ after the extra four powers of $t$ are included in the target basis. This is a map to $k+6$. One example at these counts is
$$
 t^{k+3} (x_{123}^{\rm cen})^3 L_3L_2O_0
 \ \xrightarrow{\ \Delta\ }\quad
 324 t^{k+7}(x_{123}^{\rm cen})^3 wO_0
 \ \xrightarrow{\ \Delta\ }\ 0 ,
$$
where $x_{123}^{\rm cen}$ is the central field strength. The three field strengths change $(4,5,5)_7$ to $(7,8,8)_{10}$ before the first scalar powers are inserted. The [direct multiplication test](pairs.py) builds the two scalar matrices separately and evaluates $4p^3-27q^2$ and its square, keeping the shifts of the target.

Multiplication by each of $p,q$ is invertible between the corresponding 90-dimensional spaces, triangular with nonzero diagonal under identification by the central scalar powers. To interpret the count intrinsically, localize the graded tail $k\ge10$ at the prime $(\Delta)$ of the scalar ring over the Laurent field. At this generic point $p,q$ are units. The residue field is the rational function field of $t$ since on $\Delta=0$ one has $t=-3q/(2p)$. Over the field of rational functions of $p$, the even and odd $k$ tails together have dimension $180$, by the isomorphisms under $p$. The image of $\Delta$ has dimension $44$ there. The residue field has degree two over that field. Since $\Delta^2=0$, the elementary divisors over the localized ring consist of **22 copies of length two and 46 of length one**. In particular the annihilator of the tail over the full scalar ring is $(\Delta^2)$, by primality of $\Delta$ and the nonzero length-two part. Restricting to the reduced collision divisor alone cannot detect this order.

## In the finite gauging

For the [theory with eight supercharges](GAUGING.md) cycle the first flavour to the invariant third one. Every term of the source now has identical first and second counts, and so does its target. The projection keeps **both** full sign counts and the direct $Q_2$ test, as well as both scalar actions. At level 72 the [91 independent arrows](../collision_multiplets_20261224/FLAVOUR.md#the-common-flavour-direction) in the parent symmetric twelfth power give at least
$$
 1+3+5+7+9+11+13=49
$$
invariant arrows. Indeed the total number of slots in the two negative flavours must be even. The count 49 uses several weights. Rank one above refers to the single displayed weight pair.
