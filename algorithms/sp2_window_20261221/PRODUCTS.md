# Equal Laurent ranks and unequal regular lattices

[Inputs and predictions](REGISTRATION.md) · [All 70 shifts](data/orders.csv) · [First coefficients](ordered.txt) · [Common columns](plane.txt) · [Path test](PATHS.md) · [Relative positions](lattice.txt)

Use the [ordered relative complex and marked product](../quantum_ring_strict_audit_20261204/THEOREM_AUDIT.md) with its loop variable $\hbar$. A marked expression is a polynomial in even polarized defining traces and translated hooks with the marked multiplication. Compare identical trace labels. Use regular cohomology modulo torsion over $\mathbb Q[[\hbar]]$, reducing to the [last page](RANKS.md#later-differentials). The Laurent comparison extends scalars to $\mathbb Q((\hbar))$.

## First division

At $DCC_8$ use the [universal trace complex](../so9_sp4_marked_20261221/REMAINDERS.md#the-first-coefficient) $C$ and its ideal $I$ of finite identities. The seven free classes map onto the one finite class. The preceding finite space in cohomology vanishes. At $CBBB_7$ the universal cohomology vanishes by parity. The long exact sequence and the [character counts](plane.txt) give the following ideal dimensions and outgoing split ranks, with subscripts denoting letter number.

| Type | $I_7$ | Rank | $I_8$ | Rank | $I_9$ | Rank |
|---|---:|---:|---:|---:|---:|---:|
| $DCC$ | 56 | 48 | 112 | 58 | 67 | 9 |
| $CBBB$ | 34 | 20 | 25 | 3 | 3 | 0 |

Thus $\dim H^8(I)$ is $112-48-58=6$ and $25-20-3=2$, respectively. Write $P$ for a closed marked expression with leading term $P_0=A_0+Q_0 K$ and $A_0\in I$. At the next order,
$$
Q_0(P_1-Q_1 K)=-Q_1 A_0 .
$$
The connecting map takes the first divided class to $-[Q_1A_0]$. It is injective on the length-seven class. Changing $K$ in the finite complex by a cycle adds a first image from $DCC_7$, which is empty. No incoming differential hits $CBBB_7$. The [ideal calculation](ordered.py) uses all $112-58=54$ closed columns and the full $25-20=5$ dimensional left kernel. The indicated nonzero entries use zero-based indices.

| Group | Row | Column | Modulo 251 | Modulo 239 |
|---|---:|---:|---:|---:|
| $SO(5)$ | 0 | 11 | $-125$ | $-69$ |
| $Sp(2)$ | 3 | 13 | $-38$ | $89$ |

In both fields the anticommutator vanishes. The reversed relative sign gives rank three. The exact split ranks give unit minors, so the nonzero projection gives a rational lower bound. The finite target gives the upper bound one.

Translating a marked relation or multiplying by a closed quadratic translates or multiplies its first divided class on reduction. The [classical routes](RANKS.md#rational-ranks) generate every odd surviving class this way. In particular the entire length-nine space follows from the length-seven class. The [marked Taylor substitutions](../so7_sp3_window_20261221/MOMENTS.md#consequence-for-a-vanishing-leading-product) force an order-$r$ coefficient on a constant kernel to have rows
$$
(t_1-r,t_2-r,t_3-r,\underbrace{2,\ldots,2}_{r},t_4,\ldots)_{Y-r},
\qquad t_3\ge 2+r .
$$
Here $t$ is the transposed Taylor diagram, $Y$ the initial letter number. At first order the inverse row shift is unique. Thus the full odd multiplicities occur as first gains in their specified source diagrams. [pages.py](pages.py) checks equality of the weights with the shifted weights and counts all 20,139 gains. Every gain is outside the leading image, which has even length only.

## Constant relations

[Restriction to the diagonal](../so_sp_product_map_20261221/LOCALIZATION.md#a-global-restriction-and-its-support) sends a marked polynomial to its ordinary value on the two planes. The extra zero eigenvalue in the orthogonal defining trace contributes nothing. If reduction is zero, the constant polynomial has zero diagonal. After any division the leading coefficient must still be in the kernel of restriction. For each constant relation with no nonempty positive destination, vanishing on the diagonal therefore suffices whenever the reduced rank equals the diagonal rank.

[plane_check.py](plane_check.py) independently constructs all 1031 diagonal rows at both primes. [relations.py](relations.py) traverses the diagrams in increasing size. At an input not requiring a propagation step the modular diagonal rank reaches the reduced upper bound and there is no destination. Hence the entire diagonal kernel lifts over the local ring. For a propagation step use previously proved constant relations, translated or multiplied by an even trace. The common recipes on five planes through length ten and on six through twelve attain the free ranks by direct comparison with the hook character. They give faithful coordinates. Each new independent minor therefore counts rational relations on both sides. An input with no free columns is discarded.

At $EDCA_{10}$ use in addition the [quartic current](../so7_sp3_29_20261221/RING.md#why-the-quartic-current-preserves-constant-relations) on $DDAA_8$. On the generating field $C$ the tree action is $(\partial_{\theta_k}C)^3$ in the current direction $k$. On each polarized single hook the two derivative directions leave an unused flavour. Its $2n+1$ odd edge differences on $n+2$ vertices are dependent for $n>0$. The same unused direction kills the positive charges on the single-trace primitive reducing the tree output to hooks. The action on marked cohomology thus preserves constant relations. In [current.cpp](current.cpp) a packet of size $r$ distributes its slots in groups $i\le j\le l$ of total size $r$. Append the current direction to each group. After removing the common factor three the coefficient is
$$
(-1)^{ij+il+jl}\frac{2r!}{i!j!l!\prod_{u}m_u!},
$$
where $m_u$ counts groups of equal size $u$, including empty groups. The multinomial distributes the slots, the sign moves each block past preceding differentiated factors, and the six orders of the three factors contribute $6/3=2$ before identical groups are removed. The excess-one cases are checked against the independent [two-term action](../so9_sp4_marked_20261221/planes/variation.cpp).

| Input | Free | Diagonal | Reduced | First gain | Ordinary relations | With current |
|---|---:|---:|---:|---:|---:|---:|
| $DCC_8$ | 7 | 0 | 1 | 1 | 5 | 5 |
| $EDD_{10}$ | 16 | 0 | 1 | 1 | 14 | 14 |
| $EDCA_{10}$ | 102 | 6 | 7 | 1 | 93 | 94 |
| $ECCBA_{10}$ | 240 | 50 | 52 | 2 | 186 | 186 |
| $DDDB_{10}$ | 42 | 2 | 4 | 2 | 34 | 34 |
| $FED_{12}$ | 95 | 0 | 0 | 0 | 95 | 95 |
| $GDD_{12}$ | 103 | 0 | 0 | 0 | 103 | 103 |

The first gains, reduced image and common constant relations exhaust every input except $DDDB_{10}$. This includes all shifts of order two or higher in [the scan](data/orders.csv). For the registered $EDD_{10}$ test, $16-1-1=14$ independent relations lift as constants. This leaves zero further gain into $CBBBB_8$, even on allowing every lower-order correction. Corrections from other input expressions contribute only earlier images, which are removed in the quotient.

At $DDDB_{10}$ the sole remaining possible second term lies in $BBBBBB_8$. The full one-dimensional destination is detected by the diagonal. Consequently the remaining two directions can give no further rank. Each Laurent kernel here has dimension $42-4-2=36$. The 34 common columns and the [three paths](PATHS.md) leave two relations to test. The [two lowerings](boundary/README.md) detect both the diagonal kernel on reduction and the first divided space. They prove equality of all 36 constant relations and hence of the Laurent kernels through level 31. The [two presentations of the first image](boundary/SECOND.md) have vanishing second remainder after subtracting $Q_2$.

## The two regular lattices

[Through level 32](level32/divisors/README.md) the reduction kernels first intersect in 36 components.

Through level 26 the common Laurent kernel has dimension 1,545,154. In the quotient by these common relations the image of the regular input lattice has 1,311 simple factors $\hbar$ and its remaining factors are units on each side. We now compare the positions of these factors.

Let $x,y$ be the two symplectic eigenvalue coordinates. The defining eigenvalues are $\pm x,\pm y$. Under the Lie algebra isomorphism the orthogonal eigenvalues are $\pm(x+y),\pm(x-y),0$. For the defining powers $p_m$ on the symplectic side and $p'_m$ on the orthogonal side,
$$
p'_2=2p_2,\qquad p'_4=3p_2^2-4p_4,\qquad
p'_4-\tfrac38(p'_2)^2=-4(p_4-\tfrac38p_2^2).
$$
The quartic in parentheses is harmonic. With the radial metric in the eigenvalue coordinates the root product is a constant times $xy(x^2-y^2)$. The radial Laplacian is the ordinary Laplacian plus twice the logarithmic gradient of this product contracted with the gradient. It sends $x^4+y^4$ to $36(x^2+y^2)$ and $(x^2+y^2)^2$ to $48(x^2+y^2)$. Since $p_4=2(x^4+y^4)$ and $p_2=2(x^2+y^2)$ the ratio is $72/192=3/8$.

[harmonic.cpp](harmonic.cpp) finds the harmonic quartic by contracting two adjoint slots. At $DCC_8$, four quadratic factors and one harmonic quartic times two quadratics each project onto the same nonzero line. After projection against all 103 incoming directions the respective modular entries are $-104,-70$ at 251 and $62,110$ at 239. Under the isomorphism the two recipes scale by $16,-16$. Thus a nonzero relation between them for one defining trace fails for the other. The calculation propagates the same test by translations and quadratic products.

| Type at length eight | $DCC$ | $ECC$ | $DDC$ | $DCCA$ | $EDC$ | $ECCA$ | $DDD$ | $DDCA$ | $DCCAA$ | $EDD$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Components through 26 | 192 | 342 | 171 | 252 | 176 | 84 | 22 | 42 | 9 | 3 |

The length-ten types $FDC,EDD$ add 15 and 3. Each listed multiplicity has a one-dimensional first gain. Modulo common relations its two leading kernel lines are distinct. This gives $1311$ disjoint directions on each side, including all weights.

Through level 29, [lattice.py](lattice.py) uses only translations and quadratic multiplications on one nonzero four-quadratic column at $DCC_8$. The [two rank computations](lattice.txt) check closure and project against the full incoming image. For each of the 30 Taylor types admitting a simple gain the resulting rank equals the gain multiplicity, including multiplicities greater than one. The ranks sum to 40. Expansion in native weights gives

| Level | 20 | 21 | 22 | 23 | 24 | 25 | 26 | 27 | 28 | 29 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Components | 3 | 18 | 54 | 120 | 225 | 360 | 531 | 828 | 1,425 | 2,622 |

To see why one starting column suffices, fix a rational multiple of the harmonic recipe with the same nonzero classical class on the symplectic side. This is possible by the two rank-one tests above. For each independent descendant use the same operations on both recipes. Subtraction gives zero on the symplectic side. After the Lie algebra identification the two terms on the orthogonal side acquire opposite factors, with a common extra factor of two for every quadratic multiplication. Their differences therefore give independent classes. This proves the full lower bound over the rationals without choosing a different linear combination in each field.

Let $L$ be the regular marked input lattice modulo the common Laurent relations. For each group let $U$ be the kernel of the map from $L/\hbar L$ to the reduction of the saturated image. Both kernels have dimension equal to the number of simple gains. The preceding differences exhaust the symplectic kernel and map injectively on the orthogonal side. Hence the two kernels have zero intersection.

The inverse image of each saturated lattice in the common Laurent space is $L+\hbar^{-1}\widetilde U$, where $\widetilde U$ lifts a basis of its $U$ to $L$. Indeed all nonunit factors are simple. Lift a joint basis of the two disjoint kernels and extend to a basis of $L$. In these coordinates the identical-label map between saturated spaces has the following elementary divisors.

| Through | $\hbar^{-1}$ | $1$ | $\hbar$ | Dimension |
|---:|---:|---:|---:|---:|
| 26 | 1,311 | 1,525,235 | 1,311 | 1,527,857 |
| 27 | 2,139 | 2,465,159 | 2,139 | 2,469,437 |
| 29 | 6,186 | 6,347,480 | 6,186 | 6,359,852 |

For example $6\,359\,852-2\cdot 6186=6\,347\,480$. The determinant has valuation zero. The negative powers prevent a regular isomorphism of these lattices with identical labels. The Lie algebra isomorphism itself changes the quartic labels.

The remaining components through level 27 start at levels 24, 25, 26 and 27 with multiplicities $3+18+57+138=216$. Every positive-level factor has level at least four. Hence in this truncation those components multiply only by the unit. Any graded linear identification of the two complements extends the common Laurent product map to a ring isomorphism. This last extension is noncanonical. The marked kernels agree through 31. The [mixed calculation](MIXED.md) proves the first product rank on the new complement at level 24.
