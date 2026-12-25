# Proper products in the connected theory

[Result and hypotheses](README.md) · [Higher-colour basis](BASIS.md) · [Factor spaces](factor_spaces.py) · [Explicit columns](columns.py) · [Joint ranks](joint.py)

Take the physical assumptions in [the weak-limit calculation](../ward/PHYSICAL.md), including the local charge inputs for the necessary equations on the lower factors. Use the same $j=2(E+J_L)$, $t=2J_L$ and $\ell=2J_R$ as in [the basis table](BASIS.md#protected-inputs). All factors are allowed before flavour and spin projection. Remove only **total** spacetime translations on the output. This retains relative derivatives and even products with a translated factor.

## The eight possible channels

Write $h$ for the exchange sign under $Y,Z$ and their duals, and $\mathsf C$ for graded transpose. A pair of factors giving the specified singlet at $j=18$ has levels $j,18-j$, left labels $t,2-t$, equal right spins, opposite transpose signs and equal exchange signs on the neutral components. The lowest positive level is four. By associativity a product of three or more factors occurs already in this binary calculation.

For a level not divisible by three, cyclic permutation sends each character of $\operatorname{diag}(1,\omega,\omega^{-1})$ through all three characters, since the sum of the three exponents is fixed and nonzero modulo three. Thus pairing the neutral components and summing the three rotations exhausts the singlets. At levels six and nine the [charged calculation](factor_spaces.py) instead shows no charged factor at six and no positive-$t$ charged factor at nine. A charged pair at nine is impossible. In the remaining neutral products at six and nine one factor is cyclically invariant, so the other must be too.

The entries are the two raw tree multiplicities on each side of a binary product before cyclic projection and the positive-order tests. Include translations here. A dash denotes a missing channel. The displayed signs refer to the first factor.

| $j$ | $t$ | $\ell$ | $\mathsf C,h$ | Large colour | Four colours |
|---:|---:|---:|---|---|---|
| 4 | 0 | 0 | $+,+$ | $2,7$ | $2,14$ |
| 5 | 0 | 1 | $-,+$ | $1,4$ | $1,8$ |
| 6 | 0 | 0 | $-,-$ | $1,1$ | $1,3$ |
| 7 | 1 | 1 | $+,+$ | — | $2,2$ |
| 8 | 1 | 0 | $-,-$ | $1,1$ | $1,3$ |
| 8 | 1 | 0 | $-,+$ | $1,1$ | $1,5$ |
| 8 | 0 | 0 | $+,+$ | $9,1$ | $9,1$ |
| 9 | 0 | 1 | $-,+$ | $5,1$ | $5,1$ |

Count the tree quotient by imposing finite trace relations, the incoming split and the outgoing split, then subtracting the weight one unit higher in right spin. [factor_spaces.py](factor_spaces.py) compares the signed sum at each tested input with a separate permutation character calculation. It also projects the cyclic invariants. In particular only three of the five last doublets are cyclically invariant.

## Bounds on continuing factors

For a highest right weight let $p$ be its number of minus dots. The number of plus dots is $p+\ell$. Write $D_0,D_1$ for the rational split and triangle. On a possible limiting vector $v$ impose first $D_0v=0$, then solve $D_1v+D_0v_1=0$, then $D_1v_1+D_0v_2=0$, always allowing the full homogeneous freedom. The current coefficients have been removed by rescaling the unknown corrections only. These are [necessary conditions](../ward/PHYSICAL.md#necessary-equations-for-a-limiting-ancestor) on the indicated rows. The [active triple bound](../ward/CURRENT.md#counting-active-letters) excludes the direct second shift on these sources. Whenever the last equation is used on row zero, there is no tree class at row two of the source with these spins. A component there can first be removed by a divided-charge boundary. An unknown second coefficient of shift zero therefore does not enter the test.

[lower_factors.py](lower_factors.py) gives the following dimensions through the three tests. Rows omitted at these labels give zero. All entries include translated states when present.

| $(j,t,\ell;\mathsf C,h)$ | $p$ | Large colour | Four colours |
|---|---:|---|---|
| $(14,2,0;-,+)$ | 0 | $6,6,5$ | $11,11,10$ |
| | 1 | $1,1,1$ | $3,2,2$ |
| $(11,1,1;-,+)$ | 0 | $0,0,0$ | $2,1,1$ |
| $(13,2,1;+,+)$ | 0 | $4,2,2$ | $8,2,2$ |
| $(10,1,0;+,+)$ | 0 | $1,0,0$ | $5,0,0$ |
| $(12,2,0;+,-)$ | 0 | $1,1,1$ | $3,2,2$ |

For the large-colour upper bounds take the universal stacked equations in the [weighted trace bases](../ward/CHECKS.md#variation-of-colour). The split is constant. The induced first maps have entries affine in $N^{-2}$ in these bases. Nonzero rank minors at the universal parameter four persist for all sufficiently large $N$. For the second test on level fourteen one can first eliminate the split and then use the block from row zero through row two. If a first rank increases on either source row, the sum of the two kernel dimensions already drops by at least one from seven. If both stay fixed, the middle homogeneous images have fixed dimension and a nonzero projected second minor persists. Equivalently the total rank of the stacked equations cannot decrease while the repeated first constraints on the tail are fixed. This uses a bound on the **sum** of surviving dimensions. A projected kernel at one special parameter would not suffice.

## Nine fixed lower states and three possible ones

Use the names and signs of [the explicit inputs](BASIS.md) and [the sphere integrals](../ward/OPERATORS.md). Unless otherwise specified take the exchange-even projection on the level-fourteen factor. In the cyclic alternating sector at twelve the four-colour tree multiplicities at $t=2,1$ are $2,1$. The latter is the curl of the alternating sum of `XYZL+` by the actual derivative test. Thus both $t=2$ columns are protected by the primary index in this sector. They are the alternating sums of $(W-hW,U_X)$ and of
$$
 6\,\text{YCBZ}+6\,\text{XYBA}-\text{XA ZC}
 -3\,\text{XZ AC}-3\,\text{XB YA}.
$$
Here a space separates traces. Call the second alternating sum $B_{12}$. Only the first is needed for the common higher-colour columns.

At fourteen the following six continuing vectors are common. Take the four products $U_X$ times `XX` or `YZ` and $U_Y$ times `XY` or `ZZ`, the residue $(K_{XY},U_Y)$, and the spin singlet of the stress doublet with `XL+`. At four colours add the three columns
$$
 G=(V_{XY},U_Y)+8\,\operatorname{Tr}(XY)U_Y,\qquad
 (D_{\rm cyc},U_Y),\qquad (W-hW,B_{12}),
$$
with the exchange projection on the first two. Here $D_{\rm cyc}$ is the second cyclic rotation of $D$ from the [input table](../ward/OPERATORS.md#the-product). All these use protected inputs and separated operations. At these level-fourteen charges the incoming tree space at $t=3$ is empty. Their nine independent tree classes therefore persist. This counts the whole space including derivatives.

The three possible additional leading directions at four colours are the exchange-even, negative-transpose projections of the third entry of `five()[0]` in [singlets.py](../singlets.py) and the first entry of `extra((2,1,1))` in [flavours.py](../flavours.py), and the curl of the level-eleven doublet in [columns.py](columns.py). For a plus component the curl is the plus derivative of the lowered component minus the minus derivative of the original component. The lower tests identify these columns modulo the nine fixed ones with a basis of the maximal remaining space. Let $s$ be the actual number of additional independent states at fourteen on a weak branch. Thus $0\le s\le3$. In a limiting frame the additional subspace can be **any** $s$-plane modulo the nine known states.

## Eliminating exact duplicates

At thirteen the available two columns are the two bilinears times the stress doublet. At seven both columns are derivatives of the bilinears. These spanning statements hold at weak nonzero coupling by the upper bounds and independent limiting minors. Consequently

* Every $7+11$ product reduces to $4+14$ by the translation Leibniz rule modulo total derivatives.
* The $5+13$ products are stress times the bilinear times the level-five doublet. They already occur in the $9+9$ channel.
* Of the $4+14$ products, the eight from $U$ times scalar bilinears occur in the $8+10$ scalar channel after symmetrization. The two stress products occur in $9+9$ as well. These identities use the full lower spans. For instance the product of a bilinear with the level-five doublet lies in the whole spin-doublet space at nine and the invariant contraction with the stress tensor retains only its symmetric part.

The $8+10$ channel with both exchange signs positive and $t=1$ contributes zero by the first equation. The remaining upper bounds at large colour and at four colours respectively are
$$
\begin{aligned}
 &(2\cdot6-10)+1+1+9+3=16,\\
 &[2(9+s)-10]+2+3+9+3=25+2s .
\end{aligned}
$$
These are exact algebraic reductions on continuing operators. They preclude a new product appearing by division of a linear combination with cancelling leading terms.

## All cancellations at once

Test the [sixteen common products](BASIS.md#sixteen-additive-products), the seventeenth extending state, nine additional protected products and six maximal additional products. The nine are the symmetric sums of $W-hW$ times $V_{YZ},D$, the alternating scalar $H$ times $B_{12}$, and the two bilinears times the three additional protected level-fourteen columns. The six use the same bilinears times the three still undecided columns. Finally include the three nested residues $a,b,c$.

[joint.py](joint.py) imposes all finite identities, incoming boundaries and translations **before** measuring the joint ranks. The perturbative phase and row label here are only coordinates for the limiting test. No separate conservation of those phases in the exact theory is needed.

| Phase, $p$ | Upper bound on states | Common products | Common primitive | Nine additional | Six possible | Nested |
|---|---:|---:|---:|---:|---:|---:|
| $000,0$ | 9 | 3 | 0 | 4 | 1 | 0 |
| $000,1$ | 5 | 2 | 0 | 0 | 1 | 0 |
| $111,0$ | 16 | 6 | 1 | 4 | 2 | 3 |
| $111,1$ | 4 | 2 | 0 | 0 | 1 | 0 |
| $222,0$ | 7 | 3 | 0 | 1 | 1 | 0 |
| Total | 41 | 16 | 1 | 9 | 6 | 3 |

All 35 columns are independent simultaneously. The program also forms every ordinary product of lower solutions of the necessary equations at the indicated rows and obtains the same 31-dimensional maximal product span. The first two product directions per extra lower vector are independent on **every** limiting $s$-plane. Indeed the map from the tensor product of the bilinear space and the three-dimensional quotient is injective even after removing the other 29 columns. A sequence violating the rank bound would have a subsequence with a limiting $s$-plane and would contradict this minor. Thus the exact product dimension is $25+2s$. The primary dimension is between $29+2s$ and 41. At least $12+2s$ dimensions are outside the seventeen-dimensional comparison image.

For the [three reference columns](../ward/OPERATORS.md#two-nested-integrals), modulo all 31 candidate products and the common primitive, the coordinates in $(a,b,c)$ are
$$
 \begin{pmatrix}
 -1/64&-1/192&0\\
 -33/1280&-49/3840&0\\
 -1/48&0&0
 \end{pmatrix}
 \quad\text{in the order }R,M,T_{\rm s}.
$$
In particular $[a]=-48[T_{\rm s}]$ and $3[a]+[b]=-192[R]$. The three independent quotient directions persist without any discrete gauging. The exceptional product $x$ already belongs to the sixteen plus nine product span but is independent of the higher-colour image. Its [second obstruction](../ward/OPERATORS.md#the-missing-partner-of-the-product) uses the iterated first action.
