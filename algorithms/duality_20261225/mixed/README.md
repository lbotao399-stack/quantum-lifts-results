# The first quadratic products change at ranks four and five

[Test](../MIXED_TEST.md) · [Rank three](../../so7_sp3_mixed_20261223/README.md) · [Level-34 comparison](../../so9_odd_20261222/README.md) · [All scalar degrees](../scalar/README.md) · [Checks](checks.txt)

Use the undeformed ordered $\mathcal N=4$ theory of $SO(2r+1)$ and $Sp(r)=USp(2r)$ over the Laurent field in $\hbar$. At $j=4r+14$ take the first primitive multiplet with conserved highest weights $(2r-1,4,4)$, $2J_L=2$, $J_R=0$. Multiply by the six polarizations of the defining quadratic scalar trace $L$. On either side the answer at $j=4r+18$ is as follows.

| Rank | Dimension of primitive | Independent products as states | Products in the marked span | Independent modulo marked |
|---:|---:|---:|---:|---:|
| 3 | 3 | 18 | 18 | 0 |
| 4 | 10 | 60 | 15 | 45 |
| 5 | 21 | 126 | 0 | 126 |
| 6 | 36 | 216 | 0 | 216 |
| $r\ge5$ | $(r-2)(2r-3)$ | $6(r-2)(2r-3)$ | 0 | $6(r-2)(2r-3)$ |

Marked means a linear combination of products of the protected trace multiplets with all simultaneous translations, including divisions allowed by the Laurent field. Use a flavour-equivariant lift of the primitive, for example the [zero-Cartan lift](../support/README.md). The quotient map is independent of every change of splitting. In particular five and higher give nonzero products of fortuitous states with ordinary protected scalars that are themselves quantum fortuitous. They are not new generators.

## The three tests

After removing the fourth determinant power, write $V$ for the space of three flavour polarizations, $m=2r-5$ and $S^m V$ for the primitive polarization space. Under multiplication by $S^2 V$, the irreducible flavour diagrams have rows $(m+2-i,i)$, $0\le i\le\min(m,2)$. Each occurs once. The [one-plane restriction](../scalar/README.md#a-single-trace-of-arbitrary-degree) gives a nonzero multiple of
$$
 \binom{m-i}{2}/\binom{m}{2}
$$
for $r\ge4$ after extracting degree four in the separated scalar and projecting to the lower primitive. At four the dimensions are $21,24,15$, with factors $1,1/3,0$. At five and above all factors are nonzero. Rank three was determined by the [two rational multiplication tensors](../../so7_sp3_mixed_20261223/TENSOR.md).

For $i=2$ at four, the remaining compact top is $(7,6,4)$, right singlet, excess two. Use the [full level-34 computation](../../so9_odd_20261222/MARKED.md#all-proper-products). In transposed Taylor notation ($A=1,B=2,\ldots$, subscript the letter count) the orthogonal leading product lies in $FECB_{14}$, the symplectic one in $EDBBB_{13}$. The former has $194-3-1=190$ survivors, all leading marked. The latter has two survivors, both marked after one division. The orthogonal $EDBBB_{13}$ copy is also obtained by a division. Lowering the product to any remaining unmarked type is excluded by the [mixed shift test](../../so9_odd_20261222/MARKED.md#all-proper-products), with arbitrary homogeneous corrections. Equivalently this product is killed by all reverse substitutions modulo the marked image. At a first nonzero order in that quotient, only lowest Taylor labels could occur. For this right singlet they are $GFD_{15}, FECB_{14}, EDBBB_{13}$. The first is above the starting length and the others have just been exhausted. This proves the rank 45 **in the quotient**.

## The remaining fifteen products are nonzero

Separate one free plane, set its other jets to zero and now retain degree **two** of the product before passing to the lower quotient. There are two terms. Putting $L$ on the free plane leaves the constant restriction of the original symmetric cube. It cannot contribute to the lower interacting $(2,1)$ component. Putting $L$ in the interacting block multiplies the degree-two coefficient of the primitive by that quadratic trace.

Project the interacting result to the marked $EDCB_{12}$ input at rank three, using the common Taylor coordinates in the [level-30 algebra](../../so7_sp3_mixed_20261223/README.md). This projection includes the divided correction. Only the $DCCB_{10}$ primitive, its marked changes of lift and their shifted partners matter. Indeed a marked input yielding this product must be obtained by removing a horizontal pair from $EDCB$ at fixed excess. The unmarked part at level 26 is precisely the fundamental. In the marked part at length ten and excess two the only input with nonzero kernel onto the Cartan is $FCC$, which is not contained in $EDCB$. This follows from the [full relation table](../../so7_window_20261221/level30/data/orders.csv) and [blocks.py](../scalar/blocks.py). At all the other possible input types a zero-Cartan marked term therefore vanishes. The [zero-Cartan input](../support/README.md) restricts to zero on the complete diagonal by transitivity. Alternatively retain all the $DCCB$ lift changes in the following test.

The [rank-three rational calculation](../../so7_sp3_mixed_20261223/REVIEW.md#testing-the-commuting-symbol) has rank six on all thirteen changes of lift in this channel. Adjoining either mixed column gives rank seven, already in the single $EDCB$ channel. Thus the unit coefficient from [rank descent](../descent/README.md) cannot be cancelled. The recoupling coefficient is nonzero. To see it write $x,y$ for the two flavour arguments and $z$ for the free-plane polarization. In the highest tensor
$$
 x_1(x_1 y_2-x_2 y_1)^2
$$
replace $x$ by $x+u z$. In the coefficient of $u^2 z_1^2$ one obtains
$$
 3x_1 y_2^2-4x_2 y_1 y_2 .
$$
The fully symmetric line at this weight has coefficients $1,2$. The two vectors have determinant $10$, so projection to $(2,1)$ is nonzero. Since the original channel is irreducible, the corresponding fifteen components are independent in the actual algebra.

## Independent first-order checks

We give separate checks of the crucial ranks in the earlier level-34 argument. The [character calculation](sizes.py) uses the endpoint rule allowing up to ten transverse letters. The [matrix construction](first.py) instead uses two-endpoint matching frames at actual defining dimensions nine and eight. In the ideal $I$ of trace identities compute the split $Q_0$ and the first quantum coefficient $Q_1$ on closed columns. In each field the following data are reproduced.

| Group | $I^{14},I^{15},I^{16}$ at $FECB$ | Out of 15 | Into 15 | $I^{13},I^{14},I^{15}$ at $EDBBB$ | Out of 14 | Independent commuting tests | Into 14 | With first images |
|---|---|---:|---:|---|---:|---:|---:|---:|
| $SO(9)$ | 79,317, 41,858, 8,819 | 8,812 | 33,045 | 10,228, 5,743, 1,230 | 1,230 | 13 | 4,499 | 4,500 |
| $Sp(4)$ | 92,552, 47,256, 9,703 | 9,696 | 37,560 | 14,647, 7,884, 1,620 | 1,620 | 14 | 6,248 | 6,250 |

For the first source discard pivot coordinates of the following split, which is injective on those coordinates. The resulting projection on its kernel is injective. Form 64 more linear combinations of columns than the number of retained rows. [narrow.hpp](narrow.hpp) retains the first columns and adds each remaining column with five deterministic coefficients. No probability assumption is used. The measured ranks attain the independent rational ranks from the [orthogonal](../../so9_odd_20261222/RANKS.md) and [symplectic](../../so9_odd_20261222/symplectic/README.md#two-simple-zeros) calculations. [first.cpp](first.cpp) expands 32 kernel columns back to the full original coordinates, checks the uncompressed split on each and applies the first action. These kernel samples lift over the localized rationals by the attained unit minors. On the target compute the full incoming matrix as well as the outgoing split and [commuting symbols](planes.hpp). The independent rows bound the augmented rank by $5743-1230-13=4500$ and $7884-1620-14=6250$. Both are attained.

For a closed identity $A$ write its universal class as a marked expression with leading representative $P_0=A+Q_0K$. The universal cohomology is generated by the even hooks. After specialization the first coefficient of $P-\mathbf QK$ has connecting image $-[Q_1A]$. At odd length thirteen the universal group vanishes. The computation therefore covers the whole odd group. The [incoming-state check](../../so9_odd_20261222/README.md) excludes both possible incoming orders and the third row excludes outgoing orders. Thus the tested directions are genuinely divided products.

For the remaining orthogonal first state map use [product.cpp](product.cpp). Restrict to 17 commuting profiles at $EDBBB_{14}$, recovering the 13-dimensional span of identity symbols. In the wider endpoint frame at $EBBBB_{12},DCBBB_{12}$ the symbols of closed columns each span the four-dimensional universal group. The finite three-dimensional images are entirely [first images](../../so9_sp4_33_20261221/data/comparison.csv). Appending the quadratic through each parent separately raises the target symbol rank from 13 to 14. By derivation this forces a first image of rank one at $EDBBB_{14}$, exhausting the single possible outside source at $FECB_{14}$. The wider frame is used only to find universal columns.

Finally [component.cpp](component.cpp) multiplies the symplectic rank-four primitive connecting line at $EBBBB$ by the quadratic and measures the two coordinates at $EDBBB$. The column is nonzero modulo the entire incoming split at both primes. It then extracts three horizontal-pair components at rank three. The stacked projection of the two-dimensional space has rank one **in each residue field**. It does not establish an upper bound in characteristic zero. In particular equal product ranks and these projections do not yet compare both coefficients in the two-dimensional zero-Cartan part of the common marked input at $FECB$. The [rational symplectic calculation](symplectic/README.md) determines that column independently. The orthogonal line remains to be proved over the rationals.

From the parent directory run `python3 -Bu verify_products.py --full` with the [window dependencies](../window/CHECKS.md). The replay compares the [coordinate and matrix digests](checks.txt) and runs the adjacent-rank and scalar checks as well.
