# One quantum fortuitous multiplet at the end of a growing charge range

[Overview](../README.md) · [Prediction](../NEXT_TEST.md) · [Spin test](../WINDOW_TEST.md) · [Lower levels](../RANGE_TEST.md) · [Proof](PROOF.md) · [Products](PRODUCTS.md) · [Physical assumptions](WEAK.md) · [Replay](CHECKS.md)

Consider undeformed four-dimensional $\mathcal N=4$ Yang–Mills with $SO(2r+1)$ and $Sp(r)=USp(2r)$, $r\ge3$. Use radial energy $E$, spin weights $J_L,J_R$ and the three internal charges $R_i$. Let $(a,b,c)$ be the decreasing compact highest triple of $R_i+J_L$. Include every right spin, left weight, derivative partition, letter count and both level parities in
$$
 j=2(E+J_L)=2(a+b+c)\le4r+14,\qquad b+c\le8.
$$

In the [ordered relative theory](../../n4_d2_20261219/WARD.md) the two final spectra agree at every such compact label. The two maps from polynomials in the protected trace multiplets also have the same kernel after division by the loop parameter $\hbar$. The [rank image theorem](../../quantum_fortuity_20261224/RANK.md) identifies their image with extension to arbitrarily large colour at fixed charges. Outside this image there is **one** compact copy. It is primitive even allowing all products of lower BPS states and translations. Its charges and dimension are
$$
 j=4r+14,\quad (a,b,c)=(2r-1,4,4),\quad 2J_L=2,\quad J_R=0,\qquad
 \dim=\frac{(2r-4)(2r-3)}{2}.
$$
Equivalently $E=2r+6$ and $(R_1,R_2,R_3)=(2r-2,3,3)$ at the highest weight. This is a first occurrence **in the indicated range**. Beyond the transverse bound other representations can contribute. The [Cartan test](../support/README.md) shows that one can choose the class with zero restriction to the abelian theory, at all regular orders.

## Which quantum effects matter

The first state differential is nonzero on the orthogonal side. It removes both members of each pair. On the symplectic side the classical spectrum already has the final dimensions. There some protected product combinations vanish classically and first give a new independent vector after one division by $\hbar$. The new product directions are already present as states. No higher state or product rank change occurs here.

The table adds the dimensions of the selected compact representations, including all their weights, the vacuum and descendants. Each row is cumulative through its own endpoint. A pair counts once in the third column. The last column is the remaining quotient dimension.

| Rank | Orthogonal classical | First pairs | Symplectic classical and both final | Symplectic product gains | Outside products |
|---:|---:|---:|---:|---:|---:|
| 3 | 2,641,312 | 1,040 | 2,639,232 | 250 | 3 |
| 4 | 24,207,678 | 10,031 | 24,187,616 | 525 | 10 |
| 5 | 163,699,951 | 30,069 | 163,639,813 | 900 | 21 |
| 6 | 828,692,024 | 55,649 | 828,580,726 | 1,375 | 36 |
| 7 | 3,353,219,822 | 86,693 | 3,353,046,436 | 1,950 | 55 |
| 8 | 11,467,003,643 | 124,380 | 11,466,754,883 | 2,625 | 78 |
| 9 | 34,469,832,171 | 168,815 | 34,469,494,541 | 3,400 | 105 |

For $r\ge7$ the total number of pairs is $3374r^2-12923r+11828$. For $r\ge3$ the product gains at the three levels $4r+12,4r+13,4r+14$ are respectively $1,6,18$ times $(r-1)(2r-1)$. At rank five, for example,
$$
163\,699\,951-2(30\,069)=163\,639\,813,\qquad
163\,639\,813-900-21=163\,638\,892.
$$
The latter is the symplectic leading product rank. The Laurent product rank is $163\,639\,792$ on both sides.

## Which state is left over

At the specified compact bottom the orthogonal and symplectic transposed Taylor diagrams, with letter counts as subscripts, are respectively
$$
 (2r-2,3,3,2)_{2r+4},\qquad (2r-3,2,2,2,2)_{2r+3}.
$$
At $r\ge5$ there are five orthogonal classical classes outside the leading protected span in the first diagram. Four are proper products and pair under the first map. The fifth is already classically primitive. At four there are four outside classes and three pair. At three a classical product survives while a factor pairs away. The [product proof](PRODUCTS.md#which-orthogonal-classes-were-already-composite) distinguishes these cases. On the symplectic side one must exclude the possibility of gaining the last class by a divided product. All relations at the sole possible input remain relations.

At the **magnetic** weight $(R_1+J_L,R_2+J_L,R_3+J_L;J_R)=(2r-1,4,4;0)$, include every contributing compact representation. The entries below are the first orthogonal ranks out of $e=2J_L$, mapping to $e-1$.

| Rank | $e=4$ | $e=3$ | $e=2$ | $e=1$ |
|---:|---:|---:|---:|---:|
| 3 | 7 | 20 | 10 | 0 |
| 4 | 7 | 35 | 74 | 20 |
| 5 | 7 | 38 | 107 | 38 |
| 6 | 7 | 38 | 111 | 43 |
| $r\ge7$ | 7 | 38 | 111 | 44 |

The [initial extrapolation](../WINDOW_TEST.md) of the rank-five row failed at six. The table uses the full ideal calculation and [rank induction](PROOF.md#rank-induction). At every rank the symplectic increases here are nine at $e=2$ and three at $e=3$. For example at rank five and $e=2$ the initial orthogonal dimension is $118\,789$. The $38$ incoming and $107$ outgoing directions leave $118\,644$. Of these $118\,643$ are generated at either end over the Laurent field.

## Charge positions versus components

A magnetic position specifies the ordered three conserved weights, signed $J_R$ and $2J_L$. For the following count retain a position only when the sum of its two smaller conserved weights is at most eight. Every compact representation contributing to such a position has been included. Conversely the table of whole compact dimensions above also counts weights outside this magnetic cut. [positions.py](positions.py) expands the compact tables with these two conventions separately.

| Rank | Classical state discrepancies | Leading product discrepancies after state pairing | Positions carrying the final quotient |
|---:|---:|---:|---:|
| 3 | 543 | 118 | 3 |
| 4 | 1,501 | 162 | 3 |
| 5 | 1,779 | 162 | 3 |
| 6 | 1,803 | 162 | 3 |
| $r\ge7$ | 1,803 | 162 | 3 |

All discrepancies in the first two columns disappear after the respective corrections. The two sets can overlap. At ranks from seven onward the state discrepancies sum to $16\,704$ components on these positions and the product discrepancies to 327. The three positions in the last column are the three permutations of the extremal weight, present at **both** ends.

For the rank dependence, write $j=4r+l$. Only $4\le l\le14$ can have finite corrections. Use the [interlacing rule](PROOF.md#all-allowed-diagrams) on doubled decreasing magnetic weights $(x,y,z)$. At $r\ge9$ one has $x\ge4r+4-16>16$ and the compact first entry obeys the same bound. Adding one rank increases only these first entries by four. Both ends of the interlacing interval increase by four, leaving its cardinality and parity unchanged. For each moving Taylor type one adds two first-flavour boxes to the long first row, outside the transverse columns. The strip multiplicities stay constant, as do the identity corrections by the rank proof. Thus the entire correction table at fixed $l$, two smaller weights, right spin and excess stabilizes. Summing the compact dimensions gives the [quadratic polynomials](checks.txt) by exact polynomial arithmetic. The tests at seven and eight compare the first ranks and gains entry by entry against nine. The earlier small ranks use [the full rank-three](../../so7_sp3_window_20261221/README.md) and [rank-four](../../so9_sp4_window_20261221/README.md) tables.

## Physical reach

At each fixed rank the [weak-limit argument](WEAK.md) gives the same state and product dimensions at sufficiently small nonzero coupling on either ray, under the stated spectral, current and Ward assumptions. In that argument even a residual correction smaller than every perturbative power cannot change these dimensions. It does not compute sector-by-sector instanton amplitudes or identify the primitive operators at inverse couplings. For the unrestricted small-rank analogues see [all charges through 30 at rank three](../RANK3.md) and [all charges through 33 at rank four](../../quantum_fortuity_20261224/CUSP.md).
