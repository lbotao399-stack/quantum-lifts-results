# The primitive survives removal of one eigenvalue plane

[Question](../DESCENT_TEST.md) · [Charge window](../window/README.md) · [Cartan value](../support/README.md) · [Corrected restriction](../../centralizer_20261222/RANK.md) · [Checks](checks.txt)

Use the ordered relative theory of $B=SO(2r+1)$ and $C=Sp(r)=USp(2r)$, with the defining traces and the inherited colour form. Remove state torsion over $\mathbb Q[[\hbar]]$, with $\hbar$ the loop parameter. The marked subalgebra consists of the completed protected trace multiplets and their products. Take the quotient by its **saturation**, the intersection of its Laurent span with the regular cohomology. The quotient is free at each charge. A projection to this quotient removes even a marked product first visible after division.

Take the one lowest complementary copy at $j=4r+14$, conserved highest weights $(2r-1,4,4)$, $2J_L=2$, $J_R=0$. Separate one plane on which the first scalar has eigenvalues $t,-t$. Set the remaining free fluctuations to zero. Extract $[t^2]$ and project onto the corresponding lowest copy at $r-1$. **The induced map on the two highest lines is a unit at every $r\ge4$, on each side.** In particular the different classical origins at four and three do not break this family. The statement preserves the original parameter. It assigns no relative normalization to the orthogonal and symplectic operators.

By the [chain map and product law](../../centralizer_20261222/RANK.md#products-and-divisibility) this coefficient descends to the quotient. Changes of representatives, marked lifts and boundaries do not affect it. Its reduction is ordinary deletion of the whole quadratic trace of the first scalar, with the eigenvalue factor two. All positive corrections to the **restriction** have a positive power of $\hbar$. We compute the reduction on representatives of the final state graph. This distinction matters in the orthogonal theory.

## Which classical matrix to use

Let $I$ be the ideal of finite trace identities in the universal trace complex. The classical split $Q_0$ raises the letter number by one. For row labels $A=1,B=2,\ldots$ use the transposed Taylor types and initial letter numbers
$$
\begin{array}{c|cc}
 & T & Y\\ \hline
B &(2r-2,3,3,2)&2r+4\\
C &(2r-3,2,2,2,2)&2r+3 .
\end{array}
$$
The connecting map sends a finite cycle with universal lift $K$ to $[Q_0 K]$ in $H^{Y+1}(I)_T$. On $B$ this space gives all classes outside the stable span since the universal odd cohomology vanishes. On $C$ take its kernel into universal cohomology, since the **source** now has odd length. The [commuting trace coefficients](../../transfer_20261212/SP.md#2-stable-calculation-by-cyclic-configurations) are functionals on this last map. Here the identity has only one exterior pair.

The [rank derivative](../../sp_product_family_20261221/DELETION.md) on universal cochains preserves the ideals across the two ranks and commutes with $Q_0$. It therefore computes the leading map on these connecting images. At the highest projection only the horizontal pair at the end of the first row occurs. At the lower rank the [window calculation](../window/PROOF.md#forcing-equality) and [small ranks](../window/PRODUCTS.md#what-the-quotient-counts) exclude every divided product at the specified Taylor type and length. Thus a nonzero reduction on the surviving line proves the claimed unit.

The table gives the dimensions of $I$ at $Y,Y+1,Y+2$, the ranks into and out of its middle term, and the dimension of the middle cohomology. The last column is the rank of deletion on that **whole cohomology** to the previous rank.

| Group | Rank | Cochains | Splits | Middle | Deleted |
|---|---:|---|---|---:|---:|
| $B$ | 3 | 582, 393, 86 | 306, 86 | 1 | |
| $B$ | 4 | 1,267, 952, 247 | 701, 247 | 4 | 1 |
| $B$ | 5 | 1,465, 1,134, 308 | 822, 307 | 5 | 4 |
| $B$ | 6 | 1,480, 1,149, 313 | 832, 312 | 5 | 5 |
| $C$ | 3 | 41, 31, 4 | 25, 4 | 2 | |
| $C$ | 4 | 87, 76, 16 | 55, 16 | 5 | 2 |
| $C$ | 5 | 93, 83, 18 | 59, 18 | 6 | 5 |

For $C$ the commuting tests in [transport.py](transport.py) have ranks $1,4,5$ on the middle cohomologies. These reach the known stable losses. In each of the two steps the kernel is a line and adjoining the deleted line to the lower incoming split raises its rank by one. This proves the two exceptional symplectic steps.

For $B$ at six deletion on cohomology is injective despite the unequal cochain counts. For all subsequent steps in $B$, and from six in $C$, the three cochain counts agree at successive ranks by the [character comparison](../window/PROOF.md#rank-induction). Deletion is surjective on each cochain space, hence an isomorphism on these three terms. In particular a nonzero outside class cannot become stable there. The leading restriction of a surviving class is a first cycle, since the corrected map is a chain map. Every first incoming image at the lower orthogonal type is stable. All later state maps and relevant product gains were excluded in the window. This proves every step except the two where the orthogonal kernel of deletion is nonempty.

## Testing the first kernel at four and five

Write $W$ for columns in $I^{Y+1}_T$ representing a basis of the middle cohomology. In universal cochains solve $Q_0K=W$. The first ordered correction $Q_1$ includes the closed colour loop at the **actual** defining dimension. At the target $Z=(2r-3,2,2,2,2)$ solve
$$
Q_0 V=Q_1 W,\qquad V\in I^Y_Z .
$$
This is possible because the split onto the last term has rank seven on seven rows. Then
$$
 Q_0(Q_1 K+V)=-Q_1 W+Q_0 V=0 .
$$
The stable symbol of $Q_1K+V$ modulo symbols of closed $I^Y_Z$ tests the finite $d_1[K]$. Changing $V$ adds a relation. Changing $K$ by a universal cycle changes the first image by a universal boundary, since the universal marked generators have closed lifts.

[The simultaneous calculation](induced.cpp) keeps this map and the deletion of $W$ in the same coordinates. Each row records the two field results, which agree.

| Rank | Columns | Rows tested | Rank of relations | First rank | Kernel | Lower incoming rank | With deleted kernel |
|---|---:|---:|---:|---:|---:|---:|---:|
| 4 | 4 | 4 | 1 | 3 | 1 | 306 | 307 |
| 5 | 5 | 6 | 1 | 4 | 1 | 701 | 702 |

Both first ranks reach the independently proved upper bounds, by the [four-colour-rank calculation](../../so9_sp4_window_20261221/FIRST.md#upper-bounds) and the [window bound](../window/PROOF.md#forcing-equality). Thus the deleted columns used in the last test are the reductions of the actual surviving lines. Surjectivity on the entire middle group would not by itself establish this.

## Why the modular tests lift

Use the [two-endpoint frames](../../so9_sp4_marked_20261221/COLOUR.md). At 251 and 239 every averaging order and content denominator used here is invertible. The full split ranks in the first table over the rationals come from the earlier [rank three](../../so7_sp3_window_20261221/README.md), [rank four](../../so9_sp4_window_20261221/README.md) and [larger-rank](../window/PROOF.md) calculations. The matrices attain those ranks over each residue field. Kernels, quotients and their chosen bases therefore lift over the local ring by solving with unit minors. The same argument applies to the commuting tests and the measured first maps once the lower bounds reach the given upper bounds.

For the larger solve $Q_0K=W$, [arrow.py](arrow.py) finds a solution using only the subspace of identities one rank lower, with matrix sizes $9\,884\times19\,788$ and $18\,035\times33\,131$. No claim on rank stability of those auxiliary matrices is necessary. The **universal** complex has free homology over either local ring. Indeed the [cyclic partition proof](../../transfer_20261212/SP.md#2-stable-calculation-by-cyclic-configurations) computes integral torus homology before the sign, reversal, graded permutation and tableau projections. Those are split projections here because the entire slot degree is at most sixteen and two is invertible. Odd length is acyclic over the local ring and every even cycle modulo the prime lifts. For a lift of $W$ first solve there. The difference of the two modular solutions is a universal cycle and can be lifted and added back. This realizes the tested residues even if the rational solution uses more endpoint shapes. The first action on the numerical solution can shorten the first endpoint row by at most two, so all endpoints through two ranks lower are retained. The code checks the complete anticommutator on these columns and closure after adding $V$.

In [removal.cpp](removal.cpp) branch twice in the symmetric singleton prefix. Include the two dimension ratios of the branching maps and the number of unordered choices of the two letters. Move them past the possible exterior pair and take the unique deleted horizontal strip. In the colour paths keep the two matching edges closing these letters into their own trace. The code checks the following split and preservation of incoming columns. The test drops the same nonzero plane factor on both sides. We use no uncorrected interchange of this derivative with $Q_1$.

Run `python3 -Bu verify.py` here with the [window requirements](../window/CHECKS.md). It compares all split and cohomology ranks and all byte digests in [checks.txt](checks.txt). The larger first test uses one worker. The multiplicative implications are in the [scalar calculation](../scalar/README.md).
