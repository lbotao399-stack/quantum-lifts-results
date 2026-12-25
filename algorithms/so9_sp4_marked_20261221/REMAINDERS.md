# Division of finite trace relations

[Product ranks](README.md) · [Colour and signs](COLOUR.md) · [Quartic current](CURRENT.md) · [Matrix outputs](ideal/receipt.txt)

Work over the relative complex in the [page and marked product calculation](../so9_sp4_33_20261221/PRODUCTS.md#mixed-relations). Use the [same closed products](../sp4_product_20261221/PRODUCT.md#a-functional-on-the-eleven-relations). At a fixed power of the loop variable $\hbar$ there are finitely many contractions. Their identities hold for unbounded defining dimension, where finite trace identities at these lengths are absent. Continue the closed-loop polynomial coefficients to nine for $SO(9)$ and eight for $Sp(4)$. This gives the universal trace complex $C$, its ideal of finite identities $I$, and the specialization $C/I$. The operations descend to $C/I$ term by term. Use $Q_r$ for the coefficient of $\hbar^r$ in $\mathbf Q$. Cohomology superscripts in this calculation count letters for $Q_0$.

## The first coefficient

For a closed marked product $P$ whose constant term vanishes in finite classical cohomology, write
$$
P_0=A_0+Q_0K,\qquad A_0\in I,\qquad Q_0A_0=0.
$$
The relation is the image of $[A_0]$ under $H^Y(I)\to H^Y(C)$ at length $Y$. For the length-fourteen sources this is injective, since finite $H^{13}$ at the **source** type is zero. The [orthogonal](../so9_window_20261221/data/so9.json.gz) and [symplectic](../sp4_33_20261221/data/sp4.json.gz) dimensions of $H^{14}(I)$ are

| Transposed Taylor rows, $A=1,B=2,\ldots$ | $EEEA$ | $FEE$ | $GFC$ | $GECA$ | $FFCA$ |
|---|---:|---:|---:|---:|---:|
| $SO(9)$ | 18 | 30 | 90 | 191 | 84 |
| $Sp(4)$ | 17 | 30 | 91 | 192 | 85 |

In these rows every leading relation is already classical by the [first image table](../so9_sp4_33_20261221/data/comparison.csv). Closure gives
$$
Q_0(P_1-Q_1K)=-Q_1 A_0.
$$
Thus the connecting homomorphism sends the first divided coefficient of $P-\mathbf QK$ to $-[Q_1 A_0]$. It kills precisely the image of universal cohomology. That image is zero at length thirteen because all universal generators have even length. In the four symplectic tests the finite length-thirteen targets are one-dimensional and survive. The nonzero contractions below prove rank one in each.

## The second coefficient

The intermediate orthogonal types $DDDBA,EDDB$ have finite $H^{13}=0$, and
$$
\dim H^{14}(I)=3519-2729-783=7,\qquad
4017-3108-893=16,
$$
respectively. The maps to universal cohomology are injective. Solve in $I$ and then in $C$,
$$
Q_0 A_1=-Q_1 A_0,\qquad
P_1-Q_1K=A_1+Q_0 L .
$$
The first equation follows from injectivity and the first coefficient identity. The second uses $H^{13}(C)=0$. In the finite quotient subtract $\mathbf Q(K+\hbar L)$ before dividing by $\hbar^2$. Nilpotence gives
$$
Q_0(P_2-Q_2K-Q_1 L)=-Q_2 A_0-Q_1 A_1.
$$
On either input, Taylor degree minus length is two. The three letters of the [two-interaction kernel](../g2_d2_20261219/KERNEL.md#two-interactions) carry at most $3+2=5$ slots. Two flavour determinants require six. Thus $Q_2 A_0=0$. The connecting class is $-[Q_1A_1]\in H^{13}(I)$ at the final type.

Every homogeneous change of $A_1$ is closed in $I$. Its class comes from a finite length-twelve cycle since $H^{13}(C)=0$. Applying $Q_1$ and connecting in the opposite order changes the sign by $Q_0Q_1=-Q_1Q_0$. All corresponding finite first images lie in the [stable span](../so9_sp4_33_20261221/FIRST.md#upper-bounds), so their connecting classes vanish. At the final type this also removes the ambiguity from incoming first images. Closure of the actual divided series guarantees zero outgoing obstruction. The [page calculation](../so9_sp4_33_20261221/FIRST.md) excludes later hits. This argument computes a zero of a product in the torsion-free target. It supplies no positive $d_2$ on the finite BPS states.

## Projection and exact rank tests

In each first step remove a vertical triple and insert a horizontal pair in the transposed Taylor diagram. At second order the first three rows lose six boxes in total and the tail gains four. Equality forces each removal to take one from each of the three rows, and every insertion to stay below them. The tails are uniquely
$$
(A)\longrightarrow(B,A)\longrightarrow(B,B,A),\qquad
\varnothing\longrightarrow(B)\longrightarrow(B,B).
$$
The first transition cannot produce a third box in a row of the final tail. Hence the only intermediate diagrams are the two just tested. On the highest line take the flavour determinant on the first three rows and the alternating dotted pair on the two added boxes. Removing two full flavour columns acts nontrivially on the three-flavour highest tensor. The dotted tail carries the transpose of the indicated two-column partition for the two dot labels. Tensoring with their determinant adds one box to each of its two rows, with multiplicity one and nonzero coefficient. In reordering the earlier inserted pair past the later triple each crossing must exchange the two boxes. All content differences have absolute value greater than one. The [strip argument](../g2_d2_20261219/KERNEL.md#relative-coefficient-in-the-multiplicity-spaces) therefore gives nonzero highest-line factors. The calculation can omit these common factors when testing a rank.

[tests.cpp](ideal/tests.cpp) uses $X$ for a basis of the full source split kernel and $Z$ for a basis of the left kernel of the final incoming split. Write $U,V$ for the successive first matrices and $Q$ for the intermediate split. The first test is $ZUX$. For the second test solve
$$
M Q=ZV,\qquad UX\in\operatorname{im} Q,\qquad
-[ZV A_1]=M U X
$$
columnwise on $X$. The program checks $ZV\ker Q=0$ and annihilation of $UX$ by the complete left kernel of $Q$. The bracket on the left denotes the projected coefficient. These checks retain every homogeneous solution. All coordinates below are zero-based in the reproducible factorization.

| Group | Input | Intermediate | Output | Matrix | Row, column | Modulo 251 | Modulo 239 |
|---|---|---|---|---:|---:|---:|---:|
| $SO(9)$ | $EEEA_{14}$ | $DDDBA_{13}$ | $CCCBBA_{12}$ | $66\times5501$ | 10, 1057 | 61 | 44 |
| $SO(9)$ | $FEE_{14}$ | $EDDB_{13}$ | $DCCBB_{12}$ | $131\times3050$ | 24, 711 | 29 | 36 |
| $Sp(4)$ | $FEE_{14}$ | | $EDDB_{13}$ | $1071\times3465$ | 600, 364 | $-13$ | 55 |
| $Sp(4)$ | $GFC_{14}$ | | $FEBB_{13}$ | $1397\times7325$ | 608, 1071 | $-32$ | $-36$ |
| $Sp(4)$ | $FFCA_{14}$ | | $EEBBA_{13}$ | $3\times3$ test | 0, 0 | 88 | 4 |
| $Sp(4)$ | $GECA_{14}$ | | $FDBBA_{13}$ | $3\times3$ test | 0, 0 | $-71$ | 66 |

For the last two rows [probe.cpp](ideal/probe.cpp) uses three deterministic kernel vectors and three annihilators. It multiplies them back into the rebuilt forward classical matrices and checks closure of all three outputs. For $DCCBB_{12}\to CBBBBB_{11}$ the full $6\times813$ symplectic test vanishes in both fields. The rational zero follows from [seven lifted relations](CURRENT.md).

The classical ranks in the [orthogonal](../so9_window_20261221/README.md) and [symplectic](../sp4_33_20261221/README.md) censuses are attained again for each split used in a solve. Over the rationals localized at either prime, a minor of that rank is a unit. Pivot elimination gives free kernel and cokernel and commutes with reduction. Thus the nonzero entries are rational lower bounds even for a preimage calculation. The upper bounds are one by the target dimensions except for orthogonal $FEE$, where [29 independent relations](CURRENT.md) survive out of 30. No vanishing modulo a prime supplies a rational upper bound.
