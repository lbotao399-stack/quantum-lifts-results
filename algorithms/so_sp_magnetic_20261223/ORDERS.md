# Why a simple zero and a double zero differ

[Full magnetic family](README.md) · [Division criterion](../relative_division_20261223/README.md) · [Independent checks](REVIEW.md)

Use the full regular trace complex $C$, finite identities $I$, and $\mathbf Q=Q_0+\hbar Q_1+\hbar^2 Q_2+\cdots$. The [criterion](../relative_division_20261223/README.md#the-test-on-a-relation) takes $J$ to be the saturation of the sum of middle identities and incoming boundaries in $C$. In the outgoing ideal let $V_k$ be the reductions of $\hbar^{-k}\mathbf Q A$ for all $A\in J$ with $\mathbf Q A$ divisible by $\hbar^k$. A new product direction at order $k$ is detected by the negative of this reduction in $V_k/V_{k-1}$. We compute in the two controls using their *incidence data*, then apply the same test to the new charge. When a superscript on classical cohomology denotes length the differential is $Q_0$.

For a closed marked combination $P$ choose $P_0=A_0+Q_0K$ with $A_0\in I$ closed classically. One may subtract the full boundary $\mathbf QK$ before choosing the test element in $J$. In particular $A_0$ itself suffices for the first congruence. For a second congruence we must also solve the first remainder equation up to the allowed lower image.

## Symplectic control at level 24

Take $Sp(3)$, flavour highest $(6,3,3)$ in $R_i+J_L$, right singlet and $2J_L=2$. The [full charge calculation](../so_sp_product_map_20261221/THREE.md#all-three-neighbouring-spaces) gives 165 stable incoming classes, 150 middle classes and 39 outgoing classes. All incoming classes have closed completions. There is no state torsion to enlarge the test image. At length ten the undotted relations have dimension $30-20=10$. At the next weight $(5,2,2;1,1)$ the length-ten identity cycles modulo boundaries have dimension $495-310-149=36$ and map to universal cohomology with rank $184-149=35$. Thus the connecting image from length nine has dimension one. There is no universal class of odd length. The remaining middle directions of even length have $20+129=149$ independent marked lifts.

The [eight translated scalar relations and the ninth relation](../so_sp_product_map_20261221/THREE.md#nine-directions-and-a-tenth-test) give zero in $V_1/V_0$. Read $u,v,w$ in the three specified commuting trace coordinates there. On the tenth relation
$$
(u,v,w)=(143/60,143/60,17/20),\qquad
6u-3v+w=\frac{429+51}{60}=8 .
$$
Using the [native cochain pairing](../quantum_ring_strict_audit_20261204/CERTIFICATE_AUDIT.md) with reference class $[\omega_{\rm low}]$ gives
$$
[P_1-Q_1 K]=-14(6u-3v+w)[\omega_{\rm low}]
=-112[\omega_{\rm low}],\qquad
Q_0(P_1-Q_1 K)=-Q_1A_0 .
$$
This nonzero connecting vector exhausts the one available direction. Any change of primitive by a closed universal vector gives zero in that quotient. The [129 homogeneous choices](../quantum_completion_freedom_20261204/J24_REVIEW.md) are in the marked image. The actual divided series is closed, so it has no later outgoing differential. The orders are 149 units and one simple zero, with quotient dimension zero after division.

## Orthogonal control at level 33

Use $SO(9)$ and the [secondary test](../so9_sp4_marked_20261221/REMAINDERS.md#the-second-coefficient). The letters $A,B,\ldots$ encode transposed Taylor row lengths $1,2,\ldots$ in diagram names. Subscripts count letters. The initial degree is 16 with one dot, giving $2\cdot16+1=33$. The unique intermediate type is
$$
EEEA_{14}\longrightarrow DDDBA_{13}\longrightarrow CCCBBA_{12}.
$$
At each step remove one box from each of the first three rows and add a horizontal pair below them. Reaching the final diagram requires all six removals above the tail and all four insertions in the tail. The first insertion cannot create a third box in any tail row. The highest projection has nonzero strip factors by the [two insertions calculation](../so9_sp4_marked_20261221/REMAINDERS.md#projection-and-exact-rank-tests).

There are $44-26=18$ source relations. In the intermediate type the finite $H^{13}$ vanishes, so $H^{14}(I)$ of dimension $3519-2729-783=7$ injects into $H^{14}(C)$. The class of $Q_1 A_0$ vanishes there by the first congruence. Since $H^{13}(C)=0$ choose
$$
Q_0A_1=-Q_1A_0,\qquad P_1-Q_1K=A_1+Q_0L,\qquad A_1\in I .
$$
After subtracting $\mathbf Q(K+\hbar L)$ the test element $A_0+\hbar A_1$ belongs to $I\subseteq J$. Its negative order-two vector modulo earlier images is represented by
$$
Q_0(P_2-Q_2K-Q_1L)=-Q_2A_0-Q_1A_1=-Q_1A_1 .
$$
Indeed the [two-interaction kernel](../g2_d2_20261219/KERNEL.md#two-interactions) requires six slots in three letters and this input has only two excess slots, so it supplies at most five. A homogeneous change in $A_1$ is an ideal cycle of length thirteen. It comes by connecting a finite cycle of length twelve. Its first variation is the connecting image, up to sign, of the finite first variation. The latter lies in the stable span by the [full first maps](../so9_sp4_33_20261221/FIRST.md). Thus the entire homogeneous ambiguity has zero connecting class.

At $CCCBBA_{12}$ the [classical and incident counts](../so9_sp4_33_20261221/data/comparison.csv) are
$$
5-2-1=2,\qquad 3-2=1 .
$$
The first number counts survivors and the second counts independent leading marked columns. Both incoming hits are stable. To check the enlargement to $J$, eliminate the two incoming first pivots. Their saturated vectors reduce to those two hits, up to classical boundaries. The [full page calculation](../so9_sp4_33_20261221/FIRST.md) excludes higher incoming maps. Hence reduction of the free quotient removes only stable vectors here. In addition no earlier simple division supplies the outside even-length class. A first coefficient lowers length by one, starting from universal inputs of even length. Subtracting a saturated first hit has the same parity rule since its leading term has even length and the next term loses one letter. These eliminations can be made homogeneous in the length plus the order in $\hbar$. This checks the earlier image in the criterion without inferring that a lift of every stable hit is a marked torsion vector.

The [ideal matrices](../so9_sp4_marked_20261221/ideal/receipt.txt) solve against the entire intermediate split and project against the whole final incoming split. In the $66\times5501$ secondary matrix the entry at zero-based row 10, column 1057 is $61$ modulo 251 and $44$ modulo 239. The ranks of the splits are exact in both fields, so unit pivots lift this lower bound to characteristic zero. The remaining outside dimension is one. This proves one double zero in this channel. Closure follows from the divided product itself. This proves a product zero with vanishing direct $Q_2 A_0$. It gives no positive second differential on states.

## The new full magnetic block

Use the [four middle weights and both adjacent spaces](RANKS.md) at every $r\ge5$. In the orthogonal middle the [ten independent outgoing images](FIRST.md) exhaust all ten directions outside the classical marked image. The five independent incoming images lie inside that image. After elimination, every remaining incoming and middle class is represented by a universal closed lift. Thus there are no further incoming or outgoing differentials. In the free reduction the marked map already spans. Every positive quotient $V_k/V_{k-1}$ vanishes by the criterion. This argument removes five state hits before testing the product and does not require that their full power series be marked.

In the symplectic middle all incoming sources are stable. Every class except one has a leading marked lift. For the remaining test use the [closed identity $R$ and first contact calculation](../sp_product_family_20261221/CONTACTS.md#passing-to-every-rank). Its undotted type is $(2r,3,3)$, at length $2r+4$. Projected rank derivatives lower it to column eight at rank five. In the projected current the two contact corrections pair to
$$
1\,929\,416\,380-1\,929\,416\,380=0
$$
and the current pairs to $18\,247\,680$ at rank four. The iterated contact identity gives the same nonzero pairing at every higher rank. The connecting class of the division is $-[Q_1R]$. Its type $(2r-1,2,2,2)$ contributes once at the chosen magnetic weight. The compact highest line has flavour weight $(2r,3,3)$ in $R_i+J_L$. One lowering from the first to the second flavour reaches $(2r-1,4,3)$ with multiplicity one and nonzero coefficient. Compact equivariance keeps the remainder nonzero there. The other summands cannot cancel it, since compact projection splits all the incident maps and the marked image. This is the sole kernel direction in the [even ideal calculation](RANKS.md#from-finite-identities-to-the-physical-spaces). No state saturation changes it. The divided expression is closed at every order. Thus $\dim V_1/V_0=1$, and the other positive orders have multiplicity zero.

At rank six the [complete decomposition](rank6.csv) gives
$$
\begin{aligned}
SO(13)&\quad 74\,444-442+10-5-10=73\,997,\\
Sp(6)&\quad 74\,444-448+1=73\,997 .
\end{aligned}
$$
Hence the regular products supply $73\,997$ and $73\,996$ units respectively, and both Laurent cokernels have dimension zero. The [previous compact summand](../so_sp_product_map_20261221/README.md) supplies $3\,287$ survivors and the single symplectic division. The remaining $73\,997-3\,287=70\,710$ survivors have only unit orders on both sides. Their new orthogonal incidence ranks are $5$ and $10-2=8$. The [two lower-rank controls](REVIEW.md) complete the rank range.
