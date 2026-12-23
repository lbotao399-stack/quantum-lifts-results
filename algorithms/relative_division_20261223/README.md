# First and second divisions from finite trace identities

[Question](TEST.md) · [Independent derivation and checks](REVIEW.md) · [Calculator](division.py) · [Run record](receipt.txt)

**The positive orders of the protected product map are the positive orders of a differential on trace identities, with an incoming-boundary correction.** Only the domain of the latter differential needs enlargement. If the entire state torsion in the chosen space is already supplied by marked expressions, the ordinary differential on the identities suffices. In particular one can count simple and double zeros without evaluating the matrix of completed products.

The [classical connecting quotient](../transfer_20261212/SP.md#1-exact-test-on-the-identity-complex) uses ordinary identity boundaries. The [rank-four calculations](../so9_sp4_marked_20261221/REMAINDERS.md) analyze specific successive remainders. The new step here is to change the denominator before measuring any orders. This gives a single criterion even when part of an identity remainder is removed by a later incoming state map.

## Hypotheses

Use the [ordered relative theory](../n4_d2_20261219/WARD.md) and the [specified protected generators and product](../quantum_ring_strict_audit_20261204/QUANTUM_FORTUITY_PROPOSAL.md). Work on a complete charge block, retaining the adjacent spaces. Use the native power series ring in the loop parameter $\hbar$. The universal trace complex $C$ at the specified loop value has differential $\mathbf Q=Q_0+\hbar Q_1+\hbar^2 Q_2+\cdots$. The degree superscript $i$ below denotes the middle cochain space, so $i+1$ denotes the outgoing space. It need not be a fixed letter count. Let $I$ be the ideal of finite trace identities in $C$. Assume the following.

1. The three spaces of $C$ and of $C/I$ are finite free. Evaluation is onto and commutes with the differential. Thus $I$ is saturated in cochains. For the signed groups this uses [all matching identities and polynomial specialization](../so9_sp4_marked_20261221/REMAINDERS.md), including closed colour loops.
2. The marked polynomials span universal cohomology and lift a basis of its classical reduction in the relevant degrees. This holds for the [stable hooks and their products](../transfer_20261212/SP.md#2-stable-calculation-by-cyclic-configurations) with the [closed universal lifts](../so9_sp4_marked_20261221/CURRENT.md#acting-on-a-lift). On the finite side use the images of these same products.

For the second hypothesis, remove a linear combination of lifted basis vectors and a boundary from a cycle, then divide by $\hbar$ and repeat. Completeness gives spanning. If $\mathbf Q v$ is divisible by $\hbar$, remove a closed lift and a boundary from $v$ so that it too is divisible. Hence universal boundaries are saturated. This also proves independence by reduction. Redundant universal recipes may be retained as exact kernel columns.

## Which differential counts divisions?

Saturation of a submodule means adjoining all regular vectors whose multiple by some power of $\hbar$ lies in the submodule. Write $J$ in the middle space for
$$
J=\operatorname{sat}_{C^i}\big(I^i+\mathbf Q C^{i-1}\big).
$$
Thus $J/I^i$ consists of the saturated incoming boundaries in the finite complex. Its members are cycles there. Use the map
$$
\mathbf Q:J\longrightarrow I^{i+1}.
$$
The source can be obtained by adding lifts of an entire saturated incoming basis to the identities. Any lifts give the same module. A simultaneous regular basis change on the complexes transports both lattices.

Write $H_{\rm fr}$ for cohomology with the submodule killed by powers of $\hbar$ removed. Then
$$
\boxed{
\frac{H_{\rm fr}^{i}(C/I)}{\operatorname{im} H^i(C)}
\ \simeq\
\frac{I^{i+1}\cap\mathbf Q C^i}{\mathbf Q J}.
}
$$
Indeed a finite cycle lifts to $v\in C^i$ with $\mathbf Qv\in I^{i+1}$. Send it to $\mathbf Qv$ modulo $\mathbf QJ$. This hits every numerator vector. The image vanishes precisely when $v$ differs from a universal cycle by an element of $J$. This removes exactly the marked image and finite state torsion. Both factors of the intersection are saturated, so replacing the numerator on the right by $I^{i+1}$ adds only a free summand. The nonunit, nonzero elementary divisors, namely the positive powers of $\hbar$ in a diagonal form, are therefore exactly those of the marked map into $H_{\rm fr}$. Its free cokernel rank is
$$
\operatorname{rank}(I^{i+1}\cap\mathbf Q C^i)-\operatorname{rank}(\mathbf Q I^i).
$$
Here ranks are over Laurent series, where $\mathbf Q J$ and $\mathbf Q I^i$ coincide.

One can omit the enlargement exactly when $\mathbf QJ=\mathbf QI^i$. Equivalently, every finite torsion class in degree $i$ is the image of a universal cycle. For if $u\in J$, its finite class is torsion, and $\mathbf Qu=\mathbf QA$ with $A\in I^i$ precisely when $u-A$ is a universal cycle. This includes a hit on a marked class. Counting the differential on the ideal without this check can overcount divisions.

## The test on a relation

For $k=0,1,2$, let $V_k$ consist of the reductions modulo $\hbar$ in $I^{i+1}$ of
$$
\hbar^{-k}\mathbf Q A,\qquad A\in J,\qquad \mathbf Q A\in\hbar^k I^{i+1}.
$$
Multiplying $A$ by $\hbar$ gives $V_0\subseteq V_1\subseteq V_2$. For a closed marked input $P$ with its prescribed coefficients, division through order $k$ is possible in $H_{\rm fr}$ exactly when
$$
P\equiv A\pmod{\hbar^k C^i}\quad\text{for some }A\in J .
$$
Indeed the difference divided by $\hbar^k$ is then a finite cycle since $I$ is saturated. Conversely, lift a regular representative of a divided class and subtract its multiple from $P$. The remainder lies in $J$.

At $k=1,2$ the independent part of the resulting direction is measured by
$$
-\hbar^{-k}\mathbf Q A\bmod\hbar\qquad\text{in } V_k/V_{k-1}.
$$
To prove necessity and sufficiency, first observe that every vector of $V_k$ arises this way. Universal boundaries are saturated, so solve $\mathbf Q v=\hbar^{-k}\mathbf Q A$ and take the closed lift $A-\hbar^k v$. It is marked up to a universal boundary. If the test is zero in the quotient, choose $A'\in J$ with $\mathbf Q A'$ divisible by $\hbar^{k-1}$ giving the same unsigned reduction at order $k-1$. Subtract $\hbar A'$ from $A$. The new differential is divisible by $\hbar^{k+1}$ and the same construction gives a relation with the same leading input that divides one further time. Conversely, subtracting such a deeper relation gives an element of $\hbar J$ after removal of a universal boundary, hence a vector of $V_{k-1}$. In particular changes of boundary preimage, homogeneous correction or lift with the same leading class can only change the test by the earlier image. For a **fixed** expression the congruence is tested with its actual coefficients. Passing one order deeper after a change of inputs need not make that fixed expression vanish.

More explicitly, send the reduction of a divided finite class to the displayed vector modulo $V_{k-1}$. If its reduction is a combination of earlier divided classes, their connecting vectors subtract that combination, up to an element of $\mathbf QJ$ and $\hbar$ times a connecting vector. Hence it maps to zero. In the opposite direction, if the vector equals an earlier one, subtract the corresponding earlier divided class. Its connecting representative now vanishes modulo $\hbar$ in the saturated intersection $I^{i+1}\cap\mathbf Q C^i$. Divide there, lift back by the boxed isomorphism and subtract $\hbar$ times this lift. What remains is marked. This proves that the test detects independence in the actual reduced free cohomology modulo the previous divisions.

Equivalently in diagonal coordinates each column of order at most $k$ contributes one independent reduction to $V_k$. Thus the multiplicity at order $k$ is $\dim V_k-\dim V_{k-1}$. To test several relations take the rank of their vectors in that quotient. A nonzero answer certifies a direction in the torsion-free module, including all later page effects. A zero at order two alone leaves higher orders open.

## Finite calculation

In a regular basis for the prescribed domain $J$, take $A=A_0+\hbar A_1+\hbar^2 A_2$. The subscripts refer to coefficients in $C^i$. Impose the full lattice conditions, including on the corrections. The tests use
$$
\begin{aligned}
V_0&:\quad Q_0 A_0,\\
V_1&:\quad Q_1 A_0+Q_0 A_1,\qquad Q_0 A_0=0,\\
V_2&:\quad Q_2 A_0+Q_1 A_1+Q_0 A_2,\qquad
Q_0 A_0=0,\quad Q_1 A_0+Q_0 A_1=0 .
\end{aligned}
$$
When the ordinary identity domain suffices, compute the multiplicities directly with $A_j\in I^i$. To attach an individual named product one still uses its congruence in $J$. For $P_0=A_0+Q_0 K$ with $A_0\in I^i$, subtracting the full boundary $\mathbf QK$ gives the first test $Q_0(P_1-Q_1K)=-Q_1 A_0$. If the next coefficient is $A_1+Q_0 L$, the second test gives $Q_0(P_2-Q_2K-Q_1L)=-Q_2A_0-Q_1A_1$. Both equations hold before taking the earlier-image quotient.

For a numerical implementation let $b_k$ be the ordinary coefficient-field rank of the matrix of $\mathbf Q|_J$ modulo $\hbar^{k+1}$ with all powers expanded, and set $b_{-1}=0$. Projection onto the first $k$ powers of the output is onto the preceding image and has kernel $V_k$ in the last power. The multiplicities are
$$
\boxed{b_1-2b_0,\qquad b_2-2b_1+b_0.}
$$
Only the differential through the tested order on the certified domain enters these ranks. Certifying the incoming saturation, or the criterion for omitting it, is essential. If higher incoming maps are unknown and may change that domain, a calculation on two jets alone is inconclusive. The [independent checks](REVIEW.md) include two complexes identical through order two with different late incoming maps.
