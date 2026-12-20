# The marked current and a functional that descends through every target relation

Keep the [three scalar markers and $R$](IDENTITIES.md). The native formal pair has the completeness tensor of [the original coefficient calculation](../orthogonal_descent_20261219/FIRST.md). Write $\pi$ for graded ordering within each terminal trace. The first gauginos are $L=\lambda_+,M=\lambda_-$ and $S=\operatorname{Tr}_N(LM)$ in that order. In $P$ replace the constant identity by
$$
 v\,1+t\,1_2\otimes(LM-ML).
$$
Use the homogeneous determinant factor $v^N$ at zero marks. Only differentiation at $v=1,t=0$ will be used. The new path contributes *one* to Pfaffian degree and *two* to letter number.

## Current residue

For the two root directions in the [Hessian calculation](../orthogonal_descent_20261219/FIRST.md#a-trace-identity-from-root-derivatives) let $s,j'$ be signed defining weights with $s\ne\pm j'$. Let $B_s$ be the auxiliary matrix of the scalar pencil evaluated at $s$, $D_s=v^2-\operatorname{Tr}_2(B_s^2)/2$ at $t=0$, and $K_s$ the ordered product of the two diagonal gaugino entries there. Before taking any scalar coefficient the antisymmetric Hessian divided by the complementary scalar difference is
$$
 f_\alpha=\frac{P\det U}{2}\frac{v}{D_sD_{j'}} .
$$
In fact the two off-diagonal insertions into the logarithm have the two inverse blocks $(v-B_s)/D_s,(v-B_{j'})/D_{j'}$. The constant and quadratic terms are symmetric in the insertions. The linear difference traces the three auxiliary matrices, giving $\det U$ in cyclic order. The antisymmetrized scalar Hessian of $Q_0 h$ gives the divergence of the one-jet coefficient by equivariance, so this calculation includes all possible placements on spectator traces as well. For a stable cycle the same Hessian is zero. The polynomial identity before division by the scalar difference then gives zero for the ordered first map on that cycle.

For clarity use the sums $A,B,C$ of [the root formula](../orthogonal_descent_20261219/FIRST.md#root-sum-and-the-mixed-path-coefficient), over **both** defining weights of every plane, at $t=0$. They are respectively the sums of $K_s/D_s,1/D_s,K_s/D_s^2$. Opposite weights cancel all unrestricted cross terms linear in each of two different gaugino entries. Removing the opposite pair subtracts $4C$. Consequently at $v=1$ the first image before marker extraction is
$$
 \det U\,P(2AB-4C)=\det U\,(P_{vt}-P_t).
$$
Here $P_t=2vPA,\ P_v=vPB,\ A_v=-2vC$. Equality on arbitrarily many independent planes proves equality of stable ordered traces by separation with distinct plane assignments. Empty traces enter polynomially in $N$, so this gives the identity also at odd $N$ and at small ranks. It would be insufficient to test only the physical Cartan.

Use the polynomial of the registered differential,
$$
 F(U)=G_{11}^{(a-b)/2}
 (G_{11}G_{22}-G_{12}^2)^{(b-c)/2}(\det U)^c .
$$
Moving $\det U$ through the coefficient pairing acts by $\det(\partial_U)$ on $F$. The result has the same right auxiliary rotation symmetry for the trace form, and the left highest weight drops by one in each row. There is only one such line. To compute the multiplier take the ordinary Euclidean Gram by an invertible complex change on the right. The determinant of this change in the differential cancels the one determinant removed from $F$. At the identity, compute the square-free mixed term in the three rows, one variable per row, with columns permuted. For instance with the last two columns exchanged the quadratic part of the lower two rows of the volume gives $-c$, multiplied by the first-row derivative $a$. The six terms, with their permutation signs included, are

| Permutation | Identity | $(12)$ | $(13)$ | $(23)$ | $(123)$ | $(132)$ |
|---|---:|---:|---:|---:|---:|---:|
| Signed term | $abc$ | $bc$ | $bc$ | $ac$ | $c$ | $c$ |

Indeed the first leading minor depends on just row one. The second is the sum of the three squared two-row minors. On either three-cycle the only square-free term with all three rows comes from the volume. Hence
$$
 \det(\partial_U) F=c(b+1)(a+2)\,F/(\det U).
$$
The scalar degree left is $d-3$. Including one $t$ derivative, the $v$ degree is $N-(d-3)-1$. The subtraction of $P_t$ costs one more. If $R_{54}$ denotes the mixed marked coefficient as in [the native mixed-path convention](../orthogonal_descent_20261219/FIRST.md), here with the marker differential of $F/(\det U)$ and no other marks, we get
$$
 \boxed{\pi Q_1 h(R)=(N-d+1)c(b+1)(a+2)\,\pi R_{54}.}
$$
The formula specifies the whole ordered image including all trace lengths. The family has no gaugino marks before acting.

## Descent to finite colour

Only for evaluating a functional, keep maximal trace count at letter number $d-1$, hence only quadratic traces. On their two odd slots strip the exterior signs by moving their labels to $L,M$ order with the fermion sign and assigning each the same ordinary fourth label. Thus $\operatorname{Tr}(LM)$ gives the formal fourth diagonal variable. Write $T_{ij}=T_{ji}$ for those ordinary quadratic trace variables, $1\le i,j\le4$. Before the dot specialization this is just the symmetric two-slot component in ordinary slot notation. It retains products whose two odd letters were in **different** factors. All classical boundaries vanish on this test by trace count.

For four ordinary auxiliary rows use the Gram polynomial
$$
 G_{11}^{(a-b)/2}(G_{11}G_{22}-G_{12}^2)^{(b-c)/2}
 \big(\det G_{1:3,1:3}\big)^{(c-3)/2}\det G_{1:4,1:4}.
$$
Use it as an ordinary constant-coefficient differential operator on the trace variables and evaluate at zero, substituting
$$
 G_{ii}\mapsto-4\partial_{T_{ii}},\qquad
 G_{ij}\mapsto-2\partial_{T_{ij}}\quad (i<j).
$$
These integers undo the diagonal and off-diagonal coefficients of the quadratic trace-log term
$$
 -\tfrac14\sum_{\substack{1\le i,j\le4\\\mathrm{ordered\ scalar\ labels}}}G_{ij}T_{ij}.
$$
The maximal-trace part of every first identity is the corresponding coefficient of the exponential of this term. The functional on that exponential vanishes, since four auxiliary vectors have Gram rank at most three. Restoring the two polarizations by the horizontal pair gives exactly the dotted singlet test. Complete equivariant polarization also proves annihilation on arbitrary linear combinations. For $N=d-2$ these are **all** target relations, and for $N=d-1$ there are none.

On the marked coefficient before differentiating in the three scalar markers the maximal term is $2T_{44}$ times the exponential for the first three rows. Only the diagonal cofactor of the four-row determinant enters. The functional therefore returns
$$
 -8\,(-2)^{(c-1)/2}\,F(U)/(\det U).
$$
Applying the marker differential yields $-8(-2)^{(c-1)/2}$ times the factorial sum of squares of $F/(\det U)$, strictly nonzero. The current thus sends the actual cycle to a nonzero class at $d-2$. This also proves the missing lower bound for the source quotient, since the stable span is killed and the induced operation annihilates boundaries. The latter follows from the native nilpotence identity and finite gauge invariance of the contracted pair. There are no negative dotted degrees for an earlier incoming map. At $d-1$ the complete first map vanishes.

## Independent word calculation

[review.py](review.py) uses the unmodified [pair rule](../su3_independent_prime_20261118/runtime/work/cluster-next-v2.nosync/work/so8-protected/q1d_exact.py), including twisted reconnections. In the reversal prescription an action on different traces joins two and cannot reach maximal trace count. For a single trace the action can add at most one trace. To end with all quadratic factors, every untouched trace must already be quadratic, and the original odd trace must have length three or five. The calculation keeps all $3^3+3^5=270$ ordered words, exchanging and merging at every reversal step, then computes every output pair. For the cubic and quintic logarithm the respective coefficients are
$$
 2(N-2)\det U\,T_{44},\qquad
 -4\det U\,T_{44}
 \left(-\tfrac14\sum_{\substack{1\le i,j\le3\\\mathrm{ordered\ scalar\ labels}}} G_{ij}T_{ij}\right).
$$
In particular the two separate one-gaugino traces cancel after summing the words. Among $(d-3)/2$ scalar pairs the quintic term can supply any one. The result on the functional is $-4(-2)^{(c-1)/2}$ times
$$
 \big(2(N-2)-4(d-3)/2\big)\,
 \left.F(\partial_U)F(U)\right|_{U=0}.
$$
The checker explicitly multiplies the auxiliary two-component entries and evaluates the integer marker pairings, without the determinant differential identity or the root calculation. In the three new cases the unreduced polynomials have respectively 4618, 12148 and 24020 terms. The unweighted ratio of the two factorial sums is $840,1650,2604$. The complete signed tests are in the [receipt](receipt.txt).
