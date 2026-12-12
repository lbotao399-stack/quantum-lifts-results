# Applicability, page conventions and independent review

## Which complex is certified

Use the undeformed four-dimensional $\mathcal N=4$ **relative holomorphic jet complex** of the [baseline](https://github.com/lbotao399-stack/quantum-lifts-results/commit/ee4585bc41bc4fd8e2e06567b2e6139b019ab47a). The classical rules and statistics are [letters.py](../su3_independent_prime_20261118/runtime/work/cluster-next-v2.nosync/work/so8-bmn/vendor/fortuity/full/letters.py). The stripped triangle on the two active scalar-only inputs is [pair_rule](../su3_independent_prime_20261118/runtime/work/cluster-next-v2.nosync/work/so8-bmn/vendor/fortuity/full/q1.py), including its odd-marker order. The name of that archived software directory does not specify the group used here. We use the defining orthogonal trace with inverse metric from $\operatorname{Tr}_N(AB)/2$. We use no derivative-dressed evaluation from that subroutine.

Every letter is a coefficient of the odd superfield with nonnegative dotted exponents and a subset of the three odd flavour variables. Omit the constant term. Its parity is one plus the subset size modulo two. Work on invariant polynomials with Koszul signs. Each length-$Y$ word has excess equal to the total number of Taylor indices minus $Y$. From the original [supercharge and kernel derivation](https://arxiv.org/abs/2611.24160), Appendix A, in particular (A.9), an order-$k$ action uses $k+1$ input slots, removes $k$ of each flavour, adds $k$ of each dotted index and changes length by $1-k$. This also gives the classical split at $k=0$. Thus each term lowers excess by one. The total number of available flavour slots in any $k+1$ inputs of excess at most two is bounded by $k+3<3k$ for $k\ge2$. This is a fresh arity check on the entire incoming, source and target strip. All bare orders from two through four and beyond vanish there. At excess one the triangle can only act on a scalar-scalar second jet and a distinct complementary first scalar, so the undotted formula covers every nonzero pair. All other first jets, including dotted spectators, remain in the colour contraction. At excess zero every action vanishes.

The complex identity used for possible boundaries entering the source follows from Lemma 6.1 and Theorem 6.2 of the same paper. Their hypotheses here are the ordinary Jacobi identity, invariance of the cubic superpotential and vanishing symmetric cubic gauge trace. The variation of $\operatorname{Tr} X[Y,Z]$ is
$$
 \operatorname{Tr}\big([T,X][Y,Z]+X[[T,Y],Z]+X[Y,[T,Z]]\big)
 =\operatorname{Tr}[T,X[Y,Z]]=0 .
$$
All three matter representations are adjoint. In a compact orthonormal basis each adjoint matrix is antisymmetric. Transposition gives
$$
 \operatorname{Tr}_{\mathrm{ad}}(A BC+A CB)
 =-\operatorname{Tr}_{\mathrm{ad}}(CB A+BC A)
 =-\operatorname{Tr}_{\mathrm{ad}}(A CB+A BC)=0 .
$$
The omitted constant ghost acts by simultaneous gauge rotation, which vanishes on invariants. Positive derivatives of the ghost are retained. The constant-gauge relative condition is the one in that paper's Appendix B. In this formal scheme the QME therefore gives $Q_0^2=0$, $Q_0 Q_1+Q_1 Q_0=0$ and $Q_1^2=-Q_0Q_2-Q_2Q_0=0$ on this strip. Every term at orders three and four in the square has a vanishing higher factor there. The last two identities use the full formal triangle on excess two, where the undotted software routine alone would be insufficient. This argument invokes the cited formal QME theorem, with its hypotheses checked above. There is no assumption of exact nilpotence on a space obtained by dropping differentiated letters.

Gauge equivariance and the invariant inverse metric preserve specialization identities. For even $N$ split by reflection. All endpoints tested are even, so odd inputs cannot contribute. Paired epsilon tensors reduce to metrics. At odd $N$ conjugation by a reflection is already an inner action on skew tensors up to the central sign. Thus the orthogonal invariant theorem covers the entire required channel. Taking the two ordinary singlets is exact in characteristic zero. The coefficient operations commute with their semisimple groups. No restriction to a guessed superdiagram is imposed.

The comparison with untwisted physics would need an identification of the renormalized physical relative operators with the twisted operators, intertwining the supercharge, preserving the filtration, gradings, finite-rank quotient and allowed changes of representatives. It would additionally require the channel's coupling and energy dictionary. We use only the formal statement and do not infer an anomalous-dimension order, instanton pairing or numerical energy.

## Why the fourth differential is intrinsically nonzero

At $p=10$, the source has 26 Taylor indices, length 25, and weights $(4,4;6,6,6)$. Its target has 22 Taylor indices, length 22, and weights $(8,8;2,2,2)$. The level is $3(4+4)+2(6+6+6)=3(8+8)+2(2+2+2)=60$. With the native length and charges every correction at grade $s$ has length $2p+s-1$. All earlier incoming chains have the same excess one. Nonnegative exponents and the absence of the constant letter are essential for this statement.

The [cochain prescription](README.md#endpoint-and-chains) defines four finite sums. In particular if $B_6,B_5,B_4$ are the three weighted identity vectors and $h$ is the specified adjacent-swap primitive, their stable representatives are
$$
 X_0=h(B_6),\quad X_1=h(B_5-Q_1 X_0),\quad
 X_2=h(B_4-Q_1 X_1),\quad X_3=h(-Q_1 X_2).
$$
The ordered-zero tests on the right sides are respectively the grade-six zero, odd grade-five reversal, grade-four zero, and odd grade-three reversal. On specialization these give all the required correction equations. The sign from subtracting the identity makes the obstruction the negative of the ordered remainder of the identity series. The reported probe coefficients are coordinates of that remainder. The independent separator gives value one on its own explicitly specified combination before the same overall minus sign.

If the leading term were a boundary on page four, subtract the corresponding matched boundary using the square-zero identity, starting with its leading coefficient. The remaining chain starts one order higher, and the same target would lie in the span of the earlier incoming chains. This is ruled out by the rank increase and by an explicit separator. This argument simultaneously deals with the classical source quotient, earlier incoming images, and changes by homogeneous solutions. A target of excess zero has no outgoing arrow. The two endpoints are thus both nonzero on page four.

The comparison inventory is the [frozen claim ledger](https://github.com/lbotao399-stack/quantum-lifts-results/tree/d6ac4814ca39420459faee1a7ed07fa4c5fe7871/research-roadmap/claim-ledger), its public evidence links and the later [76-point head](../../research-roadmap/unified/README.md). The old SO(19) calculation used a grade-five ancestor and the grade-four ordered relation span. Its target of interest was $S^{10}$. The new arrow starts in grade six and ends in grade **two**. None of the earlier positive first and third maps, unitary exclusions or nonzero bare kernels supplies a fourth-page rank. Changes of basis, symmetry, filtered representative and gauge isomorphism preserve the page of the first obstruction. We count this order only once, with no additional primitive-family, rank-member or product credit. The [prospective record](REGISTRATION.md) distinguishes the exploratory modular calculation from the untested replication blocks. No priority over external work is claimed.
