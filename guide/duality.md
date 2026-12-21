# S-duality in the BPS sector

[Gauge groups](README.md) · [Charge conventions](reference.md#conventions) · [Open duality test](../research-roadmap/unified/MILESTONES.md#l-f06)

For rank $n$ the local comparison is between $SO(2n+1)$ and $Sp(n)=USp(2n)$. At ranks above two the proposed coupling map is $\tau\mapsto-1/(2\tau)$ for the complex Yang–Mills coupling $\tau$. Matching a protected subspace tests this proposal. The general identification of BPS operators at the two cusps remains open.

## Charge order

The flavour-first files give the three flavour counts, then the two dotted counts. The newer tables put the dots first. The subscript $Y$ counts letters. For the same [symplectic parent](../algorithms/sp4_discovery_20261204/README.md) the two orders read

$$
(7,2,2;1,1)_{11}\quad\longleftrightarrow\quad(1,1;7,2,2)_{11},
\qquad j=2(7+2+2)+3(1+1)=28.
$$

Compare the physical charges after [the grading shifts](reference.md#conventions). Length can change under correction. A signed index can miss a pair.

## Rank three

| Question | Evidence |
|---|---|
| Can the classical dimensions differ? | At level 18 the [archived comparison](../data/sdual_SO7_Sp3.txt) counts 497 and 495 in its convention. The $SO(7)$ [rank-one map](../algorithms/so7_recombination_20261204/README.md) removes two. Both second pages count 495. |
| Do individual matrix elements agree? | [Three off-diagonal scalar pairings](../algorithms/so7_sp3_protected_pairings/README.md) give $13/21$, $325/588$ and $645/686$ at degrees 4, 6 and 8. |
| Can a classical fortuitous class become a quantum product? | At level 24 the [ordered product and boundary](../algorithms/quantum_ring_strict_audit_20261204/README.md) give coefficient $-112$. All [129 homogeneous completion directions](../algorithms/quantum_completion_freedom_20261204/J24_REVIEW.md) are protected products. |

## Higher ranks

Use the [earlier rank-four tables](../data/sdual_SO9_Sp4.txt) only within their stated levels. For the $Sp(4)$ parent above, the [incoming calculation](../algorithms/sp4_incoming_completion_20261205/README.md) gives $9389-3751-5638=0$. The [survival proof](../algorithms/sp4_quantum_checkpoint_20261204/SURVIVAL_PROOF.md) keeps the full-kernel and Cartan-image hypotheses. Product membership is a separate question.

## A metric that distinguishes the two weak limits

The [registered two-flavour tests](../algorithms/so_sp_cartan_20261221/REGISTRATION.md) agree at ranks three through five. An [angular identity](../algorithms/so_sp_cartan_20261221/TWO.md) proves the corresponding two-axis result in all degrees. At degree six the [three-direction tensor](../algorithms/so_sp_cartan_20261221/THREE.md) detects a difference.

For the [three-scalar Gram determinant](../algorithms/so_sp_cartan_20261221/README.md), the normalised squared norms are $99/56$ and $4950/2891$ at $SO(7)$ and $Sp(3)$. Their ratio is $413/400$. The class survives in both groups. [Physical duality would require coupling dependence](../algorithms/so_sp_cartan_20261221/PHYSICAL.md#consequence-for-s-duality) because it exchanges weak and strong coupling.

## What would resolve a discrepancy?

For a missing state, check the full incoming and outgoing spaces, then the quotient by lower images and all admissible corrections. For a discrepancy in products, check the protected generators and the [choice of quantum completion](../algorithms/quantum_completion_freedom_20261204/CLASSIFICATION_REVIEW.md). A weak-cusp mismatch needs [physical operator matching](../algorithms/n4_current_20261221/README.md) and control of [nonperturbative corrections](../nonperturbative-lift/research/22-n4-sym.md) before it can decide physical duality.
