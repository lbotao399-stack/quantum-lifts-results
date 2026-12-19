# Second differential in the undeformed relative jet complex

Prospective F-E05 search, 19 December 2026. Baseline `1ab48ec1e5bd34b0bbb972916d674199e4464318`, including the native kernels pinned in [the second Ward calculation](../su3_second_reverse_ward_20261207/second_reverse_ward.py). The completed three-colour window in [PR 22](https://github.com/lbotao399-stack/quantum-lifts-results/pull/22) is excluded from discovery. The public inventory and outstanding PRs count as prior work.

Use the two dotted degrees followed by the three flavour degrees. For each charge and letter length $Y$ consider the entire chain

$$
(n_+,n_-,\theta_1,\theta_2,\theta_3)_Y
\longrightarrow
(n_++1,n_-+1,\theta_1-1,\theta_2-1,\theta_3-1)_{Y-1}
\longrightarrow
(n_++2,n_-+2,\theta_1-2,\theta_2-2,\theta_3-2)_{Y-2}.
$$

These are the three **correction spaces**. The obstruction at each grade is one letter longer. Retain every admissible incoming and outgoing lower map, all derivatives, finite-colour identities and homogeneous freedoms. Test

$$
Q_0 O_0=0,\qquad Q_1 O_0+Q_0 O_1=0,
\qquad Q_2 O_0+Q_1 O_1\pmod {\operatorname{im}Q_0+Q_1\ker Q_0}.
$$

First search the two dotted target rows with source $(p-2,q-2,2,2,2)$ for $p\ge q\ge5$, $p+q\le20$, including the complete $(3,3,2,2,2)_{9}$ chain for $G_2$. Extend the search to all mixed weights of total Taylor degree at most 22 with each source flavour at least two. The initial gauge families are $SU(3),SU(4),SU(5)$, $Sp(2),Sp(3),Sp(4)$, $SO(7),SO(9),SO(11),SO(13)$ and $G_2$. Here $Sp(n)=USp(2n)$. All lengths are eligible. Prioritize sources with at least three slots beyond length, permitting the actual three-input $Q_2$, and non-Cartan targets. Keep both unitary conjugation parities. Use character or symmetry screens to order computations only. A candidate accepted after such a screen must still pass the complete native test or a proved equivalent test.

Record direct and corrected contributions separately. Require a rational nonzero pairing annihilating all lower images, both endpoint classes on the second page, the kernel and nilpotence checks, and an independent calculation before claiming a positive map. Negative results and partial searches carry zero F-E05 credit. There is no physical energy, instanton or Pro-budget claim.
