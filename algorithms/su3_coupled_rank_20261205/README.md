# Rational rank and all first-correction fibres for the SU(3) level-30 system

In the relative holomorphic Taylor complex let $O_0$ be the original charge-conjugation-odd R-007 representative. Its 6139 terms give the same 253229 native input bytes as the production calculation. Write $Q_0,Q_1,Q_2$ for the first three coefficients of its perturbative supercharge. For the first and second corrections $y,z$, the complete equations are

$$
Q_0y=-Q_1O_0,\qquad Q_0z=-Q_2O_0-Q_1y.
$$

Every rational solution of the first equation extends to the second. The affine dimension of the joint solution space over $\mathbb Q$ is $27492$. The first correction has $10308$ free coordinates, and each fixed first correction has $17184$ free second coordinates. Of the three independent native source components, only their original relative coefficients admit a solution up to an overall scalar. [Source and normalization](https://github.com/lbotao399-stack/quantum-lifts-results/blob/c778cd7c3ceb72ad8082d791b2aee5f0df082164/algorithms/su3_j30_classical_ranks/compare_dot_input.py) · [Three-source rank calculation](SOURCES.md)

## The two classical maps

At first order the cochain weights are dotted $(1,1)$ and flavour $(6,3,3)$. The nine-letter domain has dimension $28311$. At the next length, $18003$ independent incoming images and $16427$ independent outgoing images exhaust the dimension $34430$ because $Q_0^2=0$. The two native minors have determinants $586689645$ and $2131046409$ modulo $2147483647$. Their nonzero reductions give rational lower bounds. Thus the first rank is $18003$ and the kernel has dimension $28311-18003=10308$. [Adjacent minors and characters](https://github.com/lbotao399-stack/quantum-lifts-results/blob/c778cd7c3ceb72ad8082d791b2aee5f0df082164/algorithms/su3_j30_classical_ranks/instanton_probe/outgoing_channels.md)

At second order the weights are dotted $(2,2)$ and flavour $(5,2,2)$. The eight-letter domain has dimension $49328$ and the nine-letter target has dimension $63983$. On that target let $\rho_C$ restrict the jets to the Cartan subalgebra. The ranks of the incoming $Q_0$ and of the joint outgoing map $(Q_0,\rho_C)$ are at least $32144$ and $31838$. Their composition vanishes. The class $[T_0]$ of the fourfold Taylor-raised nine-letter product gives one more direction in the joint kernel. Its restriction is zero and reversing the four substitutions gives $240$ times a nonzero classical class. Consequently

$$
32144+1+31838=63983,\qquad
\operatorname{rank}_{\mathbb Q}Q_{0,\mathrm{in}}=32144,\qquad
\ker(Q_0,\rho_C)/\operatorname{im}Q_{0,\mathrm{in}}=\mathbb Q[T_0].
$$

The fixed-$y$ homogeneous dimension is $49328-32144=17184$. [Target and rank witnesses](https://github.com/lbotao399-stack/quantum-lifts-results/blob/c778cd7c3ceb72ad8082d791b2aee5f0df082164/algorithms/su3_j30_classical_ranks/bmn_return/README.md)

On second targets 12, 28 and 29 the joint classical rank is 1575 in 1602 dimensions. All 27 independent conditions on the incident first coefficients are explicit. [Rational quantum image and native verification](JOINT_QUOTIENT.md)

## Every first correction extends

For any difference $h$ of first corrections, $Q_0h=0$. Nilpotency gives $Q_0Q_1h=-Q_1Q_0h=0$. The Cartan-image theorem gives $\rho_C([Q_1h])=0$, hence $[Q_1h]=c[T_0]$ for a rational coefficient $c$. On classical cohomology each of the four reverse Taylor operations anticommutes with the induced first differential $d_1$. The composition contains two lowerings in each dotted direction. It kills $[h]$ of dotted degrees $(1,1)$, while it takes $[T_0]$ to $240$ times the nonzero nine-letter zero-dotted-degree product. Applying the composition gives $c=0$. Therefore $Q_1h$ is a classical boundary for every $h$. [Cartan-image theorem](https://github.com/lbotao399-stack/quantum-lifts-results/blob/c778cd7c3ceb72ad8082d791b2aee5f0df082164/algorithms/perturbative_cartan_targets.md) · [Reverse Ward identities](https://github.com/lbotao399-stack/quantum-lifts-results/blob/c778cd7c3ceb72ad8082d791b2aee5f0df082164/algorithms/su3_j30_classical_ranks/bmn_return/README.md#the-nine-letter-target-survives-every-perturbative-page)

The all-order R-007 completion supplies one rational pair $(y,z)$. Given any first correction $y+h$, choose $k$ with $Q_0k=-Q_1h$. Then $(y+h,z+k)$ solves both equations. At fixed $y+h$, translation by the kernel of the second $Q_0$ gives all second corrections. This proves

$$
\dim_{\mathbb Q}\ker\big((y,z)\longmapsto(Q_0y,Q_1y+Q_0z)\big)
=10308+17184=27492,
$$

$$
\operatorname{rank}_{\mathbb Q}\big((y,z)\longmapsto(Q_0y,Q_1y+Q_0z)\big)
=28311+49328-27492=50147.
$$

[All-order R-007 proof](https://github.com/lbotao399-stack/quantum-lifts-results/blob/2e22109bc140b10e6a9bf70892dcf6b586510475/nonperturbative-lift/contributions/dot-r007-all-order/ALL_ORDER_PROOF.md)

## Free coordinates in the original basis

Take the $18003$ first-equation pivots and the $32144$ independently selected pivots of the second classical map. Their joint columns are independent over $\mathbb Q$. Project a relation to its first equation to kill all first-pivot coefficients, then apply independence in the second equation. The rank just proved shows that these columns span the entire joint image. On their complementary coordinates the two corrections may therefore be prescribed arbitrarily. For a prescribed assignment, solve first on the first pivot set, evaluate $-Q_2O_0-Q_1y$, and solve on the second pivot set. Each solve is unique after the free coordinates have been prescribed.

The historical elimination and this choice have $40132$ pivot variables in common. The historical pivot choice has $293$ first-coordinate and $27199$ second-coordinate free entries. The two-stage choice has $10308$ and $17184$. Both describe the same affine space. The exported lists use the original zero-based variable indices within each order. [Stage replay and index export](verify.py) · [Dimension and index digests](result.json)

Independent replay rebuilt the twelve smaller classical minors and the four reverse substitutions, checked the original representatives in both source conventions, and tested all 7144616 reverse Ward equations in unrestricted colour coordinates. The large-sector calculation uses the pinned rank certificates. [Native minors](data/bmn-native.json) · [Source comparison](data/source.json) · [Ward equations](data/ward.json) · [Original stage comparison](data/chain.json)

The [rational action and joint solution tables](PROJECTIONS.md) give explicit coefficients in the original correction variables. The [three-prime calculation](PRIME_LIFT.md) fixes all 77639 residue classes of the original rational particular and proves that every one of its 28018 first-order pivot coefficients is nonzero. At prime 1000033, two reductions reconstruct all 13 first targets and the first 20 second targets in the [original production gauge](NATIVE_STAGES.md).

## Extension through the last allowed order

Write $O_k$ for the correction of order $k$ to R-007, with $O_1=y$ and $O_2=z$. At order $k$ its flavour degrees are $(7-k,4-k,4-k)$, its dotted degrees are $(k,k)$ and its length is $10-k$. Nonnegative flavour degrees give $k\leq4$. The remaining equations are

$$
Q_0 O_3=-Q_3O_0-Q_2O_1-Q_1O_2,\qquad
Q_0 O_4=-Q_4O_0-Q_3O_1-Q_2O_2-Q_1O_3.
$$

Once all earlier equations hold, applying $Q^2=0$ to the partial lift gives a $Q_0$-closed right-hand side. At third order the two adjacent ranks exhaust the target, $13063+13337=26400$. Thus every pair $(O_1,O_2)$ extends and the third correction has $18919-13063=5856$ free parameters.

At fourth order the odd target has $1896-825-1037=34$ classical classes. In the full target including both charge parities, the incoming map has a minor of order $1698$ and the outgoing map stacked with Cartan restriction has a minor of order $2060$. Their composition is zero and $1698+2060=3758$, the full target dimension. Cartan restriction is therefore injective on its classical cohomology. Every positive-order incoming differential restricts to zero. Inducting on the page, each surviving target still embeds in its classical cohomology, and every incoming image there is zero. In particular the fourth-order obstruction for any chosen triple $(O_1,O_2,O_3)$ is a classical boundary. The $1169-825=344$ homogeneous choices at the final order are all exact, since the preceding map has rank $344$. [Native minors and Cartan tests](https://github.com/lbotao399-stack/quantum-lifts-results/blob/c778cd7c3ceb72ad8082d791b2aee5f0df082164/algorithms/su3_j30_classical_ranks/instanton_probe/outgoing_channels.md) · [Cartan restriction on higher pages](https://github.com/lbotao399-stack/quantum-lifts-results/blob/c778cd7c3ceb72ad8082d791b2aee5f0df082164/algorithms/perturbative_cartan_targets.md)

All fibres of successive truncation are nonempty affine translates of the displayed kernels. Before identifying exact changes, the space of completions of the fixed representative consequently has

$$
\dim_{\mathbb Q}=10308+17184+5856+344=33692,\qquad
\operatorname{rank}_{\mathbb Q}=97727-33692=64035
$$

where the rank is that of the four coupled correction equations. The terminal replay recomputed the order-four native matrices and the two Cartan tests, and authenticated the archived larger minors at orders one and three. Run `python3 -B all_orders.py` to reproduce the dimensions. [Rank calculation](all_orders.py) · [Exact dimensions](data/all-orders.json) · [Native terminal replay](data/terminal-replay.json)

~~~sh
git fetch origin review/n4-lift-methods-20261118
python3 algorithms/su3_coupled_rank_20261205/verify.py --export-indices /tmp/su3-free-coordinates.json
~~~
