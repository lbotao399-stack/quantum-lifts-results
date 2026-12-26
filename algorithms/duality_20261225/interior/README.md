# From a weak ray to generic inverse couplings

[Question](../INTERIOR_TEST.md) · [Independent gauge integral](INDEX.md) · [Rank three](../RANK3.md) · [Rank four](../level34/WEAK.md) · [Growing range](../window/WEAK.md) · [Unitary groups](../../quantum_fortuity_20261224/CUSP.md)

Consider local operators in undeformed four-dimensional $\mathcal N=4$ Yang–Mills. Use the coupling of [Kibe, van Leuven and Mathieson, (2.41)–(2.42)](https://arxiv.org/abs/2612.11948),
$$
 \tau=\frac{\theta}{2\pi}+\frac{4\pi\mathrm i}{g_{\rm YM}^2},
 \qquad \operatorname{Im}\tau>0,\qquad \mathrm i^2=-1 .
$$
Here $\theta$ is the theta angle and $g_{\rm YM}$ the Yang–Mills coupling. The comparison below is conditional. It uses local analytic matrices in the interior. It needs no continuation of a specified normalized eigenvector, no power series at the cusp and no duality assumption.

For each conserved charge in the following ranges the two physical state dimensions agree at generic inverse couplings. So do the dimensions spanned by the protected trace multiplets and their products. At **every** interior point both the state dimension and the dimension outside that span are bounded **below**, charge by charge, by their weak values. At a point with the minimum state dimension the product rank is bounded **above** by its weak value. The table sums the bounds with all component multiplicities, the unit and descendants. Here $E$ is radial energy, $J_L,J_R$ are spin weights and $j=2(E+J_L)$.

| Local theory | Through $j$ | States | Generic marked rank | Outside marked |
|---|---:|---:|---:|---:|
| $SO(7)$ and $Sp(3)$ | 30 | 20,623,082 | 20,622,212 | 870 |
| $SO(9)$ and $Sp(4)$ | 34 | 198,308,979 | 198,306,334 | 2,645 |
| $SU(3)$ | 36 | 248,278,031 | 248,264,292 | 13,739 |
| $SU(4)$ | 28 | 18,092,279 | 18,092,273 | 6 |
| Octahedral projection of each rank-four theory | 34 | 8,281,079 | 8,280,970 | 109 |

Here $Sp(r)=USp(2r)$. For each signed pair of rank $r\ge5$ take all compact highest triples $(a,b,c)$ of $R_i+J_L$ with $b+c\le8$ and $j\le4r+14$, where the $R_i$ are internal charges. The outside bound at the endpoint includes the $(r-2)(2r-3)$ components of [one symmetric power](../window/README.md). At three colours the outside bounds include all [13,739 components with their two charge-conjugation signs](INDEX.md). At four colours they contain the negative-sign sextet. In particular, moving into the interior cannot absorb the last outside direction at one of these charges into the protected products. The statement concerns dimensions. It places no fixed operator along a path.

## Physical inputs

1. Use the weak-ray hypotheses of the linked calculations for the selected charges, including their required dressings, separated Ward laws, current coefficients and common prescription for product gains. For a result on the entire upper half-plane assume these conclusions along each fixed angle in an interval. Infinitely many distinct angles with a finite accumulation point suffice. For a result only on the imaginary axis it suffices to have the weak conclusions on that axis.
2. At every point in the domain, at fixed conserved charges, assume a finite isolated spectral cluster about zero of the positive radial operator $\{Q,Q^\dagger\}$ for $Q=Q^4_-$. Include all states at zero and their possible partners. Take local finite frames respecting the spin grading and compact symmetries in which the differential is real analytic. For instance an analytic resolvent on a surrounding contour with a finite rank spectral projector and the corresponding analytic charge gives such frames. No common spectral cutoff over the domain is needed. Positive-energy eigenspaces are acyclic by applying $Q^\dagger$ divided by the positive eigenvalue.
3. For the product results assume locally analytic **closed** insertions representing the specified marked image after projection to the cluster. There must be a fixed local finite list at each grading, spanning that image also at the centre of the chart. Analyticity of the harmonic projections across a recombination is not required. For the [finite gaugings](../finite/README.md) retain the invariant parent insertions, including invariant combinations of charged factors. In characteristic zero the averaging projector commutes with the differential and the spectral projection.

The interior assumptions are additional physical inputs. A proof of the formal holomorphic twist, or a finite set of weak-coupling coefficients, alone does not supply these spectral and insertion hypotheses.

## Local proof

Fix a conserved weight or a compact multiplicity, including the charge-conjugation sign when imposed. The left grading $e=2J_L$ decreases by one under $Q$. In the cluster at $e$ of dimension $n$ denote the incoming and outgoing differentials by $A,B$, and the matrix of marked columns by $M$. Thus $BA=BM=0$. Let $h,m,f$ be the BPS dimension, marked rank and dimension outside marked, respectively. With $[A\ M]$ denoting concatenation,
$$
 \begin{aligned}
 h &= n-\operatorname{rank}A-\operatorname{rank}B,\\
 m &= \operatorname{rank}[A\ M]-\operatorname{rank}A,\\
 f &= n-\operatorname{rank}B-\operatorname{rank}[A\ M].
 \end{aligned}
$$
All three matrix ranks attain their maxima simultaneously off a proper real-analytic set, by nonzero maximal minors. The generic triples on intersecting connected charts agree by taking a point where both lists of ranks are maximal. They therefore agree throughout the connected domain. The locus where $h$ or $f$ differs from its generic value is locally analytic by the same minors. Adjoining or removing a positive-energy pair does not affect these formulas.

At an exceptional point let $a,b,c$ now denote the drops in the three ranks $\operatorname{rank}A,\operatorname{rank}B,\operatorname{rank}[A\ M]$ from their local maxima. Each is nonnegative. The changes from the generic dimensions are exactly
$$
 \Delta h=a+b,\qquad \Delta m=a-c,\qquad \Delta f=b+c .
$$
Thus marked rank may increase or decrease. In particular every lost outgoing rank contributes to the outside dimension at its **source**, even if a short insertion supplies the entire new target.

Write $b_e$ for the drop of the differential from $e$ to $e-1$. In a common cluster the incoming drop is $b_{e+1}$. With the spin list extended by zeros, the endpoint condition determines every $b_e$:
$$
 \Delta h_e=b_e+b_{e+1},\qquad
 \Delta f_e\ge b_e=
 \sum_{\substack{k\ge0\\\text{successive left grades}}}
 (-1)^k\,\Delta h_{e+k}.
$$
The sum terminates because the cluster is finite. Its right side must be nonnegative at **every** starting grade. The alternating sum over the full chain vanishes. If the total state dimension increases by two in one multiplicity chain, precisely two adjacent grades gain one each. At least one new outside direction occurs in the higher grade. Summing gives
$$
 2\Delta f_{\rm total}\ \ge\ \Delta h_{\rm total}.
$$
A proposed correction adding only marked states cannot restore a missing recombination pair under these hypotheses. If the total outside count stays at its minimum, each state and each marked rank is fixed. If only the state count stays at its minimum, a product can still lose rank.

For sharpness take a two-term complex on unit vectors $u,v$ of consecutive grades with $Qu=t v,\ Qv=0$ for real $t$. Both states enter at $t=0$. With $v$ a constant marked column, only $u$ contributes to $\Delta f$, and the target marked rank increases by one. With no marked column both contribute. A separate permanent cycle $w$ with marked column $t w$ has no jump of $h$ but a loss of one marked direction. The same constructions with $t=|\tau-\tau_*|^2$ have an isolated jump at an arbitrary interior point $\tau_*$. These are tests of the rank argument, not proposed Yang–Mills multiplets.

## Which generic value

Along one fixed weak ray the hypothesis gives the same values on a nonempty tail, with no uniform bound on $g_{\rm YM}$ as $\theta$ varies. In one real variable the rank argument shows these are the generic values on that entire ray, with a locally finite exceptional set. The all-point inequalities hold on it.

In two variables suppose that the generic $h$ or $f$ differs from the common weak value. Each of those ray tails then lies in the proper locally analytic exceptional set. Its intersection with a connected vertical line is either discrete or the whole line by the identity principle. The set would contain entire vertical lines at infinitely many abscissas with an interior accumulation abscissa. On a small rectangle there, the defining functions vanish on all these vertical lines. The one-variable identity principle at every fixed height makes them zero on the rectangle. This contradicts properness. Hence the generic values are the weak values. This proof also works on any chosen open interval of angles with no common onset of the weak bounds.

## Inverse couplings

For the signed pairs test the standard map $\tau\mapsto-1/(2\tau)$, and for the unitary algebras $\tau\mapsto-1/\tau$ at the level of local operators. Compare a point outside the first exceptional set and the inverse image of the second. Their union is locally proper analytic, of empty interior and measure zero. The two generic triples agree by the independent weak results. On the imaginary axis the maps take the axis to itself, and all exceptions to this comparison are locally finite in each fixed window. Use a countable intersection for simultaneous comparisons at every integer rank. This still gives a residual set of full measure. The countable union of excluded points on the axis need not be locally finite.

For a comparison involving all proper products one can also assume analytic bilinear maps on the clusters inducing the products. On the generic locus for all lower state dimensions take local kernel bases from minors. Alternatively clear the pivot denominators and include the numerators of these bases for **every** maximal minor. They are analytic cycles, by the identity principle, and span the cycles wherever the relevant ranks are maximal. Their products give the same generic argument across charts. This gives the generic dimensions after removing proper products where weak values have been proved, including [the 45 mixed quotient products](../level34/WEAK.md#mixed-products-at-the-physical-ends). At a point where lower states jump the cleared columns may cease to span the products of the extra states. The all-point lower bound above concerns the fixed marked family.

The argument applies to any theory satisfying the three local assumptions for a specified set of protected insertions. In a different weak description even the identification of that family must be justified. Equality away from the exceptional sets does not establish their matching, equality of individual kernels or product tensors, an operator map, duality of line operators, or a particular instanton integral.
