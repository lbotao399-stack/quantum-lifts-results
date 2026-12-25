# Which finite state takes the partner at one loop?

[Quantum fortuity](../README.md) · [Sources and partners](../MATCHING.md) · [Scalar vacua](VACUUM.md) · [Multiplet interpretation](MULTIPLETS.md) · [Checks](CHECKS.md)

In the $\mathcal N=1$ Leigh–Strassler theory with $\bar W=\operatorname{Tr}(X^3+Y^3+Z^3)/3$, take $SU(4)$ at energy and spins $(E,J_L,J_R)=(8,1,0)$. Use the [ordered trace complex](../CENSUS.md) with all derivatives. Before imposing trace identities there are 21 independent second-order partners of undotted sources. At four colours every one of them is taken by a **different pairing at first order**. Twelve leading directions then have no surviving ancestor. Eleven of the twelve are primitive.

There is a further question. **Can the change in the first correction be made entirely out of lower operators?** Of all 94 independent first images from the correction row, 90 are supplied by classical products and two more by translations. The last two are exactly the partners of the symmetric and alternating single-trace sums. Both require a gauge field-strength slot and two gaugino slots, detected on [scalar vacua with two residual photons](VACUUM.md). A product of surviving states accounts for the symmetric direction when projected to these two tests. The alternating direction remains detectable even after this product is subtracted.

## The two orders

Use $U$ for universal words at colour parameter four, $F$ for their four-colour quotient and $e$ for evaluation. The subscripts on $D_0,D_1$ denote the rational tree and triangle matrices of the [native convention](../BIRTH.md#the-four-colour-identity), with common factors $c_0,c_1$ removed. The relative loop variable is $\hbar$. A first correction $u_1$ enters as $\hbar(c_1/c_0)u_1$. The direct $Q_2$ vanishes on the source by the [slot bound](../CENSUS.md#the-ordered-matrix).

For each of the [21 leading columns](../MATCHING.md#every-second-pair-at-the-specified-charges) $u$, let $z$ be its displayed second partner with $c_1^2/c_0$ omitted. Choose a universal correction through first order and a four-colour correction continuable through second order. Align their leading terms using a boundary if necessary. The equations are
$$
\begin{aligned}
 D_0u&=0,& D_1u+D_0u_1^U&=0,& D_1u_1^U+D_0u_2^U&=z,\\
 D_0 e u&=0,& D_1 e u+D_0u_1^F&=0,& D_1u_1^F+D_0u_2^F&=0 .
\end{aligned}
$$
The first line uses one choice of $z$ within its second-page class. The **difference** $v=e u_1^U-u_1^F$ satisfies
$$
 D_0v=0,\qquad D_1v+D_0(eu_2^U-u_2^F)=e z .
$$
Thus $v$ is a classical state in its own right. Its first image is precisely the state that would have paired with $u$ one order later. The finite solution subtracts this first preimage with a single power of $\hbar$. The subtraction leaves the leading operator unchanged. The [connecting class](../COLOUR18.md#which-equation-must-use-the-identity) proves that the twelve independent survivors cannot extend even after division by arbitrary powers of the coupling.

## Removing every choice of correction

Take classical cohomology on the first correction row with six letters, six scalar slots and one derivative of each dotted sign. Let $d_1$ be the induced first differential, retaining the common factor $c_1$ when using the physical charge. Let $P$ be the span of proper products of **all finite classical cycles** on this row, and $\partial H$ the span of translations of such cycles. Include every trace identity, every spin component needed to form a singlet and both binary splits $2+4,3+3$.

The test of $v$ takes values in
$$
 \frac{H(D_0,F)}
 {\ker d_1^F+eH(D_0,U)+P+\partial H}
 \ \simeq\
 \frac{\operatorname{im}d_1^F}
 {e\operatorname{im}d_1^U+d_1^F(P+\partial H)} .
$$
On the left use the first correction row. On the right use the following target row. The isomorphism is induced by $d_1^F$. All ranks and readings below use its rational matrix after removing $c_1$.

* A different universal first correction adds a universal tree cycle. A different finite continuation adds a first kernel. These are the first two freedoms in the denominator.
* To align two leading terms differing by a finite tree boundary, subtract the complete charge on a primitive, with the tree factor removed. Changing that primitive by a finite tree cycle changes the first correction by a first image and hence by a first kernel.
* A second universal ancestor with the same leading class changes the partner by the [second image of the evaluation kernel](../MATCHING.md#the-denominator-and-the-extra-product), up to first images. The nine overlapping dressings span that ambiguity. Their targets all vanish in the displayed quotient. A fully extending ancestor has zero second image there as well.

This gives a linear map on the twelve-dimensional space of leading reductions lost to extension at the second step. The definition uses the aligned difference. The field content of an individual finite correction can change under an unaligned boundary subtraction.

## The full first image

Write $\mathsf C$ for charge conjugation. The three digits count each flavour minus its trace-dual fermion modulo three. The $120$ rows occur six times each by permutation. The four rank columns refer to first images **after finite evaluation and tree cohomology**. The product and translation columns use classical factors. The last column counts the gain from adjoining all the second partners to products and translations.

| $\mathsf C$ | Phase | Universal | Products | Products and translations | All | Gain |
|---|---|---:|---:|---:|---:|---:|
| $-$ | $000$ | 3 | 8 | 8 | 8 | 0 |
| $-$ | $111$ | 9 | 20 | 21 | 22 | 1 |
| $-$ | $222$ | 0 | 0 | 0 | 0 | 0 |
| $-$ | $120$ | 3 | 10 | 10 | 10 | 0 |
| $+$ | $000$ | 0 | 2 | 2 | 2 | 0 |
| $+$ | $111$ | 1 | 0 | 1 | 2 | 1 |
| $+$ | $222$ | 0 | 0 | 0 | 0 | 0 |
| $+$ | $120$ | 0 | 0 | 0 | 0 | 0 |
| Total | | **31** | **90** | **92** | **94** | **2** |

The universal first images lie inside the product and translation span. Allowing even **all target translations** leaves that span unchanged. Each of the 21 second partners is independent modulo translations and tree boundaries at four colours, before taking the first differential. All 21 are also independent modulo translations on the universal second page. The distinction between the two pages matters.

## The one test left on primitive survivors

For a permutation $\sigma$ of the three flavours also permute their trace-dual fermions $A,B,C$. Use the two [single-trace sums](../MATCHING.md#every-second-pair-at-the-specified-charges)
$$
 T_{\rm s},T_{\rm a}
 =
 \sum_{\substack{\sigma\in S_3\\\text{flavour permutations}}}
 \chi(\sigma)\,\sigma\!\left(\operatorname{Tr}(XYZ[X,A][Z,C])\right),
 \qquad \chi=1,\operatorname{sgn}\ \text{respectively}.
$$
They have $\mathsf C=-1,+1$, respectively. Denote the remaining symmetric source by $M$, the sum of $-\operatorname{Tr}(XYZ[Y,B]^2)$ over the six permutations. Write $v(u)$ for the class of the aligned difference in the displayed quotient. Direct reduction gives
$$
 v(O_0J)=0\quad\text{for all eighteen dressings},\qquad
 3v(M)=v(T_{\rm s}),\qquad
 v(T_{\rm s}),\,v(T_{\rm a})\ \text{independent}.
$$
Here $O_0=-\operatorname{Tr}(X^2AXA)$ up to permutation and $J$ is a scalar bilinear. In particular a primitive final state can have a correction difference made out of classical products.

The space of twelve leading reductions has just one direction supplied by products of **surviving** factors. With $x$ the [explicit product combination](../MATCHING.md#the-denominator-and-the-extra-product) and $R$ the sum of the three cyclic dressings by $\operatorname{Tr}(YZ)$, its relation modulo extending classes gives
$$
 7v(x)=240v(M)+144v(T_{\rm s})-588v(R)=224v(T_{\rm s}).
$$
Consequently the induced map from the eleven primitive reductions to the correction quotient modulo $v(x)$ has **rank one**, detected by $T_{\rm a}$. Its kernel has dimension ten, including $T_{\rm s}$. The two original single-trace sums remain independent primitive survivors. The additional test measures which compulsory first correction survives both product subtractions.
