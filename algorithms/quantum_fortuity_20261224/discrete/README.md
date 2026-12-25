# When neither constituent is a local operator

[Quantum fortuity](../README.md) · [Compulsory corrections](PARTNERS.md) · [Physical bounds](PHYSICAL.md) · [Verification](CHECKS.md)

Consider the $\mathcal N=1$ sum-of-cubes theory with gauge group $SU(N)$ and
$$
 \bar W=\tfrac13\operatorname{Tr}(X^3+Y^3+Z^3).
$$
Gauge the common flavour phase multiplying the three scalars by a primitive cube root $\omega$ and their trace-dual fermions $A,B,C$ by $\omega^{-1}$. Compare four colours with arbitrarily many colours coprime to three. The [anomaly tests](PHYSICAL.md#the-finite-symmetries) specify this family.

At level $j=2(E+J_L)=18$ and energy and spins $(E,J_L,J_R)=(8,1,0)$ **the entire state space and its higher-colour image are unchanged**. The dimension left after also quotienting by translations and proper products changes from **105 to 320**. All twelve directions first losing their ancestors at second order now require independent changes of the first correction, even after removing classical products. The calculation uses the ordered holomorphic complex. The [physical index test](PHYSICAL.md) is independent of identifying individual representatives.

## A two-loop example

Use the [geometric trace conventions](../CUBIC.md#the-operator) and take
$$
 O_0=-\operatorname{Tr}(X^2AXA),\qquad J=\operatorname{Tr}(Y^2).
$$
Their phases are $\omega^{3-2}=\omega$ and $\omega^2$. Neither is an ordinary local operator after gauging. Their product is. It has no presentation by products of invariant tree cycles, even after changing its representative.

Write $\partial_\pm=\partial_{+\dot\pm}$ and $L_\pm=\partial_\pm c$ for derivatives of the ghost. The gaugino is represented by $-L_\pm/2$. With $S=\operatorname{Tr}(L_-L_+)$ and $G_\pm=\operatorname{Tr}(XL_\pm)$, the partner contains
$$
 P=3S(\partial_+G_--\partial_-G_+)-(\partial_+S)G_-+(\partial_-S)G_+ .
$$
Let $U$ be universal trace words at colour parameter four and $F$ their four-colour quotient. The [tree and triangle factors](../RELATION.md#how-to-check-the-matrices) are $c_0,c_1$. In both spaces the first induced differential on $O_0J$ is zero. For the second,
$$
 \begin{aligned}
 d_2^U[O_0J]&=\frac{16c_1^2}{3c_0}[PJ]\ne0,\\
 [PJ]&\in\operatorname{im}d_1^F,\qquad
 d_2^F[O_0J]=0 .
 \end{aligned}
$$
At four colours a second bosonic state takes the same fermionic partner one order earlier. Its leading variation is a [polarized Cayley–Hamilton identity](../BIRTH.md#the-four-colour-identity). Subtracting this state with one power of the loop parameter gives a [closed representative](../BIRTH.md#completed-singlets). Every term is invariant. The direct $Q_2$ on these sources vanishes by [slot counting](../CENSUS.md#the-ordered-matrix). Acting with $Q_1$ on the first correction gives the nonzero universal obstruction. Here “two-loop” refers to the supercharge.

At every larger allowed colour, the displayed source still pairs at second order by the [colour test](../COLOUR18.md). Ruling out an alternative realization is a separate calculation. The [complete leading space](../MATCHING.md#the-denominator-and-the-extra-product) excludes an alternative for this class even before projection. Restricting to the infinite allowed set of colour dimensions leaves rational trace identities in the colour parameter unchanged.

## Two different quotients

For a finite group acting compatibly with the supercharge and evaluation, averaging preserves cycles and boundaries. If an invariant class has an ancestor, averaging the ancestor produces an invariant one. Averaging also commutes with multiplication and division by the loop parameter, so it preserves saturation of the image. Thus the outside space of the gauged theory is the invariant part of the original outside space.

For a product in the gauged theory **each factor must itself be invariant**. Averaging a product can retain a pair of oppositely charged factors. This explains why the generator count can change while the rank comparison stays fixed.

On a singlet row with $p$ derivatives of each dotted sign the scalar slot number is $\Theta=9-3p$. The phase is $\omega^\Theta$ since the slots of a scalar, dual, gauge antifield and ghost count as $1,2,3,0$. It is one on every row, also in the adjacent grades. All translations entering the sector preserve it. The [full comparison](../CENSUS.md) therefore still gives $797-403=394$ outside, with [first failures](../filtration/README.md) distributed as $372+10+12$ at orders zero, one and two.

| First visible row | Outside | Translations | Proper products before gauging | Proper products after gauging | Primitive after gauging |
|---|---:|---:|---:|---:|---:|
| Undotted | 249 | 0 | 164 | 2 | 247 |
| One pair of dots | 142 | 69 | 53 | 0 | 73 |
| Two pairs | 3 | 3 | 0 | 0 | 0 |
| Total | 394 | 72 | 217 | 2 | **320** |

On the undotted row each factor must have a multiple of three slots. The only split is $3+6$. At three slots no two-letter class survives and the three-letter space has basis $\operatorname{Tr}(XYZ),\operatorname{Tr}(XZY)$. Both extend. At six slots and four letters the universal leading space has dimension one and the finite space has dimension two. The upper bound $2(2-1)=2$ on new products is attained. Their leading classes are independent modulo the extending image. Consequently cancelling leading products, even with division by the loop parameter, can give no additional product except from a factor starting on a later row. The [direct test](CHECKS.md#proper-products) on the next row has zero gain. Translations exhaust the two remaining rows.

The [twelve lost leading classes](../MATCHING.md#every-second-pair-at-the-specified-charges) have a basis of six permutations of $O_0\operatorname{Tr}(Y^2)$, three cyclic images of $O_0\operatorname{Tr}(YZ)$, and the three single-trace sums $T_{\rm s},T_{\rm a},M$. In the connected theory one combination is a product of surviving factors. Here all twelve are primitive and their undotted span is disjoint from even the classical invariant products modulo the final extending image.

## Also gauging an exchange

Adjoin the exchange of $X,Y$ and $A,B$, fixing $Z,C$. It commutes with the common phase. The generated group is cyclic of order six. Write $\mathsf C$ for charge conjugation, acting by transpose on matter and negative transpose on the ghost and gauge antifield. The [exchange-even calculation](exchange18.py) gives

| $\mathsf C$ | Universal | Four colours | Image | Outside | Translations in outside | Primitive |
|---|---:|---:|---:|---:|---:|---:|
| $-$ | 89 | 286 | 89 | 197 | 33 | 164 |
| $+$ | 123 | 124 | 119 | 5 | 4 | 1 |
| Total | 212 | 410 | 208 | 202 | 37 | **165** |

The only possible proper products here are [two level-nine factors](PHYSICAL.md#the-lower-operators). Their leading terms have dotted indices. Their classes modulo extension and translation vanish already with the common phase alone, by the row table. An expression as a sum of a translation and an extending class can be averaged over the exchange. This proves zero further gain. The column of four-colour states thus has $410-208-37=165$ primitive directions.

The exchange acts by three pairs on the six repeated spectators and by a fixed point and a pair on the three mixed spectators. It fixes $T_{\rm s},M$ and reverses $T_{\rm a}$. Exactly $3+2+2=7$ independent primitive reductions first lose their ancestors at second order. The [physical lower bounds](PHYSICAL.md) count both statistics at two different energies and do not identify any of these seven individually.

## A control using opposite phases

Gauge $(X,Y,Z)\mapsto(\omega X,\omega^{-1}Y,Z)$ instead. This permits all colour dimensions in the comparison. In the projected space at four colours 112 directions remain after extension and translations. Removing proper products leaves 86. Six reductions first lose their ancestors at second order.

In particular compare the three cyclic images of $O_0\operatorname{Tr}(YZ)$. Only the term with distinguished flavour $Z$ has two invariant factors. Its product presentation persists through first order. All three are primitive in the final answer. The three cases distinguish the physical requirements on a constituent. It must be allowed by the gauge symmetry, have the right physical charges, and remain in the quantum cohomology.
