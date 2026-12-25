# Which partner was lost at finite rank?

[Definition](README.md) · [Full count](CENSUS.md) · [All larger colours](COLOUR18.md) · [Explicit corrections](BIRTH.md) · [Physical bounds](INDEX.md) · [Partner calculation](partners18.py) · [First preimages](exchange/README.md) · [Vacuum coefficients](exchange/VACUUM.md)

In the $SU(4)$ sum-of-cubes theory the same **21 independent partners** can pair at order two before imposing trace identities and at order one after imposing them. Only **12** source directions thereby lose all their higher-colour ancestors. One of these is a product of lower survivors. The other **11** are primitive. The distinction can be tested before constructing an interacting basis.

## A test at any page

Let $e$ be a comparison of two complexes at the source charges and $e'$ the same comparison at the target charges. On page $r$ write $d_r^U,d_r^F$ for the differentials before and after evaluation. Assume $d_r^F e=e'd_r^U$. Then
$$
 \frac{\operatorname{im}e\cap\ker d_r^F}{e(\ker d_r^U)}
 \ \simeq\
 \frac{\operatorname{im}d_r^U\cap\ker e'}{d_r^U(\ker e)},
 \qquad e(u)\longmapsto[d_r^U u].
$$
A second ancestor differs by an element of $\ker e$. Its variation gives exactly the denominator on the right. If the variation of $u$ lies in this denominator, subtract that element from $u$ and obtain a closed ancestor. Every class on the right comes from such an $e(u)$. This proves the assertion without a choice of complement.

A finite state can survive a pairing for two reasons relevant here. Its partner may already have paired with another state, or its proposed higher-rank source may have a different realization with the same finite value. The numerator detects the missing partner. The denominator removes the cases in which a different ancestor works. In general one must also divide by incoming finite images and test later survival. In the undotted projection below there are no positive incoming shifts, all the finite sources survive, and no later test changes the result.

## Every second pair at the specified charges

Take the [ordered trace comparison](TRACE.md) at colour parameter four for
$$
 \bar W=\tfrac13\operatorname{Tr}(X^3+Y^3+Z^3),\qquad
 (E,J_L,J_R)=(8,1,0).
$$
Here $E$ is radial energy, $J_L$ the highest left weight and $J_R$ the right spin. Use $A,B,C$ for the [trace-dual fermions](CUBIC.md#the-operator) of $X,Y,Z$. Let $\sigma$ permute the three scalars and simultaneously their duals. In the sums below take all six flavour permutations, without dividing by six.

* Eighteen sources are $O_0J$ with $O_0=-\operatorname{Tr}(X^2 A X A)$, the six scalar bilinears $J$ of [the dressing test](DRESSING.md) and the three choices of the distinguished flavour.
* Two are the symmetric and alternating sums
$$
 \sum_{\substack{\sigma\in S_3\\\text{flavour permutations}}}
 \chi(\sigma)\,\sigma\!\left(\operatorname{Tr}(XYZ[X,A][Z,C])\right),
 \qquad \chi=1,\ \operatorname{sgn}.
$$
Write these as $T_{\rm s},T_{\rm a}$ respectively. Each starts outside **all classical proper products**. The commutators are tree closed because $[X,X^2-\tfrac14\operatorname{Tr}(X^2)1]=0$ and likewise for $Z$. Charge conjugation transposes the matter matrices. Reversing the two odd slots gives a minus sign. It sends the seed to minus its $X,Z$ exchange, so $T_{\rm s}$ is odd and $T_{\rm a}$ even under charge conjugation.
* The last source is the charge-conjugation odd sum
$$
 M=-\sum_{\substack{\sigma\in S_3\\\text{flavour permutations}}}
 \sigma\!\left(\operatorname{Tr}(XYZ[Y,B]^2)\right).
$$

Use $L_\pm=\partial_\pm c$ for the ghost jets with $\partial_\pm=\partial_{+\dot\pm}$. The physical gaugino is $-L_\pm/2$. For an even scalar word $W$ set
$$
 G_\pm(W)=\operatorname{Tr}(W L_\pm),\qquad
 S(W)=\operatorname{Tr}\!\left(W(L_-L_+-L_+L_-)\right).
$$
Keep $S=\operatorname{Tr}(L_-L_+)$ as in [the level-14 pair](FERMAT.md#a-two-loop-cancellation-in-a-surviving-state). For a scalar operator $f$ distinguish the two placements of the derivative,
$$
 \begin{aligned}
 A(f,W)&=f\big(\partial_+G_-(W)-\partial_-G_+(W)\big),\\
 B(f,W)&=(\partial_+f)G_-(W)-(\partial_-f)G_+(W).
 \end{aligned}
$$
Here $A,B$ with two arguments denote the derivative expressions. Keep $P=3A(S,X)-B(S,X)$ and $T=A(S,X)+B(S,X)$.

All 21 sources have zero $d_1$ before imposing identities. The following entries give $d_2$ there in units of the [common factor](RELATION.md#how-to-check-the-matrices) $c_1^2/c_0$. For every dressing, with the corresponding choice of $X$,
$$
 d_2^U[O_0J]=\frac{c_1^2}{c_0}\frac{16}{3}[PJ].
$$
For each of the last three sources take the indicated linear combination of the column headings, then sum its permutations with the **same weights as the source**. The table includes no common factor from the permutation sum.

| Source | $P\operatorname{Tr}(YZ)$ | $T\operatorname{Tr}(YZ)$ | $A(S,XYZ)$ | $B(S,XYZ)$ | $B(S(X),YZ)$ | $A(S(XY),Z)$ |
|---|---:|---:|---:|---:|---:|---:|
| $T_{\rm s}$ | $2$ | $0$ | $0$ | $-32/3$ | $4$ | $16$ |
| $T_{\rm a}$ | $0$ | $0$ | $32/3$ | $0$ | $0$ | $0$ |
| $M$ | $13/2$ | $21/2$ | $56/3$ | $8/3$ | $-8$ | $52$ |

For example, the alternating derivative of the whole product $S G_\pm(XYZ)$ is already a first image before evaluation. The alternating sum of $A(S,XYZ)$ alone survives there on page two. It is a first image at four colours. This distinguishes the derivative on one factor from a spacetime translation.

### Verifying the partner identities

For a source $u$ and the indicated target $z$ use the rational split $D_0$ and triangle $D_1$ of [the explicit construction](BIRTH.md). The [test](partners18.py) checks $D_0u=0$, $D_0z=D_1z=0$, both spin conditions and the signs. It solves, in the complete right-singlet spaces **before finite identities**,
$$
 \begin{pmatrix}D_1u\\-z\end{pmatrix}
 \in\operatorname{im}
 \begin{pmatrix}D_0&0\\D_1&D_0\end{pmatrix}.
$$
The negatives of the two preimage columns are the corrections. The direct $Q_2$ on this source vanishes by the [active-slot bound](CENSUS.md#the-ordered-matrix). Thus $D_1$ acting on the first correction supplies the second differential. For each sign and character the verifier adjoins all $(0,z)$ at once. The rank increments are

| Charge conjugation | Phase | Before identities, modulo first images | Four colours, modulo tree boundaries | Four colours, modulo first images |
|---|---|---:|---:|---:|
| $-$ | $(0,0,0)$ | 3 | 3 | 0 |
| $-$ | $(1,1,1)$ | 5 | 5 | 0 |
| $-$ | each permutation of $(1,2,0)$ | 2 | 2 | 0 |
| $+$ | $(1,1,1)$ | 1 | 1 | 0 |
| Total | | 21 | 21 | 0 |

The full outgoing matrix has rank increment 21 beyond the tree and first ranks before identities, and zero at four colours. Hence this is the entire second differential from these charges. A partner is never a tree identity in this list. Its order as torsion in regular cohomology drops from two to one. The [worked example](BIRTH.md#why-the-first-correction-has-to-change) exhibits the forced change of first correction.

## The denominator and the extra product

Apply the page test with $r=2$ to the undotted source and its two-dot-pair target. The numerator has dimension 21. The [undotted image calculation](CENSUS.md#testing-the-leading-term) gives $249-237=12$ independent directions lost when requiring the second equation. Thus the denominator has dimension nine. In fact the nine [overlapping dressings](DRESSING.md#the-identity-behind-the-first-row) with a factor of $X$ in $J$, including flavour permutations, give a basis of it. Subtract the alternative product ancestor from the original one. This difference is in $\ker e$ and has the original nonzero second image. The nine images are independent by the rank test above.

To exhibit the one remaining product, use rational trace columns with one $i$ per dual fermion. A space separates traces. Let $V$ and $W$ have the following terms and let $F$ be the first level-14 column in `five()` of [singlets.py](singlets.py).

| Column | Rational trace terms |
|---|---|
| $V$ | `3 YC ZZ`, `4 YZ ZC`, `-4 YZ YB`, `-3 YY ZB`, `12 YYZB`, `-12 YZZC` |
| $W$ | `XBY`, `-XYB` |

Project the symmetric flavour sum of $VW-2F\operatorname{Tr}(YZ)$ to negative charge conjugation, using $(1-\mathsf C)/2$ for charge conjugation $\mathsf C$. Denote this column by $x$. Write $R$ for the **three** cyclic images of $O_0\operatorname{Tr}(YZ)$ added together. In the undotted quotient by fully extending classes the exact relation is
$$
 7[x]=240[M]+144[T_{\rm s}]-588[R].
$$
[The calculation](partners18.py) checks membership of $x$ in the projected proper products, extension through first order, this relation, and independence of $x,T_{\rm s}$ and the three cyclic dressings modulo the final extending image. Thus the presentation of the 12 new directions can be chosen to give nine classical products becoming primitive, two single-trace sums already primitive at tree level, and one combination remaining a product. Primitivity throughout the calculation divides by proper products and translations. It does not remove all superconformal descendants.
