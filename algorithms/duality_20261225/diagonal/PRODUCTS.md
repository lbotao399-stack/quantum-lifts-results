# Completing the threshold sector

[Endpoint questions](ENDPOINT_TEST.md) · [Source dimensions](ORIGIN.md) · [Scalar variation and products](products.py) · [The fifteen-plet](FIFTEEN.md) · [Reproduction](endpoint.txt)

In the opposite-to-length sign, the entire undotted level-70 source has
$$
 \dim E_1=125,\qquad \dim E_2=91,\qquad \dim E_r=90\quad(r\ge3).
$$
All 90 remaining classes have formal closed lifts. At level 68 the **89 polynomial threshold directions** also have closed lifts. This assertion does not use any choice of the threshold coefficient of a positive excitation.

## A central fermion from a level-34 polynomial

Write $x_i=t_i\operatorname{diag}(1,1,-2)+\phi'_i$ in the block, with $t=t_1$. The [level-30 and 32 seeds](../../su3_residue_20261224/RANK.md#two-three-colour-inputs-for-all-90-classes) and their completed scalar products give every homogeneous polynomial of degree at least three in the central scalars times the simple primary $O_0$. The projections are statements in classical cohomology. Each scalar factor of simple length two kills $O_0$, as does its first translation.

Let $c_{12}=L_2t=-L_1 t_2$. Use the [classical substitution](../../su3_residue_20261224/SOURCE.md#a-nonzero-residue-at-four-units-of-each-remaining-flavour) $\delta X=X^2-\operatorname{Tr}(X^2)\mathbf1/3$ on the coefficient $X$ of the first odd coordinate, killing the part independent of that coordinate. For $s=\operatorname{tr}((\phi'_1)^2)/2$ it gives
$$
 \delta t=-t^2+s/3,\qquad
 \delta c_{12}=-2tc_{12}+(L_2 s)/3,\qquad \delta t_2=0 .
$$
On $O_0,L_1 O_0$ it gives $8tO_0,10t L_1 O_0$ respectively in block cohomology. In fact each first slot of a simple letter gives $2t$ times that letter, or a central translate times a simple letter with a smaller second or third count. Each of the latter coefficients is a cycle since central letters are free. Its odd simple length is seven and one of those counts is below four, so the [odd basis](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/80e37571ef9e3e5f15d2292c3cfa5f3610c4165a/subject/physics/bps/tower/spectrum.md) makes it zero. Also $sL_1 O_0=0$ since $L_1s=0$.

Use the three-colour classes with restrictions $t^n t_2 O_0$ at $n=2,3$. Applying $L_1$ gives $-t^n c_{12} O_0+t^n t_2 L_1 O_0$. Hence the following operations on the classes give the indicated restriction:
$$
 \delta L_1(t^2 t_2 O_0)-8L_1(t^3 t_2 O_0)
 \ =\ (-4+8)t^3 c_{12}O_0+(8-8)t^3t_2 L_1O_0
 \ =\ 4t^3c_{12}O_0 .
$$
The three-colour input has weight $(8,5,4;0,0)_{11}$ and positive sign. Both it and its flavour permutations survive by the [full window](../../su3_window_20261221/level36/PARTNERS.md). The substitution is used only at tree level.

## A triangular construction at 70

Use the [90 threshold monomials](../../su3_collision_20261224/counts.py). In the [leading product construction](../../su3_residue_20261224/RANK.md#leading-products) first keep the greatest number of simple translations of $O_0$, then the smallest number of central two-index fermions. At $k=9$ the old spare powers are $2,3,4,5,6$ with frequencies $7,23,24,19,17$. Only the first seven require any change.

* Three of them include $c_{23}c_{12}c_{13}$ and $L_1 O_0$. Here $c_{ij}=L_j t_i$ for $i<j$. Use $L_3\operatorname{Tr}(x_1 x_2)/6$ directly. Its central part $tc_{23}+t_2c_{13}$ multiplies $c_{12}c_{13}$, so only $tc_{23}$ contributes. This saves one power of $t$. The simple first translates lower the number of translations on $O_0$.
* The other four include $c_{12}c_{13}$ and no simple translation. Replace $t^2 O_0$ times the first translated quadratic giving $tc_{12}$ by the new input $t^3 c_{12}O_0$. Multiply by the second translated quadratic giving $tc_{13}$. The leading term is unchanged.

This proves spanning. There is also a direct integer test retaining all discarded terms.

## Exact representation of the products

In [products.py](products.py) the basis order is central letters, simple gravitons $w_i=(w_2)^i$, then a product of distinct $L_i$ in increasing operator order on $O_0$. Use the graded Leibniz rule. For the simple quadratic $S_{ij}=\operatorname{tr}(\phi'_i\phi'_j)$ and the alternating sign $\epsilon_{123}=1$ one has
$$
 L_k L_j S_{il}=\epsilon_{ijk}w_l+\epsilon_{ljk}w_i .
$$
This follows by polarizing the first scalar square in the two translations. A further translation vanishes. Move $S_{il}$ through the ordered simple translations to the primary. Only removals of two operators $L_j,L_k$ contribute. With $j$ to the left, the coefficient is the **negative** of the displayed expression times the sign for the number of intervening operators. Indeed for two operators $S_{il}L_j L_k O_0=-(L_j S_{il})L_k O_0=-(L_k L_j S_{il})O_0$. The code separately checks the double graded commutators and commutation of scalar multipliers on all eight translates.

For the three-colour quadratic and the completely symmetrized defining cubic the block operators are
$$
 6t_i t_j+S_{ij},\qquad
 -6t_i t_j t_k+t_i S_{jk}+t_j S_{ik}+t_k S_{ij}.
$$
The simple symmetrized cubic vanishes. For the cubic with all indices one this is $3q$. All operations used after the seed step are ordinary leading terms of the closed product and odd translations. No bare free central letter is used as a three-colour multiplier.

Generate columns at each weight from the specified seeds and those three operations. The search for columns keeps intermediate values of $Y-\theta_1$ from two through four. This restriction affects only which products are proposed. Use pivots modulo $1\,000\,003$ to retain original integer columns and recompute their ranks over the rationals on the **entire** threshold basis.

| Level | Without new input | With new input | Block threshold dimension |
|---:|---:|---:|---:|
| 68 | 87 | 88 | 90 |
| 70 | 89 | 90 | 90 |

The selected square matrix at 70 has determinant $-2^{496}3^{523}$. At 68 the [level-38 generator](FIFTEEN.md) supplies the additional independent polynomial direction. The [excluded block value](ORIGIN.md) is a threshold combination. Thus the resulting 89 exhaust that part of the polynomial source.

At 70 the [34 first images](DESCENT.md) and [one second image](README.md) leave exactly the 90 directions constructed above. At both levels there are no incoming positive orders to an undotted leading term. In this sign all stable projections vanish, including after division, by the [undotted projection argument](../../quantum_fortuity_20261224/THRESHOLD.md#what-the-projection-measures). The resulting quantum fortuitous directions include products and translates.
