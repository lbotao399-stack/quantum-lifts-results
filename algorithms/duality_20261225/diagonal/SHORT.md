# Rank one at level 68

[Both signs](ORDINARY.md) · [Classical extension](ORIGIN.md) · [First-order comparison](DESCENT.md) · [Regular scalar slice](REGULAR.md) · [Calculation](regular.py)

In the ordered relative complex of $\mathcal N=4$ $SU(3)$ the second differential has rank one from
$$
 (18,8,8;0,0)_{21}\ \longrightarrow\ (16,6,6;2,2)_{20},\qquad C=+1 .
$$
The entries are the three exterior counts and two dotted orders, the subscript counts letters and $C$ acts by minus transpose. The source dimensions are $124\to90\to89$ in this sign and $716\to682\to681$ including both signs. The last arrow vanishes on all the [89 polynomial threshold classes](FIFTEEN.md). Its remaining input requires the full freedom to choose the first correction.

## Two columns suffice

Let $\rho$ denote restriction to the simple block and its free centre. Write $t,f_{\rm c}$ for the central components of the first scalar and field strength, along $\operatorname{diag}(1,1,-2)$. In the simple factor write $w=(w_2)^1$ for the first graviton and $O_m$ for the tower primary of excitation $m$. For the odd translations $L_i$ use $D_3=L_3L_2(\operatorname{Tr}x_1^3/3)$.

On any class $v$ closed at first order in the block, choose $q_0 X=-q_1 v$. Consider the [linear map](DESCENT.md#the-class-in-the-preceding-diagonal) given by the class of the corrected restriction $\delta_0 X+\delta_1 v$ modulo Weyl invariants and **all** classical Levi restrictions. This map is defined on the block before imposing three-colour polynomial extension. It vanishes on restrictions of completed three-colour cycles. In the 90-dimensional threshold space at level 68 the [product construction](PRODUCTS.md) gives 88 independent such columns.

Adjoin the following two block columns:
$$
 t^6 w^4 O_0,\qquad t^7 f_{\rm c} w^3 O_0 .
$$
The absolute determinant in the [specified basis](products.py) is $2^{454}3^{471}$. In particular, modulo the first 88 columns,
$$
 t^2(\rho D_3)^4 O_0 =
 189\,t^6 w^4 O_0+648\,t^7 f_{\rm c} w^3 O_0 .
$$
These statements use integer products and a rational solve checked by multiplication. Each occurrence of the translated cubic in [the small-to-large transport](fifteen.py) supplies $3D_3$, so the fourth power is divided by 81.

By the first-order product identity, the two corrected values can be taken to be $t^6(\delta_0 w)^4 z$ and $t^7 f_{\rm c}(\delta_0 w)^3 z$ with $z$ the [threshold value](THRESHOLD.md). All contributions involving a correction of the multiplier contain the vanishing ordinary diagonal of $O_0$. By [polynomial extension on the regular scalar slice](REGULAR.md) both values are classical Levi restrictions. This kills the comparison on **all 90 columns**. It does not assert that all 90 are polynomial three-colour inputs.

## Every positive excitation

Let $b=6+2m,\ k=2b-8$ with $m\ge1$. The [classical extension theorem](../../su3_edge_20261224/EXTENSION.md) supplies a polynomial cycle $U$ of sign plus and weight $(3b-6,b,b;0,0)_{3b-3}$ with
$$
 \rho[U]=t^k w^2 O_m+c\,t^2(\rho D_3)^{b-4}O_0 .
$$
Both summands are flavour highest. An equivariant section on the image gives a highest source. The [scalar residue](RESIDUE.md) forces $c=-11/729$ at $m=1$ and gives a nonzero coefficient for every $m$. The following first-obstruction argument works independently of its value.

* The added term has zero comparison because the level-68 value just computed is multiplied by the ordinary diagonal of $D_3^{b-8}$. This polynomial is Weyl invariant and a classical block restriction, so it preserves both denominator spaces.
* For $t^k w^2 O_m$ the [block primitive and lowerings](BLOCK.md#undoing-the-odd-translations) give zero modulo classical restrictions at $m\ge2$. At $m=1$ the remaining terms have three gravitons and two translations on the threshold and are covered by the same 90 columns.

To deduce global first closure the [injection argument](DESCENT.md#injectivity-for-the-first-target) needs a shift check at one lower first degree. The target has $\theta_1=3b-7$ and cochain degree four. Only column two of the Laurent quotient can obstruct injection into the punctured comparison. Its ordinary sign is negative. In the positive sign the only possible contribution is from column zero in Lie degree one. Its bound is
$$
 2b+5\le3b-3=\theta_1+4\qquad(b\ge8).
$$
A Laurent term needs a shift at least $\theta_1+5$. Hence $[Q_1 U]=0$, with no constraint on the homogeneous correction.

In the restriction retain only central scalar monomials of degree $k$. On the threshold primary the simple scalar square and its single translations act by zero. Hence each $\rho D_3$ can contribute at most one central scalar if no other central letters are retained. The added term has degree at most $b-2<k$. This leaves precisely $t^k w^2 O_m$. The [second detector modulo every first image](../../collision_multiplets_20261224/PRODUCT.md#direct-contribution-and-numerical-detector) proves
$$
 d_2[U]=[Q_2U+Q_1 X_{\rm global}]\ne0,
 \qquad Q_0 X_{\rm global}=-Q_1 U .
$$
Its value in fundamental trace at $m=1$ is $1\,981\,808\,640$. The separate question of requiring the direct term on a specified product is treated [at level 72](../../su3_edge_20261224/CUBIC.md).

For $b=8$ the classical image has codimension one, and the omitted vector is precisely the displayed threshold correction by [the origin calculation](ORIGIN.md). The 34 independent first images on the block therefore all lift as first images, using a threshold adjustment if needed. With the 89 surviving threshold directions and the second image this exhausts $34+89+1=124$. The [ordinary sign](ORDINARY.md) contributes 592 more survivors.

## Flavour components

The first levels in this construction are $j=48+20m$. At $m=1$ the common flavour orbit of the retained term gives $\operatorname{Sym}^{10}$ of the defining flavour triplet. The second differential is injective on it. This gives 66 images at 68, before odd translations, for the arrows
$$
 (8+i_1,8+i_2,8+i_3;0,0)_{21}
 \longrightarrow (6+i_1,6+i_2,6+i_3;2,2)_{20},
 \qquad i_1+i_2+i_3=10,\quad i_1,i_2,i_3\ge0 .
$$
Use the [pure restriction at the next degree](README.md) for $k=2b-7$. Starting at $k=2b-6$ the [independent spectator proof](../../collision_multiplets_20261224/FLAVOUR.md#independent-spectator-flavours) gives $6\binom{k+2}{2}$ images. The additional term in the restriction is too low in pure central degree even after the scalar products. At level 72 the 91 weight matrices have total size 396. The 28 six-dimensional blocks have determinant $3645$ in the stated binomial coordinates. The odd translation factors $1,3,3,1$ still apply because translating a nonscalar central letter cannot produce a scalar.

Run `python3 -Bu regular.py` from this directory and compare with [regular.txt](regular.txt). This uses the same dependencies as [the earlier replay](README.md#replay).
