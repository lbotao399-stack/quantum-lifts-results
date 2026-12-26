# Discriminant exponent two and the missing level-68 threshold product

[Level-38 input](../../su_obstructions_20261223/transfer/FIFTEEN.md) · [Discriminant lower bound](../../su_obstructions_20261223/transfer/DISCRIMINANT.md) · [Scalar products](PRODUCTS.md) · [Code](fifteen.py)

For the [fixed negative-sign generator](../../su_obstructions_20261223/transfer/IEE.cycle.gz) $x$ with compact top $(9,5,5;0,0)_{12}$, let $\Delta=4p^3-27q^2$ be the characteristic polynomial discriminant of the first scalar. In the classical cohomology of $SU(3)$,
$$
 [\Delta x]\ne0,\qquad [\Delta^2 x]=0 .
$$
The exponent of the fixed generator is exactly two. A change by proper products **can** reduce it to one. The same conclusions hold in the undotted projection of the formal lifts. The statement about vanishing does not extend here to all their dotted coefficients.

## Detecting the fifteen-plet

Keep residual counts $(5,5;0,0)$, $h=Y-\theta_1=3$ and sign $(-1)^{\theta_1}$. At first counts 15 and 21, ordinary block restriction is injective. The [column-one sign](ORIGIN.md#four-units-of-each-residual-flavour) gives injection of the polynomial cohomology into the open comparison. Thus the polynomial cone already detects it. In the preceding diagonal row the [twelve Weyl matrices](../../su3_lower_20261224/WALLS.md#weyl-matrices) have full row rank, checked a second time in the original rational coordinates.

| First count | Preceding length | Unmatched | Cyclic columns | Rank |
|---:|---:|---:|---:|---:|
| 15 | 17 | 200 | 474 | 200 |
| 21 | 23 | 200 | 724 | 200 |

The [two paths to level 50](../../su_obstructions_20261223/transfer/DISCRIMINANT.md#two-injections-at-level-50) show that multiplication by $p^3$ is injective on the five copies at the highest weight $(9,5,5)$. Consequently block restriction is injective on these five copies too. Only injectivity on the highest space at level 38 is used.

## The two products

Write $s$ for the traceless block scalar square as in [the product rules](PRODUCTS.md). Since $p=3t^2+s$ and $q=-2t^3+2ts$,
$$
 \rho\Delta=4s(9t^2-s)^2 .
$$
On the undotted block space at $(9,5,5)_{12}$ the simple length is odd. The remaining two counts allow at most one graviton and only excitation zero. The square $s$ as a multiplier removes translations 2 and 3 and inserts a simple graviton, with the sign of the translation order. Therefore $s^2=0$ on this space. In fact $s$ has rank one. The only contributing word is $t^5 L_3 L_2 O_0$. An additional $L_1$ would require a letter without the first flavour, and neither residual count is available. The output of $\rho\Delta$ thus lies on the line $t^9 w_1 O_0$. The injectivity at first count 21 proves the asserted square zero.

The [independent minors](../../su_obstructions_20261223/transfer/DISCRIMINANT.md#the-generator-and-the-discriminant) prove that $\Delta$ is nonzero on $x$ and on a proper highest product. Its rank on the five copies is therefore one, with the same image on the four proper copies. Subtracting a multiple of that product kills $\Delta x$ without changing the generator modulo proper products and translations. This proves the dependence on the representative of the generator **in that quotient**.

## Transport to level 68

At the full weight $(9,5,5)_{12}$ the central monomials and translated simple primaries give eleven basis vectors as in [fifteen.py](fifteen.py). Nine independent vectors come from the [scalar and translation construction](PRODUCTS.md). They are proper since their seed has three or more scalar factors on the centre and reaching five additional letters uses a quadratic multiplier or a scalar-dressed seed. For a scalar seed of degree five use the level-30 seed times a quadratic. The degree-four inputs alone cannot raise the length by one.

The restriction of $x$ is independent of these nine. Otherwise project such a relation onto the compact highest space in the full undotted flavour representation. Restriction is equivariant, and proper products form a subrepresentation. The injectivity on the five copies would make $x$ proper. Thus ten restrictions admit formal closed lifts.

Multiply by $D_3^3$, with $D_3=L_3L_2q$. The following ranks in the 90-dimensional threshold space at $(18,8,8)_{21}$ are over the rationals. For integer columns the code uses $3D_3$ at each multiplication.

| Columns added to the 88 of the product calculation | Rank |
|---|---:|
| None | 88 |
| Cubic dressings of the nine proper inputs | 88 |
| Cubic dressing of $t^2(\rho D_3)O_0$ | 89 |
| Cubic dressings of all eleven block inputs | 90 |

The third row is [excluded from polynomial restriction](ORIGIN.md). In particular its small input cannot lie in the ten known restrictions. The eleven-dimensional space is the sum of the nine, that input, and $\rho x$. The table proves that $D_3^3 x$ increases the polynomial rank from 88 to **89**. All 89 have closed lifts by the marked product. This identifies the contribution of the level-38 generator without choosing any coordinates of its free lift.
