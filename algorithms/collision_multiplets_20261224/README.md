# Two-graviton lifts at every excitation

[Flavours](FLAVOUR.md) · [Products and the direct term](PRODUCT.md) · [All simple algebras](TRANSFER.md) · [Removing total derivatives](JETS.md) · [Rank growth](GROWTH.md) · [Replay](receipt.txt)

Consider the ordered relative complex in undeformed four-dimensional $\mathcal N=4$ Yang–Mills with the [formal supercharge and marked product hypotheses](../su3_window_20261221/RANKS.md#formal-differentials). Write flavour counts first, dotted orders next and length $Y$ as a subscript. The classical page is $E_1=H(Q_0)$ and the first survivors modulo first images form $E_2=H(E_1,d_1)$. The second differential $d_2$ includes every admissible first correction.

## Examples in one weight

| Gauge group | Level $j$ | Source | Second target | Rank at least |
|---|---:|---|---|---:|
| $SU(3)$ | 74 | $(13,12,12;0,0)_{24}$ | $(11,10,10;2,2)_{23}$ | 1 |
| $SU(3)$ | 78 | $(13,13,13;0,0)_{26}$ | $(11,11,11;2,2)_{25}$ | 6 |
| $SU(3)$ | 88 | $(21,10,10;1,1)_{28}$ | $(19,8,8;3,3)_{27}$ | 1 |
| $SU(3)$ | 94 | $(27,10,10;0,0)_{30}$ | $(25,8,8;2,2)_{29}$ | 1 |
| $SU(3)$ | 102 | $(31,10,10;0,0)_{34}$ | $(29,8,8;2,2)_{33}$ | 1 |
| $SU(3)$ | 114 | $(21,12,12;4,4)_{32}$ | $(19,10,10;6,6)_{31}$ | 2 |
| $SO(5),Sp(2)$ | 96 | $(16,16,16;0,0)_{35}$ | $(14,14,14;2,2)_{34}$ | 12 |
| $G_2$ | 128 | $(22,21,21;0,0)_{51}$ | $(20,19,19;2,2)_{50}$ | 12 |

At level 78 the [six by six coefficient matrix](FLAVOUR.md#independent-spectator-flavours) has determinant 11232. In the final two rows each root length gives all six independent graviton flavours. Here $Sp(2)=USp(4)$. The dotted rows remain nonzero [modulo both total spacetime derivatives](JETS.md). Levels 94 and 102 come from the **second excitation**. At level 102 the [explicit product](PRODUCT.md#two-different-orders-in-a-single-weight) forces the direct $Q_2$ contribution for closure.

## The tower

Start with the [published two-colour theorem](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/80e37571ef9e3e5f15d2292c3cfa5f3610c4165a/subject/physics/bps/tower/second.md) for $((w_2)^1)^2O_m$, two gravitons on the primary of excitation $m\ge1$. Add a first-scalar power of degree $k$ on the commuting line. [Polynomial extension at the origin](ORIGIN.md) and [simultaneous interpolation](WALLS.md) give a nonzero map
$$
 (8+2m+k,6+2m,6+2m;0,0)_{11+2m+k}
 \longrightarrow
 (6+2m+k,4+2m,4+2m;2,2)_{10+2m+k},
 \qquad j=40+12m+2k .
$$

| Group | Sufficient $k$ | Sufficient $k$ for [products requiring $Q_2$](PRODUCT.md) | Independent wall types |
|---|---|---|---:|
| $SU(3)$ | $k\ge11+4(m-1)$ | $k\ge15+4(m-1)$ | 1 |
| $SO(5),Sp(2)$ | even $k\ge20+6(m-1)$ | same | 2 |
| $G_2$ | even $k\ge36+10(m-1)$ | same | 2 |

For a factored representative $U$ in the second construction and any solution of $Q_0X=-Q_1U$,
$$
 Q_0 Q_2 U=-Q_1^2 U\ne0,\qquad d_2[U]=[Q_2U+Q_1X]\ne0 .
$$
The two nonzero statements have different meanings. Only the second is an invariant of the leading class under arbitrary classical boundary changes. [A separate transfer](TRANSFER.md) gives finite polynomial examples for every excitation for **every** simple algebra of rank at least two.

## Counting at one level

The [flavour and translation count](FLAVOUR.md) gives these lower bounds **across weights and lengths**, using only the derivative-free sources of the tower. The gauge and flavour groups are distinct.

| Gauge group | First four levels here | Independent images at those levels |
|---|---|---|
| $SU(3)$ | 74, 76, 78, 80 | 105, 435, 1,305, 3,075 |
| $SO(5),Sp(2)$ | 92, 94, 96, 98 | 552, 1,656, 4,968, 10,488 |
| $G_2$ | 124, 126, 128, 130 | 1,560, 4,680, 14,040, 29,640 |

These counts are compatible with the [rank-one result on a particular three-colour pair](../su3_lower_20261224/README.md) and the [alternating exact ranks in specific two-orbit pairs](../root_collision_20261224/README.md).

Allowing dotted sources gives a stronger [single-weight bound](GROWTH.md). After removing both total derivatives and fixing the smallest right spin, the logarithm of the maximum second rank in one pair lies between positive multiples of $j^{2/3}$ for every sufficiently large level. At $SU(3)$ level 320, one pair already has at least 55,628 right-spin singlet images in this quotient. These are independent perturbative lifts. The counts include products and do not establish new primitive generators, untwisted anomalous dimensions or physical S-duality.

## Checks

[Multiplet test](TEST.md) · [Dotted test](JET_TEST.md) · [Derivative quotient test](DERIVATIVE_TEST.md) · [Checks and digests](receipt.txt)

Run with Python 3.11 or later, NumPy and python-flint. Keep assertions enabled.

~~~sh
python3 -B algorithms/collision_multiplets_20261224/check.py
~~~

The replay includes the earlier diagonal rows at the limiting lengths, an [independent coroot calculation](frames.py), [shift](origin.py) and [local division](graph.py) identities, [polarization](flavour.py), [level counts](levels.py), [Euler derivatives](jets.py) and [spin multiplicities](spin.py). The all-excitation, all-rank and growth statements use the analytic arguments linked above.
