# A three-colour second differential at level 74

[Question fixed before the tests](TEST.md) · [Degrees at the origin](ORIGIN.md) · [Diagonal matrices](WALLS.md) · [Direct term required for closure](DIRECT.md) · [Earlier proof at level 100](../su3_collision_20261224/README.md) · [Replay](receipt.txt)

Use the ordered relative complex of undeformed four-dimensional $\mathcal N=4$ $SU(3)$ Yang–Mills with the [same supercharge and product hypotheses](../su3_window_20261221/RANKS.md#formal-differentials). At every integer $k\ge11$ there is a **nonzero second differential** in the full weight pair
$$
 (10+k,8,8;0,0)_{13+k}\longrightarrow (8+k,6,6;2,2)_{12+k},
 \qquad j=52+2k .
$$
The entries count the three flavours and two dotted orders. Subscripts count letters. At $k\ge17$ the complete rank is **one**, including both charge conjugations. These bounds improve the earlier sufficient value $k=24$. The minimum remains open.

| Level | Scope | Classical source $E_1$ | After $d_1$ | After $d_2$ |
|---:|---|---:|---:|---:|
| 74 | $C=-1$ | 125 | 91 | at most 90 |
| 80 | both signs | 1,477 | 1,443 | at most 1,442 |
| 86 | both signs | 1,857 | 1,823 | 1,822 |
| 100 | both signs | 2,744 | 2,710 | 2,709 |

Here $C$ is charge conjugation by minus transpose. At level 74 the arrow is $(21,8,8;0,0)_{24}\to(19,6,6;2,2)_{23}$. This is a polynomial class at the origin. No new primitive generator is inferred. At $k\ge15$ a [product construction](DIRECT.md) forces the direct term $Q_2$ to be present for closure, although its value on the detector is zero.

## Lifting the source directly

Let $\rho$ restrict three colours to the traceless two-colour block and its centre. The central first scalar is $t\,\operatorname{diag}(1,1,-2)$. Let $v=((w_2)^1)^2 O_1$ be the [two-graviton input](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/80e37571ef9e3e5f15d2292c3cfa5f3610c4165a/subject/physics/bps/tower/second.md) after cycling the flavours, with $O_1$ the first excited primary. Solve
$$
 Q_0 U=0,\qquad \rho U-q_0 H=t^k v,\qquad C U=(-1)^k U .
$$
Here $Q_0,q_0$ are the classical splits on three colours and the block. Use the rational matrix-entry order and free-coordinate choice in the [earlier construction](../su3_collision_20261224/README.md#representatives-and-correction-freedom) on this system. There is no division by a background. Lifting the already dressed block avoids having to extend the undressed primary at a still smaller first charge.

Here are the comparison bounds proving consistency and controlling every required image. Write $G$ for the original complex, $L$ for the block, and $F$ for the [cone matching the diagonal restrictions](../su3_collision_20261224/POLYNOMIAL.md#restriction-and-the-three-eigenvalue-choices). Use $h=Y-\theta_1$ for cochain degree. All complexes have the same comparison on the punctured scalar base in the sense that $G\to F$ is an isomorphism on its hypercohomology there. The block $L$ alone need not give this isomorphism.

On any one of the complexes the polynomial-to-open map at degree $h$ is injective if the shifts in degree $h-2$ are at most $\theta_1+4$. Surjectivity uses $h-1$ instead. The [reduced shift proof](ORIGIN.md) gives the following sufficient bounds for $G$ on the right-spin singlets. Full spin-zero projection is allowed since the source is undotted and all arrows are equivariant. The $F$ bounds include $L$ and use the earlier cochain estimate sharpened by [enumerating slot weights](shifts.py).

| Role | $h$ | $\theta_1+4$ | $G$ injection | $G$ surjection | $F$ both |
|---|---:|---:|---:|---:|---:|
| Source | 3 | $k+14$ | 27 | 25 | 20 |
| First image | 4 | $k+13$ | 27 | 24 | 22 |
| First correction | 3 | $k+13$ | 29 | 27 | 22 |
| Second image | 4 | $k+12$ | 29 | 26 | 24 |

For the sign $C=(-1)^k$ the source and first image have $C\ne(-1)^Y$. In this sign there is no source injection obstruction in degree $h-2=1$, and the first-image injection bound drops from 27 to **21**. Indeed only the incoming Lie algebra cohomology terms in the [second filtration](ORIGIN.md#computing-lie-algebra-cohomology-first) can have this sign. Negative powers of the scalar generators retain the relation between degree and sign.

The [diagonal tests](WALLS.md) remove the kernel of $H^h(F)\to H^h(L)$ at the source and first image for every $k\ge11$ in the required spin. The image consists exactly of classes with Weyl-compatible diagonal data by the cone sequence. It follows that:

* At $k\ge11$ all compatible block sources extend. On the chosen sign the source and first image inject. In particular $t^k v$ extends, since the simple block has odd length and hence zero diagonal. The sign projection preserves it.
* At $k\ge13$ the source injects in both signs. At $k\ge14$ the first image does too.
* At $k\ge17$ all four rows satisfy both bounds in both signs. The preceding diagonal quotient for the second image also vanishes. For the first correction the image contains every class with compatible diagonal.

## Lower and upper ranks

The [polynomial filtered restriction](../centralizer_20261222/RANK.md) induces ordinary restriction on the first page. The block first differential kills $t^k v$, so injectivity on the first image gives $d_1[U]=0$. No positive-order input reaches an undotted class. The [complete block count](../su3_collision_20261224/README.md#full-source-and-both-incident-first-maps) applies already at $k=11$. The smallest exponent of the central scalar in the 125 odd block sources is $k-2$. There are 90 threshold classes, 34 independent first images and the single positive excitation with two gravitons. All even block sources are completed products, so the first rank on the full source is 34 for $k\ge14$.

For the first correction use any $X$ solving $Q_0 X=-Q_1 U$, including arbitrary addition of a classical cycle. The [two-equation functional](../su3_collision_20261224/REVIEW.md#two-equations-in-three-colours) kills every classical boundary and every first image and gives, in the same divided jets and fundamental trace,
$$
 \Lambda Q_2 U=0,\qquad
 \Lambda Q_1 X=8\cdot247726080=1981808640 .
$$
Here the specified restricted class has coefficient one, whereas the discriminant product in the earlier calculation has coefficient $324^2$. No supercharge coefficient changed. Nilpotence gives $Q_0(Q_2U+Q_1 X)=0$ and $Q_1(Q_2U+Q_1 X)=-Q_0(Q_3 U+Q_2 X)$. Thus the nonzero pairing is on $E_2$. The first equality alone does not assert vanishing of the direct operator.

To see the upper bound for $k\ge17$, the second image injects even **after quotienting by all first images**. Indeed if its restriction is $d_1\xi$, take $\xi$ in spin zero by averaging. By the first-image row of the diagonal tests, one can subtract a completed block product combination from $\xi$ to make its diagonal Weyl invariant. Lift the result by the first-correction comparison. Its first differential has the required restriction and hence equals the original class by injectivity. This is the [full quotient argument](../su3_collision_20261224/WALLS.md#injectivity-on-the-second-target). Every threshold and even class therefore has zero second image. Only the detected class remains.

Finally the [classical dimension formula](../su3_collision_20261224/DIMENSIONS.md) holds at $k\ge13$, since the comparison and the two undotted diagonal tests now apply there. In both signs together it gives
$$
 \dim E_1=\frac{21200+760(k-24)+2(-1,3,-2)_{k\bmod 3}}6-789 .
$$
The [count check](shifts.py) repeats the weight extraction down to the new bounds. For higher $k$ the free central exponent increases, the diagonal deficit has stabilized and the scalar character is affine with the indicated period-three term.

## Replay

Use Python 3.11 or later with NumPy, python-flint and assertions enabled. The checks import the immutable three-colour inputs in the adjacent directory.

~~~sh
python3 -B algorithms/su3_lower_20261224/check.py
~~~

[Shift check](shifts.py) · [Weyl matrices](walls.py) · [Original block input hashes](../su3_collision_20261224/inputs.sha256)
