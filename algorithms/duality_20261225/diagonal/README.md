# A two-loop lift at level 70 in three colours

[Formal setting](../README.md) · [Scalar origin](ORIGIN.md) · [Exact second rank](PRODUCTS.md) · [Both signs](ORDINARY.md) · [The fifteen-plet](FIFTEEN.md) · [First-image comparison](DESCENT.md) · [Two-root calculation](BLOCK.md) · [Cartan test of quantum fortuity](THRESHOLD.md) · [Replay](checks.txt)

In the [ordered relative complex](../../su3_window_20261221/RANKS.md#formal-differentials) of four-dimensional $\mathcal N=4$ $SU(3)$ Yang–Mills, the [open pair](../../su3_edge_20261224/EARLIER.md) has a nonzero second differential
$$
 (19,8,8;0,0)_{22}\ \xrightarrow{\ d_2\ }\ (17,6,6;2,2)_{21},
 \qquad C=-1,\qquad j=70 .
$$
Here the three flavour counts are followed by the two dotted orders, the subscript counts letters and $C$ acts by minus transpose. The level is $j=2(E+J_L)$ in [physical charges](../../../guide/duality.md). The **entire negative-sign source** has ranks 34 and 1 at the first two orders. Its dimensions are $125,91,90$ on the first three pages. All 90 threshold products survive to every order by the [product calculation](PRODUCTS.md). [Including both signs](ORDINARY.md) the dimensions are $844\to810\to809$, with 719 stable directions. This gives rank one at the specified pair at every even level starting at 70 by the [earlier tail calculation](../../quantum_fortuity_20261224/PAIR.md).

At level 68 the [scalar-origin calculation](ORIGIN.md) gives a 124-dimensional positive-sign source, one short of the unrestricted block. The [level-38 fifteen-plet](FIFTEEN.md) supplies the last of 89 polynomial threshold survivors. Together with 592 stable directions this gives 681 survivors out of 716 across both signs.

## The source and its obstruction

Choose a positive excitation $m$ of the [two-colour primary](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/80e37571ef9e3e5f15d2292c3cfa5f3610c4165a/subject/physics/bps/tower/README.md#the-primary) $O_m$, and put $b=6+2m$, $k=2b-7$. In the two-colour block with free centre let $t$ be the first scalar along $\operatorname{diag}(1,1,-2)$ and $w=(w_2)^1$ the first simple graviton. By [polynomial extension](../../su3_edge_20261224/EXTENSION.md) at first count $3b-5$, there is a polynomial classical cycle $U$ with
$$
 \rho_0[U]=t^k w^2 O_m,\qquad C=(-1)^k.
$$
Here $\rho_0$ is ordinary restriction in classical cohomology. The simple length $11+2m$ is odd, so the diagonal vanishes. Choose the source flavour highest by equivariant splitting on the finite undotted charge spaces.

For $Q_i$ the coefficient at order $i$ in the ordered supercharge, the first equation is $Q_0X=-Q_1 U$. Its restriction to the block is solvable by the [two-graviton theorem](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/80e37571ef9e3e5f15d2292c3cfa5f3610c4165a/subject/physics/bps/tower/dressing.md). An obstruction could still come from the preceding diagonal quotient in the [polynomial comparison](../../su3_collision_20261224/POLYNOMIAL.md). We compute it by the following steps.

1. The [first-order descent identity](DESCENT.md#the-class-in-the-preceding-diagonal) expresses the entire remaining obstruction in terms of the **corrected Cartan value of the block solution**. It is independent of the polynomial extension.
2. For the last odd translate of $w^2O_m$, two independent polynomials of 74 terms [cancel exactly](BLOCK.md#the-cancellation). Undoing the translations proves zero corrected value modulo classical restrictions for $m\ge2$.
3. At $m=1$ the remaining terms come from the threshold $O_0$. Its own [corrected diagonal is nonzero](THRESHOLD.md). At the required weight all 90 threshold contributions have [zero image in the comparison](DESCENT.md#the-90-threshold-inputs). This proves the first equation also at $m=1$.

The [second-differential detector](../../collision_multiplets_20261224/PRODUCT.md#direct-contribution-and-numerical-detector) on the pure $t^k$ coefficient of the filtered restriction now applies. On the second page this restriction acts by the map induced from $\rho_0$. The two-colour coefficient has nonzero $d_2$ modulo **all** first images by the [block theorem](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/80e37571ef9e3e5f15d2292c3cfa5f3610c4165a/subject/physics/bps/tower/second.md). At $m=1$ the detector in the fundamental trace convention gives $1\,981\,808\,640$ for coefficient one. This proves
$$
 \begin{aligned}
 [Q_1U]&=0,\qquad [Q_2U+Q_1X]\ne0\text{ on }E_2,\\
 (k+b+2,b,b;0,0)_{k+b+5}
 &\longrightarrow (k+b,b-2,b-2;2,2)_{k+b+4},\\
 j&=40+12m+2k=50+20m .
 \end{aligned}
$$
In particular the levels are $70,90,110,\ldots$. No minimum over all operators is inferred. The [direct cubic at 72](../../su3_edge_20261224/CUBIC.md) tests the additional assertion $Q_0Q_2U\ne0$ on specified factored representatives. The argument here detects the sum of the direct and iterated terms.

## Polarization

At fixed $m$ allow $k\ge 2b-7$, using the [previous extension](../../su3_residue_20261224/FIRST.md) at the next degree. The [independent spectator argument](../../collision_multiplets_20261224/FLAVOUR.md#independent-spectator-flavours) applies with starting degree $\kappa=2b-7$. At $k=\kappa,\kappa+1$ the common flavour orbit gives $\binom{k+4}{2}$ images. At $k\ge\kappa+2$ independent central polarizations give $6\binom{k+2}{2}$. The pure spectator coefficient is an actual power times the simple two-graviton class, with no extra term in either flavour factor. The published argument for the additional scalar products and for odd translations therefore carries over.

| $m=1$ | $k$ | Independent second images before translations |
|---:|---:|---:|
| 70 | 9 | 78 |
| 72 | 10 | 91 |
| 74 | 11 | 468 |
| 76 | 12 | 546 |

Each row gives further factors $3,3,1$ at level increments $2,4,6$. The [separate direct test at 76](../finite/TWO.md) still applies to its specified products.

## Replay

Run with Python 3.11 or later, NumPy, python-flint and assertions enabled from this directory.

~~~sh
python3 -Bu check.py
python3 -Bu cone.py
set -eo pipefail
for name in origin products fifteen
do
    echo "$name.py"
    python3 -Bu "$name.py"
done | diff -u endpoint.txt -
~~~

[check.py](check.py) uses only the standard library and [the component rules](components.py). [cone.py](cone.py) regenerates the three-colour matrices. [checks.txt](checks.txt) gives their deterministic output. The [additional output](endpoint.txt) checks both source dimensions, the products and the discriminant. The optional [readback](extract.py) compares the supplied diagonal polynomial with the pinned diagram calculation using that repository's dependencies. The second differential and the existence of the block primitive use the linked tower theorems.
