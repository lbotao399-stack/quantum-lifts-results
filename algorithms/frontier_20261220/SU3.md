# All relative $SU(3)$ jets through level 32

[Registration](REGISTRATION.md) · [controls](BASELINE.md) · [measurements](replay.txt) · [all weights](data/su3-32.csv.gz) · [ranks and representatives](data/su3-32.json.gz) · [levels](data/su3-32-summary.json) · [Cartan witnesses](data/su3-32-cartan.jsonl.gz) · [second prime](data/su3-32-239.json)

In the [registered grading](REGISTRATION.md) write $Y$ for the number of letters, $d$ for total Taylor degree, $t$ for the transposed Taylor diagram and $C$ for charge conjugation by minus transpose. Stable means the image of stable trace cohomology. Proper products have two positive-degree cohomology factors. The last column divides classical cohomology by their sum with the images of both dotted translations.

| $j$ | Charges | Length and sign blocks | Nonzero | Finite cochains | Classical | Stable | Proper | Last quotient |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 31 | 1050 | 30408 | 7008 | 1749747906 | 9508926 | 9508638 | 9508344 | 144 |
| 32 | 1218 | 36540 | 8454 | 3389472201 | 15005595 | 15005109 | 15004815 | 261 |
| 0 through 32 | 9632 | 239218 | 55514 | 6970706883 | 40460461 | 40459246 | 40454762 | 822 |

The two added levels give $288+486=774$ dimensions outside the stable image. At level 32 the quotient by the stable image and translations has dimension 264. Dividing by proper products and translations gives 261. The reason is the extra product at length nine computed below.

## Rational ranks

Use the [finite-colour and Taylor construction](../su_windows_20261220/PROOF.md#complete-character-and-finite-relations) for all 542 diagrams with $t_4\le2$ and $2d+|t_{>3}|\le32$, including the empty diagram. At prime 251 split the colour path spaces by conjugation at each length. [tables.py](tables.py) and [unitary.py](unitary.py) impose the two independent character counts on every frame. In [differential.cpp](differential.cpp) terms with identical input, output and prefix map are added in the remaining tensor factor before acting on a matrix. A retained entry contains every such summand. If the space bound is exceeded, recompute the complete entry. [field.cpp](field.cpp) uses the [bounded integer products and triangular solves](G2.md#exactness-over-the-rationals). The [filtered elimination](../su_windows_20261220/PROOF.md#filtered-elimination) includes the last split and checks the representative and dual equations against the full maps. Prime 239 uses unfiltered matrices, reversed colour paths and boundary-first elimination of all generated columns on 170 diagrams with 1771 length positions. The signed tests below add specific diagrams separately.

For each length and sign subtract the two incident modular ranks from the cochain count. This gives a rational upper bound by the [unit-minor lifting argument](../su_windows_20261220/PROOF.md#differential-matrices). Except at the five positions in the following table every bound with $C\ne(-1)^Y$ vanishes. The classical differential preserves $C$. At a fixed diagram and sign with no exception the Euler sum forces all bounds to be attained, including those at the ordinary sign.

| $t$ | $Y$ | $C$ | Opposite sign calculation | Dimension at $C=(-1)^Y$ |
|---|---:|---:|---:|---:|
| $(7,4,4)$ | 10 | $-1$ | $2896-1073-1822=1$ | 4 |
| $(5,4,4,2)$ | 10 | $-1$ | $28106-14226-13879=1$ | 25 |
| $(8,4,4)$ | 10 | $-1$ | $2720-748-1971=1$ | 7 |
| $(8,4,4)$ | 11 | $+1$ | $4938-1920-3017=1$ | 7 |
| $(7,5,4)$ | 10 | $-1$ | $6664-2080-4583=1$ | 11 |

On these four diagrams [cartan.py](cartan.py) and [cartan.cpp](cartan.cpp) evaluate the products of the polarized quadratic and cubic and their Taylor translates on commuting Cartan letters. Concretely the two-dimensional reflection representation of the Weyl group has rotation weights $1,-1$ modulo three. Reflection exchanges the two weight lines. Its tensor square decomposes into the trivial line, the reflection representation and the sign line. The inclusions in the code are the two mixed tensors with plus and minus signs and the two pure tensors in reverse weight order. The norm divisors are powers of two. The resulting invariant tensor coordinates extend scalars if necessary. Matrix rank is unchanged by field extension. The two generating invariant lines are the restrictions of the two basic traces by Chevalley restriction. The coordinates of a nonzero generator on one of these lines do not affect ranks.

All boundaries restrict to zero. A nonzero minor of these evaluation columns gives a rational lower bound before any cohomology representative is lifted. [verify_su.py](verify_su.py) checks that this bound equals the ordinary-sign upper bound at **every** length of the four diagrams. The Euler sum in each sign then gives precisely one class at each listed exceptional position. All rational dimensions and hence all incident ranks are fixed. The free entries of the modular representatives and duals now lift by solving on the same pivot minors. The representatives in `complement` pair to the identity against `dual` modulo 251. The rational lift of the stable columns follows by induction from the specified parents, using the scalar quotient at $Y=d$.

## Stable image and proper products

In transposed coordinates the [connected trace calculation](../su_windows_20261220/PROOF.md#rational-ranks-and-stable-columns) gives the hook $(Y,1^{d-Y})$ for $Y\ge2$. The translation of the polarized scalar trace generates it. Cayley–Hamilton reduces all traces with $Y>3$ to proper products before translation. Translation acts by the graded Leibniz rule. Thus every stable column is generated by Taylor translation and multiplication by a quadratic or cubic. The stable quotient by products consists of one copy at each hook with $Y=2,3$, and the unit.

There are nine extra copies at $Y=7$. The table gives the stable rank before the extra copy.

| $t$ | Stable | $t$ | Stable | $t$ | Stable |
|---|---:|---|---:|---|---:|
| $(2,2,2,2,2)$ | 0 | $(3,2,2,2,2)$ | 3 | $(2,2,2,2,2,1)$ | 0 |
| $(3,3,2,2,2)$ | 8 | $(3,2,2,2,2,1)$ | 6 | $(2,2,2,2,2,1,1)$ | 0 |
| $(3,3,3,2,2)$ | 12 | $(3,3,2,2,2,1)$ | 20 | $(3,2,2,2,2,1,1)$ | 12 |

At $(2,2,2,2,2)$ the negative sign gives $68-42-25=1$. Only length-two stable factors fit under this first row, and they cannot give length seven. Every lowering has zero image modulo stable classes. The [Taylor lowering identity](../su_windows_20261220/PROOF.md#taylor-lowering) therefore supplies one independent direction modulo stable classes on each allowed vertical strip. These are exactly the nine shapes in the table, including the starting shape. The stable lower bounds fill the rest. A proper product here has factors of length at most five, all stable. At the five opposite-sign exceptions all factors have ordinary sign, since the first opposite sign is at length ten and there is no length-one invariant. Their products cannot have opposite sign.

### The additional product at $(4,3,3,2,2)$

At $Y=9,\ C=-1$ the full dimension is
$$
24356-12847-11459=50 .
$$
The stable rank here is **49**. For the upper bound, keep each possible last operation on a stable parent as a separate formal coordinate. The preceding operations land in strict subdiagrams. Their stable ranks have already been proved, and [the Cartan matrices](maps.cpp) have precisely those ranks there. Hence the matrices of all preceding operators in these coordinates are the actual stable operator matrices. A rational minor on each Cartan frame is a unit at 251. The last step is free of any assumption of injectivity at the destination.

In [relations.py](relations.py) the operation labels 1, 2 and 3 mean an odd Taylor translation and the two even multiplication operators, respectively, in execution order. Retain all branches for the new boxes. A horizontal strip has constant symmetric covector in the chosen tableau coordinates. Adjacent exchanges use the axial distance of the two boxes as in [slots.cpp](slots.cpp). Reordering the arguments before adding the branches thus gives relations on the 143 formal coordinates. The following are identities before evaluation on the Cartan.

* Two translations anticommute. The quadratic and cubic multiplications commute, including distinct polarizations of the same invariant.
* Commuting a translation with multiplication gives multiplication by the translated invariant. Symmetrization over all its new slots vanishes because the translated basic hook has an exterior pair.
* The graded commutator of one or two translations successively with multiplication is again multiplication. It commutes with either even multiplication. In particular the bracket of the second odd translation with the first odd commutator uses a plus sign.

The computed ranks of the accumulated relations are

| Operation labels | 11 | 22 | 23 | 12 | 13 | 122 | 123 | 1133 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Rank | 7 | 18 | 27 | 50 | 54 | 78 | 93 | 94 |

Thus the stable rank lies between the Cartan minor 49 and $143-94=49$. No assertion that a zero modular determinant vanishes over the rationals is needed. The final proper column comes from the ninth parent column at $(3,3,2,2,2)$, $Y=7$, multiplied by the polarized quadratic. The selected branch adds the two horizontally separated boxes in rows one and three. At 239 [verify_product.cpp](verify_product.cpp) directly adjoins all 144 columns to the $24356$ by $20845$ incoming matrix. The outgoing matrix kills this entire array. The successive ranks are $12847$, $12896$, $12897$, and $12897+11459=24356$. This verifies the extra product independently of the 251 pairing and the formal upper bound.

At every remaining position the stable lower bound exhausts the full multiplicity. [manifest.py](manifest.py) expands all five labels. [audit.py](audit.py) checks the ordinary weights by power sums and finite cochains by the [ordinary and twisted Weyl denominators](verify_su.py). The [two dotted parent identities](../su_windows_20261220/PROOF.md#dotted-derivatives-and-their-intersections) on the full spaces, subspaces and quotients give the derivative ranks and intersections. Every one of the earlier 424 diagrams and 5162 length positions agrees with the frozen control.

## Perturbative cutoff

Assume the [ordered kernels and Taylor identities](../n4_d2_20261219/WARD.md), the closed graviton completions, marked product and [Cartan image theorem](../pro_discovery_20261211/CARTAN_IMAGE_THEOREM.md). The stable image then has no outgoing differential. At order $r>0$, the highest weight has to supply $r$ copies of each flavour below the first two dotted rows of the untransposed diagram. Equivalently $t_3\ge r+2$. The first three entries of $t$ decrease by $r$ and $r$ new twos are appended. Length becomes $Y+1-r$, with $C$ unchanged. [targets.py](targets.py) checks every extra multiplicity. The eight length-seven shapes with third row two have no allowed order. The remaining possibilities are

| Source $t$ | $Y$ | Sign | Order-one target and dimension | Order-two target and dimension |
|---|---:|---:|---|---|
| $(3,3,3,2,2)$ | 7 | $-$ | $(2,2,2,2,2,2)$, 0 | excluded |
| $(4,3,3,2,2)$ | 9 | $-$ | $(3,2,2,2,2,2)$, 0 | excluded |
| $(7,4,4)$ | 10 | $-$ | $(6,3,3,2)$, 0 | $(5,2,2,2,2)$, 18 |
| $(5,4,4,2)$ | 10 | $-$ | $(4,3,3,2,2)$, 0 | $(3,2,2,2,2,2)$, 0 |
| $(8,4,4)$ | 10 | $-$ | $(7,3,3,2)$, 0 | $(6,2,2,2,2)$, 58 |
| $(8,4,4)$ | 11 | $+$ | $(7,3,3,2)$, 0 | $(6,2,2,2,2)$, 28 |
| $(7,5,4)$ | 10 | $-$ | $(6,4,3,2)$, 0 | $(5,3,2,2,2)$, 96 |

The fresh Cartan evaluation ranks on the four nonzero targets are respectively $18,58,28,96$. Since $d_1=0$ throughout and the image of $d_2$ restricts to zero there, $d_2=0$ on the full second page. No higher order is allowed on the extra classes. The weight $j$ is preserved, so this list controls the incoming maps as well. The conclusion is confined to the relative perturbative complex.

## Matched resources

The [final cold receipts](replay.txt) include compilation, the entire lower window, all independent checks and a separately compiled verification of the twelve possible targets. Each group's two new levels and all dependencies fit inside both of its [frozen totals](BASELINE.md).

| Group | Levels before and after | Before CPU seconds | After CPU seconds | Before peak bytes | After peak bytes |
|---|---|---:|---:|---:|---:|
| $SU(3)$ | 30 to 32 | 3111.40 | $2483.58+54.93+9.88+0.79=2549.18$ | 4652679168 | 3839492096 |
| $G_2$ | 23 to 25 | 52.01 | $36.51+2.76=39.27$ | 229261312 | 189972480 |

The [original exceptional run](G2.md) and the repeat with the final common code agree at both primes. Reproduce from this directory with assertions enabled, NumPy and python-flint installed for the child processes, a C++17 compiler and Accelerate or OpenBLAS.

```sh
set -e
python3 -B -S -u run.py SU3
python3 -B -S -u targets.py
python3 -B -S -u run.py G2
```
