# Two more first images at $G_2$ level 31

[Earlier calculation](../README.md) · [First kernel](../ARROW.md) · [Native table](data/g2-31.csv.gz) · [Page ranks](data/pages.csv.gz) · [Verification](receipt.txt)

Use the [same relative complex and hypotheses](../ARROW.md) for undeformed four-dimensional $\mathcal N=4$ SYM. Write $j=2(E+J_L)$ for the level, with energy $E$ and left spin component $J_L$. The letters $A=1,B=2,\ldots$ encode transposed Taylor row lengths. The subscript counts letters in the cochain.

The [level-28 first image](../ARROW.md) gives two more maps at $j=31$. Each has multiplicity rank one. The full weight counts at this level are

| First differential | Number of pairs |
|---|---:|
| $ECCAA_{10}\to DBBBAA_{10}$ | 360 |
| $FCCAA_{10}\to EBBBAA_{10}$ | 180 |
| $EDCAA_{10}\to DCBBAA_{10}$ | 144 |
| $ECCBA_{10}\to DBBBBA_{10}$ | 12 |
| $ECCAAA_{10}\to DBBBAAA_{10}$ | 24 |

Thus $3\,742\,764-2(360+180+144+12+24)=3\,741\,324$ classes survive at this level. Including all earlier levels gives $10\,230\,364-2(450+720)=10\,228\,024$.

## One input with nonzero neighbours on both sides

Write $D_Y$ for the split by $Q_0$ on $Y$ letters. The entries below use the complete colour relations and both incident matrices. The cochain counts are checked by the [Weyl denominator](../../frontier_20261220/native_counts.py). The initial upper bound on cohomology is the cochain count minus the two ranks of unit minors.

| Diagram | Cochains at ten | $D_9$ | $D_{10}$ | Upper bound | Generated lower bound |
|---|---:|---:|---:|---:|---:|
| $ECCBA$ | 83,941 | 44,433 | 39,444 | 64 | 63 |
| $ECCAAA$ | 72,343 | 38,973 | 33,317 | 53 | 52 |
| $DBBBBA$ | 9,125 | 6,218 | 2,903 | 4 | 4 |
| $DBBBAAA$ | 12,087 | 8,377 | 3,706 | 4 | 4 |

In both output diagrams lengths nine and eleven vanish. This fixes their incident ranks. In both, the first of four independent generated columns translates the unique $DBBBAA_{10}$ class. The same nonvanishing follows from [Taylor lowering](../../su_windows_20261220/PROOF.md#taylor-lowering). All immediate lowerings of this class vanish. The added box is in row five, column two or in row seven, column one. The contraction scalars are
$$
12-(2-5)=15,\qquad 12-(1-7)=18.
$$
Simultaneous translation commutes up to sign with the ordered first kernel. By the [Taylor selection rule](../../n4_d2_20261219/WARD.md#relative-complex-nilpotence-and-the-page-map) each of the two projections of the translated image has a unique possible source. This gives a nonzero first differential from each source over the rationals.

At $ECCBA$ the three consecutive upper bounds at lengths nine, ten and eleven are $2,64,1$. Both $EBBB_9$ and $DCBB_9$ reach the first by vertical strips. Their translations are independent by the lowering argument. This fixes $D_9$ and permits pairing products against its annihilator. The 63 independent generated classes have vanishing first differential by the [protected-product hypothesis](../../pro_discovery_20261211/CARTAN_IMAGE_THEOREM.md). Thus
$$
63+1\le\dim H^{10}(ECCBA)\le83\,941-44\,433-39\,444=64 .
$$
This fixes $D_{10}$ **before** using the length-eleven product with a quadratic from $DCBBA_9$. The same count at $ECCAAA$ is $52+1=53$, with both neighbours zero. A modular zero of the first kernel is never used.

## Completeness

At length nine the five new copies have precisely the vertical strips of the two original classes. There is no smaller odd factor or length-one factor. All length-ten products are generated, since every possible factor has at most eight letters. At eleven the nine new copies come from the length-nine classes times quadratics and translates of these products. At every other new length the generated columns fill the upper bound. [The route checks](pages.patch) test the earlier inputs and the incoming rank before each use of the product minor. For the proper quotient retain the [primitive quadratic and sextic hooks](../RANKS.md#proper-products).

The only nonempty destinations from outside the generated span are the five first maps in the table. Each rank is bounded by one by the generated columns at the source. All have third row three. Higher orders require a third row of at least four. Every allowed order preserves level, including on higher weights, so the cutoff misses no incoming maps. This computation includes all first corrections in the ordered relative theory. It does not decide new product images after division by the coupling.

| Domain | Charges | Nonempty blocks | Classical | Generated | Proper products | Formal survivors |
|---|---:|---:|---:|---:|---:|---:|
| Through 30 | 7,364 | 21,566 | 6,487,600 | 6,478,749 | 6,472,306 | 6,486,700 |
| 31 | 1,050 | 3,972 | 3,742,764 | 3,736,128 | 3,737,202 | 3,741,324 |
| Through 31 | 8,414 | 25,538 | 10,230,364 | 10,214,877 | 10,209,508 | 10,228,024 |

The dotted-derivative quotient modulo proper products has dimension $10\,230\,364-10\,209\,508-4\,530\,185+4\,517\,802=8\,473$. After the first maps the leading generated span has dimension $10\,214\,877-1\,170=10\,213\,707$. The 14,317 components outside this last span include translates and products.

## Replay

Use Python 3.11 or later with assertions, C++17, patch and Accelerate or OpenBLAS. The audit reads the [first field and representatives](data/g2-31.json.gz), [second field](data/g2-31-239.json) and [new second-field routes](data/routes-239.json.gz). It verifies all 466 diagrams, compares every earlier native row, reconstructs 101,339 native blocks and checks both endpoint characters. The decisive replay rebuilds the two new source and target diagrams with all their subdiagrams at both primes. The full replay rebuilds all 466 in both fields.

~~~sh
python3 -BS verify.py audit
python3 -Bu verify.py decisive
python3 -Bu verify.py full
~~~

The [independent first-kernel check](../control.py) at the original source remains part of the earlier package.
