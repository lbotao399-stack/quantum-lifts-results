# A classical generator which becomes a divided product in $Sp(3)$

[Classical proof](RANKS.md) · [Divided products](RING.md) · [Native counts](data/sp3-levels.csv) · [Physical counts](data/marked-levels.csv) · [Reproduction log](receipt.txt)

We use the [relative jet complex](../../n4_d2_20261219/WARD.md) of undeformed $\mathcal N=4$ super Yang–Mills theory. The level is $j=2(E+J_L)$ for energy $E$ and left spin $J_L$. As in the [calculation through 29](../../so7_sp3_29_20261221/README.md), transposed Taylor row lengths are written $A=1,B=2,\ldots$ and the subscript counts letters.

At level 30 there is one new lowest copy,
$$
EEBB_{11}=(5,5,2,2)_{11}.
$$
It has ten components. Its classical dimension is one in Taylor multiplicity, with zero stable image, zero proper products and zero images under Taylor translations. It survives the state differentials. The [first coefficient](RING.md#the-three-pair-test) of a vanishing marked polynomial in $FFC_{12}$ generates it after one division by $\hbar$, the loop parameter. Its order in the quotient by regular marked expressions is exactly one.

| Count | At 30 | Through 30 |
|---|---:|---:|
| Nonzero native length blocks | 3,772 | 22,480 |
| Finite cochains | 2,737,599,628 | 5,012,692,884 |
| Classical cohomology and formal survivors | 8,210,142 | 20,623,082 |
| Stable image | 8,206,605 | 20,616,249 |
| Proper products | 8,206,824 | 20,607,057 |
| Outside the stable image | 3,537 | 6,833 |
| Outside both the stable image and proper products | 2,269 | 5,190 |
| Additional directions from one division | 2,988 | 5,963 |
| Marked span over the Laurent field | 8,209,593 | 20,622,212 |
| Outside that span | 549 | 870 |

These are dimensions including descendants. The independent lowest copies through 30 are $EBBB_9,CBBBB_9,ECCAA_{10},EEBB_{11}$. Their lowest components number $10+3+18+10=41$. The [full native expansion](data/sp3.csv.gz) distinguishes dotted translations from all Taylor translations.

The [physical charge table](data/marked.csv.gz) includes the unit and connected traces in the marked span. The [order table](data/orders.csv) resolves each possible positive coefficient of a constant relation. All 72,265 preceding native rows and every preceding physical charge agree with the earlier calculation. These are formal statements at the weak cusp. The orthogonal comparison at this level and a finite-coupling identification require separate calculations.

## Reproduce

Use Python 3.10 or later with assertions, NumPy, python-flint, C++20, patch, zlib, Accelerate or OpenBLAS. Work in this directory. The first two commands check the stored certificates. The remaining commands regenerate the endpoint calculation, the finite and diagonal ranks, three first coefficients and the bound on all further coefficients.

~~~sh
python3 -Bu verify.py
python3 -Bu marked.py
python3 -Bu replay.py
python3 -Bu finite.py
python3 -Bu remainder.py
python3 -Bu relations.py
python3 -Bu planes.py
~~~

[Per-type ranks](data/sp3.json.gz) · [Commuting evaluations](data/cartan.txt) · [Finite upper bounds](data/finite.txt) · [Section at 251](data/reduction-251.json.gz) · [Section at 239](data/reduction-239.json.gz)
