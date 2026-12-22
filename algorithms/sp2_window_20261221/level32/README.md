# Rank two at level 32

[Classical and first ranks](RANKS.md) · [Cartan test](CARTAN.md) · [All products](PRODUCTS.md) · [Physical partners](PHYSICAL.md) · [Through 31](../README.md)

The Lie algebras of $SO(5)$ and $Sp(2)=USp(4)$ are isomorphic. Through level $j=2(E+J_L)=32$, with cusp energy $E$ and left spin $J_L$, the two defining traces have **49,962,625 common Laurent relations**. Their [regular lattices](divisors/README.md) have 35,637 simple poles, 25,400,809 units and 35,637 simple zeros under the identical-label map. The first 36 common divisions occur at 32. The [first differential](RANKS.md#the-translated-first-image) pairs 18 more components. There is no higher state differential in this window.

| Dimensions with the unit in cohomology | At 32 | Through 32 |
|---|---:|---:|
| Charges | 1,218 | 9,632 |
| Native blocks | 18,270 | 119,609 |
| Nonempty cohomology blocks | 4,635 | 30,449 |
| Finite cochains | 4,055,940,639 | 8,068,239,489 |
| Classical cohomology | 9,372,753 | 25,476,393 |
| Stable image | 9,355,710 | 25,436,435 |
| Classical proper products | 9,369,339 | 25,458,259 |
| Quotient by proper products and dotted translations | 501 | 3,990 |
| Formal survivors | 9,372,717 | 25,476,343 |
| Laurent marked image | 9,371,226 | 25,472,083 |
| Quantum fortuitous | 1,491 | 4,260 |

A quantum fortuitous class is counted in the quotient by all completed scalar multiplets and their marked products over the Laurent field of the loop parameter $\hbar$. Allowing products with other survivors accounts for 120 of the 4,260 dimensions. In the [new length-ten space](CARTAN.md) the stable, proper and full ranks are $36,37,38$. Even the last direction has nonzero Cartan restriction modulo the preceding 37. It supplies 15 independent components outside all products.

[Native blocks](data/sp2-32.csv.gz) · [Routes, representatives and duals](data/sp2-32.json.gz) · [Classical totals](data/sp2-32-summary.json) · [Levels](data/levels.csv) · [Survivors by weight](data/physical.csv.gz) · [Proper products by weight](data/proper.csv.gz)

## Replay

Use the [parent dependencies](../README.md#replay) with assertions enabled. Run one calculation at a time in this directory. The last command builds both complete finite-colour tables from scratch. The preceding checks can run independently on the committed files.

~~~sh
python3 -Bu rebuild.py --audit
python3 -Bu checks.py
python3 -Bu mixed32.py
python3 -Bu first32.py
python3 -Bu restriction.py
python3 -Bu checks.py --planes
python3 -Bu rebuild.py
~~~

| Calculation | Results |
|---|---|
| Independent root and weight expansion | [native.txt](native.txt) |
| Full state and product tables | [combined.txt](combined.txt) |
| Length induction, shifts, compact charges | [checks.txt](checks.txt) |
| First map with both translations | [first32.txt](first32.txt) |
| Full restriction with four controls | [restriction.txt](restriction.txt) |
| Common relations in two independent bases | [planes.txt](planes.txt) |
| Products outside the marked image | [mixed32.txt](mixed32.txt) |

The two original tests are [the translated state and proper quotient](../NEXT.md) and [the second divisions and Cartan restriction](TEST.md). The statements on states and products use the ordered relative differential and the marked Ward identities. The [weak-end argument](PHYSICAL.md) specifies additional physical assumptions.
