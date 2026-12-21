# A first differential at level 28 in $G_2$

[Prediction](REGISTRATION.md) · [Classical ranks](RANKS.md) · [First image](ARROW.md) · [All charges](data/pages.csv.gz) · [Checks](receipt.txt)

Use the [ordered relative complex](../n4_d2_20261219/WARD.md) of undeformed $\mathcal N=4$ SYM. The level is $j=2(E+J_L)$ for energy $E$ and left spin component $J_L$. Include all jets, lengths and weights through $j=30$. Encode transposed Taylor row lengths by $A=1,B=2,\ldots$ and give the number of letters as a subscript. Exactly three multiplicity maps on classical cohomology are nonzero. Each has rank one.

| Source of $d_1$ | Target | $j=28$ | $j=29$ | $j=30$ |
|---|---|---:|---:|---:|
| $ECCAA_{10}$ | $DBBBAA_{10}$ | 18 | 108 | 270 |
| $FCCAA_{10}$ | $EBBBAA_{10}$ | 0 | 0 | 30 |
| $EDCAA_{10}$ | $DCBBAA_{10}$ | 0 | 0 | 24 |

The entries count components with multiplicity. Under the closed-generator and ordered-action assumptions in [the first-image proof](ARROW.md), all higher differentials vanish here. The dimension after these maps is
$$
6\,487\,600-2(18+108+270+30+24)=6\,486\,700.
$$

| $j$ | Charges | Nonzero classical blocks | Classical | Generated | Proper products | Survivors |
|---|---:|---:|---:|---:|---:|---:|
| [Through 25](../frontier_20261220/G2.md) | 3,488 | 8,417 | 626,356 | 626,230 | 622,250 | 626,356 |
| 26 | 615 | 1,893 | 382,011 | 381,687 | 381,183 | 382,011 |
| 27 | 660 | 2,114 | 607,318 | 606,598 | 605,954 | 607,318 |
| 28 | 780 | 2,553 | 962,586 | 961,197 | 960,639 | 962,550 |
| 29 | 840 | 2,946 | 1,519,938 | 1,517,544 | 1,517,064 | 1,519,722 |
| 30 | 981 | 3,643 | 2,389,391 | 2,385,493 | 2,385,216 | 2,388,743 |
| Through 30 | 7,364 | 21,566 | 6,487,600 | 6,478,749 | 6,472,306 | 6,486,700 |

The generated column counts classical products of the degree-two and degree-six invariant rows and their translates, including the unit. Proper products require two positive factors and allow arbitrary classical classes. After dividing out proper products and the two dotted derivatives the classical dimension is 6,217. After the first differential the leading generated span has dimension $6\,478\,749-450=6\,478\,299$. The remaining 8,401 components include ten from $EBBBB_{10}$. Determining the image of quantum products after division by powers of the coupling requires an additional calculation.

The [second differential requiring $Q_2$](../g2_d2_20261219/README.md) occurs at level 36, outside this window.

## Replay

Use Python 3.11 or later with NumPy and python-flint, C++17 with Accelerate or OpenBLAS, and `patch`. Run from this folder with assertions enabled.

~~~sh
python3 -Bu run.py audit
python3 -Bu run.py decisive
python3 -Bu control.py
python3 -Bu run.py full
~~~

`audit` checks the [native table](data/g2-30.csv.gz), [Taylor data and duals](data/g2-30.json.gz), [second field](data/g2-30-239.json), [level totals](data/g2-30-summary.json) and [survivors](data/pages.csv.gz). The charge columns are the two dotted counts, three flavour counts, length and conjugation, in that order after the level. The two first ranks are outgoing and incoming at their own weights, labelled `d1_out` and `d1_in`.

`decisive` rebuilds the 109 diagrams below the two ends of the first arrow and $EBBBB$, including both endpoints. `control.py` constructs a different cycle using the [Python tensor paths](../g2_d2_20261219/first_order.py) and checks the image with FLINT. `full` instead rebuilds all 424 diagrams in both fields and includes the decisive tests and audit. The [patch](window.patch) applies only to temporary copies of the [earlier computation](../frontier_20261220/G2.md).
