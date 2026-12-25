# All $SU(3)$ jets through level 34

Use the [relative undeformed theory and gradings](../RANKS.md). At ordered dotted and flavour degrees $(n_+,n_-;\theta_1,\theta_2,\theta_3)$ write $d=n_++n_-+\theta_1+\theta_2+\theta_3$ and $j=2d+n_++n_-$. The length is $Y$ and the charge-conjugation sign is $C$. Stable counts classes in the image of the stable trace theory. Proper counts the image of products of two positive-degree classes. The last column quotients by proper products and both dotted translations together.

| $j$ | Ordered charges | Sign and length blocks | Nonzero | Finite cochains | Classical | Stable | Proper | Final quotient |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 34 | 1491 | 47334 | 11022 | 12554357832 | 36945498 | 36943779 | 36943548 | 1122 |
| 0 through 34 | 12425 | 326508 | 75830 | 26062232719 | 100995683 | 100991863 | 100986806 | 2490 |

At the new level $36945498-36943779=1719$ dimensions lie outside the stable image. There are eight new opposite-sign positions with total multiplicity nine before expansion into ordered weights.

* [Rational dimensions and product calculation](RANKS.md) and [execution record](receipt.txt).
* [Signed ranks](data/su3-34.json.gz), [Cartan columns](data/su3-34-cartan.jsonl.gz), [ordered weights](data/su3-34.csv.gz) and [totals](data/su3-34-summary.json). The first and second entries of each pair in `C` and `rank_by_sign` denote the positive and negative signs. The field `opposite` counts $C\ne(-1)^Y$.
* [Formal and physical partner calculation](PARTNERS.md), [all shifts](data/partners.csv) and [all physical matrices](data/physical-su3.csv.gz). The eight new second-order tests have nonempty targets. Six target restrictions are injective and the remaining two source copies are translations from lower levels. All second differentials vanish here. The [positive $G_2$ second differential](../../g2_d2_20261219/README.md) is in another group.
* The [unchanged programme](../../../research-roadmap/SCOPE.md) still requires the rest of the eleven-group census and the higher levels of the physical window.

## Reproduce

From this directory with Python 3.11 or later, NumPy, python-flint, a C++17 compiler and Accelerate or OpenBLAS, run

```sh
python3 -B -u run.py
```

[run.py](run.py) builds in a temporary directory with assertions enabled. It reconstructs 92 new diagrams and checks the previous 600 before expanding all ordered weights at the new cutoff. The old diagrams can contribute new weights. The two independent colour orders and both implementations are checked on DDD, GDD and FDCA. Default replay compares the decompressed records byte for byte. [census.py](census.py) checks saturation, every incidence rank, the dimensions of both images, the compact decompositions and the ordered charge counts.
