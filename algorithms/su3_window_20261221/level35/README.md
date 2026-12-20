# All $SU(3)$ jets through level 35

Use the [relative complex and native order](../RANKS.md) of undeformed four-dimensional $\mathcal N=4$ super Yang–Mills. The ordered weight gives two dotted degrees $n_+,n_-$ followed by three flavour degrees $\theta_1,\theta_2,\theta_3$. For their sum $d$ the physical level is $j=2d+n_++n_-$. Split each weight by length $Y$ and charge-conjugation sign $C$. The two images are the specialization of stable traces and the span of products of positive-degree classes. The last column removes proper products and both translations together.

| $j$ | Ordered charges | Sign and length blocks | Nonzero | Finite cochains | Classical | Stable | Proper | Final quotient |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 35 | 1596 | 51744 | 12156 | 24010017678 | 57646806 | 57643434 | 57643524 | 2106 |
| 0 through 35 | 14021 | 378252 | 87986 | 50072250397 | 158642489 | 158635297 | 158630330 | 4596 |

At level 35 the cohomology count is $24010017678-2\cdot11976185436=57646806$. There are $57646806-57643434=3372$ dimensions outside the stable image. Seven opposite-sign positions have total multiplicity nine before expansion into ordered weights.

* [Rational ranks and product identities](RANKS.md), [signed diagrams](data/su3-35.json.gz), [Cartan frames](data/su3-35-cartan.jsonl.gz), [ordered weights](data/su3-35.csv.gz) and [level totals](data/su3-35-summary.json). The pairs in `C` and `rank_by_sign` are ordered positive then negative. The field `opposite` counts $C\ne(-1)^Y$.
* [Differential calculation](PARTNERS.md), [all compact shifts](data/partners.csv) and [physical matrices](data/physical-su3.csv.gz). At level 35 all seven second-order targets are nonempty and their Cartan restrictions are injective. The complete relative window survives under the formal hypotheses. Under the separate physical hypotheses the leading perturbative graph action and every induced charge-one matrix vanish.
* The [level-36 first differential](../../su3_d1_20261221/README.md) and the [positive second differential for $G_2$](../../g2_d2_20261219/README.md) lie outside this window.

## Reproduce

Use Python 3.11 or later with NumPy and python-flint, `patch`, a C++17 compiler and Accelerate or OpenBLAS. From this directory run

```sh
python3 -B -u run.py
```

[run.py](run.py) builds the solvers in a temporary directory. It checks 692 earlier diagrams, computes 67 new diagrams at both primes, compares the two path implementations on DDD, GDD and FDCA, and reconstructs the two images. Use a temporary volume with space for the panel factors. [census.py](census.py) checks all 2254 new signed length entries and expands all 759 diagrams at the new cutoff. The default checks the retained records byte for byte after decompression. See the [execution record](receipt.txt) for the staged calculation and independent checks.
