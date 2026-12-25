# Full jets of $SU(3)$ through level 33 and two physical windows

[Signed ranks and products](RANKS.md) · [physical partners and charge-one transfer](PHYSICAL.md) · [execution record](receipt.txt)

With $j=2(E+J_L)$ in the repository grading, retain all ordered charges, lengths, derivatives and conjugation signs. Stable counts the image of the stable trace theory. Proper counts the span of products of two positive-degree classes. The final column divides by proper products and both dotted translations together.

| $j$ | Charges | Sign and length blocks | Nonzero | Finite cochains | Classical | Stable | Proper | Final quotient |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 33 | 1302 | 39956 | 9294 | 6537168004 | 23589724 | 23588838 | 23588496 | 546 |
| 0 through 33 | 10934 | 279174 | 64808 | 13507874887 | 64050185 | 64048084 | 64043258 | 1368 |

The new level adds $23589724-23588838=886$ dimensions outside the stable image. The only new opposite signs are at transposed Taylor diagram $(7,4,4,1)$ and lengths ten and eleven. Their first-order targets vanish. At order two the Cartan ranks are $65$ and $12$, equal to the full target dimensions. All formal perturbative maps in the window vanish under the [stated kernel assumptions](RANKS.md#formal-differentials).

Separately, under the [physical inputs](PHYSICAL.md), the perturbative and charge-one induced matrices vanish throughout $SU(3)$ through 33 and $SU(4)$ through 28. The test includes all shifts of the two dotted degrees and both adjacent directions in physical charges. The unchanged eleven-group census and the remaining $SU(3)$ instanton levels are still required. No additional point is claimed.

## Data

* [All $SU(3)$ weights](data/su3-33.csv.gz), [level totals](data/su3-33-summary.json), [all signed incidence ranks](data/su3-33.json.gz) and [Cartan columns](data/su3-33-cartan.jsonl.gz). `C` and `rank_by_sign` have positive and negative entries in that order. `opposite` counts classes at $C\ne(-1)^Y$ for length $Y$. Lower diagrams retain their [prior data](../frontier_20261220/SU3.md).
* [Physical source and destination test](data/partners.csv), [quartic and cubic column ranks](data/four-columns.txt) and the two complete magnetic and compact matrices for [$SU(3)$](data/physical-su3.csv.gz) and [$SU(4)$](data/physical-su4.csv.gz). The zero matrices use dimensions and ranks in place of individual zero entries.

## Reproduce

Use Python 3.11 or later with NumPy and python-flint, a C++17 compiler, and Accelerate on macOS or OpenBLAS on Linux. Run from this directory with assertions enabled. [replay.py](replay.py) builds both primes from the finite colour and Taylor inputs, checks the old controls, regenerates the Cartan and physical data, and compares the uncompressed files.

```sh
python3 -B -u replay.py
```

[window.py](window.py) separately checks the ordered weight multiplicities, finite cochain dimensions, incident ranks, products, translations and level totals. [physical.py](physical.py) checks the full magnetic expansion by compact branching in both directions.
