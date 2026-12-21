# All $SU(3)$ jets through physical level 36

In undeformed four-dimensional $\mathcal N=4$ SYM the [ordered relative supercharge](../RANKS.md#formal-differentials) has one nonzero first pairing in this window. With the two dotted degrees first, the three flavour degrees last, and cochain length $Y=11$, the negative charge-conjugation singlets give
$$
\begin{aligned}
d_1:\quad (0,0;6,6,6)&\longrightarrow(1,1;5,5,5),\\
\dim(\text{singlets})&:\quad 2\longrightarrow11,\qquad
\operatorname{rank}d_1=1,\\
\dim H(d_1)&=248278033-2=248278031 .
\end{aligned}
$$
The last line counts the full window, including the unit. Under the stated formal hypotheses all later differentials vanish. In particular the [sixteen nonempty second-order targets](PARTNERS.md#corrected-second-differential) give zero on all 22 additional input copies. The [$G_2$ length-thirteen singlet](../../g2_d2_20261219/README.md) at the same level has nonzero $d_2$.

The physical level $j$ is twice the total Taylor degree plus the two dotted degrees. The [classical calculation](RANKS.md) retains every charge, sign and length. Stable means the image from stable traces. Proper means the span of products of positive-degree cohomology classes. The last column takes the quotient by proper products and both dotted derivatives together.

| $j$ | Ordered charges | Blocks | Nonzero | Finite cochains | Classical | Stable | Proper | Quotient |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 36 | 1813 | 60676 | 14322 | 45732834900 | 89635544 | 89628995 | 89629976 | 3615 |
| 0 through 36 | 15834 | 438928 | 102308 | 95805085297 | 248278033 | 248264292 | 248260306 | 8211 |

The full-window checks are $95805085297-2\cdot47778403632=248278033$ and $248278033-248264292=13741$ dimensions outside the stable image.

* [Signed multiplicities](data/su3-36.json.gz) give cochains, incident ranks and both images. Each pair uses positive then negative sign. [Cartan frames](data/su3-36-cartan.jsonl.gz), [ordered charges](data/su3-36.csv.gz) and [level totals](data/su3-36-summary.json) include the lower levels.
* [The singlet proof](../../su3_d1_20261221/README.md), [all compact shifts](data/partners.csv) and [the ordered page ranks and cutoffs](data/fates.csv.gz) specify the complete relative decisions.
* In the separate physical calculation the pair has a [positive energy coefficient at power four](../../su3_d1_20261221/PHYSICAL.md) of the Yang–Mills coupling. The [transfer after removing it](PARTNERS.md#why-the-test-descends) gives zero [physical charge-one matrices](data/physical-su3.csv.gz) on all remaining states under the stated current, Ward and weak-cusp hypotheses. This result does not require an identification of every higher physical current with a formal kernel.

## Reproduce

From this directory use Python 3.11 or later with NumPy and python-flint, `patch`, C++17 and Accelerate or OpenBLAS. Put the temporary directory on a volume with room for the pivot panels.

```sh
python3 -B -u ../../su3_d1_20261221/verify.py
python3 -B -u run.py
```

[run.py](run.py) rebuilds both finite-colour tables and all 118 new diagram ranks at each prime. [check.py](check.py) uses the [759 earlier diagrams](../level35/README.md), verifies the rank bounds and products and performs the separate Weyl and physical expansions. The default compares uncompressed data byte for byte. [Execution record and file digests](receipt.txt).
