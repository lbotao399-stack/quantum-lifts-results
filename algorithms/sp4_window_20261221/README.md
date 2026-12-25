# $Sp(4)$ through level 31

[Level counts](data/levels.csv) · [Every charge and length](data/sp4.csv.gz) · [Diagram ranks](data/sp4.json.gz) · [Proof](RANKS.md) · [Replay](receipt.txt)

For $Sp(4)=USp(8)$ use the relative split $Q_0\Psi=[\Psi,\Psi]/2$. A row gives the two dotted counts $n_+,n_-$, the three flavour counts $\theta_1,\theta_2,\theta_3$ and the number of letters $Y$. For Taylor degree $d$ equal to the sum of the five counts, include $0\le Y\le d$, the unit and every jet with $j=2d+n_++n_-\le31$. The single reflection column is $+1$.

| Count | Dimension or number |
|---|---:|
| Transposed Taylor diagrams | 466 |
| Charges | 8,414 |
| Length blocks | 101,339 |
| Blocks with nonzero cohomology | 26,113 |
| Finite cochains | 12,975,511,756 |
| Classical cohomology | 42,281,388 |
| Stable trace image | 42,279,953 |
| Proper products | 42,260,971 |
| Modulo the image and proper products | 1,435 |
| Also modulo the two dotted derivatives | 1,393 |
| Instead modulo all Taylor translations | 952 |

## The classes at eleven letters

For the stable trace complex $C$ let $I$ be the kernel of colour specialization. The map $H^{12}(I)\to H^{12}(C)$ has a one-dimensional kernel on each of five diagrams. Letters $A,B,C,\ldots$ in a diagram encode row lengths $1,2,3,\ldots$ after Taylor transposition. Each kernel produces one copy in $H^{11}(C/I)$.

| Diagram | Origin | $j=28$ | 29 | 30 | 31 |
|---|---|---:|---:|---:|---:|
| GBBB | [Pfaffian parent](../sp4_product_20261221/RANKS.md) | 21 | 126 | 315 | 420 |
| EBBBB | Five identities in a space of dimension four | 0 | 0 | 10 | 60 |
| HBBB | Translation of GBBB | 0 | 0 | 28 | 168 |
| GCBB | Translation of GBBB | 0 | 0 | 35 | 210 |
| GBBBA | Translation of GBBB | 0 | 0 | 0 | 42 |

The third row length is two in every case. A [page differential of positive order](../so7_sp3_window_20261221/FIRST.md#what-can-move) requires at least three. Every other class has a closed stable completion. Hence all 42,281,388 survive in the formal relative complex. The [marked product at GBBB](../sp4_product_20261221/PRODUCT.md) gives a separate question about generation by products after division.

## Verification

Run with Python 3.10 or later and assertions enabled.

~~~sh
python3 -B run.py --audit
python3 -Bu run.py
~~~

The first check reconstitutes the native rows by characters, verifies their ranks and reads the recorded hashes. The second rebuilds the matrices at 251 and 239 and the compact determinants at 1,000,003. It uses the [rank-three sources](../sp3_window_20261221/README.md#verification) with the [rank-four changes](rank4.patch) applied in a temporary directory. Dependencies are patch, C++20, zlib, Accelerate or OpenBLAS, python-flint, NumPy and SciPy. The numerical checks compare decompressed table bytes.
