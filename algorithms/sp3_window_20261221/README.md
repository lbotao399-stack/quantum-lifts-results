# The full $Sp(3)$ classical window through level 27

[Native table](data/sp3.csv.gz) · [By level](data/levels.csv) · [Diagram ranks](data/sp3.json.gz) · [Endpoint proof](RESOLUTION.md) · [Restriction proof](RANKS.md) · [Checks](receipt.txt)

Use $Sp(3)=USp(6)$ and the relative divided-jet split $Q_0\Psi=[\Psi,\Psi]/2$. In dotted-first order a row gives $n_+,n_-,\theta_1,\theta_2,\theta_3$ and the letter count $Y$. The Taylor degree $d$ is the sum of the five counts, and the level is $j=2d+n_++n_-$. Include the unit and all $0\le Y\le d$ at $j\le27$. The common ledger's reflection field is the single sector $+1$.

| Count | Value |
|---|---:|
| Transposed Taylor diagrams | 275 |
| Charges | 4,763 |
| Length blocks | 50,482 |
| Blocks with nonzero cohomology | 12,927 |
| Finite cochains | 465,945,818 |
| Classical cohomology | 4,441,142 |
| Image of stable traces | 4,440,471 |
| Proper products | 4,432,500 |
| Outside the stable image and proper products | 671 |
| After also removing the two dotted derivatives | 651 |
| After instead removing all Taylor translations | 441 |

## Two lowest odd diagrams

The [two-part resolution](RESOLUTION.md) of the identity ideal $I$ in the stable traces $C$ gives only even cohomology in this window. The only failure of injectivity in $H(I)\to H(C)$ has length ten. The [restriction calculation](RANKS.md#rank-in-the-stable-complex) gives one copy on each of the following diagrams. Letters $A,B,C,\ldots$ stand for row lengths $1,2,3,\ldots$.

| Diagram | $j=24$ | 25 | 26 | 27 | Origin |
|---|---:|---:|---:|---:|---|
| EBBB | 10 | 60 | 150 | 200 | $(5,2,2,2)$ |
| CBBBB | 0 | 0 | 3 | 18 | $(3,2,2,2,2)$ |
| FBBB | 0 | 0 | 15 | 90 | Translation of EBBB |
| ECBB | 0 | 0 | 15 | 90 | Translation of EBBB |
| EBBBA | 0 | 0 | 0 | 20 | Translation of EBBB |

For the transposed Taylor type $t$ let $\epsilon(t)$ be one on these five diagrams and zero elsewhere. Exactness gives
$$
\begin{aligned}
\dim H^Y(C/I)_t&=\dim H^Y(C)_t-\dim H^Y(I)_t+\mathbf 1_{Y=10}\epsilon(t)
&& (Y\ \text{even}),\\
\dim H^Y(C/I)_t&=\mathbf 1_{Y=9}\epsilon(t)
&& (Y\ \text{odd}).
\end{aligned}
$$

Every even class is in the stable image. Subtract the unit and the connected hooks of length two, four and six to obtain the proper products. No identity starts below eight letters. Newton reduction and translation replace every larger connected trace by products. An odd proper product would require an odd factor of length below nine, absent in the table. The derivative columns use the [two lowerings and their intersection](../su_windows_20261220/PROOF.md#dotted-derivatives-and-their-intersections). These are classical statements. The [rank-three comparison](../so7_sp3_window_20261221/REGISTRATION.md) tests what changes in the quantum theory.

## Verification

Run from this directory with assertions enabled.

~~~sh
python3 -B -S audit.py
python3 -Bu run.py
~~~

The first command uses the standard library to check the hashes, exact sequences, two derivative columns and native expansion, including zero blocks. The full calculation needs Python with python-flint, NumPy and SciPy, C++20, zlib and Accelerate or OpenBLAS. It uses a temporary directory and compares all three uncompressed files with the committed data. The [diagram checks](data/sp3.json.gz) store dimension, outgoing rank and remainder for each part, the cross ranks and the four operation counts per excess. The latter give the one-pair dimension after crossing, its generated zero-hook rank, the one-hook rank and the number of input columns.
