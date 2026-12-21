# $Sp(4)$ through level 33

[Proof](RANKS.md) · [Transfers](TRANSFER.md) · [All native blocks](data/sp4.csv.gz) · [Diagram ranks](data/sp4.json.gz) · [Levels](data/levels.csv) · [The two groups](../so9_sp4_33_20261221/README.md)

For $Sp(4)=USp(8)$, use the classical relative differential $Q_0\Psi=[\Psi,\Psi]/2$. Sum the three flavour counts and both dotted counts $n_+,n_-$ to get the Taylor degree $d$. Include every jet, every length $0\le Y\le d$ and the unit at $j=2d+n_++n_-\le33$.

| [Count](data/summary.json) | Through 33 |
|---|---:|
| Transposed Taylor diagrams | 600 |
| Charges | 10,934 |
| Length blocks | 139,587 |
| Nonzero cohomology blocks | 36,523 |
| Finite cochains | 65,796,144,794 |
| Classical cohomology | 118,848,816 |
| Stable trace image | 118,841,099 |
| Proper products | 118,819,035 |
| Intersection | 118,818,027 |
| Modulo both | 6,709 |
| Also modulo dotted derivatives | 5,639 |
| Instead modulo all Taylor translations | 2,342 |

## Beyond the stable traces

Write $A=1,B=2,\ldots$ for row lengths in the transposed Taylor diagram. There is one additional copy on each of these diagrams in the indicated length. The numbers of components include all native weights in the window.

| $Y$ | Diagrams | Components | From proper products |
|---:|---|---:|---:|
| 11 | GBBB, EBBBB, CBBBBB, HBBB, GCBB, GBBBA, FBBBB, ECBBB, EBBBBA, HCBB, GCCB, HBBBA, GCBBA | 6,131 | 0 |
| 12 | GCCAA | 315 | 0 |
| 13 | EDDB, FEBB, GDBB, HCBB, IBBB, FDBBA, EEBBA, GCBBA, HBBBA | 1,271 | 1,008 |

At $GCCAA$ the new class has **even** length. For the kernel $I$ of finite-colour specialization of the stable complex $C$,

$$
\dim H^{13}(I)=1,\qquad H^{13}(C)=0,\qquad
\dim H^{12}(C/I)=415-18+1=398.
$$

The first two diagrams in the [registered test](../so9_sp4_window_20261221/REGISTRATION.md#predictions) give

$$
\begin{array}{c|r|r|r|r}
 &Y&\dim H^Y(I)&\operatorname{rank}(H^Y(I)\to H^Y(C))&
 \dim H^{Y-1}(C/I)\\\hline
EDDB&14&17&16&1\\
CBBBBB&12&2&1&1
\end{array}
$$

## Replay

With Python 3.10 or later, NumPy, SciPy, python-flint, patch, C++20, zlib and Accelerate or OpenBLAS run

~~~sh
python3 -B run.py --audit
python3 -Bu planes.py
python3 -Bu run.py
~~~

The first command independently expands the signed Taylor characters and enumerates every charge and length using the standard library. The [plane calculation](planes.txt) starts with the list of diagrams from the orthogonal calculation. The [full check](receipt.txt) builds the [level-31 code](../sp4_window_20261221/run.py) with the [degree-sixteen changes](level33.patch) in a temporary directory. The two passes change the order of the generating paths and use independent ranks of the full transpose at 239. The endpoint proof, Young frames and cut rules are shared. Every rank argument over the rationals uses a matching upper bound.
