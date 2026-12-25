# $SO(9)$ and $Sp(4)$ at every charge through level 33

[Orthogonal census](../so9_window_20261221/README.md) · [Symplectic census](../sp4_33_20261221/README.md) · [First maps](FIRST.md) · [Product bounds](PRODUCTS.md) · [Physical tests](PHYSICAL.md)

The [subsequent division tests](../so9_sp4_marked_20261221/README.md) fix both codimensions at 986. The bounds below record the information available at registration.

In undeformed $\mathcal N=4$ Yang–Mills theory take $Sp(4)=USp(8)$ and the ordered relative supercharge. Include the unit, all jets and every length at level $j=2(E+J_L)\le33$, with energy $E$ and left spin component $J_L$. In the formal perturbative theory the [first ranks](data/first.csv) at lengths ten, twelve and fourteen give
$$
119\,001\,336-2(14\,118+58\,276+3\,866)=118\,848\,816 .
$$
There is no symplectic loss or higher differential. The classical counts differ at 4,120 of the [79,579 physical positions](data/physical.csv.gz). The final unsigned dimensions agree at every position, including 28,618 nonempty ones.

| [Level](data/levels.csv) | Orthogonal classical | First rank | Orthogonal final | Symplectic classical and final | Classical differences |
|---|---:|---:|---:|---:|---:|
| Through 31 | 42,325,682 | 22,147 | 42,281,388 | 42,281,388 | 2,486 |
| 32 | 28,760,772 | 19,425 | 28,721,922 | 28,721,922 | 726 |
| 33 | 47,914,882 | 34,688 | 47,845,506 | 47,845,506 | 908 |

## Two different comparisons

For transposed Taylor diagrams write $A=1,B=2,\ldots$ for row lengths and use the number of letters as subscript. The [predictions at level 32](../so9_sp4_window_20261221/REGISTRATION.md#predictions) hold. In the symplectic ideal the restriction kernels at $EDDB_{14},CBBBBB_{12}$ have dimensions $17-16=1,2-1=1$. The orthogonal first ranks are
$$
EDDB_{12}\xrightarrow{\,6\,}DCCBB_{12}\xrightarrow{\,1\,}CBBBBB_{12}.
$$
At $GCCAA_{12}$ the surviving multiplicities are $403-5=398$ and $415-18+1=398$. The leading trace rank is 397 on each side. The one remaining copy contributes 315 components outside **every** Laurent product. Its length is even in both groups.

Including the other four matched types gives [965 independent components](PRODUCTS.md#five-pairs-outside-every-product) outside the product span on each side. The two codimensions lie in $[965,1009]$ and $[965,1249]$, respectively. The [earlier common product kernel](../so9_sp4_window_20261221/SATURATION.md) is proved through 31. At 33 a compact space has 407 surviving copies on both sides and leading product ranks 404 and 405. The [new registered tests](REGISTRATION.md) concern the ranks after division. A product with a zero at a weak end need not give a supercharge lift. The [physical weak-end calculation](PHYSICAL.md) is conditional on its current and spectral inputs. Identifying the BPS operators at inverse couplings remains open.

## Tables

Each [native row](data/native.csv.gz) records dotted counts $n_+,n_-$, flavour counts $\theta_1,\theta_2,\theta_3$ and length $Y$. For $\Theta=\theta_1+\theta_2+\theta_3$ the charges obey
$$
\begin{aligned}
2E&=\Theta+Y+2(n_++n_-), & 2R_i&=2\theta_i-\Theta+Y,\\
2J_L&=\Theta-Y+n_++n_-, & 2J_R&=n_+-n_- .
\end{aligned}
$$
The [magnetic](data/physical-magnetic.csv.gz) and [compact](data/physical-compact.csv.gz) tables retain both neighbouring spaces. The [diagram table](data/comparison.csv) selects all first endpoints, departures from the leading span and gaps above the four-plane lower bound. The [physical partners](data/partners.csv) and [product shifts](data/marked-shifts.csv) have different changes of length.

## Replay

With Python 3.10 or later the first two checks use only the standard library and the committed tables, plus `patch` for the second. For the last three use the dependencies of the linked censuses.

~~~sh
python3 -BS bounds.py
python3 -B run.py --audit
python3 -Bu ../sp4_33_20261221/run.py
python3 -Bu longer.py
python3 -Bu run.py
~~~

[Five overlap tests](bounds.txt) reproduce all earlier native, physical, magnetic, compact and level rows. [The longer probes](probes.txt) test the products and translations at both primes. [The paired calculation](receipt.txt) reuses [the earlier scripts](../so9_sp4_window_20261221/README.md#replay) in a temporary directory with [the enlarged ranges](level33.patch). The individual censuses have their own cochain checks.
