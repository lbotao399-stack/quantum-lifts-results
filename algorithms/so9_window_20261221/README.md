# $SO(9)$ through level 33 and the first odd class at level 34

[Rank proof](RANKS.md) · [The missing restriction](RESTRICTION.md) · [Native rows](data/so9.csv.gz) · [Taylor diagrams](data/so9.json.gz) · [Levels](data/levels.csv) · [Receipt](receipt.txt)

For undeformed four-dimensional $\mathcal N=4$ SYM take the [relative divided letters](../so11_window_20261220/README.md) with the classical differential $Q_0\Psi=[\Psi,\Psi]/2$. In dotted-first order $(n_+,n_-;\theta_1,\theta_2,\theta_3)$ the Taylor degree $d$, level $j$ and letter number $Y$ obey

$$
d=n_++n_-+\theta_1+\theta_2+\theta_3,\qquad
j=2d+n_++n_-,\qquad 0\le Y\le d .
$$

There is a single reflection sign since conjugation by a reflection equals conjugation by its negative. Take every weight with $j\le36$ and $d\le16$, including the unit.

| Count | All $j\le33$ | All reported rows |
|---|---:|---:|
| Native charges | 10,934 | 14,759 |
| Length blocks | 139,587 | 199,924 |
| Nonzero cohomology blocks | 35,489 | 52,287 |
| Finite cochains | 65,908,063,818 | 656,819,560,947 |
| Finite identities | 1,198,893,838 | 17,832,188,787 |
| Classical cohomology | 119,001,336 | 484,738,505 |
| Stable image | 118,924,067 | 484,359,180 |
| Proper products | 118,963,160 | 484,671,412 |
| Intersection | 118,900,995 | 484,329,072 |
| Modulo stable image and products | 15,104 | 36,985 |
| Also modulo dotted derivatives | 4,519 | 12,882 |
| Instead modulo all Taylor translations | 1,204 | 4,154 |

The stable image consists of classes obtained by specializing the stable trace complex. A proper product uses two positive-degree classes. The last three rows use the [intersection calculation](RANKS.md#products-and-derivatives).

## An odd class from a closed identity

Let $I$ be the ideal of identities among stable traces at nine colours. For the transposed Taylor diagram $(5,4,2,2,2)$ of degree 15, the map from length-14 cohomology of $I$ to stable cohomology has [rational rank 13](RESTRICTION.md) on a 14-dimensional domain. Stable lengths are even. The connecting homomorphism thus gives

$$
\dim H^{13}_{SO(9)}=14-13=1.
$$

This class lies outside both the stable image and the proper products. No lower Taylor degree has an odd class. With three flavour rows and two dotted columns the minimum level is $2\cdot15+2+2=34$. The highest flavour is $(5,4,2)$ with dotted counts $(2,2)$. Its multiplicity at that level is $(5-4+1)(4-2+1)(5-2+2)/2=15$. The weight expansion of this diagram and the three admitted one-box extensions gives the following counts.

| Level | Odd components in the calculation | All excluded length blocks |
|---|---:|---:|
| 34 | 15 | 3,078 |
| 35 | 90 | 5,508 |
| 36 | 270 | 10,954 |

The excluded rows are exactly the rows of [the common odd-orthogonal scope](../so11_window_20261220/scope.csv.gz) with $d=17,18$. Their cohomology is left open here. A classical class does not determine its perturbative fate. In particular an incoming differential can start in a larger Taylor degree.

## Verification

From this directory, with assertions enabled, run

~~~sh
python3 -B audit.py
python3 -Bu run.py
~~~

The first command checks all recorded lengths, cochain balances, the full scope partition and the odd character by removing entries from semistandard tableaux. The second rebuilds every matrix at both primes, then checks the rational systems and compares the expanded tables byte for byte after decompression. It needs Python with python-flint, C++20, patch, GMP with C++ bindings, zlib and Accelerate or OpenBLAS. Use `--scratch NEW_DIRECTORY` to retain the intermediate matrices. The [driver](run.py) copies the shared eleven-colour sources into scratch before applying [the nine-colour changes](so9.patch). It leaves those sources intact.
