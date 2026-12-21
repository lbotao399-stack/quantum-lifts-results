# Exactly 986 components outside products through level 33

[All charges](data/physical.csv.gz) · [Levels](data/levels.csv) · [Compact representations](data/compact.csv) · [Gains by type](data/gains.csv) · [Proof of division](REMAINDERS.md) · [Quartic current](CURRENT.md)

For $SO(9)$ and $Sp(4)=USp(8)$, use the [ordered relative theory of undeformed $\mathcal N=4$ SYM](../so9_sp4_33_20261221/README.md) and its [marked product hypotheses](../so9_sp4_33_20261221/PRODUCTS.md). Include the unit, all jets and all lengths at $j=2(E+J_L)\le33$, with energy $E$ and left spin component $J_L$. The marked inputs are products of protected defining traces and their translated hooks. Work over Laurent series in the relative loop parameter $\hbar$.

The two ranks agree at every one of the 79,579 physical positions. The [previous bounds](../so9_sp4_33_20261221/PRODUCTS.md) now give equalities,
$$
\begin{aligned}
SO(9)&:\quad 1\,009-2-21=986,\\
Sp(4)&:\quad 7\,717-5\,460-1\,008-21-168-54-20=986,\\
\dim\operatorname{im}&=118\,848\,816-986=118\,847\,830,\\
\dim\ker&=127\,344\,996-118\,847\,830=8\,497\,166 .
\end{aligned}
$$
These last two dimensions apply to each group separately.

| Level | Survivors | Orthogonal leading rank | Symplectic leading rank | Laurent rank | Outside |
|---|---:|---:|---:|---:|---:|
| Through 29 | 14,842,241 | 14,842,241 | 14,842,094 | 14,842,241 | 0 |
| 30 | 10,251,031 | 10,251,021 | 10,250,643 | 10,251,021 | 10 |
| 31 | 17,188,116 | 17,188,056 | 17,187,216 | 17,188,056 | 60 |
| 32 | 28,721,922 | 28,721,691 | 28,719,966 | 28,721,694 | 228 |
| 33 | 47,845,506 | 47,844,798 | 47,841,180 | 47,844,818 | 688 |

## Where the 21 additional components come from

Let $A=1,B=2,\ldots$ denote transposed Taylor row lengths and the subscript count letters. In addition to the [five earlier pairs](../so9_sp4_33_20261221/PRODUCTS.md#five-pairs-outside-every-product), the orthogonal type $DCCBB_{12}$ has ten survivors and eight leading marked copies. One of the two extra copies comes from dividing a relation at $FEE_{14}$ twice. The other survives outside products. Its symplectic partner is $CBBBBB_{11}$. Both possible symplectic inputs to that partner lift with zero residual by the [quartic current calculation](CURRENT.md). The shared multiplicity is
$$
3\ \text{at }32,\qquad 18\ \text{at }33,\qquad 965+3+18=986 .
$$
Every positive factor in a proper product has level at least four. Its level is thus at most 29 here, where every survivor is in the Laurent span. This proves the quotient by all proper products and protected singles. The result includes 315 components with the same even type $GCCAA_{12}$ at both ends.

## Orders of the product zeros

Remove torsion from regular cohomology before quotienting by the regular product image. In addition to the free rank 986 the quotients have the following elementary divisors.

| Group | Regular torsion from the product image |
|---|---|
| $SO(9)$ | 23 copies of $\mathbb Q[[\hbar]]/(\hbar^2)$ |
| $Sp(4)$ | 6,731 copies of $\mathbb Q[[\hbar]]/(\hbar)$ |

Indeed the [first and second remainders](REMAINDERS.md) attain the displayed gains. The [exhaustive shift test](../so9_sp4_33_20261221/data/marked-shifts.csv) allows no further increases once the lower relations and the [previous exclusions](../so9_sp4_33_20261221/PRODUCTS.md#five-pairs-outside-every-product) are used. The orders describe degenerations of protected products. In this window the state differential has only the [76,260 orthogonal first pairs](../so9_sp4_33_20261221/FIRST.md). The [positive second differential for $G_2$](../g2_d2_20261219/README.md) uses a different mechanism.

At the [reversal of leading ranks](../so9_sp4_33_20261221/PRODUCTS.md#the-reversed-leading-ranks), with $R_i$ the three internal charges and $J_R$ the right spin, the compact row is
$$
(j,2R_1+2J_L,2R_2+2J_L,2R_3+2J_L,2J_R,2J_L)
=(33,11,11,11,1,2).
$$
The two leading ranks give $404+2=405+1=406$ of the 407 survivors after division.

## Registered comparisons

The [first registration](../so9_sp4_33_20261221/REGISTRATION.md) and [two later tests](REGISTRATION.md) are retained. The common columns are leading coefficients admitting full regular lifts on both sides.

| Input at length 14 | $SO(9)$ | $Sp(4)$ | Result |
|---|---|---|---|
| $EEEA$ | Second to $CCCBBA$ | None | 17 common liftable directions, as predicted |
| $FEE$ | Second to $DCCBB$ | First to $EDDB$ | The no-gain prediction fails on **both** sides. The remaining 29 directions agree. The [original 30-dimensional kernels](common/README.md#the-two-leading-lines) are distinct. |
| $GFC$ | None | First to $FEBB$ | 90 common liftable directions, as predicted |
| $GECA$ | None | First to $FDBBA$ | 191 common liftable directions, as predicted |
| $FFCA$ | None | First to $EEBBA$ | Predicted rank confirmed. [All 84 directions agree](common/README.md#the-last-relation) by quadratic deletion. |

The [common Laurent kernel through 33](common/README.md) has dimension 8,497,166. It extends the [calculation through 31](../so9_sp4_window_20261221/SATURATION.md#common-image). The physical operator dictionary at inverse couplings remains open.

## Replay

The first two commands use the Python 3.10+ standard library. For the other commands install python-flint, a C++20 compiler and Accelerate on macOS or OpenBLAS on Linux. Keep assertions enabled. Run from this directory.

~~~sh
python3 -BS weights.py
python3 -BS review.py
python3 -Bu checks/replay.py
python3 -Bu planes/replay.py
python3 -Bu ideal/replay.py
~~~

[The independent character check](review.txt) rebuilds the six pairs using two vertical strips and interlacing three-flavour rows. It gives 318 physical positions with nonzero quotient. Compare [charge counts](figures.txt), [direct labelled matchings](checks/receipt.txt), [lifted columns](planes/receipt.txt) and [ideal tests](ideal/receipt.txt). The ideal tests can be split at the case boundary with arguments `0 1 2` and `3 4`. The receipt joins those computations under the same input hashes. The [colour calculation](COLOUR.md) includes the opposite-sign control.
