# Product ranks before and after division

[Predictions](REGISTRATION.md) · [Leading ranks](data/comparison.csv) · [Every possible shift](data/marked-shifts.csv) · [Bounds](bounds.txt) · [Comparison](README.md)

The [subsequent division tests](../so9_sp4_marked_20261221/README.md) fix both codimensions at 986. The bounds below record the information available at registration.

Use the even defining traces and their translated hooks as in [the marked calculation through 31](../so9_sp4_window_20261221/SATURATION.md), with the same current and marked-operation hypotheses. A **leading** product is the reduction of the regular evaluation after removing torsion. A **Laurent** product allows arbitrary powers of the relative loop parameter $\hbar$, including division. We bound the codimension of the latter span including the unit.

## Mixed relations

Write $M$ for evaluation on the free regular input of marked recipes, with target regular cohomology modulo torsion. Both modules are free over $\mathbb Q[[\hbar]]$ at a fixed charge. Reduction of the target gives the final page by elimination of the split and first pairs. For each integer $r\ge0$ consider
$$
\begin{aligned}
&\{ x\bmod\hbar : Mx\in\hbar^r H\},\\
&\{ \hbar^{-r} Mx\bmod\hbar : Mx\in\hbar^r H\},
\end{aligned}
$$
where $H$ is the torsion-free target and $x$ ranges over **all regular series**. The input spaces decrease and the output spaces increase. The increase at order $r>0$ is the quotient of the first space by the next one. Indeed two lifts of the same input differ by $\hbar y$ with $My$ divisible by $\hbar^{r-1}$. Their divided outputs agree modulo the preceding output space. If a divided output was already present, subtract such an $\hbar y$ to raise the order. The union on the output side is the reduction of the saturated image by clearing powers. Its dimension is the Laurent rank.

The [two substitution identities](../so7_sp3_window_20261221/MOMENTS.md) preserve both filtrations. After reduction they intertwine the increase with the ordinary Taylor actions, including on each quotient. To track a length-$Y$ input, take coefficient $i$ in its lift at length $Y-i$, with $i$ more of both dots and $i$ fewer of every flavour. The charge and product equations preserve this grading, so projection onto it preserves divisibility. The [highest-component test](../so7_sp3_window_20261221/MOMENTS.md#consequence-for-a-vanishing-leading-product) gives the sole possible order-$r$ increase from a relation of type $t$,
$$
(t_1-r,t_2-r,t_3-r,\underbrace{2,\ldots,2}_{r},t_4,\ldots)_{Y-r},
\qquad t_3\ge r+2.
$$
Use whole Taylor modules before cutting off the weights. The highest components related by this formula have the same level. [The shift test](channels.py) gives 50 nonempty possibilities before quotienting by products. Any increase must land **outside** the leading image. This test retains relations acquired from first hits as well as relations already present classically.

## Five pairs outside every product

The two groups have [1,009 and 7,717](data/levels.csv) components outside their respective leading spans. On the orthogonal side only $DCCBB_{12}$ twice and $CCCBBA_{12}$ once can be reached after division. On both sides $GCCAA_{12}$ admits no predecessor, since its fourth row has length one. There are 398 survivors and 397 leading marked copies on each side at this type.

On the symplectic side $EBBBB_{11}$ can only be reached as the first remainder from $FCCB_{12}$. All twelve relations there vanish by [quadratic deletion and translation](../so9_sp4_window_20261221/SATURATION.md#the-other-ten-possible-changes). That computation covers the whole multiplicity, including the weights above level 31 by the Taylor action. The only predecessors of $FBBBB,ECBBB,EBBBBA$ at length eleven are again first-order. The [first remainder commutes with lowering](../so7_sp3_window_20261221/SATURATION.md) on relations modulo leading products. Each of the three targets is a one-box extension of $EBBBB$. A nonzero remainder there would have a nonzero lowering to $EBBBB$ by the [nonrow composite](../su_windows_20261220/PROOF.md#taylor-lowering), which is impossible.

The resulting quotient contains the following matched leading types. A one-step change of the three flavour rows, tail and length leaves every physical weight unchanged, by the [charge formula](README.md#tables). The last row uses the same type.

| $SO(9)$ | $Sp(4)$ | $j=30$ | 31 | 32 | 33 | Total |
|---|---|---:|---:|---:|---:|---:|
| $FCCB_{12}$ | $EBBBB_{11}$ | 10 | 60 | 150 | 200 | 420 |
| $GCCB_{12}$ | $FBBBB_{11}$ | 0 | 0 | 15 | 90 | 105 |
| $FDCB_{12}$ | $ECBBB_{11}$ | 0 | 0 | 15 | 90 | 105 |
| $FCCBA_{12}$ | $EBBBBA_{11}$ | 0 | 0 | 0 | 20 | 20 |
| $GCCAA_{12}$ | $GCCAA_{12}$ | 0 | 0 | 45 | 270 | 315 |
| Total | | 10 | 60 | 225 | 670 | 965 |

Every positive factor has level at least four. Through level 33 all factors of a proper product therefore have level at most 29, where the [Laurent product span is full](../so9_sp4_window_20261221/SATURATION.md#common-image). Thus these 965 components survive quotienting by **all** proper products and by protected single traces.

## Guaranteed gains

The [symplectic simple zero](../sp4_product_20261221/PRODUCT.md) at $GBBB_{11}$ supplies its entire translation space. Indeed regular translation of the vanishing product and subsequent division gives the translation of the original remainder, modulo leading products. The nonrow composite applied to the lowest $GBBB$ gives one copy per vertical strip. Multiplying the same relation by the quadratic gives five more copies by [the deletion test](../sp4_33_20261221/RANKS.md#products-and-translations). In each case the original marked product has valuation exactly one, since the divided reduction is independent of the leading image.

| Source of the gain | Leading output types after division | Components |
|---|---|---:|
| Translations at length eleven | GBBB, HBBB, GCBB, GBBBA, HCBB, GCCB, HBBBA, GCBBA | 5,460 |
| Multiplication at length thirteen | GDBB, HCBB, IBBB, HBBBA, GCBBA | 1,008 |

The upper bounds on codimension are therefore $1\,009$ and $7\,717-5\,460-1\,008=1\,249$. The undecided outputs beyond the common 965 are

| Group | Possible gains | Total |
|---|---|---:|
| $SO(9)$ | $2DCCBB_{12},CCCBBA_{12}$ | $42+2=44$ |
| $Sp(4)$ | $CBBBBB_{11}, EDDB_{13}, FEBB_{13}, FDBBA_{13}, EEBBA_{13}$ | $21+21+168+54+20=284$ |

The [bounds script](bounds.py) independently removes the two dotted strips and evaluates the remaining three-flavour dimensions. A dimension bound does not identify the kernel of marked evaluation.

## The reversed leading ranks

The [magnetic table](data/physical-magnetic.csv.gz) has no reversal of the leading-rank inequality. Decomposition into [compact representations](data/physical-compact.csv.gz) gives exactly one. At
$$
(j,2R_1+2J_L,2R_2+2J_L,2R_3+2J_L,2J_R,2J_L)
=(33,11,11,11,1,2)
$$
the final multiplicity is $448-27-14=407$. The leading ranks are $407-3=404$ for $SO(9)$ and $407-2=405$ for $Sp(4)$. In the sequence of Taylor types at the same highest weight the relevant multiplicities are

| Type | $SO(9)$ final | $Sp(4)$ final | $SO(9)$ leading | $Sp(4)$ leading |
|---|---:|---:|---:|---:|
| $EEEA_{14}$ | 26 | 27 | 26 | 27 |
| $DDDBA_{13}$ | 0 | 0 | 0 | 0 |
| $CCCBBA_{12}$ | 2 | 1 | 1 | 1 |
| $BBBBBBA_{11}$ | 0 | 0 | 0 | 0 |

Here the marked input at $EEEA$ has dimension 44. A second-order zero of one of the $44-26=18$ orthogonal relations could reach $CCCBBA$. At $FEE_{14}$ both reductions have rank 36 on 66 inputs while the common diagonal lower bound is 35. At $GFC_{14}$ the leading ranks are 169 and 168. These are the [three registered tests](REGISTRATION.md). The table alone supplies none of their remainders.
