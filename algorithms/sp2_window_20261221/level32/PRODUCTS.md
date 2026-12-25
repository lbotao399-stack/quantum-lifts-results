# The common relations and the quotient by all products

[Relative elementary divisors](divisors/README.md) · [Predictions](TEST.md) · [All 99 possible coefficients](data/orders.csv) · [Rank checks](planes.txt) · [Products by charge](data/proper.csv.gz)

Use the [regular and Laurent comparison](../PRODUCTS.md) of the two defining traces. The regular ring is the ordered relative cohomology over $\mathbb Q[[\hbar]]$ modulo state torsion, with loop parameter $\hbar$. A constant relation is a linear combination of marked expressions with rational coefficients that vanishes in this ring. Saturating a span means intersecting its $\mathbb Q((\hbar))$-span with the regular ring.

## First divisions

The [first division at $DCC_8$](../PRODUCTS.md#first-division) supplies the full $CBBB_7$ class at each end. Translate the relation and multiply by closed traces. The resulting first coefficient is the corresponding classical translate or product of that class. By the [cycle calculation](RANKS.md#saturation-of-the-bounds) these operations span every odd surviving column, including the quartic path at length eleven. They are independent of the even leading image. At order $r$ on an earlier kernel the [Taylor operations](../../so7_sp3_window_20261221/MOMENTS.md#consequence-for-a-vanishing-leading-product) require a source $t$ of length $Y$ to go to
$$
(t_1-r,t_2-r,t_3-r,\underbrace{2,\ldots,2}_{r},t_4,\ldots)_{Y-r},
\qquad t_3\ge 2+r .
$$
At $r=1$ this has a unique inverse. Hence each odd multiplicity occurs in the specified input. The 69 first destinations contribute 35,673 components. The leading image loses the 25 first state images at $DDDB_{10},EDDB_{10}$.

## The last two relations

Use the [constant-relation construction](../PRODUCTS.md#constant-relations) in increasing diagram size. Both independent fields give all 1,236 diagonal rows. When no destination exists and the diagonal attains the reduced bound, its entire kernel gives constant relations. Translate and multiply such kernels, also applying the [quartic current](../../so7_sp3_29_20261221/RING.md#why-the-quartic-current-preserves-constant-relations). The computations on five planes through length ten and six through twelve have the free hook dimensions. They therefore give faithful coordinates. The independent minors of propagated relations lift on the same unit minors as the parent kernels. The [replay](checks.py) tests 99 potential shifts on 75 inputs, including $EDDAA_8,EDDB_8$ at excess seven.

The following ranks use transposed row lengths $A=1,B=2,\ldots$ and letter number in the subscript. The last column counts independent relations obtained before using the entire $DDDB_{10}$ comparison.

| Input | Free | Diagonal | Reduced | First gain | Propagated |
|---|---:|---:|---:|---:|---:|
| $DCCBAA_{10}$ | 138 | 15 | 16 | 1 | 121 |
| $DCCBB_{10}$ | 62 | 9 | 9 | 0 | 53 |
| $ECBBB_{10}$ | 115 | 36 | 36 | 0 | 79 |
| $EDDAA_{10}$ | 226 | 56 | 67 | 10 | 149 |
| $DDDB_{10}$ | 42 | 2 | 4 | 2 | 34 |
| $EDDB_{10}$ | 154 | 34 | 42 | 7 | 103 |
| $GED_{12}$ | 193 | 0 | 1 | 1 | 191 |
| $FEE_{12}$ | 45 | 0 | 0 | 0 | 45 |
| $FEE_{10}$ | 13 | 1 | 6 | 3 | 4 |

At $DDDB_{10}$ the [two lowerings](../boundary/README.md#kernel-comparison) prove that $42-4-2=36$ constant relations agree. At $EDDB_{10}$ append translations of **all 42** inputs at $DDDB_{10}$ to the 103 propagated relations. Both primes give rank 111. Only six of the translated columns can be independent modulo common relations because the translation acts on the common quotient of dimension six. Thus
$$
111-6\le \dim(\text{common relations at }EDDB_{10})
\le 154-42-7=105 .
$$
Both inequalities are equalities. All remaining inputs are exhausted directly by the reduced rank, the first gain and the propagated relations.

For the three [second-division tests](TEST.md) the residual input dimensions are therefore
$$
\begin{aligned}
GED_{12}\longrightarrow ECBBB_{10}&:\quad193-1-1-191=0,\\
FEE_{12}\longrightarrow DCCBB_{10}&:\quad45-0-0-45=0,\\
FEE_{10}\longrightarrow DCCBB_8&:\quad13-6-3-4=0 .
\end{aligned}
$$
Indeed one can choose a constant basis consisting of the independent leading columns, the once-divisible columns independent after division, and the common zero columns. Any series of corrections in this basis contributes only earlier images. This proves zero second **product** gain on the full previous kernel. The [state differentials](RANKS.md#the-translated-first-image) are a separate calculation.

Expansion by [level](data/levels.csv) gives
$$
\begin{aligned}
25\,436\,435-25&=25\,436\,410,\\
25\,436\,410+35\,673&=25\,472\,083,\\
75\,434\,708-25\,472\,083&=49\,962\,625,\\
25\,476\,343-25\,472\,083&=4\,260 .
\end{aligned}
$$
The third line is the dimension of the common Laurent kernel. The fourth counts the quotient by the marked subalgebra.

## Products with a class outside the marked subalgebra

Quotient the regular lattice by the saturated marked span. In each charge this quotient is free since saturation removes all torsion. It is a module for the saturated marked algebra. Its reduction consists of the 4,260 directions above. The first level is 24. Two such positive factors have level at least 48. Through 32 the only additional products therefore have a length-eight outside factor of level at most 28 and a positive marked factor of level at most eight, necessarily of length two or four.

On reduction the [ordinary product ranks](RANKS.md#the-last-proper-product) give the following additional multiplicities at length ten. The [weight calculation](mixed32.txt) accounts for all compact components.

| Type | $ECCBA$ | $ECBBB$ | $DCCBB$ | $DCCBAA$ | $EDDAA$ | Total |
|---|---:|---:|---:|---:|---:|---:|
| Taylor multiplicity | 1 | 1 | 1 | 1 | 1 | 5 |
| Components | 84 | 15 | 3 | 9 | 9 | 120 |

Suppose a further product direction occurs. Take its first order $r>0$ after allowing all lower corrections in the product inputs. Divide by $\hbar^r$ and reduce modulo the earlier images. The two Taylor operations preserve the saturated marked span and act by derivations. Applying either to the corrected relation gives the corresponding corrected relation on the transformed input. Changing the corrections contributes only earlier images. Hence the new map intertwines the classical Taylor actions and obeys the displayed shift. One may choose homogeneous lifts since the loop, slot and length shifts are additive.

For a possible output remove $r$ tail rows of size two and add $r$ boxes to each upper row. The input must contain the outside factor by the Littlewood–Richardson rule. [mixed32.py](mixed32.py) enumerates these necessary conditions, allowing both positive lengths. They leave only
$$
EDDAA_{10}\longrightarrow CBBBBAA_8,\qquad
r=2,\qquad \text{outside factor }CCCAA_8,\ DCCAA_8\ \text{or }DDCAA_8 .
$$

Modulo marked classes $CBBBBAA_8$ is the single double dotted translation of $CBBBB_8$. The [regular Euler lowering and linear substitutions](../boundary/README.md#two-lowering-operations) preserve the saturated marked span and positive products. On reduction they give [the classical lowering](../../su_windows_20261220/PROOF.md#taylor-lowering). On the two translations of the nonrow diagram of size eleven the contraction and reinsertion operator has lower bound $2(11+2-1)-2\cdot11=2$. The joint lowering is injective. The only one-box parent in the translation family is $CBBBBA_8$. There is no lower-level proper product there, even after division, by the same exhaustive list. Lowering a saturated additional product would give such a product. This excludes the last candidate.

The unit and the basic quadratic and quartic hooks contribute 6,022 dimensions. Their scalar generators are independent modulo products by the invariant polynomial ring. The translated hooks remain independent by [lowering](../RANKS.md#rational-ranks). A positive-order product gain would require a two-box tail row, absent on these hooks. Thus the proper Laurent rank and the dimension outside all positive products and basic generators are
$$
25\,472\,083-6\,022+120=25\,466\,181,\qquad
4\,260-120=4\,140 .
$$
In particular the number of classical length-seven primitives that become products is
$$
25\,466\,181-(25\,458\,259-25)=7\,947 .
$$
The count gives ranks for both rings. It leaves the comparison of individual mixed multiplication coefficients at inverse couplings open.
