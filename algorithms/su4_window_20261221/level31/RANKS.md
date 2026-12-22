# The signed ranks and the last relation at level 31

[Results](README.md) · [Rank table at 251](data/ranks-251.txt) · [Rank table at 239](data/ranks-239.txt) · [Audit](verify.py)

## Signed cohomology

For Taylor diagram $t$ with $d$ boxes keep $t_4\le2$ and $2d+|t_{>3}|\le31$, treating absent rows as zero. Here $|t_{>3}|$ counts boxes below row three. Use the [fold of the four-colour adjoint](../README.md#rational-dimensions) with the two charge-conjugation signs $C=(-1)^b$. Each row stores the diagram, $b$ and successive pairs of outgoing rank and remaining multiplicity in letter numbers $Y=0,\ldots,d$.

The 42 new diagrams add 1,266 signed positions. On all 466 diagrams [verify.py](verify.py) reconstructs the 11,590 cochain counts independently by the [two Weyl traces](../../su_windows_20261220/PROOF.md#complete-character-and-finite-relations) and checks the top scalar quotient. The [filtered split calculation](../../su3_window_20261221/level36/RANKS.md) eliminates independent rows of one split from the next source by the complex identity. All unit minors bound rational ranks from below. For the terminal split the rank is its target dimension minus the [commuting quotient](../../su_windows_20261220/PROOF.md#terminal-scalar-quotient) in sign $(-1)^d$, and the full target dimension in the other sign. The [previous terminal tests](../level30/RANKS.md#exact-signed-ranks) are repeated.

At each fixed sign the upper bounds vanish at every $Y$ with $C\ne(-1)^Y$. The Euler sum in that sign forces equality at all remaining lengths, fixing both incident ranks. The 932 signed sums and the [native expansion](data/su4-31.csv.gz) give
$$
16\,056\,961\,609-2\cdot7\,984\,961\,742=87\,038\,125.
$$
The joint matrix of cycles at a given length and their duals can therefore be lifted over the integers localized at either test prime by the same unit minors.

## Finite stable ranks

By the [earlier calculation](../level30/RANKS.md#upper-bounds-and-division) there are five positions through 30 where diagonal restriction loses a stable direction. The two new losses both occur on $FDDA$. The remaining ranks follow from the [diagonal product columns](../level30/data/cartan.txt), the two excess copies on $DBBBBA$ and the signed upper bounds.

At $FDD_{11}$ a stable class lies in the one-dimensional kernel of diagonal restriction, since $30-29=1$. Its Taylor lowerings at $EDD_{11}$ and $FDC_{11}$ vanish. Indeed restriction commutes with lowering and has full stable rank on these two predecessors. Appending the first box of row four and then lowering it acts by $14-(-3)=17$ on this kernel by the [Taylor lowering identity](../../su_windows_20261220/PROOF.md#taylor-lowering). This gives an additional stable direction at $FDDA_{11}$ beyond the 230 diagonal columns. Its signed upper bound is
$$
129\,610-64\,575-64\,804=231 .
$$

At $FDDA_{12}$ the independent construction [columns.cpp](columns.cpp) uses [205 parent spaces](data/fdda-239.txt). A line starting with Z selects a scalar cochain. Other column lines select a previous shape, length, last operation and parent index. Check closure of each parent before saving the nineteen required final inputs. Construct a basis for the finite cohomology and a full dual by the two incident splittings. Check both closure equations and the identity pairing. Project actual products to the dual. The [chosen columns at 239](data/routes-239.txt) and [at 251](data/routes-251.txt) agree. They consist of ten translations from $EDDA$, forty from $FDCA$, three from $FDD$ and two quadratic product sets of sizes fifteen and thirty-one from $DDDA$ and $EDCA$. Thus
$$
10+40+3+15+31=99=102\,062-64\,573-37\,390 .
$$
The [second frame](data/fdda-251.txt) uses a separately chosen parent list. The product minor at 239 alone suffices for the rational lower bound.

## The generator

The [last-operation argument](../../su_quantum_20261221/RELATIONS.md#last-operations) leaves a horizontal strip of size one, two, three or four from a translation, quadratic, cubic or quartic scalar respectively. Cayley–Hamilton reduces the higher scalars. A positive product involving any earlier excess class has level at least $28+4=32$. Thus through 31 all products at $DBBBBA_{10}$ come from stable factors.

The unit minors in [the two relation calculations](receipt.txt) bound the space of such columns by $33-25=8$. The cycle and the dual are given at [251](data/witness-251.txt) and [239](data/witness-239.txt), with the two product lists at [251](data/factors-251.txt) and [239](data/factors-239.txt). The [direct tests](reproduce.py) give the same numbers in both fields.

| Signed cochains | Incoming | With products | With cycle | Outgoing | Pairing |
|---:|---:|---:|---:|---:|---:|
| 20,003 | 13,386 | 13,394 | 13,395 | 6,608 | 1 |

The dual kills every boundary and the displayed products. The cycle is closed. Since the augmented incoming rank reaches the rational upper bound, the simultaneous annihilator and the cycle lift with a unit pairing. The inherited length-nine excess at $DBBBB$ translates to $DBBBBA$ with composite $12-(-5)=17$ modulo stable classes. The product upper bound at length ten and the absence of a length-ten excess in its predecessors make the new length-ten copy lowest.

## The last relation

Apply [the reduction by lower relations](../../su_quantum_20261221/SATURATION.md#which-relations-can-add-a-direction) to a possible first gain after dividing a marked expression by $\hbar^r$, with $\hbar$ the relative loop parameter. The output can be taken lowest. The input has $r$ additional letters and $r$ more boxes in each of the first three rows, with $r$ two-box rows removed from the tail. The signs require even $r$. At $DBBBBA_{10}$ this leaves exactly $r=2$ and $FDDA_{12}$.

On the 264 spaces in the downward closure [the patched relation code](extra.patch) builds 1,999 maps. It uses scalar commutation, translation anticommutation, the hook identities and the graded commutators of differentiated multipliers with scalars. At deficient intermediate diagonal ranks use the [free quotient by the earlier identities](../../su_quantum_20261221/RELATIONS.md#rational-rank-bounds). Equality of the relation bound and finite minor permits complementary rows in that quotient.

| Position | Last columns | Independent identities | Finite rank | Remainder |
|---|---:|---:|---:|---:|
| $DBBBBA_{10}$ | 33 | 25 | 8 | 0 |
| $FDDA_{12}$ | 860 | 761 | 99 | 0 |

There is no independent input left for this division. The [three earlier divisions](../level30/RANKS.md#upper-bounds-and-division) are unchanged. Subtracting the unit and connected hooks of lengths two, three and four from the stable ranks gives the proper-product ranks. With the [two dotted translations and their intersection](../../su_windows_20261220/PROOF.md#dotted-derivatives-and-their-intersections), the quotient has dimension
$$
87\,038\,125-87\,029\,373-32\,582\,109+32\,574\,057=700 .
$$
