# Classical dimensions and products at level 36

Use the [transposed Taylor diagrams](../RANKS.md) of total degree $d$, with row lengths encoded A for 1 through Z for 26. The physical level of their compact top is $2d$ plus the number of boxes below the first three rows. Of the 877 admitted diagrams, [759 are already certified](../level35/RANKS.md). The remaining 118 contribute only their compact tops to this cutoff. Each relative cochain length $Y$ splits into the two eigenspaces of charge conjugation $C$. The ordinary sign is $(-1)^Y$.

## Minors and upper bounds

Use the [signed path bases](../RANKS.md#two-finite-fields-and-the-rational-upper-bounds), [factored equal-letter maps](../level34/RANKS.md#boundary-minors) and [panel elimination](../level35/RANKS.md#boundary-ranks) at 251 and 239. The [terminal quotient](../../su_windows_20261220/PROOF.md#terminal-scalar-quotient) uses $3d\le54$ here. Both colour tables include every exchange and bracket on paths from and to the trivial representation. Their cochain counts are independently checked by ordinary and twisted Weyl integration.

The [storage change](reduce.patch) accumulates the contributions to an existing right side directly or in strips of at most 384 columns. Once the last incident packet has been processed that source can be released. The right side and all eliminations on it are unchanged. At HGC with positive sign the sampled outgoing rank at $Y=12$ at 251 was 9838. The full prefixes with kernel verification yield 9839 at both primes. Use the larger minor on both sides of that edge. At EDCBAA, for example, the length-ten counts give
$$
\begin{aligned}
C=+1&\quad 656510-316801-338960=749,\\
C=-1&\quad 656173-317501-338672=0 .
\end{aligned}
$$

Subtract at each vertex the two incident rank lower bounds from the exact cochain dimension. The result is a cohomology upper bound. A missed pivot at an edge requires slack at **both** endpoints. The lower bounds below leave no such edge in any signed diagram. This proves equality over the rationals for each rank, including the ranks adjacent to an isolated surplus. The two prime runs test agreement of all 4156 new entries. The rational conclusion uses the lower bounds, irrespective of agreement.

## Lower bounds before computing the proper products

First restrict stable products to diagonal jets. The [Cartan minors](data/su3-36-cartan.jsonl.gz) are rational lower bounds since every classical boundary restricts to zero. Add the following previously certified source lines by [Taylor lowering](../../su_windows_20261220/PROOF.md#taylor-lowering). In each row use every admitted vertical strip from the indicated source to a new diagram. A strip contributes one independent copy. The kernel of restriction in the stable image and the quotient by the stable image are separate modules preserved by translation and lowering.

| Space | $Y$ | Source diagrams |
|---|---:|---|
| Stable, zero restriction | 9 | DDD |
| Stable, zero restriction | 10 | EEE |
| Stable, zero restriction | 11 | FEE, EEDB, FDDAA |
| Modulo stable | 7 | BBBBB |
| Modulo stable | 9 | CCBBBB, DBBBBAA, DCCBB |
| Modulo stable | 10 | EDDB, GDD |
| Modulo stable | 11 | FDDB, GDDA, HDD, HED |
| Modulo stable | 12 | IDD |

[lowering.py](lowering.py) checks every one-box predecessor in the indicated module. All are zero except at HED. There the dimension is two and the only nonzero predecessor is HDD with dimension one. Its translate has rank one. Divide by the translation module of HDD, which is invariant under lowering by the commutator formula. The remaining HED line now has zero predecessors. The same formula in this quotient proves the independence count, in particular two copies in each of HEE and IED at length eleven. The source lines modulo stable have positive sign at eleven and negative sign otherwise.

The full positive slacks before using incidence are as follows. The superscript is $C$ and a coefficient counts copies.

| $Y$ | Upper bound minus lower bound |
|---:|---|
| 9 | $\mathrm{BBBBBBB}^+,\ \mathrm{CCCBBAA}^-,\ \mathrm{DCBBBAA}^-$ |
| 11 | $2\,\mathrm{EEEAA}^-,\ \mathrm{EEEB}^-,\ \mathrm{FEDAA}^-,\ \mathrm{FEDAA}^+,\ \mathrm{FEDB}^+,\ \mathrm{FFF}^-,\ \mathrm{GDDB}^+$ |
| 12 | $\mathrm{GDDB}^-,\ \mathrm{HEE}^-,\ \mathrm{IED}^-$ |
| 13 | $\mathrm{JDD}^+$ |

GDDB changes sign between the two consecutive lengths. Each $Q_0$ edge preserves sign. This verifies the saturation criterion.

## Stable span and products

The [connected hook and trace identities](../../frontier_20261220/SU3.md#stable-image-and-proper-products) leave only the single quadratic and cubic hooks among positive stable classes modulo products. Every proper factor has length at least two. At length seven the factors have length at most five and all are stable. At lengths through eleven both factors have the ordinary sign, so opposite-sign classes in this range cannot be proper. At FFF all proper factors at length eleven lie on subdiagrams of FFF of length at most nine. [images.py](images.py) verifies that they are stable. The FEE translate gives one stable line, and [the rank-one first differential](../../su3_d1_20261221/README.md) annihilates the stable image. Thus $2-1=1$ source line lies outside the stable and proper images.

At length nine the three earlier source lines modulo stable are all proper, so their translations are proper. For the two deficient stable bounds, leave the last translation, quadratic or cubic multiplication formal. Use the [graded commutator relations](../level35/RANKS.md#stable-and-proper-products). Each commutator with translation differentiates a factor, and multiplication by the resulting derivative graded-commutes with the other multipliers. The two endpoints have $d-Y\le7$. [relations.py](relations.py) checks the dimension of every earlier stable image against its diagonal rank on the required subdiagrams and verifies all horizontal-strip matrices. These earlier bases lift by the unit minors. Thus the computed independent relations give upper bounds on the stable span in cohomology.

| Diagram | Last operations | Relations from pairs | Through one derivative | Through two | Through three | Stable bound = Cartan rank |
|---|---:|---:|---:|---:|---:|---:|
| CCCBBAA | 144 | 43 | 83 | 91 | 91 | $144-91=53$ |
| DCBBBAA | 493 | 177 | 279 | 304 | 305 | $493-305=188$ |

[The parent reconstruction](parent_columns.py) uses 438 earlier frames with the [additional stable choices](choices.json). Only the displayed ranks of appended columns are needed, so a subset of stable operations suffices here. The [signed augmentation](sign.patch) checks closure and includes all incoming columns. The gain is the augmented rank minus the incoming rank.

| Diagram | $Y$ | $C$ | Stable trials | Additional proper operations | Incoming | Augmented | Gain |
|---|---:|---:|---:|---|---:|---:|---:|
| CCCBBAA | 9 | $-$ | 144 | CCBBBA times quadratic | 45269 | 45323 | 54 |
| DCBBBAA | 9 | $-$ | 420 | DBBBBAA translated, CCBBBA and CBBBBAA times quadratic | 85365 | 85555 | 190 |
| EEEB | 11 | $-$ | 121 | None | 30911 | 30922 | 11 |
| EEEAA | 11 | $-$ | 163 | None | 39767 | 39784 | 17 |
| FEDAA | 11 | $-$ | 898 | None | 152184 | 152352 | 168 |
| GDDB | 12 | $-$ | 0 | EDDB and GDD times quadratic | 93252 | 93253 | 1 |
| HEE | 12 | $-$ | 0 | GED times quadratic | 8520 | 8521 | 1 |
| IED | 12 | $-$ | 0 | GED and HDD times quadratic | 7905 | 7907 | 2 |
| JDD | 13 | $+$ | 0 | GDD times cubic, HDD times quadratic | 4157 | 4158 | 1 |

All gains equal the full signed cohomology dimension. The two length-nine gains exceed the stable dimensions by one and two. At JDD the remaining opposite line at length twelve is a translate of IDD, already proper. This accounts for every case above the stable and translated bounds. The [ordered calculation](check.py) includes both dotted derivatives, subtracting their [intersection](../../su_windows_20261220/PROOF.md#dotted-derivatives-and-their-intersections) in each module. Its second expansion uses the power sums and independently checks all signed Weyl counts, including zero rows.
