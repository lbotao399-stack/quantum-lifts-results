# Induced maps at level 34

Use the [formal hypotheses](../RANKS.md#formal-differentials) in the ordered relative complex and separately the [physical hypotheses](../PHYSICAL.md). The [signed dimensions](RANKS.md) are common input. At levels through 33 the two arguments have already been applied. The first nonzero map in either induction kills the stable image. In the formal calculation use the closed scalar generators, translations and the marked product. In the physical calculation use the protected scalar primaries and the separated insertion Ward argument on the entire harmonic graph. In both calculations the first image has zero diagonal restriction by the respective [formal](../../pro_discovery_20261211/CARTAN_IMAGE_THEOREM.md) and [physical](../PHYSICAL.md#all-physical-partner-shifts) image arguments.

At the first nonzero order, applying the charge to a translated lower-level cycle gives the translate of the earlier induced map. In the relative complex the differentiated kernel is translation covariant. In the unitary theory use the centralizer currents [in their physical normalization](../../su3_primary_20261220/CHANNEL.md). In the commutation identity all corrections to the translation multiply lower coefficients of the graph action, which vanish. Every translated term adds a slot of positive level. Projection to the compact top only combines lower-level inputs. This also proves vanishing on any class represented by a translation modulo stable classes.

## Shift test

For each source outside the stable image, $t$ has at least two boxes in its third row. Put $p$ equal to the number of rows of length two below the first three and $l$ equal to the number of rows of length one there. The two dotted degrees at the compact top are $(p+l,p)$. By [the compact quotient argument](../PHYSICAL.md#all-physical-partner-shifts), a shift $r$ of both dotted degrees gives
$$
t'=(t_1-r,t_2-r,t_3-r,2^{p+r},1^l),\qquad Y'=Y+1-r,\qquad C'=C.
$$
The physical range is $-p\le r\le t_3-2$. In the ordered relative complex $r$ is positive and equals the order. [census.py](census.py) independently matches every compact top using the conserved weights and the adjacent value of $2J_L=d-Y$. It retains both copies at HED, $Y=11,C=+1$.

At the new level there are 46 physical shifts with 24 nonempty destinations. Nineteen shifts are positive, eleven with nonempty destinations. Of all 46 shifts, the following seven have a target whose restriction is not known to be injective from the Cartan column count. Each source is the [indicated translate](RANKS.md#rational-saturation) modulo the stable image.

| Source | $Y,C$ | Lower source | $r$ | Target | $Y'$ | Target dimension | Cartan lower bound |
|---|---|---|---:|---|---:|---:|---:|
| DDCBB | $9,-$ | DCCBB | $-1$ | EEDB | 11 | 17 | 16 |
| DDCBB | $9,-$ | DCCBB | 1 | CCBBBB | 9 | 7 | 6 |
| EEDB | $10,-$ | EDDB | 0 | EEDB | 11 | 17 | 16 |
| EEDB | $10,-$ | EDDB | 2 | CCBBBB | 9 | 7 | 6 |
| GEE | $10,-$ | GDD | 0 | GEE | 11 | 2 | 1 |
| GEE | $10,-$ | GDD | 1 | FDDB | 10 | 1 | 0 |
| GEE | $10,-$ | GDD | 2 | ECCBB | 9 | 201 | 200 |

The [shift table](data/partners.csv) gives one further nonempty first-order channel, ECCBB to DBBBBB at $Y=9,C=-1$, with both ranks eleven. At every remaining shift of either sign the lower bound equals the full target dimension. This excludes a first nonzero physical graph action. It also excludes a first nonzero relative differential.

## Corrected second order

Write $O_0$ for a classical cycle and $O_1$ for a first correction. In the relative complex
$$
Q_0O_1=-Q_1O_0,\qquad d_2[O_0]=[Q_2O_0+Q_1O_1].
$$
The equation has solutions throughout the window by $d_1=0$. For any other correction $O_1+Z$ one has $Q_0 Z=0$ and $[Q_1 Z]=d_1[Z]=0$. The two second-order shifts covered by translation are listed above. The remaining six have the following dimensions.

| Source | $Y,C$ | Target | $Y'$ | Dimension | Cartan minor |
|---|---|---|---:|---:|---:|
| FDDB | $10,-$ | DBBBBB | 9 | 11 | 11 |
| FDDB | $11,+$ | DBBBBB | 10 | 1 | 1 |
| HED | $10,-$ | FCBBB | 9 | 228 | 228 |
| HED | $11,+$ | FCBBB | 10 | 162 | 162 |
| IDD | $11,+$ | GBBBB | 10 | 87 | 87 |
| IDD | $12,-$ | GBBBB | 11 | 34 | 34 |

Zero restriction of the corrected image and these minors give zero for every column, including the two HED copies. Conservation of $j$ includes all incoming maps.

## Physical matrices

Use the [same radial forms, graph recursion and charge-one insertion](../PHYSICAL.md) at the larger cutoff. The argument only uses a finite charge space at any fixed level, an arbitrary finite scalar insertion degree and the stated physical inputs. The transferred charge-one equation at the lowest Laurent power with log polynomial $P$ gives $2\pi iP=0$. Thus every matrix entry is zero in this sector as well. The adjoint gives the conjugate orientation.

| Basis through level 34 | Nonempty spaces | Adjacent rectangles | Entries |
|---|---:|---:|---:|
| Magnetic weights | 61006 | 38754 | 1899067630019 |
| Compact highest weights | 6776 | 4291 | 1144604658 |

[The matrices](data/physical-su3.csv.gz) retain all the native summands and both partner dimensions for each block. The two descriptions are checked against each other by multiplying by the compact Weyl denominators and inverting by Gelfand–Tsetlin branching. The [earlier four-colour result](../PHYSICAL.md) is unchanged.
