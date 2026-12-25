# A new generator after the first differential at level 46

[Choice of charge](../LEVEL46.md) · [The first lift at 36](../../su3_d1_20261221/README.md) · [The first lift at 42](../singlet/README.md) · [Product columns](igg.cpp) · [Replay](igg.py) · [Trace relations](cubic.py) · [Ranks](igg.txt)

Take positive charge conjugation in the [ordered relative complex](../../su_quantum_20261221/SATURATION.md#the-two-complexes) of $SU(3)$. The compact weight in dotted-first order is $(0,0;9,7,7)$. In transposed Taylor rows $A=1,B=2,\ldots$ the first two shifts are
$$
\mathrm{IGG}\longrightarrow\mathrm{HFFB}\longrightarrow\mathrm{GEEBB}.
$$
At this source the first and second induced maps $d_1,d_2$ both vanish at lengths thirteen and fourteen. At fourteen a quadratic times the first-lifting singlet and a cubic times a translate of the first-lifting level-36 class both give a nonzero class in the same one-dimensional quotient. The three explicit surviving products below exhaust the products and translations of lower survivors. No positive-order differential enters an undotted top.

## The signed ranks

For the classical differential $Q_0$ the [signed elimination](kernel.cpp) gives the following bounds by minors at 251. The two ranks in a row are for the preceding length and the indicated length $Y$.

| Rows | Sign | $Y$ | Cochains | Incoming | Outgoing | Upper bound |
|---|---|---:|---:|---:|---:|---:|
| HFE | $+$ | 11 | 23,038 | 5,589 | 17,448 | 1 |
| GGF | $-$ | 11 | 12,226 | 2,833 | 9,392 | 1 |
| IGG | $+$ | 12 | 32,755 | 5,850 | 26,905 | 0 |
| IGG | $+$ | 13 | 104,812 | 26,905 | 77,906 | 1 |
| IGG | $+$ | 14 | 225,569 | 77,906 | 147,659 | 4 |
| IGG | $+$ | 15 | 342,983 | 147,659 | 195,324 | 0 |

At HED the [level-36 census](../../su3_window_20261221/level36/data/su3-36.json.gz) gives two positive copies at eleven letters. Of the three one-box removals, GED and HEC have none and HDD has one. Hence the common lowering kernel has dimension at least one. The [exterior strip injection](../../su_windows_20261220/PROOF.md#taylor-lowering) in rows two and three supplies the HFE class. It has a regular quantum lift by the [result through 36](../../su3_window_20261221/level36/PARTNERS.md). Multiply by a quadratic to IFF and append successively to IGF and IGG. The four closure checks have $49\,174,133\,330,303\,759,225\,569$ rows. Adjoining the result raises the incoming rank to $26\,906$. The zero at twelve fixes the incoming rank at thirteen, so this product attains the length-thirteen bound over the rationals and fixes the incoming rank at fourteen.

The negative GGF line at eleven is obtained by two distinct flavour translations of the negative FFF source. Its further append gives the [nonzero first image at GGG](../primaries/PROOF.md#the-negative-sign). Thus both length-eleven bounds are attained. The positive GGF and GGG columns at twelve are the [fixed representatives](../primaries/README.md#selecting-the-two-new-classes). All input cycles can be lifted with the indicated residues by solving the outgoing unit minors and lifting the free entries. The exact ranks guarantee the remaining equations.

## Eight products

In the table each name after the parent records one operation. A one-box step is a translation, a two-box step a polarized quadratic and a three-box step a polarized cubic. The numbers on the left are the zero-based column numbers in [the calculation](igg.cpp). The coordinates are reduced modulo 251 in the ordered basis of columns $0,1,2,4$.

| Column | Parent | Route | Coordinates |
|---:|---|---|---|
| 0 | GGG stable | IGG | $(1,0,0,0)$ |
| 1 | GGG triplet translate | IGG | $(0,1,0,0)$ |
| 2 | GGG new singlet | IGG | $(0,0,1,0)$ |
| 3 | GGF stable | HGG, IGG | $(0,0,0,0)$ |
| 4 | GGF triplet translate | HGG, IGG | $(0,0,0,1)$ |
| 5 | GGF negative | IGG | $(164,200,103,143)$ |
| 6 | GGF stable | HGF, IGG | $(187,0,0,0)$ |
| 7 | GGF triplet translate | HGF, IGG | $(0,187,0,96)$ |

All eight columns are closed on the $342\,983$ rows. After removing the $26\,905$ independent preceding pivots, the augmented split satisfies
$$
104\,812-26\,905+8-77\,910=5.
$$
The projection of these five solutions onto the added coordinates has rank four. Its annihilator gives the displayed coordinates. Thus the eight columns contribute $77\,910-77\,906=4$ independent classes. This attains the bound at fourteen. Both choices $0,1,2,4$ and $0,1,4,5$ are rational bases since the exchange coefficient $103$ is a unit. No rational value is assigned to a coordinate from its residue alone.

Columns $0,1,4$ have regular lifts by [survival of the triplet](../triplet/README.md) and the ordered product identities. It suffices to lift column 5 through second order. This argument then includes column 2 without making any assumption about the separate higher obstructions of its singlet factor.

## The cubic calculation

Use the [straightened level-36 equation](../quadratic/SECOND.md#straightening-the-level-36-pair). For the nonstable FFF source $x$ choose its correction $X$ and a closed universal lift $\widehat v$ of the stable first image in EEEB. With $\hbar$ the formal parameter and $Q=Q_0+\hbar Q_1+\hbar^2Q_2+\cdots$,
$$
QX=\hbar\widehat v+O(\hbar^3).
$$
Let $A$ apply the two flavour translations to GGF, then the polarized cubic to IGG, with compact projections as in column 5. This is even and intertwines $Q$. Its leading operation on the compact top of EEEB stays in the joint reverse kernel since it adds only undotted slots. The result has HFFB top. Its leading diagonal vanishes by the [image theorem](../../pro_discovery_20261211/CARTAN_IMAGE_THEOREM.md) and compatibility of restriction with the classical operations.

The [last-operation calculation](../quadratic/README.md#stable-images-with-zero-diagonal) uses 1,160 diagram and length pairs, 27,405 diagonal columns and 10,120 operation matrices. The relation minors and diagonal ranks give the following bounds on the stable span.

| Rows | $Y$ | Inputs | Relations | Upper bound | Diagonal |
|---|---:|---:|---:|---:|---:|
| EEEB | 11 | 138 | 127 | 11 | 9 |
| FFEB | 11 | 342 | 256 | 86 | 82 |
| HEEB | 14 | 1,783 | 1,744 | 39 | 39 |
| HFEB | 14 | 3,689 | 3,519 | 170 | 170 |
| HFFB | 14 | 1,857 | 1,787 | 70 | 70 |
| IGG | 14 | 19 | 18 | 1 | 0 |

At HFFB the diagonal lower bound attains the upper bound. Thus every stable expression there with zero leading diagonal is a relation generated by the reductions in the calculation. Each starting finite relation used through level 36 has at most four rows. The [first-order relation argument](../quadratic/SECOND.md#relations-through-first-order) applies, since the exceptional input CCCBBB has six rows. All subsequent reductions use propagated relations or universal identities. It follows that there is a finite primitive $K$ with
$$
 A\widehat v=QK+O(\hbar^2),\qquad
 Q(AX-\hbar K)=\hbar(A\widehat v-QK)+O(\hbar^3)=O(\hbar^3).
$$
The second equation includes the direct $Q_2$ term and the correction acted on by $Q_1$. Changing the first correction by a $Q_0$ cycle changes the second class by a first image, which is zero on the second page. This proves vanishing through second order without computing separate entries of the two terms or assuming that the second target is empty. Higher orders on column 5 remain open.

## Passing to the algebra of survivors

The four classical classes at fourteen are products. On the second and third pages **one new generator** remains after all lower products and translations. It is a flavour sextet since
$$
\frac{(9-7+1)(7-7+1)(9-7+2)}2=6.
$$

To see completeness, use the [last-operation reduction](../primaries/PROOF.md#upper-bound-of-one-at-gff). Two factors outside the stable image require at least $2\cdot24>46$. The stable factor of a product of survivors is a sum of words in the two scalar generators and translations. Move the translations through the remaining product by Leibniz. All intermediate operations preserve the first kernel and positive-order incoming images are absent at these undotted weights. A proper product or a translate must therefore end with one of the operations below. The [parent replay](iggparents.py) supplies the new bounds. For HGG use the [length-fourteen calculation](PRODUCTS.md). The remaining parents already occurred among the eight products.

| Final operation | Parent | Sign | $Y$ | Cochains | Incoming | Outgoing | Classical | Diagonal |
|---|---|---|---:|---:|---:|---:|---:|---:|
| Translation | HGG | $+$ | 14 | 123,164 | 50,006 | 73,157 | 1 | 0 |
| Translation | IGF | $+$ | 14 | 303,759 | 115,860 | 187,898 | 1 | 1 |
| Quadratic | HGF | $+$ | 12 | 57,466 | 15,244 | 42,219 | 3 | 1 |
| Quadratic | IGE | $+$ | 12 | 58,592 | 12,831 | 45,751 | 10 | 10 |
| Cubic | HGE | $-$ | 11 | 21,085 | 4,068 | 17,014 | 3 | 3 |
| Cubic | IGD | $-$ | 11 | 10,685 | 1,573 | 9,110 | 2 | 2 |

In this table a matching diagonal rank supplies a stable basis. All stable outputs at IGG lie on column 0 by the bound $19-18=1$ and its nonvanishing. The translate from HGG is column 4. At HGF the two columns obtained by appending to positive GGF have zero diagonal. They are independent since their quadratic products, columns 6 and 7, are independent. A diagonal product supplies the third HGF column. At GGG the survivors are exactly the first two positive columns. The negative GGF line has no survivor.

The remaining issue is whether column 7 adds a fourth direction over the rationals. Apply the [symmetrized commutator of a translation and a quadratic](../../su_quantum_20261221/RELATIONS.md#last-operations) to the second positive GGF column. The derivative of the scalar quadratic with all three slots symmetrized vanishes. Project the identity onto IGG. Translation first passes through GGG or HGF, giving columns 1 and 7. Multiplication first passes through HGG or IGF, giving column 4 or a stable output.

The coefficient through HGF is nonzero. Indeed, in the transposed diagram the contents of the added boxes are column minus row. The allowed orders are $(7,8,4),(7,4,8),(4,7,8)$. The diagonal entries of the full symmetrizer on these paths are respectively
$$
\frac16,\qquad\frac5{18},\qquad\frac59 .
$$
They follow by averaging the six permutations with the [seminormal exchanges](../../su_windows_20261220/PROOF.md). The first two orders start through HGF, giving $1/6+5/18=4/9$. Since the remaining pair must be symmetric and this branch has multiplicity one, the projected identity solves for column 7. Thus columns $0,1,4$ span the full denominator over the rationals. All three survive by regular products. On each of the second and third pages the quotient has dimension $4-3=1$, represented either by column 2 or by column 5.

This is a change of algebra generators after a differential. It does not assert that the generator survives every higher differential.

## Reproduce

Use the [level-36 dependencies](../../su3_window_20261221/level36/README.md#reproduce) with assertions enabled. From this directory run

~~~sh
python3 -Bu igg.py
python3 -Bu iggparents.py
python3 -Bu cubic.py --compare --previous
~~~

The last command also repeats the earlier quadratic calculation. The finite test rows used by the [relation projection](../quadratic/relproject.py) give genuine relations. Missing another relation could only increase the upper bound.
