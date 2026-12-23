# The two signs of the level-48 adjoint

[Choice of sources](../SEARCH48.md) · [Negative products](negative48.py) · [Positive products](adjoint.py) · [First target of the singlet](stable42.py) · [Relations](adjoint_stable.py) · [Receipt](adjoint.txt)

Use the ordered relative $SU(3)$ complex. In [transposed Taylor rows](../../su_windows_20261220/PROOF.md), $A=1,B=2,\ldots$, the undotted compact tops IHG and JGG have flavour degrees $(9,8,7)$ and $(10,7,7)$. The signs below specify charge conjugation.

* Both negative adjoints and all six negative decuplets at fourteen letters are products of lower survivors. They contribute $2\cdot8+6\cdot10=76$ surviving components.
* All six positive adjoints at fourteen letters are classical products. Five independent translations survive through the second differential. The sixth uses the [first-lifting singlet at 42](../singlet/README.md). Its fate depends first on a single multiplication in the first target, specified below.

## Boundary ranks

Use the [signed finite-colour construction](../../su3_window_20261221/level36/RANKS.md#minors-and-upper-bounds) at 251. The two rank columns initially give lower bounds over the rationals by minors. The last column subtracts them from the cochain dimension.

| Rows | Sign | Letters | Cochains | Incoming | Outgoing | Difference |
|---|---|---:|---:|---:|---:|---:|
| IHG | $-$ | 13 | 137,079 | 30,470 | 106,606 | 3 |
| IHG | $-$ | 14 | 350,304 | 106,606 | 243,696 | 2 |
| JGG | $-$ | 13 | 89,897 | 17,993 | 71,904 | 0 |
| JGG | $-$ | 14 | 256,072 | 71,904 | 184,162 | 6 |
| IHG | $+$ | 13 | 137,024 | 30,306 | 106,718 | 0 |
| IHG | $+$ | 14 | 350,588 | 106,718 | 243,864 | 6 |

At negative IHG with thirteen letters use the [lowest spaces of HGG and HGF](HHH.md#the-three-classical-copies). Append rows one and two to the two lowest HGG copies and rows one through three to the lowest HGF copy. These three exterior strips are independent by [Taylor lowering](../../su_windows_20261220/PROOF.md#taylor-lowering). Thus the bound three is attained. This and the two zeros fix all three incoming ranks at fourteen letters.

## Negative sign

Use the opposite-to-stable signs at every length, starting with GDD at ten letters, HDD, HED, HEE, HFD and IED at eleven, and IEE at twelve. Take the full seed spaces of dimensions $1,1,2,2,1,2,5$. All survive by the [calculation through 36](../../su3_window_20261221/level36/PARTNERS.md) and the [IEE proof](FIFTEEN.md). Their signed cycles lift by solving the same unit pivot equations with their free entries lifted to centred integers.

The [83 steps](words/negative48.txt) specify diagram, length, column cap, save flag and seed flag. Between admitted spaces, [mixtures.cpp](mixtures.cpp) forms every one-slot append and every horizontal quadratic and cubic multiplication. It retains fixed combinations with coefficients from successive `mt19937` outputs seeded at 251, reduced modulo 251 and centred. The proof uses only the resulting minors. All final columns are closed. In particular, a relation not sampled in this construction cannot decrease the lower bounds.

Adjoin three columns at IHG and seven at JGG to the respective incoming splits. Omit coordinates at independent preceding pivots, which leaves the boundary image unchanged by nilpotence. The two nullities are
$$
137\,079+3-30\,470-106\,608=4,\qquad
89\,897+7-17\,993-71\,910=1 .
$$
The relations are verified on every row. Each projection to the added coordinates has rank one and uses the last coordinate. The first two and first six columns consequently give bases over the rationals. The ordered products and translations of the lifted factors are full lifts, and there are no incoming positive-order maps at zero dotted degree.

## Positive sign

The [six columns](words/IHG14.txt) use the fixed [GGF and GGG cycles](../primaries/README.md#selecting-the-two-new-classes). The following column numbering starts at zero. A one-box step appends a slot. A two-box step multiplies by the scalar quadratic.

| Column | Start | Successive diagrams |
|---:|---|---|
| 0 | GGF column 1 | HGG, HHG, IHG |
| 1 | GGF column 1 | HGF, HHG, IHG |
| 2 | GGG column 0 | IGG, IHG |
| 3 | GGG column 1 | IGG, IHG |
| 4 | GGG column 2 | IGG, IHG |
| 5 | GGG column 2 | HGG, IHG |

The [word evaluation](words.cpp) checks closure on $635\,039$ rows. Write $D$ for [one lowering followed by an append](transfer.cpp), contracted over the Taylor slot. Adjoin the six columns and their six contractions to the incoming split. The nullity is
$$
137\,024+12-30\,306-106\,724=6 .
$$
The six relations on $350\,588$ rows project invertibly onto the last six coordinates. Thus the six original columns are independent. They exhaust the bound and give
$$
D=\begin{pmatrix}
31&-9&0&-45&-98&124\\
0&15&0&0&0&-100\\
0&0&17&0&0&-86\\
0&0&0&17&0&-101\\
0&0&0&0&17&-7\\
0&0&0&0&0&0
\end{pmatrix}\pmod{251}.
$$
A lowest column, meaning one killed by all Taylor lowerings, has coordinates $(-15,-77,-54,65,89,1)$ modulo 251.

To count translates over the rationals, a vertical strip of $k$ boxes on a lowest tensor of degree $d$ has contraction scalar
$$
k(d+k-1)-\text{sum of new contents}-k(k-1)/2 .
$$
Indeed in the [lowering composite](../../su_windows_20261220/PROOF.md#taylor-lowering) the sum of exchanges of a new slot with an old one equals the sum of new contents less the sum of exchanges between new slots. Each exchange between new slots acts by $-1$. Content means column minus row. Starting at HHG, IGG, IHF, HGG, HHF, IGF or HGF gives respectively $15,17,19,31,33,35,48$. The product of $1-D/e$ over these seven scalars $e$ is the lowest projector. It is defined over the rationals with denominator prime to 251. Its image and complementary image are direct summands, so their ranks are unchanged by reduction. Thus the first five columns exhaust the translation image. The same projector applied to column 5 gives the stated lowest residue.

Columns 0 through 3 lift regularly by the [triplet calculation](../triplet/README.md) and the [HHG products](PRODUCTS.md). Column 4 survives through the second differential by the [IGG calculation](IGG.md#the-cubic-calculation). Therefore the first rank is at most one.

## Proper products of first survivors

The [last-operation reduction](../primaries/PROOF.md#upper-bound-of-one-at-gff) applies. The [census](../../su3_window_20261221/level36/data/su3-36.json.gz) first has a class outside stable products with at most three rows at level 30. Both factors of an undotted product must be undotted, and $30+30>48$. Moving translations off a stable factor by Leibniz leaves translations of whole products or the following final multiplications.

| Operation | Parent | Sign | Letters | Incoming | Outgoing | Upper bound | Diagonal minor |
|---|---|---|---:|---:|---:|---:|---:|
| Quadratic | HHF | $+$ | 12 | 7,828 | 28,963 | 0 | 0 |
| Quadratic | IGF | $+$ | 12 | 11,789 | 47,446 | 2 | 2 |
| Quadratic | IHE | $+$ | 12 | 7,074 | 32,877 | 2 | 2 |
| Quadratic | HGG | $+$ | 12 | 7,453 | 24,037 | [3](PRODUCTS.md) | $0$ |
| Cubic | HGF | $-$ | 11 | 3,148 | 15,147 | 0 | 0 |
| Cubic | HHE | $-$ | 11 | 1,369 | 7,982 | 0 | 0 |
| Cubic | IGE | $-$ | 11 | 1,953 | 12,983 | 1 | 1 |
| Cubic | IHD | $-$ | 11 | 553 | 4,480 | 0 | 0 |

The [stable presentation](adjoint_stable.py) at IHG has twelve last-operation columns and eleven independent relations. Its upper bound one is attained by column 2. In the parent HGG, two first survivors are the three-flavour translates of GFF. Modulo translations of the whole product all three appends move onto the quadratic. This vanishes in three undotted flavours since the translated quadratic would have hook $(2,1,1,1)$. The third HGG copy has nonzero first differential. Thus products and translations of lower first survivors give precisely the first five columns at IHG. If column 5 survives the first differential, it adds one generator on the next page.

## First target of the singlet

Write $v$ for the first image of GGG column 2 at twelve letters in FFFB. The [exact incoming rank](../singlet/README.md#exact-boundary-rank) is $177\,066$. The outgoing minor gives
$$
453\,549-177\,066-276\,454=29 .
$$
The [44 products of protected factors](words/FFFB12.txt) give augmented rank $177\,095$. Indeed the nullity after skipping earlier pivots is $247\,961+44-70\,893-177\,095=17$ and projection onto the 44 positions has rank 15. Thus $44-15=29$ independent stable products exhaust the rational space. In particular $v$ is a nonzero stable class with vanishing Cartan restriction by the [image theorem](../../pro_discovery_20261211/CARTAN_IMAGE_THEOREM.md). The diagonal product rank at 251 is 24.

By the product and translation laws the only unresolved first image is obtained from $v$ by appending to GFFB and multiplying by the quadratic to HGFB. The order matters. The [relation calculation](adjoint_stable.py) gives the following upper bounds on finite stable ranks.

| Rows | Letters | Last columns | Relations | Upper bound | Cartan rank at 251 |
|---|---:|---:|---:|---:|---:|
| FFFB | 12 | 193 | 164 | 29 | 24 |
| GFFB | 12 | 435 | 343 | 92 | 85 |
| HFFB | 14 | 1,857 | 1,787 | 70 | 70 |
| HGFB | 14 | 2,175 | 1,987 | 188 | 183 |
| IHG | 14 | 12 | 11 | 1 | 0 |

In this presentation modulo 251 the five-dimensional kernel of restriction at FFFB has image ranks zero under multiplication to HFFB, five under translation to GFFB and four under translation followed by multiplication to HGFB. A nonzero vector in the last presentation may still be a boundary at finite colour. This calculation leaves the first map on column 5 open.

## Reproduction

Use the [level-36 dependencies](../../su3_window_20261221/level36/README.md#reproduce). From this directory run

~~~sh
python3 -Bu negative48.py
python3 -Bu adjoint.py
python3 -Bu stable42.py
python3 -Bu adjoint_stable.py
~~~
