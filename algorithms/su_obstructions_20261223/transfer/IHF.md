# Two surviving products at the negative level-46 top

[Search choice](../SEARCH48.md) · [Adjacent ranks](../quadratic/README.md) · [Three routes](words/IHF14.txt) · [Verification](ihf.py) · [Receipt](ihf.txt)

In the ordered relative $SU(3)$ complex take negative charge conjugation and fourteen letters. The undotted top has charges $(0,0;9,8,6)$, with the two dotted counts first. In [transposed Taylor rows](../../su_windows_20261220/PROOF.md), with $A=1,B=2,\ldots$, this gives
$$
\mathrm{IHF}_{14}\longrightarrow \mathrm{HGEB}_{14}
\longrightarrow \mathrm{GFDBB}_{13}.
$$
Both source copies are products of lower survivors. The first and second induced differentials have rank zero on this source. With flavour Dynkin labels $(9-8,8-6)=(1,2)$ each copy has $2\cdot3\cdot5/2=15$ components.

## Exact incoming rank

The [finite-colour split](kernel.cpp) gives minors modulo 251. Their sizes are rational lower bounds by the [signed frame construction](../../su3_window_20261221/level36/RANKS.md#minors-and-upper-bounds). Here $3\cdot24<251$.

| Letters | Cochains | Incoming | Outgoing | Difference |
|---|---:|---:|---:|---:|
| 12 | 46,373 | 7,561 | 38,812 | 0 |
| 13 | 158,719 | 38,812 | 119,902 | 5 |
| 14 | 361,406 | 119,902 | 241,502 | 2 |

At thirteen letters restriction to commuting diagonal letters supplies four independent stable classes. There is a fifth class. At [HGF](../quadratic/README.md) the two translates are stable and the remaining copy can be chosen lowest, outside the stable image. Append an exterior strip in rows one and two to IHF. The [two lowerings](../../su_windows_20261220/PROOF.md#taylor-lowering) recover the starting copy up to a nonzero scalar. In particular the exchange sum on the two new boxes is $(9-1)+(8-2)+1=15$, giving $2(21+1)-15=29$ for lowering followed by append. Lowerings preserve the stable image. Thus this translate is outside it and the dimension at thirteen is exactly five. The incoming rank at fourteen is exactly $119\,902$.

## Three words

Use the [survivors through level 36](../../su3_window_20261221/level36/PARTNERS.md). At GDD take its negative ten-letter copy. At HEE take the first basis column of its two positive eleven-letter copies in the specified signed solver order. The seeds have rational lifts with the prescribed residues by the exact adjacent ranks. In each word a step adding one box is a translation. Adding two or three boxes multiplies by a polarized quadratic or cubic scalar, respectively.

| Column | Route |
|---:|---|
| 0 | HEE → HFE → IFE → IHF |
| 1 | GDD → GED → GEE → HFE → HFF → HGF → IHF |
| 2 | GDD → GED → HED → HFE → HFF → HGF → IHF |

The [calculation](words.cpp) checks the three columns on all $580\,666$ outgoing rows. Adjoin the three columns to the length-thirteen split. Removing incoming pivots leaves nullity
$$
158\,719+3-38\,812-119\,904=6 .
$$
Substitution on all $361\,406$ rows gives the following projection of those six relations onto the three products, modulo 251.
$$
\begin{pmatrix}
0&0&0&0&0&0\\
75&111&-72&-42&-78&-24\\
78&5&-105&-124&-51&-35
\end{pmatrix}.
$$
This projection has rank one. In cohomology column 2 is $28$ times column 1 over this field. Columns 0 and 1 are independent. A rank-$119\,904$ augmented minor lifts, and the exact incoming rank then gives two rational product directions. They exhaust the upper bound $361\,406-119\,902-241\,502=2$.

## Consequence at the lower tops

The last two words have a nonzero prefix at HGF with twelve letters. At HFE the [two copies at twelve](../quadratic/README.md) consist of a translation from HEE and a lowest copy. The step from HEE into HFE uses row two. Appending from HFE through HFF to HGF uses rows three and two. On the HEE translate this would put row two twice in an exterior strip, giving zero. Consequently the product through GEE also spans the other HFE copy modulo translations. The surviving products therefore exhaust HFE, HFF and HGF at negative sign and twelve letters, with respective multiplicities two, two and one.

All products here use the [regular quantum completion](../../su_quantum_20261221/SATURATION.md#the-two-complexes). Translation preserves closed operators. The displayed columns are leading terms of closed series. Since the tops are undotted, no positive-order image can enter them. These copies survive all formal orders.

## Replay

Use the [level-36 dependencies](../../su3_window_20261221/level36/README.md#reproduce) and run from this directory

~~~sh
python3 -Bu ihf.py
~~~

Pass `--work PATH` to retain the frames and pivots in a new directory.
