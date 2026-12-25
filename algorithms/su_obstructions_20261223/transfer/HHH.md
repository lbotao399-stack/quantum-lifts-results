# A new level-48 singlet lifts at first order

[Search choice](../SEARCH48.md) · [Two first lifts at 44](README.md) · [Source calculation](hhh.py) · [Receipt](hhh.txt)

In the ordered relative complex for $SU(3)$ take charge conjugation $-1$ and thirteen letters. With two dotted counts before the three flavours, the compact top has charges $(0,0;8,8,8)$. In [transposed Taylor rows](../../su_windows_20261220/PROOF.md) with $A=1,B=2,\ldots$, the first and second shifts from this source are
$$
\mathrm{HHH}_{13}\longrightarrow\mathrm{GGGB}_{13}
\longrightarrow\mathrm{FFFBB}_{12}.
$$
The subscripts count letters. There are three classical singlets. Two are translations with independent first images. The third generates a new classical line after quotienting by every proper product and translation. Its first image is independent of those of the two translations. The first differential has rank three.

## The three classical copies

The [signed split solver](kernel.cpp) gives the following lower bounds on the incoming and outgoing ranks by minors over the field with 251 elements. The table uses the [signed finite-colour construction](../../su3_window_20261221/level36/RANKS.md#minors-and-upper-bounds), with $251>3\cdot24$.

| Rows | Sign | Letters | Cochains | Incoming | Outgoing | Difference |
|---|---|---:|---:|---:|---:|---:|
| HHE | $+$ | 10 | 1,572 | 129 | 1,443 | 0 |
| HHF | $-$ | 11 | 9,431 | 1,242 | 8,189 | 0 |
| HGF | $-$ | 13 | 117,515 | 42,283 | 75,229 | 3 |
| HGG | $-$ | 13 | 74,967 | 23,977 | 50,986 | 4 |
| HHG | $-$ | 13 | 78,184 | 21,419 | 56,762 | 3 |
| HHH | $-$ | 12 | 9,828 | 1,526 | 8,302 | 0 |
| HHH | $-$ | 13 | 34,345 | 8,302 | 26,040 | 3 |
| HHH | $-$ | 14 | 79,014 | 26,040 | 52,974 | 0 |

At HHH the zeros at twelve and fourteen force both incident ranks at thirteen over the rationals. In particular
$$
34\,345-8\,302-26\,040=3.
$$
Any proper product has a stable factor. Indeed each of two factors outside the stable image would have to occur at level 24. The [census through 36](../../su3_window_20261221/level36/data/su3-36.json.gz) has only the seven-letter BBBBB line outside that image through 24. Two copies have fourteen letters and nonzero dotted support.

Move all translations off the stable factor by Leibniz, allowing an overall translation of the product. By the [last-operation reduction](../primaries/PROOF.md#upper-bound-of-one-at-gff), a term can end with a quadratic from HHF, a cubic from HHE, or a translation from HHG. The first two spaces vanish in the table. Thus the entire denominator is the translation image.

Call a copy lowest when all Taylor lowerings kill it. Use the [exterior strip decomposition](../../su_quantum_20261221/SATURATION.md#which-relations-can-add-a-direction) and the [calculation at HGF and HGG](../quadratic/README.md). At HGF two of the three copies are translations, leaving one lowest copy. At HGG two of the four are translations, leaving two lowest copies. To reach HHG append the strip in rows two and three from HGF, or the second row from either lowest HGG copy. These three images are independent by [Taylor lowering](../../su_windows_20261220/PROOF.md#taylor-lowering). They attain the bound at HHG. In reaching HHH the first route repeats row three, so its exterior projection is zero. The two other routes append the vertical strip in rows two and three from HGG, which is injective. This leaves
$$
3-2=1
$$
new classical singlet. It lies outside the stable image as a connected stable class of length thirteen would require first row thirteen.

## A representative of the lowest line

Use the [contraction](transfer.cpp) $D$ of one Taylor lowering followed by a translation. On a two-box exterior strip over a lowest copy of degree $d$, the [lowering identity](../../su_windows_20261220/PROOF.md#taylor-lowering) gives twice $d+1$ minus the sum of exchanges of a new and an old slot. The sum of exchanges is the sum of the two new contents, with the exchange between the two new slots subtracted. The latter acts by $-1$. A box has content column minus row. Consequently on the two translated HHH copies
$$
D=2(22+1)-\big((8-2)+(8-3)+1\big)=34 .
$$
On the lowest line $D=0$.

Let $X$ contain the three cycles obtained from the independent pivots at lengths twelve and thirteen. They are checked on all $79\,014$ outgoing rows. Use a second elimination at length twelve, adjoining $X$ and $DX$ to the split. Its nullity on the complement of the preceding pivots is
$$
9\,828+6-1\,526-8\,305=3 .
$$
The three relations on all $34\,345$ rows have an invertible projection onto the last three coordinates. Solving for $[DX]$ in the basis $[X]$ gives
$$
D=
\begin{pmatrix}
135&88&137\\
97&121&144\\
91&211&63
\end{pmatrix}
\pmod{251},\qquad
D^2=34D,\qquad
\operatorname{rank}D=2,\qquad
D\begin{pmatrix}48\\-21\\1\end{pmatrix}=0 .
$$
To fix a rational representative, keep the centred free entries and solve the same unit pivot equations over the rationals. The ranks above make the omitted rows automatic. Apply $1-D/34$ to the combination with coefficients $48,-21,1$. This kills all translates and fixes the lowest summand. Its residue is the displayed nonzero vector.

## First images of the translations

The [first differential at HGG](README.md) has rank two and kills exactly its two translates. Its image is killed by all lowerings. Indeed the undotted source has no dotted predecessor, and flavour lowerings lead to HGF, where the [first differential vanishes](../quadratic/SECOND.md), or to GGG, which vanishes at this sign and length. Use [commutation in the graded sense](../../su_quantum_20261221/SATURATION.md#lowering-on-the-ordered-kernels).

The two images have GFFB top. Translating in rows two and three to GGGB preserves independence. The two new contents give
$$
2(21+1)-\big((7-2)+(7-3)+1\big)=34 .
$$
The flavour strip on the compact tops is the antisymmetric two-flavour component. Both before and after the shift it occurs once in the product of a triplet and the dual triplet, and the Taylor append gives that component by the exterior injection. Thus the HHH first rank is at least two. Any first image of its lowest line is killed by every lowering and cannot be a nonzero linear combination of those two translates. There is no incoming positive-order differential at HHH.

## The full first map

Let $V$ be the three first images of $X$ in GGGB. The [ordered action](first.cpp) uses the [same five pair types](../../su3_d1_20261221/COMPONENTS.md) as at level 36. The [reverse identity](../../n4_d2_20261219/WARD.md#relative-complex-nilpotence-and-the-page-map) leaves only this top in cohomology. The products of the two classical splits with $X$ and with $V$, respectively, vanish on $79\,014$ and $3\,461\,739$ rows. To distinguish the lowest image from the two translated images, include $DV$ in the test.

Write $A$ and $B$ for the two consecutive GGGB splits through length twelve. At 251 the [elimination](kernel.cpp) gives
$$
\dim C^{12}=891\,928,\qquad
\operatorname{rank} A\ge209\,998,\qquad
\operatorname{rank}(B\mid V\mid DV)=681\,933.
$$
Here $C^{12}$ is the twelve-letter cochain space. Omit the $209\,998$ pivot coordinates of $A$ from the domain of $B$. This leaves its image unchanged by $BA=0$. The remaining nullity is
$$
891\,928+6-209\,998-681\,933=3 .
$$
[Back substitution](tape.inc) verifies the three relations on all $2\,104\,471$ original rows. Their projection onto the added columns, in order $V,DV$, is
$$
\begin{pmatrix}
-41&40&103\\
-47&-38&-107\\
-66&125&-64\\
-31&36&-3\\
51&7&-61\\
-121&66&122
\end{pmatrix}\pmod{251}.
$$
The bottom square is invertible. Thus there is no relation on $(B\mid V)$ on the retained domain. In particular
$$
\operatorname{rank}(B\mid V)=681\,933,\qquad
\operatorname{rank}B=681\,930=891\,928-209\,998 .
$$
The negative of the top square times the inverse of the bottom square reproduces the displayed source contraction. This checks the action on the lowest line as well as the two translates.

Both rank lower bounds lift over the rationals using the rational source cycles above. Nilpotence and the minor of $A$ still give $\operatorname{rank} B\le681\,930$. Hence
$$
\operatorname{rank}d_1=3,\qquad\dim\ker d_1=0.
$$
Adding any first correction changes $V$ by boundaries. None of the three copies reaches the second page.

## Replay

Use the [level-36 dependencies](../../su3_window_20261221/level36/README.md#reproduce). From this directory run

~~~sh
python3 -Bu hhh.py --first
~~~

Omit `--first` to stop after isolating the lowest classical line. Use `--work PATH` to keep the bases, pivots and log files in a new directory.
