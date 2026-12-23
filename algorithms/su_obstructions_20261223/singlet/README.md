# The new positive singlet lifts at first order

[Three classical representatives](../primaries/README.md) · [Ordered action](first.cpp) · [Separating functional](FFFB.dual.gz) · [Execution record](receipt.txt)

In the ordered relative complex of undeformed four-dimensional $\mathcal N=4$ super Yang–Mills with gauge group $SU(3)$, take charge conjugation $+1$ and letter count $Y=12$. Write the two dotted degrees first, followed by the three flavour degrees. At level $j=42$ the first induced differential $d_1$ has
$$
(0,0;7,7,7)\ \longrightarrow\ (1,1;6,6,6),
\qquad \dim\ker d_1=2,\qquad \operatorname{rank}d_1=1
$$
on the indicated Taylor multiplicity spaces. In [transposed rows](../../su_windows_20261220/PROOF.md) with $A=1,B=2,\ldots$ this is GGG to FFFB. The new lowest singlet pairs. The stable column and the translate of the [level-38 triplet](../triplet/README.md) survive. The [negative sign at length eleven](../primaries/PROOF.md#the-negative-sign) has a different origin.

## Exact boundary rank

Use $Q_0$ for the classical split. Each pair of adjacent ranks below first gives lower bounds by field minors, with the difference an upper bound on cohomology. Use the [rational signed frames](../../su3_window_20261221/level36/RANKS.md#minors-and-upper-bounds). The prime 251 exceeds three times the total Taylor degree. Stable products evaluated on diagonal jets supply the independent lower bounds in the last column.

| Type | $Y$ | Cochains | Incoming | Outgoing | Difference | Diagonal |
|---|---:|---:|---:|---:|---:|---:|
| FEEB | 10 | 145,198 | 41,094 | 104,045 | 59 | 59 |
| FEEB | 11 | 261,748 | 104,045 | 157,699 | 4 | 0 |
| FEEB | 12 | 308,061 | 157,699 | 150,341 | 21 | 21 |
| FFFB | 10 | 87,505 | 16,608 | 70,893 | 4 | 4 |
| FFFB | 11 | 247,961 | 70,893 | 177,066 | 2 | 0 |

At FEEB, the two even lengths fix both ranks at eleven. Its four copies admit a simultaneous kernel of the Taylor lowerings of dimension at least
$$
4-\dim H^{11}(\mathrm{EEEB})^+-\dim H^{11}(\mathrm{FEDB})^+-\dim H^{11}(\mathrm{FEEA})^+
=4-0-2-1=1 .
$$
Here $H^{11}$ denotes classical cohomology at eleven letters. The [previous census](../../su3_window_20261221/level36/README.md) supplies the three dimensions. The FEEA copy is itself killed by all lowerings, since EEEA, FEDA and FEE have zero positive multiplicity there.

The [Taylor lowering identity](../../su_windows_20261220/PROOF.md#taylor-lowering) injects both vertical strips
$$
(6,5,5,1)\longrightarrow(6,6,6,2),
\qquad (6,5,5,2)\longrightarrow(6,6,6,2).
$$
Their images are independent. Three successive lowerings detect the first strip and kill the second, which has only two new slots. This gives the matching lower bound two at FFFB. Consequently the dimension of the full boundary space in FFFB at twelve is exactly
$$
247\,961-70\,893-2=177\,066 .
$$

## The functional

Use in order the [GGG columns](../primaries/data/GGG.cycles.gz) with the [rational lifts](../primaries/PROOF.md#rational-witnesses) given there. Apply the [five ordered pair types](../../su3_d1_20261221/COMPONENTS.md) of the first correction $Q_1$, with the same common colour factor removed as at level 36. The [Taylor selection rule](../../su3_window_20261221/level36/PARTNERS.md) permits just the FFFB multiplicity for the induced first map. There is no incoming first map at the undotted source.

Write $B$ for the $453\,549\times247\,961$ boundary matrix at FFFB and $V$ for the three projected images. Denote the saved row by $\lambda$. The two tests are
$$
\operatorname{rank}_{251}(B\mid V)=177\,067,
\qquad
\lambda B=0,\qquad
\lambda V=(0,0,1)\pmod {251}.
$$
The notation $\operatorname{rank}_{251}$ means rank after reduction modulo 251. The [reverse solve](reverse.hpp) transposes the [successive eliminations](section.hpp), recovering one row at a time. The [separate verification](first.cpp) reads only the functional and applies the original transposed split on **every** length-eleven input, including columns omitted during elimination. All three images are closed. [Another evaluation](repack.hpp) leaves the equal leading blocks unfactored, changes coordinates by the two Taylor inclusions and projections, and agrees in all $3\cdot453\,549=1\,360\,647$ entries.

The first two rational images are boundaries by [stable completion](../../su_quantum_20261221/SATURATION.md#the-two-complexes) and by commutation of the first differential with translation of the triplet. The rank over the rationals is therefore at most $177\,066+1$ and the unit minor attains it. For a rational functional, retain independent boundary columns and the third image. Solve the transposed equations on their first independent rows reducing to a unit minor, lifting the free entries of the saved row to centred integers. The rank equality extends the annihilation to all other columns. Thus the third image has a nonzero class for every representative. There is no first correction to that source, so it cannot furnish a second differential.

## Translates at every higher derivative order

Let $x$ be the third source and $v=d_1x$. Every flavour lowering of $x$ belongs to GGF, whose two copies come from the two surviving GFF columns. Thus all three lowerings kill $v$ by [graded commutation](../../su_quantum_20261221/SATURATION.md#lowering-on-the-ordered-kernels). For a flavour $i$ write $T_i$ for right Taylor append and $L_i$ for lowering. The image $v$ is a flavour singlet of Taylor degree 20 with six of each flavour. The three distinct appends give
$$
L_3 L_2 L_1 T_1 T_2 T_3 v
=(22-6)(21-6)(20-6)v=3360v.
$$
The shorter composites give $14v$ and $210v$. Off-diagonal flavour replacements vanish on the singlet. All eight exterior translates therefore give nonzero pairs.

For either dotted direction write $T$ for its translation and $L$ for the leading dotted lowering. On a divided jet of total degree $k$ containing $n$ copies of this dot, the two orders of composition have coefficients $(n+1)k$ and $n(k-1)$. On a cochain of total Taylor degree $d$ and dotted count $n$ their commutator acts by $d+n$. Translation is injective on classical cohomology at positive degree. Indeed for a nonzero class $w$ let $m$ be maximal with $L^m w\ne0$. Then
$$
L^{m+1}Tw=(m+1)(d+n-m)L^m w\ne0,\qquad 0\le m\le n .
$$
Both dotted translations commute with $d_1$. For $r$ distinct flavour appends and $s$ dotted derivatives, the image contains
$$
\binom{3}{r}(s+1)\quad\text{independent components at}\quad j=42+2r+3s,\qquad
0\le r\le3,\quad s\ge0 .
$$
The components have distinct charges. This counts the stated family only.

## Reproduce

Use the [level-36 dependencies](../../su3_window_20261221/level36/README.md#reproduce). From the repository root run

~~~sh
python3 -Bu algorithms/su_obstructions_20261223/primaries/verify.py
python3 -Bu algorithms/su_obstructions_20261223/triplet/verify.py
python3 -Bu algorithms/su_obstructions_20261223/singlet/verify.py --compare --regenerate
~~~

The last command regenerates all signed inputs, checks the saved row, compares the two suffix bases and reconstructs a detecting row. Omitting the optional flags keeps the signed minors, closure and the full functional test. In the decompressed functional each packet header gives the nonsingle letter sizes, the row count and one column. Read the centred residues in signed path order, with equal leading runs grouped by their endpoint.
