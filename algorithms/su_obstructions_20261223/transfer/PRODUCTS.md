# First-page survivors generated below the test level

[Search choices](../DOTTED.md) · [Positive HGG and HHG](products.py) · [JFF and FFFAA](lineage.py) · [Rank record](products.txt)

Use transposed Taylor rows $A=1,B=2,\ldots$ and the [ordered relative complex](../../su_quantum_20261221/SATURATION.md#the-two-complexes) of $SU(3)$. Signs are charge conjugations and $Y$ counts letters. Each entry below is a multiplicity at the compact top. The component of the second induced map out of each **surviving** subspace is zero.

| Top | Level | Sign | $Y$ | Cochains | Incoming | Outgoing | Classical | First rank | Remaining |
|---|---:|---|---:|---:|---:|---:|---:|---:|---:|
| FFFAA | 42 | $+$ | 10 | 113,755 | 22,497 | 91,247 | 11 | 0 | 11 |
| FFFAA | 42 | $+$ | 12 | 562,645 | 220,625 | 341,987 | 33 | 0 | 33 |
| HGG | 44 | $+$ | 12 | 31,493 | 7,453 | 24,037 | 3 | 1 | 2 |
| HGG | 44 | $+$ | 14 | 123,164 | 50,006 | 73,157 | 1 | 0 | 1 |
| JFF | 44 | $-$ | 12 | 23,588 | 3,886 | 19,700 | 2 | 0 | 2 |
| JFF | 44 | $-$ | 14 | 159,546 | 55,975 | 103,565 | 6 | 0 | 6 |
| HHG | 46 | $+$ | 12 | 26,901 | 5,168 | 21,732 | 1 | 1 | 0 |
| HHG | 46 | $+$ | 14 | 156,688 | 56,504 | 100,182 | 2 | 0 | 2 |

There is no incoming positive-order differential at any listed source. In FFFAA the two dotted degrees are $(2,0)$, so a positive-order predecessor would need a negative second dotted degree. The other sources are undotted. These results are specific to the displayed lengths and signs. The [two independent negative HGG lifts](README.md) are at thirteen letters.

## HGG and HHG

At twelve letters translate the two [lowest GFF copies](../primaries/PROOF.md#the-two-translations) by the three-box vertical strip to HGG. Both survive by the [triplet calculation](../triplet/README.md). Now take the [first-lifting singlet at GGG](../singlet/README.md). Its first image is killed by the ordinary Taylor lowerings. For a flavour lowering this follows by commutation with the induced differential since the two GGF copies survive. A dotted lowering kills the undotted source. The [lowering identity](../../su_windows_20261220/PROOF.md#taylor-lowering) injects the corresponding one- and two-slot exterior translates of the image at the shifted tops. Equivalently on the flavour highest vector add the first flavour, then the second. Removing each added flavour again gives a nonzero factor. Thus the singlet supplies one first lift at each of HGG and HHG. Together these constructions attain the respective upper bounds three and one.

At fourteen letters take the second [GGF column](../primaries/data/GGF.cycles.gz), a translate of the surviving nonstable GFF class. Use a quadratic scalar to reach HGG. To reach HHG use this quadratic followed by one append, and use one append to HGF followed by a quadratic. The [three explicit columns](parents.cpp) give augmented incoming ranks
$$
50\,006+1=50\,007,\qquad 56\,504+2=56\,506 .
$$
Both neighbouring upper bounds at thirteen and fifteen are zero for both diagrams. This fixes the two incident ranks over the rationals. Products and translations of regular surviving cycles give regular lifts of all three columns.

## JFF

At twelve letters the [IEE calculation](FIFTEEN.md) gives five copies and a three-dimensional translation image. The [lowering decomposition](../../su_quantum_20261221/SATURATION.md#which-relations-can-add-a-direction) leaves two independent lowest copies. Append the vertical strip in rows one, two and three. The resulting two JFF classes exhaust the bound
$$
23\,588-3\,886-19\,700=2.
$$
They survive by the IEE calculation. At fourteen letters the [six words](words/JFF14.txt) start from the negative GDD class at ten letters and the positive HEE space at eleven. All seeds survive by the [level-36 result](../../su3_window_20261221/level36/PARTNERS.md). The augmented incoming rank is $55\,981$, and $55\,981+103\,565=159\,546$. At thirteen the four diagonal evaluations attain the upper bound four. At fifteen the upper bound vanishes.

## FFFAA

At ten and twelve letters the diagonal ranks are ten and twenty-nine, leaving one and four directions to check. Evaluate the [eleven words](words/FFFAA10.txt) and [thirty-three words](words/FFFAA12.txt) starting from the quadratic and cubic scalar traces. The signed split and the actual products give
$$
\begin{aligned}
22\,497+11&=22\,508,&22\,508+91\,247&=113\,755,\\
220\,625+33&=220\,658,&220\,658+341\,987&=562\,645.
\end{aligned}
$$
The neighbouring upper bounds vanish at nine and thirteen. At eleven the positive FEEA copy is killed by every lowering since EEEA, FEDA and FEE have zero multiplicity of this sign and length. The vertical strip in rows two, three and five gives one FFFAA class, attaining the bound there. This fixes both incident ranks in each row. The explicit columns are stable and exhaust both spaces, including every direction missed by diagonal restriction.

## Reconstruction

The [signed elimination](kernel.cpp) uses minors modulo 251. An augmented rank is a rational lower bound since all parent columns have rational lifts and the operation matrices have unit denominators. In each product test subtract the exact incoming rank to obtain the lower bound in cohomology.

In a word file the first line counts spaces. Each header lists the diagram, length, number of columns and number of parent groups. Zero groups indicate seeds. A parent group gives its diagram, length, number of operations and pairs of zero-based input and output column numbers. The increase in Taylor degree specifies an append, a quadratic or a cubic for one, two or three slots. [words.cpp](words.cpp) evaluates all operations. [streamcup.hpp](streamcup.hpp) carries the marked slots through successive spectators and compares against the full product matrices in spaces with fewer than $15\,000$ coordinates.

Run with the [level-36 dependencies](../../su3_window_20261221/level36/README.md#reproduce) from the repository root

~~~sh
python3 -Bu algorithms/su_obstructions_20261223/transfer/products.py
python3 -Bu algorithms/su_obstructions_20261223/transfer/lineage.py
~~~
