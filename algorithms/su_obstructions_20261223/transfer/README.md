# Two independent first lifts at level 44

[Classical generators](../quadratic/README.md) · [Second order on the kernel](../quadratic/SECOND.md) · [Replay](verify.py) · [Receipt](receipt.txt) · [Negative fifteen-plet at 38](FIFTEEN.md) · [Product tests](PRODUCTS.md) · [New sextet after the first lift at 46](IGG.md) · [Two negative products at 46](IHF.md) · [Three first lifts at 48](HHH.md) · [Adjoints and decuplets](ADJOINT.md) · [A new classical triplet at 50](IHH.md) · [Annihilators of the first image at 36](ANNIHILATOR.md)

In the ordered relative complex of $SU(3)$ take charge conjugation $-1$ and thirteen letters. In [transposed Taylor rows](../../su_windows_20261220/PROOF.md) write $A=1,B=2,\ldots$. The compact tops of HGG and GFFB have charges $(0,0;8,7,7)$ and $(1,1;7,6,6)$, with the two dotted counts first. On this source the first induced differential has
$$
\dim H^{13}(\mathrm{HGG})^-=74\,967-23\,977-50\,986=4,\qquad
\operatorname{rank}d_1=2,\qquad
\dim\ker d_1=2 .
$$
The rank counts copies. The flavour triplet gives $2\cdot3=6$ independent component images. There is no incoming positive-order map to the undotted top.

| [Source column](../quadratic/data/HGG.cycles.gz) | Origin | First image | Second image |
|---|---|---|---|
| 1 | Stable HGF translate | Zero | Zero |
| 2 | Other independent HGF translate | Zero | Zero |
| 3 | Quadratic times the GGF class at eleven letters | Nonzero | Does not reach this page |
| 4 | New classical generator | Independent of column 3 | Does not reach this page |

The [product calculation through second order](../quadratic/SECOND.md) proves the two zeros in each of the first two rows. The [ordered local coefficients](../angular/README.md) apply at cochain level. They give no additional lift on this source.

## Computing the two images

Write $Q_0$ for the classical split and $Q_1$ for the first correction. Use the [rational source lifts](../quadratic/README.md#adjacent-ranks) and the [compact first-map rule](../../su3_window_20261221/level36/PARTNERS.md). In [first.cpp](first.cpp) apply the [five pair types](../../su3_d1_20261221/COMPONENTS.md) to every source packet using the same common colour factor as in the [singlet calculation](../singlet/README.md). Let $V$ consist of the four projected images. The independent split calculation checks $Q_0$ closure on all $124\,090$ source and $2\,655\,094$ target equations per column modulo 251.

Let $D$ be the canonical contraction of a Taylor lowering followed by a translation. The [right contraction and append](../../su_windows_20261220/PROOF.md#taylor-lowering) both anticommute with $Q_0$, so $D$ commutes with it. Work in the ordinary polarized slots of the transposed description. On a single block of size $k$, contracting any slot and appending it back contributes $k(k-1)$ to the diagonal. For distinct blocks of sizes $i\ge2$ and $j\ge1$, alternate the origin, move its last slot to the end of the destination, then alternate the new blocks. The $i$ equal terms and the lowering weight give $i(i-1)$. Include the graded signs for moving the two blocks into position and restoring order. The implementation [transfer.cpp](transfer.cpp) checks the commutation equation in both signs on smaller diagrams.

Let $B$ be the split from length twelve to thirteen in GFFB and $A$ the preceding split from eleven to twelve. In the following calculation all ranks are over the field with 251 elements. The [signed frames](../../su3_window_20261221/level36/RANKS.md#minors-and-upper-bounds) retain every finite-colour relation. Project out independent incoming pivots and use $BA=0$. The dimensions and the augmented rank are
$$
605\,687\xrightarrow{A}1\,455\,515\xrightarrow{B}2\,347\,957,\qquad
\operatorname{rank}A\ge468\,854,\qquad
\operatorname{rank}(B\mid V\mid DV)=986\,650.
$$
Restrict the length-twelve inputs to the complement of the $468\,854$ certified incoming pivots. This leaves the image unchanged by nilpotence. On this complement the augmented nullity is
$$
1\,455\,515+8-468\,854-986\,650=19.
$$
The [reverse substitution](tape.inc) checks all $2\,347\,957$ original equations on each of these nineteen columns. Projecting the kernel onto the eight appended coordinates gives rank six, with rows **3 and 4 identically zero**. It follows that columns 3 and 4 of $V$ are independent modulo $B$ and all four columns of $DV$ lie in the image of $B$. Hence
$$
\operatorname{rank}B=986\,650-2=986\,648,\qquad
\dim\ker B=1\,455\,515-986\,648=468\,867.
$$
Take the $19-6=13$ independent cycles in the complement from the kernel of that projection. Denote the matrix of their $D$ images by $W$. They are closed, and a separate incoming minor gives
$$
\operatorname{rank}(A\mid W)=468\,867
=1\,455\,515-986\,648.
$$
Consequently every cycle is a boundary plus a $D$ image of a cycle. The induced action on the whole length-twelve cohomology in this field is surjective and hence invertible. Only the lower bound on the rank of $A$ was needed.

## Why the two classes lift to characteristic zero

Use the free signed complex over $R=\mathbb Z_{(251)}$, the rationals with denominators prime to 251. The [colour and slot frames](../../su_windows_20261220/PROOF.md) have unit pivots here. Write $H^Y(R)$ for its cohomology at length $Y$ and $H^Y(\mathbb F_{251})$ for cohomology after reduction. Write $[251]$ for the kernel of multiplication by 251. The coefficient sequence gives the $D$-equivariant exact sequence
$$
0\longrightarrow H^{12}(R)/251H^{12}(R)
\longrightarrow H^{12}(\mathbb F_{251})
\longrightarrow H^{13}(R)[251]\longrightarrow0 .
$$
The invertible middle action induces a surjection on the right, hence an isomorphism. If $D$ killed a nonzero torsion class in $H^{13}(R)$ it would also kill a nonzero multiple of order 251. Thus $D$ is injective on the finite torsion module and acts invertibly on its reduction inside $H^{13}(\mathbb F_{251})$.

A rational dependence of the last two classes could be cleared to a linear combination with coefficients in $R$, at least one a unit, whose class is torsion. Its reduction is nonzero by the projected kernel calculation and killed by $D$, a contradiction. This proves the lower bound two over the rationals without assuming stability of the boundary rank under reduction. The two independent HGF translations give the upper bound two.

## Reproduce

Use the [level-36 dependencies](../../su3_window_20261221/level36/README.md#reproduce) with assertions enabled. From the repository root run

~~~sh
python3 -Bu algorithms/su_obstructions_20261223/quadratic/verify.py --compare
python3 -Bu algorithms/su_obstructions_20261223/transfer/verify.py
~~~

Pass `--work PATH` with a new directory to retain the frames, pivots and full logs. The [open-colour character calculation](dimensions.py) predicts the dimensions of equal-letter frames. The [frame code](memo.cpp) selects independent columns on a rectangle of the projector, recomputes their full embeddings, and checks a left inverse. The [split solver](kernel.cpp) uses [streamed elimination](spill.inc) for large packets. Its sampled rows certify lower bounds. Full substitution, nilpotence and the matching counts above supply the upper bounds.
