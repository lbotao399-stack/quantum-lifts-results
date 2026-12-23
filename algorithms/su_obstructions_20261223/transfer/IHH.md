# One new classical triplet at level 50

[Choice of sources](../SEARCH50.md) · [Contraction test](ihh.py) · [Direct product test](ihh_check.py) · [Stable images](ihh_stable.py) · [Numerical record](ihh.txt)

For $SU(3)$ the undotted top of transposed Taylor shape IHH, with $A=1,B=2,\ldots$, has flavour degrees $(9,8,8)$. Removing eight flavour determinants leaves the fundamental triplet. The compact tops at the two successive shifts are HGGB and GFFBB. With the subscript indicating the number of letters, the positive charge-conjugation test is
$$
\mathrm{IHH}_{14}\longrightarrow\mathrm{HGGB}_{14}
\longrightarrow\mathrm{GFFBB}_{13}.
$$
There is **one new classical generator** with three components. The eight copies consist of six translations, one further product and this generator. Only one of the eight copies belongs to the classical stable image. The first differential on the new generator is open.

## The signed complexes

The [finite-colour split](../../su3_window_20261221/level36/RANKS.md#minors-and-upper-bounds) gives the following lower bounds by minors at 251. The sign specifies charge conjugation.

| Sign | Letters | Cochains | Incoming | Outgoing | Difference |
|---|---:|---:|---:|---:|---:|
| $+$ | 13 | 64,700 | 12,509 | 52,191 | 0 |
| $+$ | 14 | 190,913 | 52,191 | 138,714 | 8 |
| $+$ | 15 | 392,808 | 138,714 | 254,094 | 0 |
| $-$ | 12 | 14,884 | 1,782 | 13,102 | 0 |
| $-$ | 13 | 65,380 | 13,102 | 52,275 | 3 |
| $-$ | 14 | 189,194 | 52,275 | 136,919 | 0 |

Nilpotence and the adjacent zeros force equality in both incident ranks at each nonzero entry. At both nonzero entries the cohomology is free over the local ring of rationals with denominators prime to 251. To lift the eight positive columns $X$ of the [split solver](kernel.cpp), keep the free coordinates as centred integers and use the same outgoing unit minor. The exact rank makes the other equations automatic. Reduction checks all $392\,808$ rows.

## Proper products and translations

The [three-colour census](../../su3_window_20261221/level36/data/su3-36.json.gz) first departs from the stable image at level 30 among undotted tops. An undotted product can only use undotted factors, and $30+30>50$. Every proper product therefore has a stable factor. Apply polarized traceless Cayley–Hamilton and move translations off that factor by Leibniz as in the [last-operation reduction](../primaries/PROOF.md#upper-bound-of-one-at-gff). A final append has parent HHH or IHG. Removing a horizontal strip gives exactly the four other possibilities below.

| Last multiplication | Parent | Sign | Letters | Incoming | Outgoing | Upper bound |
|---|---|---|---:|---:|---:|---:|
| Quadratic | IHF | $+$ | 12 | 7,429 | 39,300 | 0 |
| Quadratic | HHG | $+$ | 12 | 5,168 | 21,732 | 1 |
| Cubic | HHF | $-$ | 11 | 1,242 | 8,189 | 0 |
| Cubic | IHE | $-$ | 11 | 800 | 7,109 | 0 |

The [HHG line](PRODUCTS.md#hgg-and-hhg) is the twice-translated first-lifting singlet at 42. Write $p$ for the [word](words/IHH14.txt) starting at [GGG column 2](../primaries/README.md#selecting-the-two-new-classes), appending to HGG and HHG and multiplying by the quadratic to IHH. Columns here start at zero. The split annihilates this column on $392\,808$ rows.

Let $D$ be a [Taylor lowering followed by an append](transfer.cpp), contracted over the slot. The [exterior-strip calculation](ADJOINT.md#positive-sign) gives a nonzero scalar on each proper translated summand. For a vertical strip of $k$ boxes over a lowest tensor of degree $d$, the scalar is $k(d+k-1)$ minus the sum of the new contents and minus $k(k-1)/2$. Each content is column minus row. Lowest means killed by every Taylor lowering. For IHH the possible terms are

| Parent | New rows | Scalar | Multiplicity at 251 |
|---|---|---:|---:|
| HHH | 1 | 16 | 0 |
| IHG | 3 | 19 | 1 |
| HHG | 1, 3 | 34 | 1 |
| IGG | 2, 3 | 36 | 3 |
| HGG | 1, 2, 3 | 50 | 1 |

Adjoin $X,DX,p$ in this order to the incoming split. Removing the 12,509 preceding independent pivots preserves its image. The augmented nullity is
$$
64\,700+17-12\,509-52\,199=9.
$$
All nine solutions satisfy the original $190\,913$ equations. Their projection to the 17 appended coordinates has invertible bottom square of size nine. The negative of the top eight rows times the inverse of this square gives the coordinates of $(DX,p)$ in $X$. The [full matrix](ihh.txt) yields
$$
\operatorname{rank}D=6,\qquad
\operatorname{rank}(D\mid p)=7
\pmod{251}.
$$

The lowest projector $R$ is the product of $1-D/e$ over the five distinct scalars $e$ in the table. They are units, so both the image and the complementary image split over the local ring. Their ranks are unchanged by reduction. The first two coordinates of the first projected cycle and projected product are
$$
\begin{pmatrix}244&130\\201&129\end{pmatrix},
\qquad 244\cdot129-201\cdot130=5\,346\equiv75\pmod{251}.
$$
Consequently $Rp$ is independent of the six translated columns and $RX_0$ is independent of all seven. This gives $8-6-1=1$ new generator over the rationals. In the fixed basis $X$ the representative $RX_0$ reduces to
$$
(244,201,38,232,138,148,56,220).
$$

## The stable copy and the two signs

The [presentation of stable products](ihh_stable.py) gives the following bounds. The [relation minors at 251](../quadratic/README.md#stable-images-with-zero-diagonal) lift over the rationals.

| Top | Letters | Last columns | Relations | Upper bound | Diagonal rank at 251 |
|---|---:|---:|---:|---:|---:|
| IGG | 14 | 19 | 18 | 1 | 0 |
| IHG | 14 | 12 | 11 | 1 | 0 |
| IHH | 14 | 1 | 0 | 1 | 0 |
| HGGB | 14 | 664 | 593 | 71 | 55 |

The stable [IGG column 0](IGG.md#eight-products) appends to [IHG column 2](ADJOINT.md#positive-sign). This last column is nonzero and has contraction eigenvalue 17 modulo 251. At IHG only the one-slot translation of a lowest IGG tensor has that eigenvalue. Hence the stable IGG column has a nonzero lowest component. The lowering and translation operations preserve stable products. The [vertical strip injection](../../su_windows_20261220/PROOF.md#taylor-lowering) in rows two and three therefore gives a nonzero stable IHH copy. The stable rank is exactly one. The remaining seven copies contribute $7\cdot3=21$ classical components outside this image.

The first and second differentials vanish on **five** independent positive translations. Indeed the strips from [HGG and HHG](PRODUCTS.md#hgg-and-hhg) and the three from [IGG](IGG.md#the-cubic-calculation) have this property. One translation from IHG and two lowest directions remain to be tested. The two differentials respect translations in the graded sense, and an undotted source has no incoming differential of positive order.

At **negative** sign and thirteen letters all three copies lift at first order. Append to the [lowest HHH singlet](HHH.md#the-full-first-map) in row one, and to the [two lowest HGG triplets](README.md) in rows one through three. Their first images, before appending, are lowest at GGGB and GFFB respectively. For the first this follows by commutation with [lowerings](../../su_quantum_20261221/SATURATION.md#lowering-on-the-ordered-kernels), and for the second it follows from the [vanishing at HGF](../quadratic/SECOND.md). The same strips land at HGGB with contraction scalars
$$
23-7=16,\qquad 3(21+2)-(7+5+4)-3=50 .
$$
Both strips inject. Their eigenvalues are different, so the resulting first rank is $1+2=3$, or nine components. This exhausts the negative thirteen-letter bound.

## The remaining first maps

The [first image of the level-42 singlet](ADJOINT.md#first-target-of-the-singlet) belongs to the kernel of diagonal restriction at FFFB. The following ranks describe the action on this entire five-dimensional kernel **in the stable presentation modulo 251**. Each route starts by translating from FFFB to GFFB at twelve letters.

| Remaining steps | Rank |
|---|---:|
| Translate to GGFB, multiply by the quadratic to HGGB | 5 |
| Multiply by the quadratic to HGFB, translate to HGGB | 4 |
| Both routes together | 9 |

The translates of the diagonal kernels at HGFB, GGGB and HGGA have ranks $5,4,2$ and joint rank 11. Adjoining the first route raises 11 to 14. Adjoining the second alone leaves 11 unchanged. This separates the two tests for products. Evaluating the actual first image and accounting for any further finite-colour boundaries are essential for deciding either rank in cohomology.

## Independent check at 239

Use a new table of 210 diagrams and [generate the cycles anew](ihh_check.py) at 239. Take all six positive IHG cycles at fourteen letters and the positive HHG line at twelve. The [seven columns](words/IHHcheck.txt) append from IHG or multiply by the quadratic from HHG. No contraction matrix or choice of a lowest vector is used in this calculation.

The columns pass the split on $392\,808$ rows. At the incoming split the augmented nullity is
$$
64\,700+7-12\,509-52\,198=0 .
$$
Hence the seven directions are independent modulo boundaries at this prime too.

## Reproduction

Use the [level-36 dependencies](../../su3_window_20261221/level36/README.md#reproduce) and run the following commands from this directory.

~~~sh
python3 -Bu ihh.py
python3 -Bu ihh_check.py
python3 -Bu ihh_stable.py --compare
~~~
