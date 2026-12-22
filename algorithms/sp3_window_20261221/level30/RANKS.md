# Classical ranks through level 30 for $Sp(3)$

[Counts](README.md) · [Verification](verify.py) · [Endpoint replay](replay.py) · [Previous calculation](../../so7_sp3_29_20261221/CLASSICAL.md)

Use the universal trace complex $C$, its specialization ideal $I$ and letter number $Y$ of the previous calculation. The stable image is the image of $H^Y(C)$ in $H^Y(C/I)$. At every transposed Taylor diagram $t$ the two equalities are
$$
\begin{aligned}
\dim\operatorname{im}\bigl(H^Y(C)\to H^Y(C/I)\bigr)
 &=\dim H^Y(C)-\dim H^Y(I)+\dim\ker\bigl(H^Y(I)\to H^Y(C)\bigr),\\
\dim H^Y(C/I)
 &=\dim\operatorname{im}\bigl(H^Y(C)\to H^Y(C/I)\bigr)
 +\dim\ker\bigl(H^{Y+1}(I)\to H^{Y+1}(C)\bigr).
\end{aligned}
$$

With Taylor degree $d=|t|$, the least level is $2d+|t_{>3}|$, where the last term counts the boxes below the first three rows. The [two-strip expansion](../../so7_sp3_29_20261221/native.py) gives 424 diagrams. Of the 66 new ones, 27 have $d=15$ and at most three rows. For these [the complete scalar-sector calculation](../../bmn_level_census_20261205/data/complete-Sp3.json) gives every length rank including all nonscalar intermediate letters. The stable and proper-product ranks both equal cohomology. The replay checks the input digest, finite dimensions and both adjacent ranks. The other 39 have $d\le14$, so the [resolution](../RESOLUTION.md) with the [fourteen-letter bound](../../so7_sp3_29_20261221/CLASSICAL.md#symplectic-rank-three) applies unchanged.

## Cancelling the remaining pairs

Work over the rationals localized at 251 and repeat at 239. Use [unit cancellation](../../so9_window_20261221/RANKS.md#saturation) on the full differential, with the ordinary join first. Every indicated pivot is a unit. Lower bounds on surviving dimensions below use cycles lifting over the local ring, the exact sequence and rational rank bounds. A zero residue alone gives no upper bound on a rational rank.

Below degree fifteen, the two endpoint spaces $F_4$ and $G$ compress 2,850,859 relation cochains to 29,643 coordinates after joining. The two ordinary dimensions before positive hooks are 2,304 and 410. The [crossing](../RESOLUTION.md#the-map-between-them) cancels 365 from each, with the chain identity checked on 402,684 entries on 126 common diagrams. As before, $p$ counts odd open ends and $q$ counts excess Taylor slots in positive closed hooks. The corresponding lengths in $F_4,G$ are $d-p-q$ and $d-2-p-q$.

* The [ordinary cut](cut.cpp) at $(p,q)=(1,1)$ reaches the full $(3,0)$ rows of $F_4$ at $BBBBBB$ and $DDDB$ with ranks $1/1$ and $2/2$ on one and eight trials. At $DDDB$ this cancels two length-eleven rows against length twelve.
* Use the [corrected quadratic hook](../../so7_sp3_29_20261221/TRANSFER.md#one-positive-quadratic-hook) on the same bidegree. Its four terms include the crossing of the preimage. The [full joint check](level.patch) gives the next cancellations. A row of the table gives the crossing rank, then the joint rank including those four terms, then the increase.

| Diagram | Crossing | Joint | Increase |
|---|---:|---:|---:|
| $FDD$ | 2 | 3 | 1 |
| $EDDA$ | 1 | 2 | 1 |
| $EDCB$ | 1 | 2 | 1 |
| $FDBB$ | 3 | 5 | 2 |
| $GCBB$ | 5 | 5 | 0 |
| $HBBB$ | 3 | 3 | 0 |
| $EEBB$ | 3 | 3 | 0 |
| $FCCB$ | 1 | 1 | 0 |

At $FDBB$ the four individual differential ranks are $7,10,11,6$. On flattening these four differential matrices the sole relation is $(1,1,1,1)$. The cancellation is computed after summing the terms. No row in the ordinary cut list occurs in this list.

The odd coordinates left are one each at $ECCAA,FCCAA,EDCAA$ at $Y=11$. The first is fixed [through 29](../../so7_sp3_29_20261221/CLASSICAL.md#symplectic-rank-three). Its nonzero finite image at length ten translates to the latter two shapes by [Taylor lowering](../../so11_window_20261220/RANKS.md#saturation-by-actual-cycles). Equivalently, use the split action on the quotient by the stable image, which is translation and lowering invariant. The vertical extensions of the nonrow lowest copy are injective there. Each attains the single possible odd ideal coordinate by the connecting map. Every other surviving ideal coordinate has even length. This gives equality in the ideal bounds.

## Restriction and products

Use [the scalar, open and closed tests](../RANKS.md#rank-in-the-stable-complex). At closed excess at least two, positive hooks are read by multiplication with the corresponding closed factors on the earlier scalar restrictions. For the two substitutions at excess one, [separate the two positive quadratic hooks](../../so7_sp3_29_20261221/CLASSICAL.md#two-substitutions-at-closed-excess-one) from the single excess-two hook before taking the open rank. The [verifier](verify.py) computes the single-hook multiplicities by symmetric-group characters. The post-crossing open ranks, residual one-hook ranks and both parts before and after crossing are stored by diagram.

The two-pair length-ten rows are all vertical extensions of $FCC,FDAA$. At twelve the pure two-pair rows left after the preceding reductions at new diagrams are $GDAAA,FEAAA,FDBAA,EDCAA,DDDAA,FCCB,EDCB$, each with multiplicity one. For the first five, apply the [second substitution and corrected preimage](../../so7_sp3_29_20261221/TRANSFER.md#pure-two-pair-restrictions). The trials are generated by earlier stable restrictions. The circle rank is bounded by the sum of the corresponding post-crossing multiplicities, counted separately before hook projection.

| Diagram | Trials | Circle bound before equations | Circle rank | Open rank | Trials left | Pure rank |
|---|---:|---:|---:|---:|---:|---:|
| $GDAAA$ | 122 | 40 | 40 | 8 | 74 | 1 |
| $FEAAA$ | 80 | 26 | 26 | 5 | 49 | 1 |
| $FDBAA$ | 93 | 35 | 35 | 14 | 44 | 1 |
| $EDCAA$ | 32 | 16 | 15 | 5 | 12 | 1 |
| $DDDAA$ | 5 | 3 | 2 | 2 | 1 | 1 |

For the last two projections first set the degree-nine coefficients to zero. The remaining positive quadratic coefficients obey the [one-hook crossing equation](conditions.hpp) because each substituted restriction is a cycle. It is obtained by projecting the four terms modulo the uncorrected crossing and branching the quadratic slot back through the retained intermediate shape. The entry through $EDC$ on $EDB$ at $EDCAA$ and through $DDD$ on $DDC$ at $DDDAA$ is nonzero by the $EDDA$ test. Neither parent has a crossing loss. This removes one degree of freedom on that kernel. Adding back the possible degree-nine rank gives the stated bounds $15,2$. Each open rank then attains the remaining ordinary dimension. These two kernel computations therefore lift. The five pure ranks use the full transferred columns. At $FCCB,EDCB$ we instead use the finite tests below.

A product with an odd factor at length eleven must use a length-nine class times a quadratic hook. Dualize the connecting map and delete its closed factor. For $CBBBB_9$, [scalar deletion](../../sp4_33_20261221/quadratic.cpp) with the changed parent gives one at each of $EBBBB,DCBBB$. For $EBBB_9$ first take the joint kernel of crossing and the four corrected terms at positive excess one. Its dimension is the trial dimension minus the joint rank above. Read the $EBBB$ component of the positive quadratic hook. For a scalar quadratic, [delete the circle](products.cpp) also in the one-pair preimage, commute the two slots through the other hook by adjacent exchanges, and solve again for the cut of every nonprojected term. Test the result on the one-dimensional quotient by earlier restrictions at each indicated parent. The preimage equations and the residual ordinary cut are checked directly.

| Diagram | Trials | Joint kernel | Positive hook | Via $ECBB$ | Via $FBBB$ | Joint deletion |
|---|---:|---:|---:|---:|---:|---:|
| $GCBB$ | 46 | 41 | 1 | 1 | 1 | 3 |
| $HBBB$ | 15 | 12 | 0 | 0 | 1 | 1 |
| $EEBB$ | 25 | 22 | 0 | 0 | 0 | 0 |
| $FCCB$ | 35 | 34 | 1 | 1 | 0 | 2 |
| $EDCB$ | 34 | 32 | 1 | 1 | 0 | 1 |
| $FDBB$ | 46 | 41 | 1 | 1 | 1 | 2 |

Only the positive minors are needed here. In particular the scalar and translated columns at $EDCB$ contribute **one** joint direction. The [independent finite calculation](finite.py) on $C/I$ gives the following upper bounds by adjacent full minors in both fields.

| Diagram | Length | Cochains | Incoming | Outgoing | Remaining |
|---|---:|---:|---:|---:|---:|
| $CCCBB$ | 9 | 18,601 | 9,302 | 9,298 | 1 |
| $FCCB$ | 11 | 82,957 | 47,323 | 35,632 | 2 |
| $EDCB$ | 11 | 127,044 | 75,260 | 51,783 | 1 |

Together with the diagonal ranks and vertical extensions of $EBBB_9,CBBBB_9$, the lower and upper bounds agree at every length. At length ten the new even ideal kernels have multiplicity one each on $CCCBB,DCBBB,EBBBAA,FCCB$. At twelve use the six last-column values of the deletion table, the two deletions to $CBBBB$ and one further copy at $EEBB$.

## Primitivity of the new copy

At $EEBB$ the length-twelve ideal, stable and diagonal dimensions are $36,50,15$. Thus $36+15-50=1$ is forced. The restriction tests reach rank 35. The connecting class has length eleven and the universal odd cohomology vanishes. No proper subdiagram has a class of length eleven.

The only smaller odd factors are $EBBB_9$ and its translation $ECBB_9$. The coefficient of $EEBB$ in $EBBB\otimes BA$ is zero, while that in $ECBB\otimes B$ is one. Move the extra translation through the product. On the second factor it gives $BA$ and hence zero. On the original product the intermediate type would have to embed in $EEBB$ by adding one box, and contain $EBBB$ by a horizontal two-strip. Only $EDBB$ qualifies and $H^{11}(C/I)$ there is zero. Equivalently the three boxes in $EEBB/EBBB$ form one row, so the recoupling to the horizontal three-strip has nonzero coefficient. This proves the rational product upper bound zero. It also excludes a translated parent.

## State differentials

Stable classes lift. All other classes through 29 survive by the [earlier argument](../../so7_sp3_29_20261221/FIRST.md). The new lengths nine and ten come from the indicated vertical translations. At eleven the products lift by the derivation identity. At $EEBB_{11}$ the third row has length two, whereas a positive order $r$ requires at least $2+r$. These exhaust all potential sources in the full Taylor modules. Hence all state differentials in this window vanish. The [first coefficients of marked polynomials](RING.md) test a different map.
