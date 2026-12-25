# A new classical triplet at level 44 in three colours

[Search](../LEVEL44.md) · [Reconstruction](verify.py) · [Cycles](data/HGG.cycles.gz) · [Dual rows](data/HGG.dual.gz) · [First and second maps on the translated columns](SECOND.md) · [Receipt](receipt.txt)

In the classical relative complex of $SU(3)$ take charge conjugation $-1$ and thirteen letters. In [transposed Taylor rows](../../su_windows_20261220/PROOF.md) write $A=1,B=2,\ldots$. With dotted counts first, the compact top of HGG is $(0,0;8,7,7)$ at level $j=2(8+7+7)=44$. Its flavour dimension is $(1+1)(0+1)(1+0+2)/2=3$.

| Diagram | Classical copies | Stable | Proper products | Translates | Outside products and translates |
|---|---:|---:|---:|---:|---:|
| HFF | 1 | 1 | 1 | 0 | 0 |
| HGF | 3 | 2 | 3 | 2 | 0 |
| HGG | 4 | 1 | 3 | 2 | **1** |

The columns overlap. Stable means in the image of universal traces, proper means a product of positive-level classes, and translates include every one-slot append. The HGG result gives one new **classical** generating copy. It [lifts at first order](../transfer/README.md).

## Adjacent ranks

Use the [rational signed frames](../../su3_window_20261221/level36/RANKS.md#minors-and-upper-bounds) with all 156 subdiagrams of HGG and all finite-colour multiplicities, at prime $251>3\cdot22$. For the split $Q_0$ the two minor ranks give rational lower bounds, so each difference is initially an upper bound at letter count $Y$. The [full rows](receipt.txt) also include the neighbours used below.

| Diagram | $Y$ | Cochains | Incoming | Outgoing | Difference |
|---|---:|---:|---:|---:|---:|
| GFF | 11 | 12,286 | 3,556 | 8,728 | 2 |
| GGF | 11 | 12,226 | 2,833 | 9,392 | 1 |
| HGE | 11 | 21,085 | 4,068 | 17,014 | 3 |
| HFE | 11 | 22,926 | 5,617 | 17,303 | 6 |
| HFE | 12 | 48,965 | 17,303 | 31,660 | 2 |
| HFE | 13 | 69,042 | 31,660 | 37,381 | 1 |
| HFF | 13 | 63,457 | 26,047 | 37,409 | 1 |
| HGF | 13 | 117,515 | 42,283 | 75,229 | 3 |
| HGG | 13 | 74,967 | 23,977 | 50,986 | 4 |

Both neighbouring differences vanish at GFF and GGF at eleven and HGG at thirteen. The three diagonal ranks at HGE eleven and HFE eleven and thirteen are $3,6,1$ respectively. They attain the upper bounds. This fixes both incident ranks at HFE twelve. There are no negative copies at thirteen in GFF, GGF or GGG, and no positive copies at ten in GGE or HGD.

Use [the signed data through level 36](../../su3_window_20261221/level36/data/su3-36.json.gz) and the [Taylor lowering calculation](../../su_windows_20261220/PROOF.md#taylor-lowering). At twelve the unique negative copy of HEE is killed by all lowerings since GEE and HED vanish in this sign. The other predecessors of HFE are GFE and HFD, both zero. Thus one copy at HFE is the HEE translate and one is killed by all lowerings. Indeed the joint lowering has rank at most one on multiplicities by the one-box rule and is nonzero on the translate.

The vertical strips from HEE and this new HFE copy give two independent translates in HFF at twelve. Two lowerings detect the first and kill the second. The strip from the new HFE copy to HGF gives one at twelve. These bounds attain the differences $2,1$ at twelve, respectively. Both differences at fourteen vanish. This fixes all ranks in the last three rows of the table.

## Stable images with zero diagonal

The [calculation](present.py) starts from the signed stable spaces through level 36. Use multiplication by a quadratic or cubic scalar and translation. The [last-operation argument](../../su_quantum_20261221/RELATIONS.md#last-operations) uses the traceless Cayley–Hamilton identity and moves derivatives off the multiplying scalar by Leibniz. The three operations add horizontal strips of sizes two, three and one respectively. Only the cubic changes charge conjugation. A connected hook with thirteen letters reduces to products by the same trace identity.

Leave the last operations formal and impose the universal identities of the [earlier calculation](../../su3_window_20261221/level35/relations.py). At a known space with full diagonal rank use its actual restricted basis. For each earlier deficient space the identities attain the known stable rank. Beyond the census keep the quotient by the identities even when it has larger dimension than its diagonal. It still surjects onto the actual stable span. The construction uses 845 diagram and length pairs and 6,592 diagonal operation matrices.

| Diagram | $Y$ | Last columns | Independent identities used | Upper bound | Diagonal |
|---|---:|---:|---:|---:|---:|
| GFF | 11 | 6 | 5 | 1 | 0 |
| GGF | 11 | 3 | 3 | 0 | 0 |
| HFF | 13 | 38 | 37 | 1 | 0 |
| HGF | 13 | 31 | 29 | 2 | 1 |
| HGG | 13 | 5 | 4 | 1 | 0 |
| GEEB | 13 | 1,116 | 1,087 | 29 | 29 |
| GFEB | 13 | 1,841 | 1,732 | 109 | 109 |
| GFFB | 13 | 768 | 722 | 46 | 41 |

The [implementation](relproject.py) contracts each tableau index with integer rows **before** constructing large arrays. It uses the complete coordinate rows up to dimension fourteen and fourteen fixed test rows above that. Each contracted relation is genuine. Missing one could only weaken the bound. After each elimination it verifies the projection on every diagonal column. In the comparison run it also evaluates the uncontracted formula for small arrays. The products of centred or nonnegative residues are exact integers. A binary64 dot product here has absolute sum below $100000\cdot250^2<2^{53}$.

For the rational argument, at each step lift the selected relation minor, a unit at 251. Eliminate only those columns. The retained columns give rational generators over the ring of denominators prime to 251 and all induced coordinates reduce to the displayed ones. At the known faithful spaces use the diagonal minor instead. Thus a later relation applies to genuine lifts even when earlier formal columns were redundant. In particular the difference $46-41$ at GFFB does not prove five physical classes.

## Product and translation witnesses

The [cycle and transpose solves](basis.cpp) first work with the full signed parent spaces. At HFF the first cubic on the two stable positive FFE columns gives a basis. Its dual kills all 37,628 boundary columns. The negative FFE translate in FFF and the quadratic from FFF into this HFF basis have matrices
$$
\begin{pmatrix}-23\\57\end{pmatrix},
\qquad
\begin{pmatrix}57&29\end{pmatrix},
\qquad
57(-23)+29\cdot57\equiv91\pmod{251}.
$$
Thus the quadratic is nonzero even on the stable line. The diagonal at HFE thirteen is injective and at HFF thirteen is zero. Hence the HFF copy is killed by every lowering. There are no translates in this joint kernel since all lowest ancestors are nonrows and the lowering composite on each nonempty strip is invertible. Its append to HGF is nonzero.

At HGF take the two cubic products from positive GFE at ten and the first quadratic from negative GFF at eleven. Adjoining these columns to the incoming split gives $42\,283+3=42\,286$. The three recovered rows kill every one of the 57,431 original boundary columns and evaluate to the identity. The first two classes are stable and the presentation bounds their span by two. The only possible incoming translates are from HFF, GGF and HGE. At HGE the bound $100\,482-40\,042-60\,435=5$ is attained by diagonal columns. Their append on the HGF diagonal gives
$$
(-123,12,0,0,-82)\pmod{251}.
$$
This nonzero image is independent of the HFF translate, whose diagonal vanishes. Both come from stable spaces. Thus the translates exhaust the two stable copies in HGF.

At HGG a one-slot append can only come from HGF or GGG, a quadratic from HGE or GGF, and a cubic from HGD or GGE. The GGG and cubic spaces are zero in the required signs. Every proper product belongs to this last-operation span. In fact the [first nonstable level is 24](../../su3_window_20261221/level36/README.md) and $2\cdot24>44$, so at least one factor is stable. All HGF classes are proper, and translation preserves proper products.

Take the three HGF appends, then the three HGE quadratics and finally the GGF quadratic. Their coordinates on the initial four dual rows of HGG are
$$
\begin{pmatrix}
-117&48&75&-109&114&91&38\\
122&-5&102&-88&-106&-67&-85\\
103&-68&71&8&-36&-108&113\\
35&50&-116&-124&56&-83&33
\end{pmatrix}
\pmod{251}.
$$
Columns 1, 2, 4, 5 and 6 are stable, so together they have rational rank at most one. Columns 3 and 7 add at most two. The determinant on columns 1, 3, 7 and the first initial quotient vector is $85$ modulo 251. Thus stable rank is one, translation rank two, and proper rank three. The translation rank counts the image before quotienting by products. In the original dual coordinates the row $(1,88,162,188)$ modulo 251 kills all seven inputs and pairs to one with the last vector.

The [saved cycles](data/HGG.cycles.gz) use the three actual products followed by the extra vector. The [dual rows](data/HGG.dual.gz) are supplied in column storage. The solver checks the identity pairing, the original outgoing equations on every vector and the original transpose on all 31,025 incoming columns. Lift free entries and solve the unit pivot equations over the rationals. Exact incident ranks guarantee all remaining equations. The rational product bound then extends the separating row from the three independent products to the entire span.

The [ordered second-order coefficients](../angular/README.md) apply to all four copies, including their three-slot letters. The [induced first map](../transfer/README.md) pairs columns 3 and 4 independently. Only the two translated copies reach the second page.

## Reproduce

With the [level-36 dependencies](../../su3_window_20261221/level36/README.md#reproduce), run from the repository root

~~~sh
python3 -Bu algorithms/su_obstructions_20261223/quadratic/verify.py --compare
~~~

The two compressed files store packet headers followed by four centred residues per row. Each header gives the nonsingle letter sizes, the row count and the column count. Equal leading runs are grouped by endpoint in the [signed frames](../../su3_window_20261221/level34/RANKS.md#boundary-minors).
