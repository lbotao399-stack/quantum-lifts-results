# The same marked relations at the two ends

[Charges](README.md) · [State ranks](RANKS.md) · [Propagation](relations34.txt) · [New inputs and outputs](marked34.txt) · [Continuous weak-ray bounds](WEAK.md)

Work over regular series in $\hbar$ modulo state torsion and then over the Laurent field. Use the [ordered product and the two Taylor actions](../../so9_sp4_33_20261221/PRODUCTS.md#mixed-relations). Identify the same polarized even defining traces and all their simultaneous translations. Write $A=1,B=2,\ldots$ for transposed Taylor row lengths and put the letter count $Y$ in a subscript. The leading rank is computed on the surviving graph after the state maps. A *gain* is an independent reduction of a divided product modulo all earlier reductions, as in the [division criterion](../../relative_division_20261223/README.md).

For a first new coefficient of order $i$ at input $t_Y$ the only possible output has type
$$
 (t_1-i,t_2-i,t_3-i,2^i,t_4,\ldots)_{Y-i},\qquad t_3\ge i+2 ,
$$
where $2^i$ denotes $i$ rows of length two. The coefficient of the state differential at the same order would have one more letter. The [earlier argument](../../so9_sp4_marked_20261221/common/README.md) covers all inputs of minimum level at most 33, including their higher components. We give the argument for every new input.

## Ranks by marked input

Take the following ranks **on the input** including any output reached by division. The two leading columns can be different. The two total ranks coincide. The last column counts independent relations proved in common. All rows at minimum level 34 with total rank exceeding the rank on four diagonal planes occur in the table.

| Input | Free | Diagonal | $SO(9)$ leading | $Sp(4)$ leading | Each total | Common |
|---|---:|---:|---:|---:|---:|---:|
| $HCCAA_{12}$ | 1116 | 1084 | 1085 | 1084 | 1085 | 31 |
| $IDD_{12}$ | 129 | 127 | 128 | 127 | 128 | 1 |
| $FECB_{14}$ | 322 | 189 | 190 | 189 | 191 | 131 |
| $FFE_{14}$ | 104 | 74 | 75 | 75 | 76 | 28 |
| $GDCB_{14}$ | 422 | 261 | 262 | 261 | 262 | 160 |
| $GEE_{14}$ | 197 | 132 | 133 | 133 | 134 | 63 |
| $GFD_{14}$ | 403 | 302 | 303 | 302 | 303 | 100 |
| $GGC_{14}$ | 279 | 206 | 207 | 206 | 207 | 72 |
| $HCCB_{14}$ | 289 | 195 | 196 | 195 | 196 | 93 |
| $HED_{14}$ | 559 | 425 | 427 | 425 | 427 | 132 |
| $HFC_{14}$ | 697 | 538 | 541 | 538 | 541 | 156 |
| $IDD_{14}$ | 385 | 314 | 316 | 314 | 316 | 69 |
| $IEC_{14}$ | 850 | 665 | 668 | 665 | 668 | 182 |
| $JDC_{14}$ | 681 | 560 | 563 | 560 | 563 | 118 |
| $KCC_{14}$ | 332 | 274 | 275 | 274 | 275 | 57 |

We prove both bounds. On the last thirteen inputs [relations34.py](relations34.py) uses the [signed plane coordinates](../../so9_sp4_marked_20261221/CURRENT.md#seven-and-four-planes). On seven planes the rank of the selected recipes reaches the free dimension in every required row. Use the four-plane diagonal kernel as a starting space only on earlier inputs where the known leading ranks give that kernel and no possible shift can remove any of it. At each other vertex take the columns already obtained and apply products, translations and the [quartic currents](../../so9_sp4_marked_20261221/CURRENT.md#acting-on-a-lift). This produces common liftable reductions. The seven-plane tests at both 251 and 239 give the last column. In particular
$$
 GDCB_{14}:\ 158+2=160,\qquad
 HCCB_{14}:\ 91+2=93 .
$$
Each nonzero minor gives a lower bound for the number of common relations. The starting kernels lift over the localized rationals because the known ranks are reached. This procedure does not assume any equality of finite-group product tensors.

## Nonzero symplectic remainders by restriction

Consider the [regular restriction](../../centralizer_20261222/RANK.md#removing-a-plane-or-a-line) to rank three plus a free plane of scalar eigenvalues $t,-t$. Set all other free jets to zero. On marked expressions the coefficient of $t^2$ is twice the sum of deletions of a scalar quadratic with the selected polarization. Consequently a relation at rank four must delete to a relation at rank three. The same holds for a liftable reduction. At length fourteen the sources in this test have excess two or three. Every deleted strip used below removes flavour boxes only. In the four-row cases both tail boxes remain on the lower block. The skew pair is horizontal, so that its polarized coefficient is nonzero. Equivalently the three-row horizontal-strip embedding has a nonzero lowest dot component with all dots retained.

On the full four-plane kernel, compose this deletion with projection modulo the [common rank-three relations](../../sp3_window_20261221/level30/RING.md). In the following table the last column is a rank lower bound. It is a lower bound for the number of independent gains at the symplectic end because all the tested inputs there have leading rank equal to the diagonal rank.

| Length fourteen | Length twelve at rank three | Kernel at four | Common relations at three | Rank after deletion |
|---|---|---:|---:|---:|
| HCCB | FCCB | 94 | 57 | 1 |
| GDCB | EDCB | 161 | 55 | 1 |
| FECB | EDCB | 133 | 55 | 1 |
| GFD | GEC | 101 | 116 | 1 |
| GGC | GEC | 73 | 116 | 1 |
| HED | HDC | 134 | 101 | 2 |
| HFC | HDC | 159 | 101 | 3 |
| IDD | HDC | 71 | 101 | 2 |
| IEC | HDC | 185 | 101 | 3 |
| JDC | HDC | 121 | 101 | 3 |
| KCC | ICC | 58 | 55 | 1 |

[deletion.cpp](deletion.cpp) acts recursively on universal recipe coordinates. Either the last factor is removed, or the deleted pair must cross it. The crossing coefficient is computed with the horizontal-strip embedding and dual in the two orders. A translation of a scalar trace on the free plane vanishes. First act on selected recipes. Applying that same map to the dependent recipes and comparing to direct recursion checks 1,613 branches and 47,213,491 entries in each field. Rebuilding the rank-three kernels in the same frame gives their full known dimensions. Thus the minors modulo the lower kernels are rational lower bounds. The extra ranks in the first table are attained this way except for the adjustments below.

For these deletions the actual **order one** follows as well. By the [first-order restriction identity](../../so9_sp4_marked_20261221/common/DELETION.md), a column with zero first remainder would have zero first remainder after deletion. The symplectic source has no incoming state map, and the odd target has zero leading marked image. At the rank-three destinations there are only simple gains. Hence a deleted leading relation outside the lower constant kernel has nonzero first remainder. This uses the corrected chain map, including its off-diagonal part.

## Direct and translated gains

* At $FECB_{14}$ use the [two first-coefficient tests](../mixed/README.md#independent-first-order-checks) into $EDBBB_{13}$. Their ranks are one for $SO(9)$ and two for $Sp(4)$. They include the extra symplectic direction missed by the lower bound from deletion. The odd outputs are exhausted. The available upper bound from 131 common relations is sharp.
* At $FFE_{14}$ and $GEE_{14}$ translate the [two gains at $FEE_{14}$](../../so9_sp4_marked_20261221/REMAINDERS.md#the-second-coefficient). The symplectic first image $EDDB_{13}$ gives $EEDB_{13}$ and $FDDB_{13}$. The orthogonal second image $DCCBB_{12}$ gives $DDCBB_{12}$ and $ECCBB_{12}$. The corresponding vertical strips on the input and on the indicated output have nonzero lowering composite. To see that no image disappears modulo earlier terms, lower back to the earlier class. The earlier spans are invariant, and the parents are lowest modulo those spans. The possible orthogonal intermediate targets $EEDB_{13},FDDB_{13}$ are empty. Thus the orders are exactly one and two, respectively.
* At $HCCAA_{12},IDD_{12}$ translate the symplectic simple image at $GBBB_{11}$ to $GBBBAA_{11},HCCB_{11}$. There is one copy each by lowering. The [restricted generation test](weakrelations.txt) gives 31 common relations at the first input. For the second input use the length-twelve common kernel inside $HCC$. Subtracting the lower nonrow vertical strips gives
$$
\begin{array}{c|rrrrrrr}
 &FCC&GCB&HBB&HCA&GCC&HCB&HCC\\ \hline
\text{relations}&0&2&3&1&3&9&10\\
\text{lowest}&0&2&3&1&1&3&1 .
\end{array}
$$
  This uses the [translation and lowering identity](../../su_windows_20261220/PROOF.md#taylor-lowering) on the common constant kernel of lower levels. Its one new line at $HCC$ translates nontrivially to $IDD$ by adding one box in each of the three rows. The upper bound there is $129-128=1$. This avoids using an incomplete frame of five excess slots.

## Exhaustion and constancy

[marked34.py](marked34.py) first puts in the earlier gains and the new lower bounds. It checks for each group separately that at every potential destination the leading image has the diagonal rank. In particular no earlier positive gain arrives there before the order being tested. The following induction justifies using these proposed ranks as a complete test.

At the first order of a possible further gain, equivariance gives the indicated Taylor shift. Its value must be zero on the diagonal by [polynomial Cartan restriction](../../so_sp_product_map_20261221/LOCALIZATION.md#a-test-before-localization). At a destination with no outside space the leading image is already everything. At any generated input the lower bound on relations plus the exhibited image fills the free dimension. The only remaining possibilities beyond minimum level 33 are symplectic, at length twelve and order one,
$$
\begin{array}{c|c|c}
\text{input}&\text{output at eleven}&\text{earlier bottom}\\ \hline
 DDCBB&CCBBBB&CBBBBB\\
 ECCBB&DBBBBB&CBBBBB\\
 FDDB&ECCBB&EBBBB\\
 GDCB&FCBBB&EBBBB\\
 HCCAA&GBBBAA&GBBB\\
 IDD&HCCB&GBBB .
\end{array}
$$
The last two are already attained and bounded above. In the first four, lowering the putative image gives a nonzero class at a known bottom, by the positive vertical-strip composite. The earlier calculation leaves both $CBBBBB$ and $EBBBB$ outside the image. Lowering commutes with the first remainder on the quotient, a contradiction. This covers all 86 nonempty shifts, 36 new. At every input where the final marked rank equals the diagonal rank, containment in the diagonal kernel and equality of dimensions identify the whole relation space.

To make the relations constant apply the [successive division proof](../../so9_sp4_marked_20261221/common/README.md#why-the-constant-relations-suffice). Hold a liftable reduction fixed as an input. If its value is divisible by $\hbar^i$, dividing and reducing puts it in the image from orders strictly below $i$, by subtraction of a full lift. This is a simultaneous induction on the entire kernel, so the reduction intertwines the Taylor actions. At every possible destination that earlier image injects on the Cartan by the shift check. The input has zero Cartan value, hence the divided reduction vanishes. Separatedness now gives an exact constant relation. Repeated subtraction of constant terms generates the entire regular kernel and clearing denominators gives the Laurent assertion.

## Relative elementary divisors

Compare the intersections of the Laurent marked spaces with regular state cohomology, mapping the orthogonal expression to the same symplectic expression. Work on the common input modulo the constant kernel. A regular basis is obtained at each end by dividing the independent vanishing columns by their stated powers and keeping ordinary complementary columns. Their reductions are independent by construction.

The two vanishing lines at $FEE$ are [distinct](../../so9_sp4_marked_20261221/common/README.md#the-two-leading-lines). The same is true at $FFE,GEE$, since lowering each line back gives a nonzero multiple of the corresponding line at $FEE$. At $FECB$ both leading kernels lie in the 133-dimensional diagonal kernel. The symplectic one fills it. The orthogonal kernel has dimension $322-190=132$. Modulo the 131 common relations this gives one line in a plane. Both orders on that line are one, so its fifteen components have relative order zero. There is no other joint contribution. The [full weight expansion](weights34.txt) yields
$$
\begin{array}{c|rrr}
\text{power of }\hbar&-2&0&1\\ \hline
\text{multiplicity}&89&198\,291\,699&14\,546
\end{array}
\qquad
 \operatorname{ord}_{\hbar}\det =14\,546-2\cdot89=14\,368 .
$$
Thus the same expressions define a singular comparison of the regular lattices, despite giving an isomorphism of the marked algebras over the Laurent field.

## Removing all products

Subtract vertical strips on the quotient, in increasing Taylor degree. At letter number twelve or fourteen on the orthogonal side the remaining bottom types are
$$
 FCCB_{12},\ GCCAA_{12},\ DCCBB_{12},\ HCCB_{14},\ GDCB_{14}.
$$
At eleven, twelve or thirteen on the symplectic side they are
$$
 EBBBB_{11},\ GCCAA_{12},\ CBBBBB_{11},\ GBBBB_{13},\ FCBBB_{13}.
$$
In both lists the last two copies have dimensions $21,24$ at this level. Multiplication by the first quadratic reaches them by the [mixed product proof](../mixed/README.md#the-three-tests). The third channel gives no additional quotient product. All other proper products are marked since the lowest positive level is four and the first unmarked level is 30. Thus the level-34 quotient by all proper products and marked singles has dimension $1\,659-21-24=1\,614$. All of it comes from the earlier multiplets. The [comparison of marked coefficients](../mixed/orthogonal/README.md) gives $(940,-609)$ up to scale at both ends.
