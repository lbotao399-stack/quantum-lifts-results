# The 22,147 first pairs

[Comparison](README.md) · [Classical dimensions](../so9_window_20261221/RANKS.md) · [Product tests](probes.txt) · [Rational calculation](products.py) · [All arrows](receipt.txt)

Use the relative [page Ward identities](../n4_d2_20261219/WARD.md#relative-complex-nilpotence-and-the-page-map) and [marked-product hypothesis](../su_quantum_20261221/SATURATION.md). For a transposed Taylor diagram $t$ write successive row lengths as $A=1,B=2,\ldots$. At order $r\ge1$ and length $Y$ the only possible arrow is
$$
(t_1,t_2,t_3,t_4,\ldots)_Y
\longrightarrow (t_1-r,t_2-r,t_3-r,\underbrace{2,\ldots,2}_{r},t_4,\ldots)_{Y+1-r},
\qquad t_3\ge r+2.
$$
A stable class has a closed completion. The first map is a derivation on these classical products and respects simultaneous translation with its graded sign. We give lower bounds contained entirely in its stable **target**. Compare them to all sources outside the stable span.

## Two degree-eleven sources of length ten

For $ECC\to DBBB$ the [one-edge formula](../orthogonal_current_20261220/PAIR.md) has coefficient
$$
(9-11+1)\,3\cdot4\cdot7=-84.
$$
For $CCCB\to BBBBB$ keep the same auxiliary matrix $U$ of three scalar rows, Pfaffian $P$ and mixed insertion $t(LM-ML)$ with $L,M$ the two odd dotted letters. Apply $\det(\partial_U)^3\partial_t$ at zero markers and $v=1$. The coefficient is a finite relation since its Pfaffian degree is $9+1=10>9$. Its trace degree is eleven. Take the [odd-trace primitive](../orthogonal_first_relation_20261212/PROOF.md#from-a-finite-identity-to-a-detector-on-the-whole-source) before specialization.

In the [root sum](../orthogonal_descent_20261219/FIRST.md#root-sum-and-the-mixed-path-coefficient) set both single gaugino markers to zero. The Hessian gives $\det U(P_{vt}-P_t-tP_{tt}/2)$ before extraction. One further mixed derivative leaves a coefficient of $v$-degree $9-6-2=1$. Moving $\det U$ across the derivative pairing gives the multiplier of $\det(\partial_U)^2\partial_t^2 P$,
$$
3\cdot4\cdot5\,(9-6-2-1-1/2)=-30.
$$

To test the projection take five ordinary labels with symmetric quadratic trace matrix $T$. The maximal trace part has five factors. Write $G$ for the three-row auxiliary Gram matrix. On the first three labels $\det(\partial_U)^2$ acting on $\exp(-\operatorname{tr}(G T_{1:3,1:3})/4)$ at zero gives
$$
3!\,(-1/2)^3(-2)\det T_{1:3,1:3}
=\tfrac32\det T_{1:3,1:3},
$$
by pairing the two determinant permutations, since the auxiliary trace metric in the $H,E,F$ basis has determinant $-2$. The other factor is $4\operatorname{Tr}(LM)^2$. Polarize $L$ on labels four and five with odd coefficients $l_4,l_5$, and $M$ with $m_4,m_5$. In the coefficient of $l_4l_5m_4m_5$ the last square gives $-2\det T_{4:5,4:5}$. The result before the multiplier is
$$
-12\,\det T_{1:3,1:3}\det T_{4:5,4:5}.
$$
Its projection onto $\det T$ is nonzero. In the determinant expansion the common terms are exactly the block-preserving permutations with matching signs. With the positive symmetric-power pairing each contributes its squared coefficient times a positive weight. This proves nonvanishing on $BBBBB$. At this diagram the length-ten stable multiplicity is one and the identity cohomology vanishes. The same absence of relations holds at $DBBB$.

At fixed length ten both targets have minimum degree. The [nonrow translation identity](../su_windows_20261220/PROOF.md#taylor-lowering) therefore gives a copy per admissible vertical strip from each. The sum of their native multiplicities through level 31 is 8,363. Multiplying $BBBBB$ by the quadratic scalar also reaches $BBBBBB$ at length twelve by the same determinant projection. Its identity multiplicity is zero.

## Locating the first line without a fit

The two stable coordinates of $DBBB$ are the quadratic profile $(2,2,2,2,2)$ and $(4,2,2,2)$. At $DDBB$ the product with a quadratic must vanish. Its only possible source $EEC$ at length twelve is entirely stable. In [probes.cpp](probes.cpp) take the full scalar dual at the output. Project the ten-edge restriction to the identity cohomology. On its kernel delete one quadratic circle with its multiplicity. At $DDBB$ three scalar columns have restriction rank two. The one surviving functional on the two input coordinates is nonzero. Its annihilator must therefore be the first line just proved. We use only this line, with no identification of its normalization with that of the current.

| Terminal test | Stable columns | Restriction rank | Nonzero after deletion from the indicated product |
|---|---:|---:|---|
| DDBB | 3 | 2 | None |
| DBBBB | 2 | 1 | Both $DBBB$ and $BBBBB$ |
| EBBBA | 1 | 0 | $DBBB$ |
| FBBB | 5 | 2 | $DBBB$ |
| HBBB | 11 | 7 | $DBBB$ through $FBBB$ |
| GBBBA | 3 | 2 | $DBBB$ through $FBBB$ and through $EBBBA$ |

Every restriction reaches the rational dimension from the [independent resolution](../so9_window_20261221/RANKS.md). The kernels therefore lift over each local ring. The last two tests delete twice. They exhaust the length-fourteen sources, giving $196+42=238$.

## Products with a translated quadratic

At excess one apply the [exterior pair](../so9_window_20261221/RESTRICTION.md#the-rational-codimension) to scalar duals. Retain the open and one-hook restrictions and also the coefficients of $DBBB$ times the hook $(2,1)$, one for each trace profile. In both cases this hook occurs once for each profile. There is no product from $BBBBB$ since the fifth row would have to contain two boxes.

| Output | Test columns | Restriction rank | With both profiles |
|---|---:|---:|---:|
| DDBBA | 9 | 3 | 5 |
| EDBB | 17 | 6 | 8 |

The increments prove that **any** nonzero first line at $DBBB$ has a nonzero product here. Both projections of its product with the untranslated quadratic followed by a total translation vanish. Indeed there is no predecessor among the four nonzero scalar types. The two placements of the translation therefore have opposite values.

## Propagation to excess two

[products.py](products.py) computes rational lower bounds without using the symplectic counts. Work in ordinary auxiliary slots before specialization. The first factor is the full translated $DBBB$ or $BBBBB$ first image, the second the translated quadratic. These products are first images by the page derivation. On their formal tensor product, pull back finite dual functionals. The initial rows are the scalar tests above. At $DBBBB$ both input entries are nonzero. An independent change of coordinates in each first factor sets their ratio to one for the rank calculation. The check uses a second ratio $-3$ with the transposed seminormal basis. This changes no physical coefficient.

The row coordinates consist of a starting diagram, a sequence of box additions and the number of translations acting on the first factor. Add the two quadratic slots first. Then list the translations on the first factor followed by the translations on the second. Each list of translations is alternating. The two additional excess-one rows are the projection symmetric in the quadratic slots minus its total three-slot symmetrization, with opposite signs for the two placements.

To verify the recursion, use the primal odd operation replacing an exterior pair by one slot inside a letter. Its anticommutator with appending a slot is linear replacement. On an exterior word the terms selecting two old slots cancel. The remaining terms pair the appended slot with each old slot once. In a string of translations, selecting position $j$ counted from zero therefore gives sign $(-1)^j$ and acts on the original slots of that factor and its translations to the right. It annihilates singletons before translation. This operation descends through the split and finite trace evaluation by the [slot identity](../so11_window_20261220/OPERATIONS.md#one-exterior-pair).

Transpose the recursion. Append two alternating slots. Exchange the last with each eligible slot, move the penultimate slot to the selected translation position and branch off the last. For the original slots of the first factor use the content of the last box minus the exchanges with **all** preceding added slots. This is the sum of transpositions with the original slots by the Young content formula. For adjacent boxes with second content minus first content $d$, the diagonal is $1/d$ and the exchanged coefficient $1-1/d$ when the exchanged path exists. The second calculation uses $1+1/d$. The code tests both the quadratic symmetry and the two alternating strings on all generated rows.

These rows remain pullbacks of finite duals. Thus their independent columns give lower bounds even if the formal product presentation has other relations. Every final type has fourth row at most two and all its factor diagrams are admitted. Specialization to three flavours and two dotted directions preserves each tested multiplicity. The degree cannot exceed fourteen at length twelve since a first target has at least two boxes below the first three rows. Summing the ranks on [all native weights](data/native.csv.gz) gives 13,546.

## Upper bounds

The [comparison](compare.py) checks the lower bounds against every multiplicity outside the stable span. The only shortfall is
$$
GDD_{12}\ \xrightarrow{\,4\,}\ FCCB_{12}\ \xrightarrow{\,3\,}\ EBBBB_{12}.
$$
Here $FCCB$ has 73 copies, 69 stable. The four entering images lie in the stable span. The last target has dimension three, so the middle leaves $73-4-3=66$ copies including one outside the leading stable span. Its third row is three, excluding every later outgoing arrow. No other source for a later map remains. At $Sp(4)$ all five [exceptional types](../sp4_window_20261221/README.md) have third row two. This proves the two final pages without assuming their equality.
