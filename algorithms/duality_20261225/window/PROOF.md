# The classical spaces and every state differential

[Result](README.md) · [Scalar calculations](SCALARS.md) · [Independent diagonal bounds](PLANES.md) · [Products](PRODUCTS.md) · [Weak limits](WEAK.md) · [Checks](CHECKS.md)

Write $B$ for $SO(2r+1)$ and $C$ for $Sp(r)=USp(2r)$. Work at $r\ge5$ in the [ordered relative theory](../../n4_d2_20261219/WARD.md). Use its two Taylor substitutions, marked product and the [Cartan image theorem](../../pro_discovery_20261211/CARTAN_IMAGE_THEOREM.md). We compute the two sides independently. No equality of their cohomologies is a premise.

## All allowed diagrams

Let $E$ be radial energy, $J_L,J_R$ the spin weights and $R_i$ the three internal weights. At level $j=2(E+J_L)$ take every decreasing compact highest triple $(a,b,c)$ of $R_i+J_L$ with $b+c\le8$ and every right spin. The level bound is $4r+14$. To include odd levels use twice the weights $(A,B',C',K)=(2a,2b,2c,2J_R)$, each of parity $j$. At a dominant magnetic position
$$
 A+B'+C'=j,\qquad A\ge B'\ge C'\ge K\ge0,\qquad B'+C'\le16.
$$
For the total number $h$ of dotted slots use every $K,K+2,\ldots,C'$. The flavour-first slot counts, their sum $d$ and the number $Y$ of letters at excess $e$ are
$$
 \left(\frac{A-h}{2},\frac{B'-h}{2},\frac{C'-h}{2};
       \frac{h+K}{2},\frac{h-K}{2}\right),\qquad
 j=2d+h,\qquad Y=d-e,\qquad e=2J_L.
$$
Each letter has at most one first-flavour slot. Hence $0\le e\le (B'+C')/2\le8$. Transverse slot counts add under multiplication. For a lower parent the sum excluding the largest of its three conserved weights is bounded by the sum excluding the same direction as in the child. This also bounds every factor at a tested weight. A compact highest weight dominating a tested weight has no larger transverse count.

Use the transposed Taylor diagram $t$ on ordinary polarized labels, then specialize to three horizontal and two vertical strips. At most eight boxes lie below row one. The fourth row has at most two. At least $|t_{>3}|$ dots are necessary, where $|t_{>3}|$ counts all boxes below row three. Filling the first three rows by their respective flavours and the bottom rows by the two dots attains this minimum. Thus the minimum level is $2|t|+|t_{>3}|$. All subdiagrams obey the same bounds.

Put $s=2r+7-d$. At the distinguished magnetic weight $(2r-1,4,4;0)$ at the last level this is the count of **each** dotted label. Elsewhere it is a degree offset. Enumerate every partition with
$$
 |t|=2r+7-s,\qquad |t_{>1}|\le8,\qquad t_4\le2,\qquad |t_{>3}|\le2s .
$$
For $0\le s\le4$ this is exactly the union of the types at the distinguished weight and those of minimum level at most $4r+10$, checked by [range_check.py](range_check.py). The latter include every proper product factor. At $s=5$ only the first identity length is possible. For $s\ge6$ even the full complex in that Taylor degree has no identities. A type and its possible first target have equal minimum level and transverse bound. This holds in reverse as well.

The [universal hook series](../FAMILY.md#universal-count) gives the cohomology dimensions before finite evaluation. [spectrum.py](spectrum.py) and [range_check.py](range_check.py) restore the multiplicities at the indicated weights and apply the flavour Weyl numerator and the right-spin difference. For the inverse, at decreasing doubled magnetic weights $(x,y,z)$ and nonnegative doubled right weight at most $K$, count integers of the fixed parity in
$$
 \max(B',x,x+y-B')\le i\le \min(A,x+y-C').
$$
The other entry in the interlacing row is $x+y-i$. This inverts all seven columns separately, including the first ranks. The chamber contains every higher weight needed for this inversion. The last-level program uses the two interlacing entries directly and retains the zero rows too.

## Which ranks suffice

Let $I$ be the finite trace identity ideal in universal cochains. The split $Q_0$ adds one letter. At fixed $t$ the [exact sequence](../../so_sp_magnetic_20261223/RANKS.md#from-finite-identities-to-the-physical-spaces) subtracts from the universal dimension at $Y$ the rank of the map from $H^Y(I)$ to universal cohomology. Call this the **loss**. Add the kernel dimension of the same map at $Y+1$. This counts classes outside the stable span, meaning outside the images of universal products of translated single traces. At odd length universal cohomology is zero, so the whole ideal cohomology there contributes one letter lower.

For the ideal cohomology use the cochain dimension minus lower bounds on the two incident split ranks. Denote this upper bound by $h_B(t,Y)$ or $h_C(t,Y)$. [resolution.py](resolution.py) calculates them from the two earlier base tables, the [previous all-rank calculation](../../so_sp_magnetic_20261223/RANKS.md), deletion and [new split matrices](minors.csv). We next justify the reduction to a finite test and the few first splits determined without elimination.

## Rank induction

Use the [full rank derivative](../../sp_product_family_20261221/DELETION.md). Delete a whole first-scalar quadratic trace, counting all occurrences, then project to the highest type with first row shortened by two. This commutes with $Q_0$ and surjects on the entire ideal cochain space by the path filtration. Equality of all dimensions gives an isomorphism on the ideal complexes. Injectivity into universal cohomology persists in such a step since a cycle mapping to a boundary still does so after deletion. We never commute this operation through the first quantum map.

At $Y=2r+c'$ the only relevant offsets are $2\le c'\le7$. At most $b'\le8$ letters differ from the singleton first scalar, including in each Weyl subtraction. Once the first label is present at least eight times, extra copies must be singleton spectators. This is already true at rank nine for the changing types. At adjacent ranks from nine on, inserting two first-flavour boxes inside the constant initial segment of the first row preserves all strip counts and specializations. The first-label count at the tested weights is at least $d-8$ and covers all lower columns.

For the endpoint characters use the [two defining indices per adjoint](../../so_sp_magnetic_20261223/RANKS.md#why-the-finite-test-suffices). At size $2Y$ the outer height is at least $2r+2$, with at most $b'$ singleton rows. The inner size is $2(Y-b')$, height at least $2r+2-2b'$ with at most $2b'$ singleton rows. Thus the counts of rows longer than two are bounded by
$$
 2c'-4+b'\le18,\qquad 2c'-4+4b'\le42 .
$$
At $r\ge42$ rows 43 and 44 of both shapes have length two. Insert or remove this equal pair between the two ranks, preserving even or paired rows. The two skew rows are empty. All boxes of the skew diagram above them lie in columns beyond two, all those below in the first two columns. Thus every skew character is unchanged. [charges.py](charges.py) compares the full compressed skew multisets in both groups, for all six offsets and nine values of $b'$ on every consecutive step from $9\to10$ through $42\to43$. This gives $2\cdot6\cdot9\cdot34=3\,672$ equalities before taking characters. The split and plane calculations need no further base ranks.

## First identity length

At $Y=2r+2$ the map from the ideal to the part with $r+1$ quadratic traces is injective on cochains. In $B$ all paths are singletons in the first Pfaffian pencil. The even auxiliary invariants are spanned by Gram products, all supplied by this maximal term. In $C$ all $r+1$ self-adjoint paths have length two. Each pairing has its own product of quadratic traces in the maximal term. Polarize first and apply the projections to the packet symmetries afterwards. No boundary at this length can have this term, since the split preserves trace count and a one-letter trace vanishes. In particular there is no class outside stable products at $2r+1$.

The two first splits omitted on new diagrams have $s=0,1$, hence $e=5,4$. The [plane bounds](PLANES.md#upper-bounds) on their initial cycles are zero and 40. At $s=1$ [the translation identity](../../su_windows_20261220/PROOF.md#taylor-lowering) supplies all 40. Remove a vertical four-strip from $t$ to leave even rows of total size $2r+2$. Exactly four odd rows are necessary, so the removal is unique. All ten possible parents have at most three rows, allowing the actual first scalar relations on both sides. For a nonrow parent translation is injective on the vertical branch. On the one-row parent of length $2r+2$ the translated hook permits the added strip entirely below row one. Its coefficient on the translated maximal trace product is nonzero by polarization. Equivalently use the term with all added slots on one quadratic factor. The first-row bound $t_1\le Y$ discards the other branch. The ten magnetic multiplicities in decreasing diagram order are
$$
 1+14+2+3+8+2+6+2+1+1=40.
$$
There is no incoming first state image from $s=0$ at this length. The next odd bound there vanishes. The calculation in `beginning` of [resolution.py](resolution.py) uses exactly this vertical-strip rule. The same argument applies to the lower-only types at the first length.

For every other new split [matrices.py](matrices.py) constructs the entire finite ideal in two bases at 251 and 239. The 351 changing diagrams use every packet configuration through excess three. An additional fourth excess at $s=0$ has at most three rows, hence only four pairs, two pairs with one triple, or two triples, with the [simultaneous exchange projections](../../so_sp_magnetic_20261223/REVIEW.md#new-matrices-from-two-defining-endpoints-per-adjoint). The dimensions agree with the independent character test. All adjacent computed compositions vanish. Independent elimination reads the signed matrix entries in the two fields. At this step only **lower** bounds on split ranks are used.
## Forcing equality

At the distinguished magnetic weight let $D$ denote the kernel of diagonal restriction in the universal stable products. The [construction on planes](PLANES.md) gives its **exact weight dimensions** before any allocation to diagrams. It puts all of $D$ in the classical kernel for $C$. On the $B$ side, after reducing by incoming first images, it gives a subspace of that kernel of codimension at most one in $D$ at each of
$$
 (2r,3,3),\qquad (2r+1,3,3),\qquad (2r,4,3),\qquad Y=2r+4,
$$
and the whole $D$ at all other types. Let $\delta$ be one at these three pairs of diagram and length, zero elsewhere. Their magnetic multiplicities are $9,1,2$. In particular the three bounds apply to ordinary copies, before multiplying by weight multiplicities.

The first differential preserves letter number. The [Taylor substitution rule](../../n4_d2_20261219/WARD.md#relative-complex-nilpotence-and-the-page-map) sends a diagram with third row at least three to
$$
 (t_1-1,t_2-1,t_3-1,2,t_4,\ldots) .
$$
Let $u$ be the inverse source at a proposed destination $t$, when it exists. Only sources outside the stable span contribute, as stable products have closed lifts. Thus the rank landing inside the stable span at even $Y$ is at most $h_B(u,Y+1)$, taken as zero for an absent source. No assumption about where an arbitrary incoming image lands is needed. Adding the possible classical loss gives
$$
 \dim D(t,Y)\le
 \min\big\{h_C(t,Y),\
           h_B(t,Y)+h_B(u,Y+1)+\delta(t,Y)\big\}.
$$

There is one further bound. At $Z=(2r-3,2,2,2,2)$, $Y=2r+4$ the [independent exterior test](PLANES.md#an-independent-upper-bound-at-the-five-row-target) gives $\dim D(Z,Y)\le5$. Here the whole cochain and split lists from $2r+2$ on are constant in rank.

| Group | Cochains | Outgoing splits | Ideal cohomology bounds |
|---|---|---|---|
| $B$ | $18,47,37,7$ | $18,29,7,0$ | $0,0,1,0$ |
| $C$ | $34,93,83,18$ | $34,59,18,0$ | $0,0,6,0$ |

Both odd bounds are zero, forcing the incident ranks. The single orthogonal class maps injectively into stable cohomology by the [rank-five base](../../so11_window_20261220/data/so11.json.gz) and deletion. The finite orthogonal destination is wholly stable by the next zero. Hence at most $5-1=4$ directions can be hit there, since a first image vanishes on the diagonal.

[forcing.py](forcing.py) takes these upper bounds **without the proposed first ranks** and sums them with the positive weight multiplicities. In each of the eleven blocks at each rank they add to the exact weight dimension of $D$. This gives equality in every individual bound, including five at $Z$. The code checks 436 even positions per rank. More precisely, at all of them
$$
 \dim D(t,Y)-\delta(t,Y)
 = h_B(t,Y)+h_B(u,Y+1)
   -\mathbf 1_{\{t=Z,\ Y=2r+4\}} .
$$
The constructed lower bound is therefore attained, proving each orthogonal loss and incoming stable rank separately. At $Z$ use the just-proved cap four on the incoming rank. Everywhere else every possible source is exhausted by its stable images. In particular all even orthogonal cohomology bounds are sharp with injective image. Every split has an even endpoint, so both incident ranks are exact at every odd term as well.

For clarity take the source of the four images at $Z$,
$$
 t=(2r-2,3,3,2),\qquad Y=2r+4 .
$$
Its orthogonal classical loss is eight and the entering stable rank is five, accounting for all thirteen diagonal relations. Its odd ideal cohomology one letter higher is forced to have dimension five by the even terms on **both** sides. Four of those five finite outside classes map out. One remains. The five incoming images are stable, so cannot remove it. This last copy has third row three and cannot support a later outgoing map.

All odd $C$ bounds vanish, so all symplectic split ranks are exact directly. The difference $h_C(t,Y)-\dim D(t,Y)$ is one at just four types at $Y=2r+4$. This gives a single finite outside copy at $2r+3$ in each of
$$
 (2r-1,2,2,2),\quad (2r,2,2,2),\quad
 (2r-1,3,2,2),\quad (2r-3,2,2,2,2).
$$
Their third rows are two. Thus not even a first state differential is possible. These assertions are checked before comparing final dimensions.

## The lower diagrams

For the types absent at the distinguished weight, [the independent lower tests](resolution.py) have the following outcomes.

* At $Y=2r+2$ the vertical-strip calculation gives one symplectic relation precisely on the even-row parents with the indicated added vertical strip, subject to $t_1\le Y$. For $B$ the parents with up to three rows give the same classical rank. Four- and five-row parents instead give the [scalar first images](SCALARS.md#first-length-on-the-orthogonal-side). A translation of a nonrow image has full rank on each allowed branch by the lowering identity in finite cohomology. The three lowest outside sources are $(2r-3,3,3),(2r-5,5,3),(2r-5,3,3,2)$ at $s=4$. The two further sources $(2r-3,4,3),(2r-4,5,3)$ at $s=3$ give the translated hits. Each contributes one. All five odd bounds are attained.
* At $Y=2r+4$ the needed scalar multiplicities are exactly the [scalar kernels](SCALARS.md). There is no incoming hit here on the lower-only list. At excess one the remaining nonzero ranks have at most three rows. [four_rows.py](four_rows.py) generates the full upper bounds on both sides by products, translation and the quartic variation, using integer elimination after ordinary lowering. This computation is called by `check_lower`. It persists when the bound stays constant by the [surjectivity on generated columns](PLANES.md#rank-induction).
* There are no remaining positive odd bounds here. At $s=5$ the only possible length is $2r+2$ at excess zero. The even-row calculation above applies directly.

Thus on these diagrams the two reduced kernels agree by containment of the very same generated columns and equality of their dimensions. The calculation permits every right spin and both level parities.

## From the first page to the final states

With the single exception found on each side, the orthogonal survivors are all leading stable products. On the symplectic side there are three further outside types, filled by the [first product remainders](PRODUCTS.md). All stable products have closed lifts. An order $m$ differential requires third row at least $2+m$. Every other remaining source has third row at most three. No order $m\ge2$ can remove any further pair. The [product proof](PRODUCTS.md) now compares the Laurent kernels and establishes primitivity. The [physical argument](WEAK.md) separately checks corrections which need not obey this shift rule.
