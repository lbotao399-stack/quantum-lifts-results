# S-duality in the BPS sector

[Gauge groups](README.md) · [Charge conventions](reference.md#conventions) · [Mixed product test](../research-roadmap/README.md#m3)

For rank $n$ the local comparison is between $SO(2n+1)$ and $Sp(n)=USp(2n)$. At ranks above two the proposed coupling map is $\tau\mapsto-1/(2\tau)$ for the complex Yang–Mills coupling $\tau$. Matching a protected subspace tests this proposal. The general identification of BPS operators at the two cusps remains open.

[Which effects restore agreement?](../algorithms/duality_20261225/README.md) · [Index integrals](../algorithms/duality_20261225/interior/INDEX.md) · [Finite-coupling hypotheses](../algorithms/duality_20261225/interior/README.md) · [Integrated correlator at all instanton numbers](../algorithms/duality_20261225/fourpoint/README.md)

In the [finite flavour projections](../algorithms/duality_20261225/finite/generators/README.md) the scalar multiples of the first ten rank-four components give the same generators on both sides even after removing every local product in the daughter. The binary icosahedral gauging gives ten such directions, including two at level 86.

## All levels away from scalar collisions

In the [relative cohomology calculation](../algorithms/so_sp_product_map_20261221/LOCALIZATION.md), invert the characteristic discriminant of one scalar. Every non-Cartan root then pairs by multiplication by its nonzero root value. The marked algebra of **all states**, with every derivative, becomes the same Weyl-invariant diagonal jet algebra for both groups. The result holds before division by the loop parameter.

The [global restriction](../algorithms/so_sp_product_map_20261221/LOCALIZATION.md#a-global-restriction-and-its-support) has kernel and cokernel supported over possible collisions of scalar triples. For $SU(N)$ two triples must coincide. In the signed groups two must agree up to a simultaneous sign, or one must vanish. These are conditions of codimension three on the diagonal scalar base. The finite-level comparisons below retain the states lost on localization.

## What survives at collisions?

For the [two-graviton second differential](../algorithms/root_collision_20261224/README.md), one component comes from a vanishing pair and the other from an equal pair up to sign. [All simultaneous collisions of codimension two](../algorithms/root_collision_20261224/TWO_STRATA.md) give equal local error lengths at the two ends. Consequently the full second ranks in this weight family agree eventually for $SO(7),Sp(3)$. The proof gives no starting level of equality.

The [all-order restriction](../algorithms/centralizer_20261222/RANK.md) composes through intermediate ranks. Ordinary restriction on cochains misses a [nonzero second-order term](../algorithms/centralizer_20261222/TWO.md). At a semisimple scalar orbit the [completed ring](../algorithms/centralizer_20261222/VACUA.md) reduces to the simultaneous centralizer, with state torsion included.

If $s$ of the $r$ eigenvalue pairs have zero scalar triple, every other block is common. For $s\le2$ the completed regular rings are isomorphic. The low-rank Lie isomorphisms can change the named traces. For $s\ge3$ the first vanishing powers of the [quadratic gaugino trace](../algorithms/centralizer_20261222/POWERS.md) are $r+s-1$ and $r+1$. The first discrepancy therefore occurs in codimension nine. At the origin this excludes every charge-preserving regular isomorphism. After inverting the loop parameter both first vanish at $r+1$. This leaves the comparison at inverse couplings open.

At $SO(21)$ the [twelfth power](../algorithms/centralizer_20261222/POWERS.md#four-distinct-positive-orders-for-one-operator) has first annihilating orders $0,1,3,4,5$ on different scalar strata. At $Sp(10)$ the same power vanishes on all of them.

## Charge order

The flavour-first files give the three flavour counts, then the two dotted counts. The newer tables put the dots first. The subscript $Y$ counts letters. For the same [symplectic parent](../algorithms/sp4_discovery_20261204/README.md) the two orders read

$$
(7,2,2;1,1)_{11}\quad\longleftrightarrow\quad(1,1;7,2,2)_{11},
\qquad j=2(7+2+2)+3(1+1)=28.
$$

Compare the physical charges after [the grading shifts](reference.md#conventions). Length can change under correction. A signed index can miss a pair.

## Rank two

The Lie algebras of $SO(5)$ and $Sp(2)$ are isomorphic. The [first differential and its translations](../algorithms/sp2_window_20261221/level32/RANKS.md#the-translated-first-image) pair 1, 6 and 18 components at levels 30, 31 and 32, leaving
$$
25\,476\,393-2(1+6+18)=25\,476\,343 .
$$
The defining traces give a stronger test. The [49,962,625 Laurent relations](../algorithms/sp2_window_20261221/level32/PRODUCTS.md) agree through 32. At level 30 the [two presentations of the first image](../algorithms/sp2_window_20261221/boundary/SECOND.md) require $Q_2$ for closure on the selected cochain. Their divided remainders vanish in both target directions. Identical labels already fail to identify the regular lattices through 26. [Through 32](../algorithms/sp2_window_20261221/level32/divisors/README.md) the relative orders are $-1,0,1$ with multiplicities $35,637$, $25,400,809$, $35,637$. The kernels of reduction intersect for the first time at 32 in 36 components. A [third class on the Cartan](../algorithms/sp2_window_20261221/MIXED.md) at level 24 is outside the two stable directions. Its quadratic product survives. At level 32 [all 38 directions](../algorithms/sp2_window_20261221/level32/CARTAN.md) at $ECBBB_{10}$ restrict independently, with 36 stable directions and 37 products. Through 32, [120 of the 4,260 components](../algorithms/sp2_window_20261221/level32/PRODUCTS.md#products-with-a-class-outside-the-marked-subalgebra) outside the marked algebra are mixed products. The [weak-end argument](../algorithms/sp2_window_20261221/level32/PHYSICAL.md) leaves the multiplication at inverse couplings open.

## Rank three

| Question | Evidence |
|---|---|
| Can the classical dimensions differ? | At level 18 the [archived comparison](../data/sdual_SO7_Sp3.txt) counts 497 and 495 in its convention. The $SO(7)$ [rank-one map](../algorithms/so7_recombination_20261204/README.md) removes two. Both second pages count 495. |
| Do individual matrix elements agree? | [Three off-diagonal scalar pairings](../algorithms/so7_sp3_protected_pairings/README.md) give $13/21$, $325/588$ and $645/686$ at degrees 4, 6 and 8. |
| Can a classical fortuitous class become a quantum product? | At level 24 the [ordered product and boundary](../algorithms/quantum_ring_strict_audit_20261204/README.md) give coefficient $-112$. All [129 homogeneous completion directions](../algorithms/quantum_completion_freedom_20261204/J24_REVIEW.md) are protected products. |

### The full truncated ring through 29

At all [44,348 physical positions](../algorithms/so7_sp3_29_20261221/README.md) the [state calculation](../algorithms/so7_sp3_29_20261221/FIRST.md) gives

$$
12\,423\,506-2(2\,139+3\,144)=12\,412\,940 .
$$

For the [marked product map](../algorithms/so7_sp3_29_20261221/RING.md) the two regular images have different orders of vanishing. After division the image dimensions agree,

$$
12\,412\,274+345=12\,409\,644+2\,975=12\,412\,619 .
$$

All 3,015,888 relations agree. The quotient has $126+42+21+6+126=321$ components. Its first positive level is 26. Any product with another positive class has level at least $26+4=30$. Choosing a graded identification on complements therefore gives an isomorphism of the full truncated rings under the marked hypotheses. The [weak-coupling tests](../algorithms/so7_sp3_29_20261221/PHYSICAL.md) leave continuation between the two cusps open.

### First quotient at level 26

The [complete comparison through level 27](../algorithms/so7_sp3_window_20261221/README.md) checks all 32,198 physical positions. The classical multiplicities differ at 739. The seven [predicted ranks](../algorithms/so7_sp3_window_20261221/REGISTRATION.md) and the length-eight family give

$$
4,444,514-2(1,284+402)=4,441,142.
$$

The [map on protected products](../algorithms/so7_sp3_window_20261221/SATURATION.md) accounts for 4,441,121 components on either side. On the symplectic side 650 need division by the loop parameter once. A [rank-two deletion test](../algorithms/so7_sp3_window_20261221/products.txt) rules out the same mechanism for the last 21. At level 26 the orthogonal representative is a classical product with a lifting factor. Its symplectic partner is classically primitive. Neither survivor is a product in the Laurent theory. The [separated Ward tests](../algorithms/so7_sp3_window_20261221/PHYSICAL.md) address possible further lifts under the physical weak-coupling hypotheses. They leave the quotient map at dual couplings open.

## Rank four

The [comparison through 34](../algorithms/duality_20261225/level34/README.md) includes 11,748 further charge positions. On the orthogonal side another 60,303 first pairs disappear. The two ends have 198,308,979 survivors each. After one and two divisions the protected trace expressions at each end have the same 16,121,453 independent relations. Of 2,645 components outside this span, [45 are products](../algorithms/duality_20261225/mixed/README.md) of the ten-component primitive with a quadratic scalar. The remaining 15 mixed products lie in the marked span. In the [two-dimensional multiplicity space](../algorithms/duality_20261225/mixed/RIGID.md) they give the same line $(940,-609)$ by independent rational computations for [SO](../algorithms/duality_20261225/mixed/orthogonal/README.md) and [Sp](../algorithms/duality_20261225/mixed/symplectic/README.md). The full formal algebras therefore agree through 34 after inverting the loop parameter.

Separate calculations at [$SO(9)$](../algorithms/duality_20261225/scalar/dressing/orthogonal/README.md) and [$Sp(4)$](../algorithms/duality_20261225/scalar/dressing/README.md) determine the same module of scalar products of the first multiplet modulo marked expressions. At levels $30,34,38,42,46,50$ their dimensions are $10,45,84,135,198,273$. The level-38 test uses both the quartic trace and two quadratic traces. At $Sp(4)$ three directions from a lower divided product enter the classical calculation. At $SO(9)$ four first state images and one first action on the ideal are needed. The test extends the comparison of this module to all levels. The full algebra comparison remains through 34.

### Through level 33

The [full comparison through 33](../algorithms/so9_sp4_33_20261221/README.md) starts with 4,120 differences in 79,579 positions. The [first ranks](../algorithms/so9_sp4_33_20261221/FIRST.md) give

$$
119\,001\,336-2(14\,118+58\,276+3\,866)=118\,848\,816 .
$$

The [Laurent product ranks](../algorithms/so9_sp4_marked_20261221/README.md) agree at 118,847,830 in total and at each charge separately. There are 986 components outside products, including 315 from the even type $GCCAA$ at length twelve. At the [compact reversal](../algorithms/so9_sp4_33_20261221/PHYSICAL.md#two-compact-tests) the ranks after division are

$$
404+2=405+1=406
$$

among 407 survivors. The [two orthogonal second-order zeros](../algorithms/so9_sp4_marked_20261221/REMAINDERS.md) and the symplectic simple zeros give different regular quotients. The [quartic current](../algorithms/so9_sp4_marked_20261221/CURRENT.md) proves 29 common liftable relations at $FEE$. The [no-gain prediction](../algorithms/so9_sp4_33_20261221/REGISTRATION.md) failed there for both groups. The [two leading lines](../algorithms/so9_sp4_marked_20261221/common/README.md#the-two-leading-lines) are distinct. [Quadratic deletion](../algorithms/so9_sp4_marked_20261221/common/DELETION.md) fixes the 84th common relation at $FFCA$.

The [common Laurent kernel](../algorithms/so9_sp4_marked_20261221/common/README.md) has dimension $127\,344\,996-118\,847\,830=8\,497\,166$. The complement starts at level 30. Its products with positive levels vanish through 33, so any graded identification there extends the marked map. For the marked map from the orthogonal side to the symplectic side the regular lattices have relative orders
$$
-2\quad(23),\qquad 0\quad(118\,841\,076),\qquad 1\quad(6\,731).
$$
The determinant order is $6\,731-46=6\,685$. The isomorphism requires division by the loop parameter. The calculation leaves the physical map at inverse couplings open.

### Two compact weights at level 34

The entries count highest-weight multiplicities summed over left spins. The compact labels are twice each internal charge plus twice the left spin and twice the right spin, in the conventions of the linked tables.

| Compact weight | Orthogonal pairs | Survivors on each side | Common marked rank | Outside |
|---|---:|---:|---:|---:|
| [(14,12,8,0)](../algorithms/so9_odd_20261222/README.md) | 142 | 30,485 | 30,482 | 3 |
| [(22,6,6,0)](../algorithms/so9_odd_20261222/length16/README.md) | 2 | 6,840 | 6,840 | 0 |

At the second weight the two [product divisions](../algorithms/so9_odd_20261222/length16/README.md#two-product-divisions) on the symplectic side both occur at $2J_L=3$. The orthogonal first images end at $2J_L=0$.

### Exact product kernel through 31

The [complete window through 31](../algorithms/so9_sp4_window_20261221/README.md) has 2,486 classical differences among 59,914 physical positions. The [first ranks](../algorithms/so9_sp4_window_20261221/FIRST.md) at lengths ten, twelve and fourteen give

$$
42\,325\,682-2(8\,363+13\,546+238)=42\,281\,388 .
$$

The [common Laurent product kernel](../algorithms/so9_sp4_window_20261221/SATURATION.md) has dimension 2,285,064. The products account for 42,281,318 survivors. The quotient has ten components at level 30 and sixty at level 31. At $(E;R_1,R_2,R_3;J_L,J_R)=(14;6,3,3;1,0)$ the [compact comparison](../algorithms/so9_sp4_window_20261221/PHYSICAL.md) leaves one such copy among 858 on either side. The two leading weights have different lengths. The operator map at inverse couplings remains open.

## One matched sector in every rank from three

For rank $r$, take internal highest charges $(2r-1,2,2)$ and left and right spin weights $(1,0)$ at level $4r+12$. The [rank-three first image](../algorithms/so_sp_product_map_20261221/THREE.md) removes one extra orthogonal copy. From rank four [two first images](../algorithms/sp_product_family_20261221/CURRENT.md) remove both extra copies. On the symplectic side [one classical primitive](../algorithms/sp_product_family_20261221/CONTACTS.md) is a protected product divided by one power of the native loop parameter $\hbar$.

| Groups | Level | Orthogonal classical | Symplectic classical | Formal survivors on each side per flavour component |
|---|---:|---:|---:|---:|
| $SO(7)$ and $Sp(3)$ | 24 | 151 | 150 | 150 |
| $SO(9)$ and $Sp(4)$ | 28 | 528 | 526 | 526 |
| $SO(11)$ and $Sp(5)$ | 32 | 1,416 | 1,414 | 1,414 |
| $SO(13)$ and $Sp(6)$ | 36 | 3,289 | 3,287 | 3,287 |

The [map on every protected recipe](../algorithms/so_sp_product_map_20261221/README.md) preserves all 16 relations at rank three and all 17 thereafter over the Laurent field. A [reverse Taylor operation](../algorithms/so_sp_product_map_20261221/SHEAR.md) rules out mixing of the relations with four-dot products at the next order.

At rank four the [coefficient after division](../algorithms/sp4_product_20261221/PRODUCT.md) is $-69120/72=-960$. The [526 matching columns](../algorithms/sp4_product_20261221/FRAME.md) include all 441 independent changes of completion. [At every rank in the family](../algorithms/sp_product_family_20261221/README.md) the determinant identifying the chosen products has order $(r-1)(2r-1)$ in $\hbar$. The two regular product images therefore differ even though the Laurent dimensions agree. The [weak-coupling argument](../algorithms/sp_product_family_20261221/PHYSICAL.md) bounds additional nonperturbative losses under its spectral and current assumptions.

### Earlier rank-four inputs

Use the [earlier rank-four tables](../data/sdual_SO9_Sp4.txt) only within their stated levels. For the $Sp(4)$ parent above, the [incoming calculation](../algorithms/sp4_incoming_completion_20261205/README.md) gives $9389-3751-5638=0$. The [survival proof](../algorithms/sp4_quantum_checkpoint_20261204/SURVIVAL_PROOF.md) keeps the full-kernel and Cartan-image hypotheses.

## A metric that distinguishes the two weak limits

The [registered two-flavour tests](../algorithms/so_sp_cartan_20261221/REGISTRATION.md) agree at ranks three through five. An [angular identity](../algorithms/so_sp_cartan_20261221/TWO.md) proves the corresponding two-axis result in all degrees. At degree six the [three-direction tensor](../algorithms/so_sp_cartan_20261221/THREE.md) detects a difference.

For the [three-scalar Gram determinant](../algorithms/so_sp_cartan_20261221/README.md), the normalised squared norms are $99/56$ and $4950/2891$ at $SO(7)$ and $Sp(3)$. Their ratio is $413/400$. The class survives in both groups. [Physical duality would require coupling dependence](../algorithms/so_sp_cartan_20261221/PHYSICAL.md#consequence-for-s-duality) because it exchanges weak and strong coupling.

## What would resolve a discrepancy?

For a missing state, check the full incoming and outgoing spaces, then the quotient by lower images and all admissible corrections. For a discrepancy in products, check the protected generators and the [choice of quantum completion](../algorithms/quantum_completion_freedom_20261204/CLASSIFICATION_REVIEW.md). A weak-cusp mismatch needs [physical operator matching](../algorithms/n4_current_20261221/README.md) and control of [nonperturbative corrections](../nonperturbative-lift/research/22-n4-sym.md) before it can decide physical duality.
