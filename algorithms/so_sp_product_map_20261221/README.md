# The SO–Sp map on every marked product in one spin sector

[All degrees on the regular scalar locus](LOCALIZATION.md) · [Registered prediction](REGISTRATION.md) · [Rank three](THREE.md) · [Reverse Taylor operation](SHEAR.md) · [Higher-rank inputs](../sp_product_family_20261221/README.md) · [Checks](receipt.txt)

**The two evaluation kernels coincide for every rank $r\ge3$.** In the holomorphic relative theory the unique linear map over $\mathbb Q((\hbar))$ sending every marked expression to the identical expression on the other side is an isomorphism of the complete surviving spaces below. The regular product quotients differ by one simple zero per flavour component. The claim concerns one homogeneous part of the marked product, without a determination of the physical strong-coupling metric or the S-duality transformation.

Use $SO(2r+1)$ and $Sp(r)=USp(2r)$ with the defining traces and native loop parameter $\hbar$. The energy, internal charges and spins at the compact highest weight are
$$
(E;R_1,R_2,R_3;J_L,J_R)=(2r+5;2r-1,2,2;1,0).
$$
The level is $j=4r+12$. The middle cochains with common dotted count $s$ have flavour-first weights and lengths
$$
(2r-s,3-s,3-s;s,s)_{2r+4-s},\qquad 0\le s\le3 .
$$

| Rank | Level | Classical $SO$ | Classical $Sp$ | Common survivors | Independent product relations | Survivors including flavour |
|---:|---:|---:|---:|---:|---:|---:|
| 3 | 24 | 151 | 150 | 150 | 16 | 1,500 |
| 4 | 28 | 528 | 526 | 526 | 17 | 11,046 |
| 5 | 32 | 1,416 | 1,414 | 1,414 | 17 | 50,904 |
| 6 | 36 | 3,289 | 3,287 | 3,287 | 17 | 180,785 |

Except in the last column these are multiplicities per flavour component. All statements assume the [ordered relative charge, mark and descent identities](../quantum_ring_strict_audit_20261204/THEOREM_AUDIT.md). The exact comparison includes relations among products omitted when a basis is selected by leading minors.

## The common domain

Use the graded commutative algebra on even-length polarized symmetric traces and their Taylor translates, with the linear relations of each connected hook. Project to the specified compact representation. The length-$Y$ connected space of excess $e$ is the transposed hook $(Y,1^e)$ by the [stable circle calculation](../transfer_20261212/SP.md#2-stable-calculation-by-cyclic-configurations). These single-row relations hold already on the protected representatives. To check this, commute letters **inside** the symmetric colour tensor, retaining their parity. The resulting coefficient is its ordinary graded polarization. The polarized symmetric tensor inserts the same commuting polynomial back into one trace by averaging over all letter permutations. The two maps compose to the identity on the commuting coefficients. Boundaries have zero such coefficient, and the translates span the hook. Thus any linear dependence of single-row translates in stable cohomology is literal in the chosen symmetric representative. Graded commutativity and associativity hold in marked cohomology. It follows that every universal relation used to form this domain holds exactly on both sides.

One may retain traces above degree $2r$ in this common source. Each product has even length at leading order so only $s=0,2$ occur. The dimensions of the two spaces are the two middle stable coefficients in the [hook recurrence](../sp_product_family_20261221/counts.py). At ranks three and four they are $(30,136)$ and $(95,448)$. Restricting to any common subspace of recipes preserves kernel equality. Traces through degree $2r$ suffice for the image. Indeed the polarized Newton relations are exact on single-scalar evaluations, and their translations give the required classical replacements. The proof below keeps the higher traces as well.

## Classical kernels and first remainders

At $s=2$ the two stable images have identical coefficients on the $r$ diagonal planes. The diagonal loss is seven on both sides and the classical stable images both attain the diagonal rank. At $s=0$ the diagonal kernel has dimension ten at rank three and eleven thereafter. It equals the symplectic classical kernel. The orthogonal classical kernel is contained in it, of codimension one. These statements follow from [rank three](THREE.md), [rank four](../sp4_product_20261221/RANKS.md) and [rank descent](../sp_product_family_20261221/RANKS.md).

Write $P$ for the marked completion of a recipe, with $P_i$ its coefficients, $C$ for stable traces and $I$ for the corresponding identity ideal. In the symplectic classical kernel lift $P_0=A+Q_0K$ with $A$ a closed identity. The connecting class of the first remainder is $-[Q_1A]$ by [the product calculation](THREE.md#passing-from-an-identity-to-a-product). The stable length there is odd, so this detects its vanishing. At rank three the remainder is exactly $-14(6u-3v+w)$ times the audited reference. At rank four the [full detector](../sp4_product_20261221/PRODUCT.md) gives $-1728(6u-3v+w)/(6\cdot72)=-4(6u-3v+w)$ times its corresponding parent. At each rank the three commuting coefficients have the specified number of quadratic spectators. Their combination vanishes on the entire orthogonal kernel.

For $r\ge5$ use $D$, polynomial differentiation in $\operatorname{Tr}(X^2)$ for the first scalar $X$. Let $Q_1^{(N)}$ be the native symplectic pair at loop value $N$. Use $A_{\rm loop}$ for its empty-circle coefficient and $B$ for the pair creating a quadratic trace with that trace deleted. In the [deletion formula](../sp_product_family_20261221/CONTACTS.md#deleting-before-or-after-the-pair) apply the rank-four highest projection after the indicated operators:
$$
D^{r-4}Q_1^{(2r)}
=Q_1^{(8)}D^{r-4}
 +(r-4)(2A_{\rm loop}D+B)D^{r-5}.
$$
The [full rank-five calculation](../sp_product_family_20261221/CONTACTS.md#exact-rank-five-evaluation) kills the second term under the rank-four return functional on **all eleven** identity classes. Intermediate projected deletions may be inserted by [Pieri](../sp_product_family_20261221/DELETION.md#descent-and-highest-weight). If the recipe belongs to the orthogonal classical kernel, its iterated projected derivative still does at rank four, since deletion preserves identities in both groups and commutes with $Q_0$. The first term also has zero pairing. The resulting detector is nonzero on the [lift of column eight](../sp_product_family_20261221/CONTACTS.md#passing-to-every-rank), where it gives $18247680$. The symplectic connecting kernel at this position is one-dimensional. Thus this detector is faithful there, and the kernel of the first remainder equals the orthogonal classical kernel at every rank. No inverse of deletion on the rank-five to rank-four step is required.

## Excluding every later relation

The [rank-three](THREE.md#the-surviving-first-image-and-the-vanished-multiple), [rank-four](../sp4_product_20261221/CURRENT.md) and [higher-rank](../sp_product_family_20261221/CURRENT.md) first images remove exactly the nonstable orthogonal copies. Every incoming direction has a closed completion. In the symplectic theory the single nonstable middle copy has a completion by the product with simple zero. At $s=2$ every possible leading term of a closed middle cycle is therefore detected on the diagonal modulo classical boundaries. At $s=3$ the middle classical space is zero on both sides.

Take any of the common undotted classical relations. Remove its constant boundary. Its first coefficient is exact at $s=1$ on the orthogonal side by vanishing of the space, and on the symplectic side by the preceding calculation. Subtract the full boundary times $\hbar$. The remaining leading coefficient at order two has third flavour count one and dotted degrees $(2,2)$. The [moment identity](SHEAR.md#no-second-order-diagonal-remainder) forces its Cartan symbol to vanish. Hence it is exact. At order three use $s=3$ and thereafter a flavour count is negative. This proves the entire undotted common kernel by subtraction in the power series ring. It also excludes a shift of a classical relation into a nonzero linear combination of the four-dot products. A classical relation among the $s=2$ expressions has at most the single further position $s=3$ and vanishes by the same last step.

Select independent diagonal columns at $s=0,2$ and append any undotted expression with nonzero first remainder. In the orthogonal theory its leading class is nonzero, independent of all the diagonal columns. In the symplectic theory divide the appended product once by $\hbar$. The reductions on both sides are independent in the survivor space. Indeed the incoming arrow on the transferred free modules vanishes by the closed completions of all its sources. The kernel of the outgoing arrow is saturated, since division of a divisible cycle again gives a cycle. Leading reduction and successive subtraction give regular bases. This also proves independence over the Laurent field, excluding any further relations with mixed coefficients.

The common full kernel is the span of the nine or ten undotted relations and the seven four-dot relations. In particular the map on the complete spaces determined by identical products is unique. Its matrix in the stated regular bases is diagonal with one $\hbar$ and the remaining entries one. The flavour representation $(2r,3,3)$ has dimension $(r-1)(2r-1)$. On the full flavour space the determinant in these bases is $\hbar^{(r-1)(2r-1)}$. Per component the regular cohomology modulo the regular marked-product image is zero for $SO(2r+1)$ and $\mathbb Q[[\hbar]]/(\hbar)$ for $Sp(r)$. A regular invertible comparison preserving those products is impossible.

## Verification

From this directory, with Python assertions enabled, C++17, NumPy, SciPy and python-flint, run

~~~sh
python3 -Bu three.py
python3 -Bu relations.py
python3 -Bu shear.py
~~~

The first checks the two adjacent spaces and the middle from both groups. The second reconstructs the common kernel and tests the pinned polynomial. The last checks the inverse identity over the integers and independent minors at both small ranks. The all-rank step uses the separately reproducible [contact tests](../sp_product_family_20261221/README.md#reproduction).
