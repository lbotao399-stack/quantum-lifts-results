# Complete relations between marked orthogonal determinants

Work over the rationals. Write $D=N+1$, where $N$ is the defining
orthogonal dimension. Polarize all letters before imposing their species
and statistics. At length $L$ this gives $2L$ labelled vector endpoints.
We treat reflection-even contractions. The result below is about the
**formal pairing space**, before specializing the colour dimension.

For two disjoint ordered lists $A,B$ of size $D$, mark their determinant
$[A\mid B]$. The remaining endpoints have an arbitrary perfect matching.
Denote its edges by $g_{ij}=g_{ji}$. The expansion forgets the mark by
replacing the bracket by $\det(g_{a_i b_j})$. Every expanded vector
vanishes in defining dimension $N$. The question is when an expansion
already vanishes as a linear combination of formal matchings.

## Generators and signs

The following relations generate the whole kernel.

1. Keep the alternating sign in each list and take the auxiliary
   $SL_2$ coinvariants on determinant endpoints, with the spectator
   matching fixed. This includes transpose symmetry. Explicitly, encode
   $[A\mid B]$ by the ordered exterior product of the left-labelled
   endpoints of $A$, followed by the right-labelled endpoints of $B$.
   Kill the sums obtained by changing one left label to right in a word
   with counts $(D+1,D-1)$, or right to left in a word with counts
   $(D-1,D+1)$. Reorder by the exterior sign. For example, for
   $A=(a_0,\ldots,a_D)$, $|B|=D-1$, the first sum is
   $\sum_i(-1)^{D-i}[A\setminus a_i\mid (a_i,B)]$.
2. Now let $A=(a_0,\ldots,a_D)$, $B=(b_0,\ldots,b_D)$ have
   $D+1$ endpoints each, all different. Leave every other spectator
   fixed. For any two rows $i,k$, take the difference
   $$
   \sum_{j=0}^D(-1)^{i+j}g_{a_i b_j}
             [A\setminus a_i\mid B\setminus b_j]
    -\sum_{j=0}^D(-1)^{k+j}g_{a_k b_j}
             [A\setminus a_k\mid B\setminus b_j].
   $$
   Deletion preserves order. Equivalently weight the row expansions by
   arbitrary scalars of sum zero. A single row expansion is the larger
   determinant and generally has **nonzero** formal expansion. It must
   not be set to zero.

The second relation also follows by polarizing the vanishing cofactor
expansion with a duplicated row. Replace row $i$ by a duplicate of
row $k$, and replace both occurrences of the duplicated vector by
$a_k+t a_i$. The coefficient of $t$ in expansion along row $i$
is precisely the indicated difference. In the second term the surviving
minor has $a_i$ at the old position of $a_k$. Moving it across the
$|k-i|-1$ intervening rows gives the minus sign after the cofactor
sign is included.

## Proof of completeness

Let $E$ be the rational space with basis the endpoint labels. Its
dimension $2L$ is unrelated to the colour dimension. Use the polynomial
ring $R=\operatorname{Sym}(\operatorname{Sym}^2 E)$ in the entries of a
generic symmetric matrix. Grade $g_{ij}$ by one occurrence of each of
its endpoint labels. The multidegree with every entry one in $R_L$ has
the perfect matchings as a basis. For $L<D$ the marked domain is zero.
Otherwise the same multidegree in
$$
  (\Lambda^D E\otimes\Lambda^D E)\otimes R_{L-D}
$$
is exactly the marked domain with the list signs imposed. The expansion
is determinant followed by polynomial multiplication. In particular it is
a problem about syzygies of minors of the **generic symmetric** matrix.
There are no relations among unmarked formal pairing monomials.

### Constant coefficients

The tensor of the two exterior powers is the auxiliary weight
$(D,D)$ in $\Lambda^{2D}(E\otimes\mathbb Q^2)$.
Contracting the exterior slots in pairs with
$g_{ij}$ times the alternating two-dimensional form gives the
Pfaffian of that pairing matrix. On the left-then-right ordering this
is $(-1)^{D(D-1)/2}\det(g_{a_i b_j})$. The common sign does not
change any kernel. This proves auxiliary invariance.

Exterior Cauchy decomposition pairs $\mathbb S_\nu E$ with
$\mathbb S_{\nu'}\mathbb Q^2$, where partitions use **row lengths**.
The latter has an $SL_2$ singlet just for $\nu'=(D,D)$.
In every nonsinglet with zero weight, the zero-weight line is reached
from the adjacent weight by a raising or lowering operation. Thus item 1
leaves precisely $\mathbb S_{(2^D)}E$. Its expansion is nonzero, as
seen on a principal minor. Irreducibility proves injectivity on this
quotient and accounts for all constant relations.

### One spectator edge

Pieri's rule adds a horizontal strip of size two, giving
$$
 \mathbb S_{(2^D)}E\otimes\operatorname{Sym}^2 E
 =
 \mathbb S_{(4,2^{D-1})}E
 \oplus\mathbb S_{(3,2^{D-1},1)}E
 \oplus\mathbb S_{(2^{D+1})}E.
$$
The polynomial ring of symmetric entries has only even-row partitions.
The first summand maps nontrivially by the product of a leading principal
minor and $g_{11}$, a highest vector. The third maps nontrivially by
Laplace expansion of a principal minor of size $D+1$. This leaves
exactly the irreducible middle summand as kernel.

Item 2 lies in this kernel by the two Laplace expansions. It is nonzero
after item 1. For disjoint lists, the component with spectator
$g_{a_i b_0}$ occurs in the first sum alone and its minor is a nonzero
polynomial. Consequently the linear syzygy module in this degree is
generated as a representation by item 2. In multilinear degree the same
statement follows from Schur–Weyl duality, since the weight with each
label used once is the irreducible Specht module of that shape. Permuting
the distinct labels already spans it.

### Arbitrarily many spectator edges

We use the symmetric determinantal resolution of
[Józefiak, Pragacz and Weyman, Theorem 3.19 and diagram (7), printed p. 139](https://www.numdam.org/item/AST_1981__87-88__109_0.pdf#page=32).
For clarity, their rank parameter is $r=D-1$. Their diagram consists
of a rectangle of width $2t$ and height $2t+r-1$, with a partition
$J$ appended on the right and its transpose below. For the resolution
of the **quotient ring**, the positive homological degree is
$$
 \frac{2t(2t+r-1)+2|J|}{2}-rt
 =t(2t-1)+|J|.
$$
Here the rank of the diagram in their formula is $2t$. At degree one
only $t=1,J=\varnothing$ occurs, giving the determinant generators
of shape $(2^D)$ and polynomial degree $D$. At degree two only
$t=1,J=(1)$ occurs, giving shape $(3,2^{D-1},1)$ and polynomial
degree $D+1$. For $t\ge2$ the homological degree is at least six.
Thus the linear kernel just exhibited generates every first syzygy over
$R$. There is no further generator of higher polynomial degree.
See also [Kurano, J. Algebra 124 (1989), 388–413](https://doi.org/10.1016/0021-8693(89)90139-7).

Take the component in which every endpoint occurs once. A contributing
linear syzygy must use $2D+2$ distinct labels, and its coefficient is
a linear combination of matchings on the complementary labels, since all
endpoint degrees are nonnegative. This proves that adding unchanged
spectator edges to item 2 and relabelling gives every relation after
item 1 at every length.

## Passage to skew letters and paths

Antisymmetrize the two endpoints of each letter. Impose bosonic and
fermionic exchange signs on occurrences of identical species. Both
operations are exact in characteristic zero because, for each finite group, a
lift of an invariant vector can be averaged with the prescribed sign.
Expansion commutes with all relabellings. Thus imposing these native
symmetries on the two families above gives the full kernel on the
corresponding marked skew contractions. In the graph description the
letter edges and spectator edges join into open paths and closed cycles.
Changing a path orientation requires the sign of skew transposition on
each letter and the Koszul sign of the reversed order of its odd letters.
When the auxiliary exterior endpoints are also put in reverse order,
their interchange contributes a further minus sign. Moving them across
interior odd letters twice contributes no additional sign. Thus an open
path of commuting scalar letters of length $q$ has endpoint-exchange
sign $(-1)^{q+1}$. These signs are in addition to the cofactor signs.

The symmetric determinantal second fundamental theorem identifies the
image of expansion with the full finite-colour identity space in the
reflection-even sector. This is the Gram-matrix description in
[Józefiak, Pragacz and Weyman, introduction, printed p. 110](https://www.numdam.org/item/AST_1981__87-88__109_0.pdf#page=3).
Passing further to a quotient by classical commutators requires a separate
argument about the image of the preceding differential. The syzygy result
alone makes no assertion that any chosen functional kills that image.
