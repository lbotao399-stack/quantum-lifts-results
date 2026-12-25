# The full eleven-colour identity complex

Use the [registered](REGISTRATION.md) divided letters, $Q_0\Psi=[\Psi,\Psi]/2$ and [transposed Taylor diagrams](../su_windows_20261220/PROOF.md#complete-character-and-finite-relations). Write $Y$ for the letter number and $d$ for total Taylor degree. Write $I$ for the kernel of specialization of stable traces as in [D005](../../RESEARCH_DISCUSSION.md). We resolve the dual of $I$ over the rationals.

## All endpoint relations

Polarize the two defining indices of each adjoint. Every orthogonal transformation has the same conjugation action as a special orthogonal one, since $-1$ has determinant $-1$. The invariants are spanned by pairings. Their stable permutation module on $2Y$ endpoints contains each even-row partition once by the symmetric-square Cauchy identity. Specialization truncates at eleven rows. Indeed, a highest vector in the polynomials on the Gram matrix is a product of nested principal minors. It vanishes precisely when some minor has size at least twelve, as seen by taking the first eleven vectors independent.

Twist by sign on the **endpoints** in the dual. A pairing becomes a monomial in directed skew edges $e_{ij}=-e_{ji}$, with sign the permutation into the concatenated ordered pairs. Exchanging two pairs has sign plus. The two endpoints of each letter are now symmetrized. Thus $I^*$ takes the partitions with adjacent equal rows and first row at least twelve. The endpoint twist is independent of transposing the Taylor diagrams.

[spectrum.py](spectrum.py) averages the paired-row characters. For each $r$-cycle on letters use either two $r$-cycles or one $2r$-cycle on endpoints. These lifts have equal frequency under the endpoint symmetrizers. For the independent stable count multiply the lifted permutation sign by the number of fixed matchings. For $m$ cycles of length $i$ the factor is

$$
\sum_{\substack{0\le 2l\le m,\ i\ {\rm even}\ \text{or}\ 2l=m\\l\ {\rm pairs\ of\ cycles}}}
\frac{m!\,i^l}{(m-2l)!\,l!\,2^l}.
$$

Unpaired even cycles have just the antipodal matching. A pair has $i$ relative displacements. For the independent finite count start at twice the Weyl vector $(9,7,5,3,1)$. For each $r$ add twice $r$ times each of the 50 roots of $B_5$, or zero with multiplicity five. Fold to decreasing positive coordinates with the sign of the signed permutation and discard walls. Return the coefficient of the starting point. This multiplies the Weyl alternant by the adjoint power sums since each power sum is Weyl invariant. At **every** cycle type through 18 the difference is the paired-row count above. After projecting to nonempty Taylor blocks there are 2,738,947 identity cochains in 513 diagrams.

## Exact resolution by opening edges

Take the multilinear weight of the endpoint space $E$ at the end. An unpaired endpoint $i$ carries a two-component even variable $z_i$ or an odd variable $\xi_i$. Brackets in this construction are the alternating determinant in the two auxiliary components. In the diagonal $SL_2$ invariants at $n\ge12$ and resolution degree $p$ take

$$
\#e=Y-n-p,\qquad \#z=2n+p,\qquad \#\xi=p .
$$

Negative counts give zero. There are $m=n+p$ open paths after symmetrizing the two ends at each letter. Let $K_n^p$ be the kernel of the three odd substitutions $\xi_i\mapsto H z_i$ for traceless matrices $H$. Use the odd derivations

$$
\delta e_{ij}=[z_i,\xi_j]+[\xi_i,z_j],\qquad U z_i=\xi_i,\qquad\alpha\xi_i=z_i
$$

with other generators sent to zero. The anticommutator of $U$ and a traceless shift is the simultaneous infinitesimal $H$ action. Traceless shifts anticommute with $\delta$ by invariance of the bracket. Substitution gives

$$
U^2=\alpha^2=\delta^2=0,\qquad \{U,\delta\}=0,\qquad
\{U,\alpha\}=2m,\qquad\{\alpha,\delta\}e_{ij}=2[z_i,z_j].
$$

Thus $F_n^p=K_n^p/U K_{n+1}^{p-1}$ has unique representatives killed by **all four** shifts, via the projector $1-U\alpha/(2m)$ on $K_n^p$. The quotient differential is induced by $\delta$. The last anticommutator explains the projection after a cut.

On the Grassmannian of two-dimensional quotients of $E$ let $Q$ denote the tautological quotient and $K$ without subscripts its kernel bundle. Bars in this paragraph denote projection to $Q$. The map

$$
\bigwedge^2 E\longrightarrow Q\otimes E,\qquad
u\wedge v\longmapsto \bar u\otimes v-\bar v\otimes u
$$

has kernel $\bigwedge^2 K$ and image $J=\ker(Q\otimes E\to{\rm Sym}^2 Q)$ by locally splitting $E=K\oplus Q$.

On the full-rank frames $z:E\to\mathbb Q^2$ an invariant of bidegree $(2n+p,p)$ in $(z,\xi)$ transforms by determinant to power $n+p$. Convert the $p$ covariant $\xi$ slots by $Q^*=Q\otimes(\det Q)^{-1}$. The shifts contract with the forms $[u,H\bar v]$ on $Q\otimes E$. The traceless ones span the symmetric forms on $Q$. The scalar one adds the alternating form. Hence

$$
\begin{aligned}
K_n^p&=\Gamma\big((\det Q)^n\otimes\bigwedge^p J\big)
       \otimes{\rm Sym}^{Y-n-p}(\bigwedge^2 E),\\
F_n^p&=\Gamma\big((\det Q)^n\otimes\bigwedge^p(Q\otimes K)\big)
       \otimes{\rm Sym}^{Y-n-p}(\bigwedge^2 E).
\end{aligned}
$$

The complement of the full-rank frames has codimension $\dim E-1>1$. Regular coefficients on the frames extend to polynomials.

The sheaf differential for $K_n$ is the displayed edge map extended by derivation. Locally it replaces a symmetric variable in $J$ by its exterior copy. Reverse this operation. The anticommutator counts the total number of $J$ variables. Only $(\det Q)^n\otimes{\rm Sym}^{Y-n}(\bigwedge^2 K)$ remains in degree zero.

All terms have zero higher sheaf cohomology. Filter $J$ by $Q\otimes K$ and $\det Q$. In $\bigwedge^l(Q\otimes K)$ the exterior Cauchy summands have shape $\mu$ of at most two rows on $Q$ and transpose $\mu'$ on $K$. The last quotient weight is at least $n$ and the first kernel weight is at most $l\le Y-n$. In the remaining symmetric power of $\bigwedge^2 K$ the first kernel weight is also at most $Y-n$. Here $Y-n\le6$. The dominant case of Borel–Weil–Bott gives the concatenated weight in degree zero and vanishing above it. Global sections therefore compute that same cohomology. By the skew-square Cauchy identity $H^0(K_n)$ consists of the paired-row diagrams with first row exactly $n$. Before adjoining ordinary edges the possible shapes for $F_n^p$ are

$$
(n+p-l,n+l,2^l,1^{p-2l}),\qquad 0\le 2l\le p .
$$

By $\{U,\alpha\}=2m$ the kernel of $U$ on $K_{n+1}$ is its preceding image. The short exact sequence with terms $F_{n+1}^{p-1}$, $K_n^p$, $F_n^p$ and first map $U$ gives, descending from $n=Y$,

$$
H^{p>0}(F_n)=0,\qquad
0\longrightarrow H^0(K_n)\longrightarrow H^0(F_n)
\longrightarrow H^0(F_{n+1})\longrightarrow0 .
$$

For a stable dual polynomial $P$ on matchings the restriction is

$$
P_n=[t^n]P(e+t[z,z]).
$$

Indeed $\delta P_n=U P_{n+1}$, so the connecting map gives the next coefficient. For a highest vector of first row $n$ take the product over its $n$ columns of the corresponding nested principal Pfaffians. Each Pfaffian is linear in $t$ since $[z,z]$ has rank two. Its leading coefficient is nonzero on setting $z_1,z_2$ independent and all other $z_i$ zero. The product's top coefficient belongs to $H^0(K_n)$. For first row below $n$ the coefficient is zero. The exact sequence identifies the full map with restriction to the identity dual up to the displayed equivariant isomorphism. No independence of the determinant generators is assumed.

## Joining letters

In a directed component the classical transpose joins two neighbouring exterior packets along the selected edge. A packet of size $i$ has parity $i-1$. The [native ordered sign](../g2_d2_20261219/KERNEL.md#signs-and-ordinary-polarization) is $(-1)^{i(1+j)}$. Dual exterior multiplication collects each labelled shuffle once. Reversing the selected edge and exchanging the packets accounts for the second order of the bracket and cancels the unordered-pair division. The bar basis sign on a packet of size $i$ is $(-1)^{\binom i2+1}$. Its ratio at a join is $(-1)^{ij+1}$, giving $(-1)^{i-1}$ for replacing adjacent packets by their wedge. This is a diagonal change of coordinates in the classical matrices. Preceding odd endpoints and packets give the Leibniz sign. A self-edge at one symmetrized letter vanishes.

Write $\mu$ for this join. Two successive joins cancel by associativity with the suspended signs. A join and a cut select different edges and cancel in the anticommutator, including when the edges share a letter. The remaining endpoints keep their order. Marking $n$ edges commutes with joining since the joined edge must be unmarked. The shifts and $U$ respect the join with graded signs. Taking the resolution first in the complex with differential $\mu+\delta$ on $F_{12}$ therefore gives $H(I)^*$. Its total degree is $d-Y+p$, so the original relation length is the current number of letters minus $p$.

At fixed $p$ take joining first. An open word is the positive reduced bar complex of the exterior algebra on the ordinary Taylor labels. In slot degree $k$ only symmetric singles remain, in excess zero. In fact the Koszul resolution on $\bigwedge V\otimes{\rm Sym}\,V$ for the space $V$ of labels uses exterior multiplication on the first factor and differentiation on the second. Reversing these operations gives anticommutator equal to total degree. Tensor with the augmentation and compare to the bar resolution by symmetric insertion of singles. The insertion is a chain map since adjacent wedges cancel, and lifts the identity of the augmented module. Reversal and permutation projections are exact. The contraction on each labelled word can be averaged equivariantly before coupling endpoints.

For closed words the cyclic partitions compute the torus in the [stable trace proof](../su_windows_20261220/PROOF.md#rational-ranks-and-stable-columns). In length $k$ and slot degree $k+q$ the connected representation is the hook $(k,1^q)$. Its primal is generated by Taylor translations of the trace of $k$ equal singles. These translations commute with reversal. Minus transpose acts by $(-1)^k$ on the generator, hence on the entire hook. Exactly even $k\ge2$ occur. Take the free graded-commutative algebra on the connected hooks with parity $q$ before native specialization.

[spectrum.py](spectrum.py) computes the first page. For the two ends of an open word of size $k$, reversal on symmetric singles gives $(-1)^{k-1}$ from its edges. For an $r$-cycle use the two endpoint lifts above with that sign on the second lift. Multiply by the symmetric $k$-slot character at the $r$th powers. [spin.py](spin.py) checks the terms without positive-$q$ hooks separately by auxiliary spin. The four shifts are contractions with three spin-one directions and one spin-zero direction. Resolving the exterior kernel of the four contractions gives in order $l$ the coefficient $(-1)^l{\rm Sym}^l(\mathbf1\oplus\mathbf3)$ on the unrestricted terms with $l$ fewer odd endpoints. This follows by taking the exterior-power sequence of $Q\otimes E\to Q\otimes Q$ and using the same dominance bound. The spin multiplicities of $\mathrm{Sym}^i(\mathbf3)$ are one at $i,i-2,\ldots$. Finally tensor with every positive hook by the Pieri rules. Both counts give 1,157,193 coordinates. The alternating sum agrees with the original identity cochains in every Taylor diagram.

[Rational ranks and products](RANKS.md)
