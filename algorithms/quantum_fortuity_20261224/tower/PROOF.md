# Counting all the affine primaries

[Schur space](README.md) · [Current relations](../SCHUR.md) · [Nonzero pairings](OPE.md) · [Computational tests](CHECKS.md)

## Physical inputs

Take $SO(n)$ with $m=n-2$ flavours as in the [Schur calculation](../SCHUR.md), at an interacting point with a unique stress multiplet. Use the unitary four-dimensional Schur correspondence, including locality, the vacuum, finite-dimensional weight spaces and the nondegenerate conformally invariant two-point pairing after dividing by nulls. The chiral pairing is bilinear. Positivity enters through four-dimensional unitarity. The affine form has negative level. Use the protected flavour-refined Schur and Macdonald indices, with the free-letter integrals of [Gadde et al.](https://arxiv.org/abs/1110.3740) and the charges in [Beem et al., table 1 and §4.4](https://arxiv.org/abs/1312.5344). We work with local operators, without line or surface defects.

For the defining flavour space $F$ of $USp(2m)$, the current level and stress tensor central charge are
$$
 k=-\frac{m+2}{2},\qquad c=-(m+2)(2m+1),\qquad
 k+h^\vee=\frac m2 .
$$
Here $h^\vee=m+1$ is the dual Coxeter number. The two [saturated bounds](../SCHUR.md#two-consequences-of-the-anomaly-coefficients) give the Sugawara stress tensor and a vanishing symmetric two-current field of type $\Lambda^2_0F$ (the primitive two-form). By the [split Casimir argument](../SCHUR.md#which-finite-weights-can-start-a-current-module), a finite highest multiplet killed by all positive current modes has rectangular row lengths $(p^m)$ and weight
$$
 h_p=\frac{p(m+p+1)}2 .
$$
We call it an affine primary. Write $V_{(p^m)}$ for its finite representation, and $U_p$ for the multiplicity space of **actual** affine primaries in the Schur space. No complete reducibility of an affine representation is assumed. The empty rectangle gives just the vacuum, so $\dim U_0=1$.

At weight $h$, the subspace spanned by all negative currents on lower weights has orthogonal complement exactly the affine primaries there. This follows by moving a mode to the other side of the nondegenerate two-point pairing. In the absence of primaries the whole weight space therefore consists of current descendants. This argument also works in any fixed parity.

## The first top and the two allowed channels

The [index coefficient](../SCHUR.md#a-signed-coefficient-that-attains-the-bound) for the primitive middle form $V_{(1^m)}=\Lambda^m_0F$ at $h_1=n/2$ is $-2$. No vacuum descendant here has this type. Each current has two symmetric flavour slots. At least $m$ different currents are needed to fill one column of height $m$, since at most one slot per factor survives antisymmetrization. A symplectic insertion in the column vanishes on projection to the primitive part. Yet the number of currents is at most $\lfloor n/2\rfloor<m$.

The whole isotypic space is thus primary and its pairing is nondegenerate. It contains at least two odd copies. The vacuum pole of order $n$ on two odd copies is alternating on their multiplicities. Indeed exchanging the operators gives the factor $-(-1)^n$, and the invariant pairing on the finite representation has symmetry $(-1)^m$. Choose two copies with nonzero pairing, and use $x,y$ for vectors in this two-dimensional multiplicity space. Write $B(x)$ for the corresponding field, allowing every component of its finite flavour representation.

For $p\ge1$, the only rectangles in the finite tensor product
$$
 V_{(1^m)}\otimes V_{(p^m)}
$$
are $V_{((p-1)^m)}$ and $V_{((p+1)^m)}$, each once. To verify this, multiply the type $C_m$ Weyl alternant for $(p^m)$ by the weights of the primitive middle form. Its steps in the $m$ coordinates are $-1,0,1$. The shifted coordinates $p+m,\ldots,p+1$ stay positive. Thus the only reflections in returning to the chamber are permutations. Only row lengths $p-1,p,p+1$ can contribute. The two extremes each use the unique extreme step. The unchanged rectangle has multiplicity equal by the same alternating sum to the $GL(m)$ singlet count in the primitive middle form. Indeed the permutation shift differs from the general linear Weyl shift by a common constant. On a Lagrangian splitting into a space and its dual the only possible singlet in the middle exterior power, for $m$ even, is a power of the symplectic form, removed by primitivity.

Take the first nonzero coefficient of $B(x,z)$ acting on a primary multiplet of row length $p$, considering **all** flavour components together. The current Ward identity for a current $J$ is
$$
 [J_j,B(x,z)]=z^j (J_0 B(x))(z).
$$
Every positive mode annihilates that first coefficient. By the tensor rule and the Sugawara weight, the first power of $z$ is either
$$
 h_{p-1}-h_p-h_1=-(n+p-1),\qquad
 h_{p+1}-h_p-h_1=p .
$$
In particular, if the coefficient into the smaller rectangle vanishes, the product has a zero of order at least $p$. Looking at just one flavour component before applying the Ward identity would not establish this alternative.

## A simultaneous kernel is impossible

On a finite highest vector use the **lowest** flavour component of $B(x)$ in the coefficient at pole $n+p-1$. Denote the resulting linear map of multiplicities by $D_x:U_p\to U_{p-1}$. This pair of flavour vectors detects the unique smaller-rectangle channel. The dual finite coupling is the projection of the tensor of highest vectors onto their Cartan product $V_{(p^m)}$.

If a vector lies in the common kernel for both $x$, all flavour components of both fields start at $z^p$ on its multiplet. Use the mode convention $B_{(j)}=[z^{-j-1}]B(z)$. All modes with $j\ge-p$ kill this multiplet. Choose two component fields $A,B$ from the selected pair with nonzero vacuum pole. The mode anticommutator on a vector $v$ of this multiplet is
$$
 \{A_{(t)},B_{(n-2-t)}\}v
 =
 \sum_{\substack{0\le j\le n-1\\\text{singular operator products}}}
 \binom tj (A_{(j)}B)_{(n-2-j)}v.
$$
The left side vanishes for $-p\le t\le n-2+p$. The right side is a polynomial in $t$ of degree at most $n-1$. Its leading coefficient is the nonzero vacuum pairing times $v/(n-1)!$. There are $n-1+2p$ distinct roots. Hence $v=0$.

In particular $U_1$ embeds into the dual of the selected pair. There are exactly two copies, both odd. To fix their charges, keep the Macdonald refinement $q^{h-R-r}t^{R+r}$ with fugacities $q,t$ and $r=j_2-j_1$. The same [one-gaugino count](../SCHUR.md#a-signed-coefficient-that-attains-the-bound) at this weight and flavour gives
$$
 -t^{n/2}-q\,t^{n/2-1}.
$$
All other candidate singlets are absent by their flavour type, so the two terms correspond to the first spins $j_1=0,1/2$, since $h-R-r=2j_1$. Conjugation exchanges the two spins, with the same flavour type. The two spin pairs must be $(0,1/2)$ and $(1/2,0)$ by odd statistics. Thus the charges are $r=1/2,-1/2$. The fields $B_+,B_-$ correspond to the gauginos of the two chiralities. The chiral operator product preserves $r$.

## Two successive lowerings commute

At positive weight strictly below $h_2=n+1$ every even state is a vacuum current descendant. The only possible nontrivial top below $h_2$ is odd, and the orthogonal-complement argument applies successively. In particular the product of two $B$'s through its constant term consists of vacuum current fields.

For $p\ge2$, take a highest vector $v$ in the $p$-th top. In $B(x,z)B(y,w)v$ take both lowest flavour components and keep weight $h_{p-2}$. At $z=w$ all poles and the constant term vanish in this projection. Indeed each such term acts by a field made from currents. Its modes cannot take an affine primary to lower weight. Commuting positive currents to the right leaves only negative and zero modes on that primary.

Multiply the projected expression by $z^{n+p-1}w^{n+p-1}$. The pole bound for the field next to $v$ gives regularity at $w=0$. Locality and the same bound in reverse order give regularity at $z=0$. There is no diagonal pole, so the result is a polynomial. Its degree is
$$
 2(n+p-1)+h_{p-2}-h_p-2h_1=1.
$$
It vanishes at $z=w$. The coefficient at $w=0$ is $zD_x D_y v$. Exchanging the odd fields gives the value $-wD_y D_x v$ at $z=0$. Consequently $D_xD_y=D_yD_x$. This argument uses the projection to lower weight, without setting the full operator product of opposite chiralities to zero.

Iterating the injective pair of maps down to $U_0$ now embeds $U_p$ into the symmetric $p$-linear forms on a two-dimensional space. Thus
$$
 \dim U_p\le p+1 .
$$

## Attaining the bound and splitting the modules

For fixed $x$, all products of two fields $B(x)$ start at order at least one, by the two channels and the alternating vacuum coupling. This holds for all their flavour components. A product of $p$ such insertions on the vacuum is regular in every variable by locality and has a factor $z_i-z_j$ for every pair. The coefficient of the product of these differences in lowest total degree is killed by positive current modes by the Ward identity. With the highest flavour components it has type $(p^m)$ and weight $h_p$. Denote this vector by $v_p(x)$.

The [pole calculation](OPE.md) gives, against the lowest flavour components with chirality $y$,
$$
 K_p(x,y)=p!\left(\frac{2K_1(x,y)}{n!}\right)^p
             \prod_{j=0}^{p-1}\frac{(n+2j)!}{(2+2j)!}.
$$
It uses only the first pair, its leading current coefficient and the matrix Ward identity. In particular it is independent of the upper bound on $U_p$. The $p$-th power of a nondegenerate alternating form on a doublet polarizes to a nondegenerate pairing of symmetric powers. In a paired basis the matrix is antidiagonal with nonzero binomial coefficients. This supplies $p+1$ primary copies and proves nondegeneracy on the full primary subspace. The multiplicities, parities and $r$ charges in the [decomposition](README.md#the-full-space) follow.

At each weight the primary subspace is now a nondegenerate orthogonal complement to all current descendants. Decomposition at each weight gives generation by the top multiplets. A proper nonzero submodule in a module induced by one of these copies inside the Schur space would have a lowest nonzero weight above its top. It would supply a primary which is also a current descendant. The intersection is zero. Hence each generated module is simple. The sum is direct, since a first relation among the simple modules would already identify independent top copies. This also excludes indecomposable extensions in the physical space being considered.

## The chirality action

The chiral algebra is generated by the flavour currents and the two $B$ multiplets. All singular products of two $B$'s lie in the vacuum current sector. Their coefficients are determined by pairing with current descendants and moving the current modes to the other insertions. The form on the vacuum module is nondegenerate by the splitting above. Thus every such coefficient depends on $x,y$ only via $K_1(x,y)$. The current with $B$ uses the given finite representation and is independent of chirality.

It follows that the determinant-one changes of the two chiralities act on the full algebra. For detail, correlation functions of generator fields on the sphere are fixed recursively by their principal parts in one coordinate and decay at infinity. A principal part replaces two fields by a current expression or a single generator. Current Ward identities then remove the extra currents. Induct first on the number of $B$ fields and then on currents. All these functions are invariant under the stated changes. The modes of their expansions give the pairings of all words. A relation is precisely a linear combination pairing to zero with all words, by generation and nondegeneracy. The transformations therefore descend through all relations and preserve products. They act on $U_p$ by the $p$-th symmetric power since acting on $v_p(x)$ changes the same chirality in every factor.

The fixed algebra is exactly the vacuum current module. Its complement in the displayed decomposition is the quotient for the [current comparison](README.md#which-comparison-fixes-the-neutral-answer). This is a statement about Schur operators. It does not postulate an $SL(2,\mathbb C)$ global symmetry of the four-dimensional Lagrangian.
