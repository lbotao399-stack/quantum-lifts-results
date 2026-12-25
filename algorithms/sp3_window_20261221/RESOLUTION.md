# Resolving symplectic identities through thirteen letters

[Sp(3) window](README.md) · [Ranks](RANKS.md) · [Endpoint test](crossproof.py)

Polarize the two defining indices at each adjoint letter. For $Y\le13$ letters the lost symplectic summands have paired equal rows and height greater than six by the [principal Pfaffian argument](../sp_product_family_20261221/DELETION.md#why-the-dimensions-stabilize). Twist by the endpoint sign in the dual. Edge variables $e_{ij}=e_{ji}$ are now symmetric, the two ends of a letter antisymmetrized and the lost diagrams precisely the even-row partitions of $2Y$ with first row at least eight. Work over the rationals with a sufficiently large endpoint space $E$ and take multilinear weight last.

## One even and one odd endpoint

For $n\ge4$ take polynomials $K_n^p$ with commuting $x_i$, anticommuting $\beta_i$ and counts
$$
(\#e,\#x,\#\beta)=(Y-n-p,2n+p,p).
$$
Negative counts give zero. The odd derivation $D_{x\beta}$ replaces an edge by $x_i\beta_j+x_j\beta_i$. The substitution $U:x\mapsto\beta$ anticommutes with this differential. Its anticommutator with the reverse substitution is $2(n+p)$. Consequently the quotient $F_n^p=K_n^p/U K_{n+1}^{p-1}$ gives the exact sequence
$$
0\longrightarrow F_{n+1}^{p-1}\xrightarrow{U} K_n^p\longrightarrow F_n^p\longrightarrow0.
$$
Before ordinary edges the quotient has shape $(2n+p,1^p)$ by Pieri, choosing representatives killed by the reverse substitution.

On the space of line quotients of $E$ let $Q$ be the tautological quotient and $K$ the kernel bundle. The map
$$
\mathrm{Sym}^2 E\longrightarrow Q\otimes E,\qquad
uv\longmapsto\bar u\otimes v+\bar v\otimes u
$$
is onto with kernel $\mathrm{Sym}^2 K$. Exteriorizing the image and twisting by $Q^{2n}$ gives $K_n^\bullet$ on global sections. The varying line factor in each term has exponent $2n+p$ so there is no higher cohomology of the terms. Split the map locally. Replacing an exterior variable by its symmetric copy anticommutes with the differential to give the number of variables from the image. Hence only
$$
Q^{2n}\otimes\mathrm{Sym}^{Y-n}(\mathrm{Sym}^2 K)
$$
remains in sheaf cohomological degree zero before taking derived global sections.

For an even-row weight $\lambda$ of size $2(Y-n)$ in the symmetric-square Cauchy decomposition, apply Borel–Weil–Bott to $(2n,\lambda)$. If $\lambda_1\le2n$ this contributes in degree zero. Otherwise one shifted exchange gives $(\lambda_1-1,2n+1,\lambda_2,\ldots)$ in degree one, since $\lambda_1\ge2n+2$ implies $\lambda_2\le8$.

Descend from $n=Y$. The map $H^0(F_{n+1})\to H^1(K_n)$ vanishes by the even first row of its source and odd first row of its target. Thus $H^0(F_4)$ contains precisely the lost even-row summands. The only other cohomology is $H^1(F_4)$, containing once each
$$
(\lambda_1,\lambda_2,\lambda_3,\ldots),\qquad
\lambda_1,\lambda_2\ \text{odd},\qquad\lambda_2\ge9,\qquad
\lambda_i\ \text{even}\ (i\ge3).
$$
The stable dual restriction is $[t^4]P(e+t xx^{\mathsf T})$ on an edge polynomial $P$. Indeed $D_{x\beta}$ of the coefficient of order $n$ gives $U$ of the next coefficient. For an even-row highest vector use the product of nested principal minors of $e$. Every factor is linear in $t$ with nonzero top coefficient even when only $x_1$ is nonzero. The connecting maps therefore give nonzero restriction on every required summand.

## Two even and two odd endpoints

Use even $(x,y)$ and odd $(\alpha,\beta)$ in the doublet of a diagonal $SL_2$. The differential is $D_{x\beta}-D_{y\alpha}$ with the symmetric edge rule. At index $p$ take invariant terms of ordinary edge, even and odd counts
$$
(Y-9-p,18+p,p).
$$
Require the scalar reverse substitution $R:(\alpha,\beta)\mapsto(x,y)$ to vanish. Divide by traceless forward substitutions $U_H:(x,y)\mapsto H(\alpha,\beta)$ on this kernel, contracting their label equivariantly. Denote the result by $G^p$. The edge differential anticommutes with $R$ by antisymmetry of the two-colour bracket and with the traceless forward substitutions because the bracket with $H$ inserted is symmetric on the two odd ends.

To verify this quotient introduce $q$ commuting auxiliary slots in the symmetric power of the traceless matrices, with counts now
$$
(Y-9-q-p,18+2q+p,p).
$$
Differentiate in an auxiliary slot and apply the corresponding forward substitution. This maps $(p,q)$ to $(p+1,q-1)$. On invariants it preserves the scalar reverse kernel. In fact $\{R,U_H\}$ is the simultaneous infinitesimal action of $H$. Its contraction with the auxiliary derivative is zero on invariants by the skew Lie bracket against symmetric derivatives.

Use the oscillator inner product and matrix-unit norm. The adjoint of the auxiliary differential also preserves the kernel since reverse substitutions anticommute. Write $U_{ij}=\xi_i\partial_{z_j}$ for forward units with the endpoint contraction implicit and $z=(x,y)$, $\xi=(\alpha,\beta)$. Then
$$
\{U_{ij},U_{kl}^\dagger\}
=\delta_{jl}\,\xi_i\partial_{\xi_k}+\delta_{ik}\,z_l\partial_{z_j}.
$$
The Laplacian is a nonnegative sum of forward times reverse operators plus this expression on each auxiliary slot compressed to the traceless subspace. The first term is a sum of $p$ exchanges bounded below by $-p$. In the even variables the irreducible of weight $(a,b)$ is $(\det)^b\mathrm{Sym}^{a-b}$. Invariance requires $(a-b)/2\le p/2+q$, hence $b\ge9$. The second term is at least $b$ on each slot since the symmetric-power part is the positive matrix of creation after annihilation. The bound $q(9-p)>0$ for $q>0$ follows from $p+q\le4$.

At $q=0$ the orthogonal representatives are killed by all four reverse substitutions. Equivalently project modulo all four forward images. The scalar forward image complements the reverse kernel by their anticommutator. For the traceless contribution one may first remove the scalar forward image of the input since all forward substitutions anticommute. This gives the section in [source.cpp](source.cpp). Without ordinary edges the resulting weights are
$$
(9+\mu_1,9+\mu_2,\mu'),\qquad |\mu|=p,\qquad \ell(\mu)\le2,
$$
by exterior Cauchy on $Q\otimes K$ for two-dimensional quotients.

Compute the edge differential first in the same auxiliary resolution. The two-dimensional quotient gives the image $J=\ker(Q\otimes E\to\wedge^2 Q)$ of the symmetric-edge map above, with kernel $\mathrm{Sym}^2 K$. The scalar reverse kernel gives $\wedge^p J$. Indeed on full-rank two-frames the identification $Q^*=Q\otimes(\det Q)^{-1}$ makes the reverse substitution contraction with the alternating form. Regular coefficients extend to polynomials across the rank-deficient locus by codimension greater than one. The twist $(\det Q)^{9+q}$ with the auxiliary symmetric power splits into quotient weights
$$
(9+2q-2i,9+2i),\qquad 0\le2i\le q.
$$
Filter $J$ by $Q\otimes K$ and $\mathrm{Sym}^2 Q$. Kernel weights in the terms have first row at most $p$, and in the remaining symmetric power of $\mathrm{Sym}^2 K$ at most $2(Y-9-q)\le8$. The local contraction and dominant Borel–Weil–Bott calculation leave only $p=0$. No further differential can act since the total degree is $p$. Concatenating the displayed weights with the remaining even rows gives exactly the two-odd-row list for $H^0(G)$, once each. Higher degrees vanish.


## The map between them

Let $A$ be the ordinary derivation replacing $e_{ij}$ by $y_i y_j$ and let $B$ be the odd substitution $\beta\mapsto y$. For $f(e,x,\beta)$ use
$$
T f=\pi B\,\frac{A^4}{4!} f\ \in G^{p-1},\qquad f\in F_4^p ,
$$
with $\pi$ taking diagonal invariants and the quotient. Before projection the result is killed by $R$ since there are no $\alpha$ ends and $B^2=0$. Inserting $U$ in the source gives a traceless forward image plus $y\partial_x$ on an expression with no $\alpha$, killed by the invariant projection using simultaneous lowering. Thus $T$ descends.

For $g=A^4f$ the sum of the two compositions before division by $4!$ projects to
$$
\pi(D_{xy}g-D_{y\alpha}B g).
$$
Apply the traceless forward substitution $y\mapsto\alpha$ to $BA^5 f$. Projecting gives
$$
0=\pi\big(\alpha\partial_\beta A^5 f+5D_{y\alpha}B g\big),\qquad
\pi\alpha\partial_\beta A^5 f=-\pi x\partial_y A^5 f=-5\pi D_{xy}g .
$$
This proves anticommutation. Put $F_4^p$ in degree $p$ and $G^p$ in degree $p+2$.

It remains to test $H^1(F_4)\to H^0(G)$. [crossproof.py](crossproof.py) does this before letter or Taylor specialization. For each of the 34 possible weights, form highest polynomials by pairing columns of its diagram with the symmetric matrix, bordering rows or columns by $x$ or $\beta$. In a pair of heights $a,b$ the upper-left block is the first $a$ rows and $b$ columns of $e$. Append the selected vector columns on the right and vector rows below, with zero lower-right block. Unpaired columns are allowed when vectors fill them. The determinant is highest by triangular row and column operations. Use nine $x$ and one $\beta$ in total.

The upper bound for the differential on these tests is the multiplicity in $F_4^2$, computed by multiplying the even-row character by the hook $(10,1,1)$ via Pieri. Apply $U D_{x\beta}$, which vanishes precisely on the quotient kernel. Equivalently alternate the mixed derivative in the edge direction $xv^{\mathsf T}+v x^{\mathsf T}$ and the even direction $w$, evaluating the odd slot at a third vector. Each determinant has degree at most two in either change. For the last row replace $\beta$ by $y$, take four $yy^{\mathsf T}$ marks and project. On $x=u+s v$, $y=v+t u$ take the coefficients of $s^i t^i$ weighted by $(-1)^i/\binom9i$. This is the determinant pairing of two ninth powers, nonzero on the invariant component. The omitted common factor is ten.

| Differential upper bound | 0 | 1 | 2 | 3 |
|---|---:|---:|---:|---:|
| Highest weights | 20 | 8 | 4 | 2 |
| Joint rank at both primes | 1 | 2 | 3 | 4 |

These are lower minors of rational maps. Each last row raises the upper bound by one, so it detects a rational cycle. Boundaries map to zero. The two degree groups have multiplicity one on every listed weight. This proves the isomorphism, leaving precisely the specialization kernel dual in degree zero of the total resolution.
