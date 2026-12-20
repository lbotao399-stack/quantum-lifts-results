# Squared norms on classical cohomology

The compact invariant form used in $S$ is also the form used for the colour Wick contractions. In an orthonormal colour basis for this form the bilinear is the sum of matched plus and minus components. A scale on the form is paired with its inverse on coefficients. In particular $B=\operatorname{Tr}_{26}/6$ restricts to $\operatorname{Tr}_9/2$ on the supplied $B_4$ subalgebra of $F_4$. No independent rescaling of the target or any letter is made.

## Same-dot equations

The pure terminal space at $p$ of each dotted kind is the invariant endomorphism space of $\bigwedge^p\mathfrak g$ after pairing one side by the colour metric. The induced metric is the determinant metric on each exterior power by signed Wick contraction. In the frame with all plus letters first, $S^p$ represents $(-1)^{p(p-1)/2}p!$ times the identity. Before boundary removal,
$$
 \|S^p\|^2=(p!)^2\binom{\dim\mathfrak g}{p}.
$$
A predecessor has exactly one second jet. The adjoints of its three bracket splits contract a pair of plus letters, a pair of minus letters, or one of each. They are equivariant. Vanishing against invariant predecessors is therefore equivalent to vanishing of the contractions on the invariant tensor.

For compact real colour vectors $x,y,z,w$ write $(\ ,\ )$ for the supplied invariant inner product. Let the bracket act on an exterior pair by $x\wedge y\mapsto[x,y]$. Its square in the positive form is the two-slot coupling because
$$
 ([x,z],[y,w])-([x,w],[y,z])=([x,y],[z,w]).
$$
Indeed invariance pairs the left side with $x$ through the following Jacobi identity.
$$
 [z,[y,w]]-[w,[y,z]]
 =[y,[z,w]],
 \qquad (x,[y,[z,w]])=([x,y],[z,w]).
$$
Expanding the negative squares of the total compact generators on the exterior power gives $p$ adjoint Casimirs minus twice the sum of these positive pair couplings. On the antisymmetric tensor each two-slot test uses the same bracket map after a slot permutation. Thus the common kernel $B_p$ of the pair contractions is exactly the eigenspace with Casimir equal to $p$ times the adjoint Casimir. Contraction of one free slot maps $B_p$ into $B_{p-1}$ since every remaining pair still contracts to zero.

The signed cycle expansion of the exterior character in [harmonic.py](harmonic.py) and the literal exterior weight expansion in [exterior.py](exterior.py) agree. Dynkin coordinates follow the simple roots of those files. All indicated constituents have multiplicity one.

| Colour | Power | $B_{p-1}$ | $B_p$ in order |
|---|---:|---|---|
| $G_2$ | 3 | $(3,0)$ of dimension 77 | $(4,0)$ of dimension 182 |
| $F_4$ | 5 | $(0,0,2,1)$ of dimension 205751 | $(0,0,3,0)$ of dimension 629356 and $(0,1,0,3)$ of dimension 952952 |

## Mixed equation

Write $\Pi_\nu$ for the orthogonal projector onto the indicated constituent of $B_p$ with highest weight $\nu$. Invariance now gives a sum of these projectors. Let $U=B_{p-1}$, simple of highest weight $\lambda$. Single contraction embeds $B_p$ in $U\otimes\mathfrak g$, with squared length multiplier $p$ by counting the exterior positions. Use the orthogonal projector on its image when acting in that tensor product. The two-slot contraction into the mixed second jet is, up to the common factor from the positions, obtained by the following three operations on $U$.

1. Adjoin the inverse colour tensor in the two adjoints.
2. Project $U$ and the first adjoint to the $\nu$ summand.
3. Apply the bracket to the two adjoints.

These operations follow by inserting a metric dual pair in the two exterior contractions. Each required summand in $U\otimes\mathfrak g$ occurs once, since $\nu-\lambda$ is a root. The resulting equivariant map from $U$ to $U\otimes\mathfrak g$ is determined by its component at the original highest vector of $U$, by [highest projection](COLOUR.md#highest-components). The output there is a Cartan vector. In the following equations it is tested on the simple coroots.

For a root $\alpha$, the coefficient of the inverse tensor at its root pair $(\alpha,-\alpha)$ is the reciprocal of the invariant pairing of those two basis vectors. Bracketing the pair and testing on the Cartan cancels this reciprocal by invariance, leaving $\alpha$. The Cartan–Cartan bracket is zero. Thus the column to test is
$$
 \sum_{\substack{\alpha\in\Phi\\\mathrm{roots}}}
 \alpha\,
 \frac{\text{projected coefficient at }(\alpha,-\alpha)}
      {\text{inverse tensor coefficient at }(\alpha,-\alpha)} .
$$

[The first test](harmonic.py) builds rational adjoint matrices, checking every Chevalley and Serre relation over $\mathbb Q$ after proposing entries from a finite field. At total adjoint weight zero the two-slot lengths are 16 and 64, with 8 and 20 admissible paths. The coupling of $U$ to the first adjoint has eigenvalue zero precisely on the indicated constituents. The code checks the nullity, the nonzero leading minor, the full lower-weight supports and the direct complement given by the image of the coupling. In these examples the two $F_4$ top weights have equal height and are incomparable. Normalizing their distinct leading positions separates the two paths uniquely. Resolving the inverse tensor along these columns and the complement therefore gives the two projections.

[The other test](exterior.py) works directly in exterior monomials. Take the highest wedge $u$ of $U$ and a root vector $X_\alpha$. The ratio in the preceding display equals
$$
 \frac{(u\wedge X_\alpha,\Pi_\nu(u\wedge X_\alpha))}
 {p\,(u,u)(X_\alpha,X_\alpha)}
$$
in the positive Hermitian form. This follows by the adjointness of single contraction and exterior multiplication and the squared length multiplier $p$. If the root is already in $u$ the numerator is zero. Otherwise the word has distinct nonzero root lines, so the ratio is its projector diagonal divided by $p$. Weyl reflection moves its weight to a dominant one. Each root vector is carried to a nonzero multiple of the reflected root vector and this multiple cancels on the diagonal.

The exterior weight enumeration gives one-dimensional top weights. Lower the highest wedge by all simple generators. On the dual side lower its coordinate by all transposed raisings. At each weight take independent columns on both sides, denoted $V,D$. They span the constituent and its dual there, since every lowering sequence ends in one of these steps. The projector in this weight space is
$$
 V(D^{\mathsf T}V)^{-1}D^{\mathsf T}.
$$
Only weights above a required component can occur along a lowering path. The calculation uses 14 weights of total dimension 54 for $G_2$ and 231 weights of total dimension 6034 for $F_4$. This test uses neither the projected Casimir matrix nor the recoupling solve.

Both calculations give zero in both $G_2$ coordinates. In $F_4$ they give
$$
 \begin{pmatrix}
 0&0\\0&0\\
 312/425&-352/475\\
 -2964/2125&176/125
 \end{pmatrix}
 \binom{3740}{3705}=0 .
$$
The kernel has dimension one. Orthogonal projection of the identity weights each projector by its trace dimension, since different projectors are orthogonal. In the given order the coefficients are
$$
 \frac{629356\cdot3740+952952\cdot3705}
 {629356\cdot3740^2+952952\cdot3705^2}
 \binom{3740}{3705}
 =\frac{1}{3719}\binom{3740}{3705}.
$$
Restoring the exterior coefficient of the original operator gives
$$
\begin{array}{c|r|r}
 &\text{raw square}&\text{harmonic square}\\ \hline
 G_2&36\binom{14}{3}=13104&36\cdot182=6552\\
 F_4&14400\binom{52}{5}=37425024000&
 \displaystyle\frac{14400(629356\cdot3740+952952\cdot3705)}{3719}
 =\displaystyle\frac{84736491840000}{3719}.
\end{array}
$$
This also supplies the nonzero leading vectors required for the physical continuation.

## The two G2 currents

Use the six ordered bilinears $\mathbf L_{Ii},\mathbf G^I_j$ of the [archive comparison](https://github.com/lbotao399-stack/quantum-lifts-results/blob/97aafa6b253c479ef6370844151af51134b2684c/algorithms/verify_g2_superfield_sign.py), with $I$ the flavour and $i,j$ the dotted components. In [gram.py](gram.py) the two columns in order are the superfield representatives
$$
 \frac{S}{6}\epsilon^{ij}\mathbf L_{Ii}\mathbf G^I_j,
 \qquad
 \epsilon^{IJK}\epsilon^{ik}\epsilon^{jh}
 \mathbf L_{Ii}\mathbf L_{Jj}\partial_k\mathbf L_{Kh}.
$$
The alternating tensors use the ordered component labels of the archive. There are 18 and 30 canonical words and both classical splits vanish. With the archived superfield matter orientation the two Cartan probes give determinant $36864$. The alternate printed matter test gives $-36864$. This relative sign in the dictionary is unnecessary for the rank. The entries below use just the stated superfield words.

In the seven-dimensional compact model, take the oriented cyclic triples $(i,i+1,i+3)$ modulo seven. Let $\varphi$ be their alternating three-form and $\delta$ the orthonormal metric. On two skew slots the colour projector is
$$
 \tfrac12(\delta_{ik}\delta_{jl}-\delta_{il}\delta_{jk})
 -\tfrac16\varphi_{ijm}\delta^{mn}\varphi_{kln}.
$$
The test checks idempotence, trace 14 and preservation of $\varphi$. In the Wick contraction of traces, use the colour entries of six times this projector, then divide by $6^6$. Every intermediate integer is bounded in absolute value by $7^{12}3^6<2^{63}$. The sum over matching permutations uses the exterior sign and the [letter factors](../su3_primary_20261220/CHANNEL.md#complete-cochains).

The independent $Q_0$ boundary columns found by five-letter trace enumeration have ranks 3 in the pure weight and 17 at the two-current weight. These reach the complete ranks from [the finite census](../frontier_20261220/G2.md) and the [archived incoming computation](archive.json). Thus the search need not assume that trace words generate all $G_2$ tensors. For each Gram matrix subtract the product of the cross block with the inverse boundary block and its transpose. [The exact output](gram.json) contains the pivots and all subtraction coefficients. For $S^3$ this gives $13104-6552=6552$. For the current columns the raw and harmonic matrices are
$$
 \begin{pmatrix}3731/6&546\\546&255528\end{pmatrix},
 \qquad
 H=\begin{pmatrix}
 222761/480&52437/40\\52437/40&1690227/10
 \end{pmatrix},
 \qquad \det H=\frac{383612229}{5}.
$$
Applying the six forward operations and their adjoints directly to these words, then solving with $H$, gives the matrix of $A(0)$ on this pair,
$$
 M=\begin{pmatrix}5&36\\1/12&3\end{pmatrix},
 \qquad HM=M^{\mathsf T}H,\qquad
 \det(x\mathbf1-M)=(x-2)(x-6).
$$
The harmonic Gram of the two transformed columns is exactly $M^{\mathsf T}HM$, so no orthogonal residual was dropped. The two eigenvalues agree with the content calculation on $(3,3,1)$ and $(3,2,1,1)$. The literal action on $S^3$ is zero.
