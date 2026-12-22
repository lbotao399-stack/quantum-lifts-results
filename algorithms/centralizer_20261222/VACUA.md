# What agrees at a scalar collision

[Chain map](CHAIN.md) · [Polynomial restriction](RANK.md) · [Earlier regular open set](../so_sp_product_map_20261221/LOCALIZATION.md)

Use the same ordered charge and marked-product hypotheses. A formal neighbourhood here means invariant jets expanded in fluctuation degree along a fixed semisimple scalar orbit, followed by the loop filtration. We take cohomology of this completed complex. We do not infer that taking cohomology commutes with arbitrary completions.

## Removal of charged fluctuations

Let $J_0,J_1,J_2$ be commuting semisimple scalar values and $\mathfrak l$ their simultaneous centralizer. A generic linear combination separates every root outside $\mathfrak l$, since each excluded combination belongs to one of finitely many proper hyperplanes. Complete that combination to a determinant-one flavour frame with the separating value in position one. The other values are central in $\mathfrak l$. Use the [fluctuation map](CHAIN.md#solving-the-map-equation) with $J=J_1$ at $t=1$. The unused-flavour intertwining includes both other shifts. Evaluation at $t=1$ is finite for each input and output degree at fixed loop order.

At order zero split the algebra into $\mathfrak l$ and the nonzero eigenspaces of $\operatorname{ad}J_1$. Use a formal conjugation to set the charged part of the first scalar fluctuation to zero. Its linear change on these eigenspaces is $X\mapsto[X,J_1]$, invertible there. At each next homogeneous degree apply the same inverse to the remaining charged part. This constructs the formal slice. The ambiguity is precisely the centralizer, since any residual charged conjugation would have a first nonzero order acted on by this invertible map. Thus invariant germs are centralizer-invariant germs on the slice, with the same assertion for the other jet entries by simultaneous conjugation. Equivalently, extend a slice function along the orbit by the gauge choice just constructed. Use the connected complex classical groups here, with the stabilizers listed below.

On positive jets the classical differential kills the scalar entries. Its restriction to the slice is obtained by setting the omitted entries to zero. Filter by fluctuation degree. Its preserving part is the linear differential from the three shifts. For a colour test of weight $\lambda\ne0$ under $J_1$, it pairs coefficients with and without flavour one, with nonzero multiplier $\lambda$ up to the sign of exterior insertion. The constant ghost and the charged first scalar are the omitted pair. In detail the coefficient differential on the exterior indices is contraction by the three eigenvalues with the graded extraction signs. Use the inverse of its flavour-one part from the coefficient without that flavour to the one with it, zero in the other direction. The remaining two contractions anticommute with this inverse. For zero dotted order one first quotients by the two omitted basis entries, a subcomplex preserved by the inverse. Thus the anticommutator is one on each remaining charged coefficient. Equivalently, in a simultaneous weight space change the three odd variables so the linear form of the eigenvalues is a multiple of the first variable and use the same pairs.

Extend the inverse by the odd derivation rule and divide on each positive eigenspace by the number of charged letters. Its anticommutator with the linear differential is then the identity off the pure centralizer complex. The contraction is centralizer equivariant. Restriction is the identity on the surviving neutral letters. Its mapping cone is therefore acyclic in the preserving differential. To lift a cone primitive, subtract its differential and repeat in the next fluctuation degree. This converges in the stated completion.

At order $n$ the charge changes length by $1-n$ and the correction lowers it by at most $n-1$. Thus the maps are continuous coefficientwise. The cone of the full map is acyclic by the same subtraction in successive powers of $\hbar$, starting with the classical cone just proved acyclic. The product homotopy is continuous by the corresponding length bound. Consequently the completed relative cohomology **as a regular algebra** equals that of the unshifted centralizer completed at zero. This includes all jets, colour relations and state torsion. The proof computes the local theory at the orbit and does not identify different orbits globally.

## The signed groups

For $SO(2r+1)$ and $Sp(r)=USp(2r)$ match their simultaneous eigenvalue triples in the defining representations. There are $r$ opposite pairs and one additional zero in the orthogonal case. Write $s$ for the number of zero pairs and $m_i$ for the multiplicities of the distinct nonzero triples up to sign. For either bilinear form, the equation for two eigenvectors pairs them to zero unless their triples sum to zero. On each nonzero pair of eigenspaces one may choose any matrix $X$ on one side, with the other forced to be $-X^{\mathsf T}$ in dual bases. The zero space has its original form. The two centralizers are therefore
$$
\begin{aligned}
\mathfrak{so}(2s+1)&\ \oplus
 \bigoplus_{\substack{i\\\mathrm{nonzero\ pairs\ of\ triples}}}\mathfrak{gl}(m_i),\\
\mathfrak{sp}(s)&\ \oplus
 \bigoplus_{\substack{i\\\mathrm{nonzero\ pairs\ of\ triples}}}\mathfrak{gl}(m_i).
\end{aligned}
$$
The zero factor is absent at $s=0$. The group on each nonzero pair is $GL(m_i)$ with total determinant one on the pair. Orthogonal determinant one therefore leaves $SO(2s+1)$ on the zero block. The symplectic stabilizer is connected as well.

For the defining trace, the form on each common block is $2\operatorname{Tr}(XY)$ and its even power trace is $2\operatorname{Tr}(X^{2m})$. This identity polarizes, including simultaneous translations and the prescribed scalar shifts. Thus for $s=0$ the completed theories agree even at **arbitrary multiplicities** of the nonzero triples. With equal inherited forms the identification preserves all marked inputs over the regular ring. With different trace units include the dotted factor below.

## The first two zero blocks

For $s=1$ the symmetric square of the defining symplectic plane preserves the induced symmetric form. For $s=2$ take the exterior square of the defining symplectic four-space orthogonal to its invariant line for the wedge pairing. The resulting forms are nondegenerate. Both actions are nonzero with simple source and dimensions of the Lie algebras agree, respectively $3$ and $10$. This gives the two Lie isomorphisms. On a symplectic Cartan with entries $\pm x$ or $\pm x,\pm y$ the orthogonal defining eigenvalues under these isomorphisms are
$$
0,\ \pm 2x,\qquad
0,\ \pm(x+y),\ \pm(x-y)
$$
respectively. Hence the quadratic defining-trace ratios are $4,2$. For the second case the pulled-back quartic is
$$
2((x+y)^4+(x-y)^4)=4(x^4+6x^2y^2+y^4)
$$
against $2(x^4+y^4)$. The Lie isomorphism does not implement equality of the named defining traces.

More precisely, under a pullback $\varphi^*$ let the actual pulled-back form be $a$ times the target form. The ratio $a$ includes the native trace units as well as the displayed trace ratios. Each order-$n$ charge has $n+1$ cubic vertices and $2n+1$ contractions. The product has $n$ cubic vertices and $2n$ physical contractions. The form enters once per vertex and inversely once per contraction. Thus both coefficients acquire $a^{-n}$. Substitution $z^+\mapsto a z^+$ on the target jets after pullback supplies $a^n$ relative to the input, since each order adds $n$ plus derivatives. This is an explicit comparison of the two existing operators. Neither native form is changed. One may instead scale both dots by a common square root of $a$ after scalar extension.

Use this intertwiner separately on each simple factor of the centralizer. The differential is a sum of the differentials on the ideals, since each path has connected colour and all mixed brackets vanish. The centre is free. This gives an isomorphism of regular complexes and their cohomology modules, including torsion. For a single common form ratio on all interacting factors apply the same substitution on every jet, including the centre. The product then intertwines on cochains.

For unequal ratios on different factors use the [three-input homotopy with independent coefficient complexes](FACTORS.md). It compares the full multiplication with the tensor product of the factor multiplications on all cochains. This promotes the factorwise isomorphism to a ring isomorphism on regular cohomology, including state torsion.

In particular for $s\le2$ the two completed theories have isomorphic regular cohomology rings under the marked identities. The first zero block requiring a further comparison of different simple Lie algebras has $s=3$. On the common ordered scalar base the locus $s\ge3$ imposes at least $3\cdot3=9$ independent equations. The finite signed permutation quotient preserves this codimension. This locates the remaining local **abstract** comparison. It does not give a global marked dictionary, a metric identification, or a physical continuation to inverse couplings.

## The unitary theory

For $SU(N)$ the joint eigenvalue triples have sum zero. The centralizer is
$$
\left\{(X_i)\in\bigoplus_{\substack{i\\\mathrm{distinct\ triples}}}
\mathfrak{gl}(m_i):
\sum_{\substack{i\\\mathrm{distinct\ triples}}}\operatorname{Tr}(X_i)=0\right\}.
$$
At group level the product of the block determinants is one. This kernel is connected, being an extension of a torus by the product of the special linear groups. At the Lie algebra level each block contributes its traceless algebra and the independent scalar blocks form a free centre of dimension the number of distinct triples minus one. The defining trace and the trace of each power are sums of the block traces. Hence the same comparison gives the full completed local theory at every semisimple orbit, and [constant restriction](RANK.md#removing-a-plane-or-a-line) descends along all refinements of the blocks. The adjoint jet construction is insensitive to quotienting the gauge group by its centre. It does not decide the duality of theories with line operators or nontrivial bundles.
