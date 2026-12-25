# Why the protected index counts actual states here

[Neutral derivative](README.md) · [Index calculation](JETS.md) · [All affine modules](AFFINE.md)

## Physical inputs

Use the interacting local Schur sector of $SU(N)$ QCD with $2N$ full flavours and $N\ge3$. Assume the unitary four-dimensional Schur correspondence, finite weight spaces with a unique vacuum, a unique stress tensor multiplet and the nondegenerate invariant chiral two-point pairing after quotienting by nulls. Use the protected Higgs operators including the baryons and their polynomial relations, and the symmetry-refined Macdonald index. The free gauge end itself does not have the required stress tensor hypothesis.

Write $E,R,j_1,j_2$ for energy, highest $SU(2)_R$ weight and the two spins. On Schur states the holomorphic weight and abelian $R$ charge are
$$
 h=E-R=R+j_1+j_2,\qquad r=j_2-j_1 .
$$
The chiral product preserves $r$ and fermion parity. Its $R$ components are bounded above by the sum of the input $R$ weights. We use [Beem et al., sections 2.3, 3.1, 4.2–4.4 and 5.2](https://arxiv.org/abs/1312.5344). Use the covering flavour group $U(2N)$ acting on quarks in the defining representation and on antiquarks in the dual. The common gauge centre acts trivially on local operators. Baryon number is $Nu$ for an integer $u$ by the gauge centre. The flavour centre imposes the corresponding $SU(2N)$ centre character $(-1)^u$.

For the affine $\mathfrak{sl}_{2N}$ currents use the trace form with long roots of squared length two. The central terms at the simple factor and in the abelian baryon current $J$ are
$$
 k=-N,\qquad J(z)J(0)\big|_{\rm poles}=-\frac{2N^2}{z^2}.
$$
Use the following two operator identities.

* The full stress tensor is the sum of the two Sugawara tensors. Indeed $k+h^\vee=N$, with $h^\vee=2N$ the dual Coxeter number. The central charge is $2-4N^2=-(4N^2-1)+1$, saturating the [reductive unitarity bound](https://arxiv.org/abs/1812.06099), equation (22).
* The traceless adjoint component of the symmetric square of two simple currents vanishes. This is the saturated $SU(2N)$ bound $k_{4d}=2N$ in [table 3 and equation (5.35)](https://arxiv.org/abs/1312.5344). This projection of the simple-current product has no Higgs component. The product of the abelian and a simple current is a different adjoint. A derivative of a moment map is excluded by the symmetric primary projection. We use the operator null, beyond a zero norm in an indefinite bilinear form.

No assumption about generation by the baryons or simplicity of an induced affine module enters below.

## The allowed affine primaries

An affine primary is killed by all strictly positive current modes, including those of $J$. Let its finite irreducible $\mathfrak{sl}_{2N}$ representation have highest weight $\lambda$ with rows $\lambda_1\ge\cdots\ge\lambda_{2N}=0$. On the tensor product of the defining representation with this representation use the split Casimir $\Omega$, half the difference of the total quadratic Casimir and the two separate Casimirs. The current null implies
$$
 \Omega^2+N\Omega-\frac{C_2(\lambda)}{2N}1=0 .
$$
Indeed the zero mode of the symmetric field on an affine primary acts by the symmetrized product of the generators. Using traceless matrix units, the symmetric part of the square on the defining factor has only its trace by the null. That trace is $C_2(\lambda)$. The commutator part is $-2N\Omega/2$ by the matrix-unit bracket. Here $C_2(\lambda)=(\lambda,\lambda+2\rho)$, with $\rho$ the Weyl vector.

Tensoring with the defining representation adds one allowed box. For addition in row $i$ the eigenvalue is $\lambda_i+1-i-|\lambda|/(2N)$, with $|\lambda|$ the number of boxes. All these eigenvalues are distinct. The quadratic permits at most two steps, so any nonempty diagram is a rectangle with row length $p$ and height $l$. The two roots have sum
$$
 p-l-\frac{pl}{N}=-N,\qquad (p+N)(1-l/N)=0.
$$
Thus the finite weight is $p\omega_N$ where $\omega_N$ is the middle fundamental weight. The centre implies $p\equiv u\bmod 2$. By Sugawara the only possible weight is
$$
 h(p,u)=\frac{C_2(p\omega_N)}{2N}-\frac{(Nu)^2}{4N^2}
       =\frac{Np}{2}+\frac{p^2-u^2}{4}.
$$
For $p=0$ positive energy leaves only $u=0$ and the vacuum.

The orthogonal complement of the negative current modes on lower weights is precisely the affine primaries. This follows by moving a mode in the nondegenerate pairing. It applies to dual flavour types and opposite charges. At a weight with no primaries the entire space therefore comes from lower weights. This argument is valid even before proving a direct-sum decomposition.

## Lowering by either baryon

The baryon $b$ and antibaryon $\widetilde b$ have $p=1$, $u=1,-1$ and $h=N/2$. They are affine primary by the preceding bound at their charges. Both are bosonic and have $r=0$. They have a nonzero vacuum pairing by the nonzero Higgs operator and unitarity. Write $b_\sigma$ for either entire flavour multiplet, with $\sigma=1,-1$. Identify both finite representations with $\Lambda^N\mathbb C^{2N}$ by the flavour volume form.

For a primary copy at $(p,u)$ with $p>0$ consider the first nonzero coefficient of $b_\sigma(z)$ acting on the whole copy, allowing all components. For a current mode $A_j$ the Ward identity
$$
 [A_j,b_\sigma(z)]=z^j(A_0 b_\sigma)(z)
$$
makes that coefficient affine primary. By adding a vertical strip of $N$ boxes the only possible rectangles in the finite tensor product have rows $p-1$ or $p+1$, each once. The first comes from completing a full column of height $2N$ and deleting it. The possible exponents of $z$ are
$$
 h(p-1,u+\sigma)-h(p,u)-N/2=-N-\frac{p+\sigma u}{2},
 \qquad
 h(p+1,u+\sigma)-h(p,u)-N/2=\frac{p-\sigma u}{2}.
$$
The first coefficient defines a lowering map $D_\sigma$ to the primary multiplicity at $(p-1,u+\sigma)$, using the lowest baryon on a highest vector. This particular component detects the full intertwiner because the dual map is the Cartan product of two highest vectors.

Here a missing channel has zero lowering map. The two lowering maps have no common kernel. Suppose a copy were killed by both. Use $B_{(j)}=[z^{-j-1}]B(z)$ for field modes. The second exponent implies that all $b_{\sigma,(j)}$ with $j\ge-(p-\sigma u)/2$ kill the copy. Choose two opposite-charge components $B,\widetilde B$ with a nonzero vacuum pole, $B$ positively charged. On any vector $v$ of this copy the mode commutator gives
$$
 [B_{(t)},\widetilde B_{(N-2-t)}]v
 =\sum_{\substack{0\le j\le N-1\\\text{singular products}}}
 \binom tj (B_{(j)}\widetilde B)_{(N-2-j)}v .
$$
The left side vanishes at all integers $-(p-u)/2\le t\le N-2+(p+u)/2$. There are $N-1+p$ such integers. The right side has degree at most $N-1$ and leading coefficient the vacuum pairing times $v/(N-1)!$. Hence $v=0$. Only one nonzero pair of baryons was needed.

Iterating, every nonzero primary admits a sequence of $p$ lowerings to the vacuum. Consequently
$$
 |u|\le p,\qquad r=0,\qquad (-1)^F=1 ,
$$
where $F$ is fermion number. The last two equalities hold because both fields used for lowering preserve them. They hold for **every Schur state** by the orthogonal-complement argument, applied separately in the other charge or parity spaces. Thus the Macdonald index has no cancellations in this interacting family. In particular it can be used for an upper bound on actual states at fixed $R$ and spins. The [proof of the exact multiplicity](AFFINE.md) is independent of the index calculation.
