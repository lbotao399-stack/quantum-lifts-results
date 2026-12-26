# Instanton poles from the smooth stratum, including exceptional groups

[Question](../GEOMETRY_TEST.md) · [Codimension-one fixed loci](ORBITS.md) · [Tangents](TANGENT.md) · [Independent classical integrals](ALL.md) · [Checks](EXCEPTIONAL.md)

The first short-root modes in the sphere test are charge **two** for $F_4$ and **three** for $G_2$. [Dorigoni and Vallarino, after (3.15)](https://arxiv.org/abs/2308.15252) ask for an independent calculation. Here is a geometric one for all charges. Specify the adjoint Euler numerator on smooth framed instantons, then allow **arbitrary rational multiplicities on every bubbling stratum** in its Chern–Schwartz–MacPherson extension. They all give the same integrated four-point function. We compute it without assuming duality.

For $SU(N)$ this includes the usual smooth instanton resolution. For $SO$ and $USp$ compare the answer with the [separate contour derivation](ALL.md). For exceptional groups the result is a theorem about the geometric measures below. To infer the physical answer one still needs to identify the localized mass insertion, or establish sufficient properties of it at small instantons. No derivation of the exceptional path integral is assumed.

## The measure

Let $G$ be complex simple and simply connected. Work with the full affine Uhlenbeck space $X$ of charge $k>0$ on the plane, retaining the translations. We use its reduced variety. By [Braverman–Finkelberg–Gaitsgory, Theorem 7.2 and §7.9](https://arxiv.org/abs/math/0301176) the strata consist of

* a $G$-bundle on the projective plane framed on the line at infinity, of charge $b$,
* distinct points in the affine plane with multiplicities given by a partition $\lambda$ of $k-b$.

Write $T$ for the product of the framing torus and two rotations. Denote their parameters by $u$ and $E,F$ respectively. Initially the two rotations are independent. The unique fixed point $o$ is the trivial bundle with all charge at the origin. Use rational equivariant Chow groups. For a class on $X$ its localized integral means the coefficient of $[o]$ after inverting nonzero characters. Only the fixed locus must be proper.

Choose a constructible function $\varphi$ constant on these strata and one on the open stratum. Write $c^T_i(\varphi)$ for the part of its equivariant Chern–Schwartz–MacPherson class **of complex dimension** $i$. With adjoint mass $M$ put

$$
 Z_k^\varphi(M)=\int_X^{\rm loc}
 \sum_{\substack{0\le i\le\dim X\\\text{homological dimensions}}}
 M^i c^T_i(\varphi),\qquad Z_0=1 .
\tag{24}
$$

For the standard properties see [Ohmoto, Theorem 1.1, Remark 1.2 and Proposition 5.1](https://arxiv.org/abs/math/0407348). In particular the class of the local Euler obstruction of a closed irreducible subvariety is the proper push of the total Chern class of its Nash tangent bundle capped with the Nash fundamental cycle. Thus (24) is finite. On a smooth variety of dimension $d$ the insertion for the constant function is $\prod_{i=1}^d(M+w_i)$ for tangent Chern roots $w_i$. An isolated smooth fixed point contributes $\prod_i\frac{M+w_i}{w_i}$. A proper equivariant map preserves the homological grading in pushforward. Hence any smooth proper-over-$X$ model whose fibre Euler characteristics are $\varphi$ gives exactly (24). In type $A$ the Gieseker map has products of punctual Quot schemes as fibres, since the double dual is locally free and a finite quotient splits over distinct support points. This gives the ordinary adjoint measure with the [sphere mass convention](POLES.md).

## Statement

Set $E=1+e$, $F=1-e$, $M=-1+\mu$, with $\mu=i m$ for real sphere mass $m$. For every signed root $\alpha$ let $n_\alpha$ be the ratio of the long squared length to its squared length, $v=\alpha\cdot u$, and use the [discriminant ratio](SHORT.md) $W_\alpha$. At ordered positive divisors $p,q$ put $s=pE$, $t=qF$. Then

$$
\left.\frac{2 Z_k^\varphi}{e^2-\mu^2}\right|_{\mu=e}
=
-\frac{2}{EF}\,C_k^\varphi+
\sum_{\alpha\in\Delta}
\sum_{\substack{p,q>0,\ n_\alpha pq=k\\\text{ordered divisors}}}
 \frac{s-t}{e(s+t)}
 \frac{W_\alpha(s)}{v+s+t}.
\tag{25}
$$

The first term is determined entirely by the values on **pure** bubbles. If $\lambda$ has $\ell$ parts, with $m_j$ of size $j$, then

$$
 C_k^\varphi=
 \sum_{\substack{\lambda\vdash k\\\text{point partitions}}}
 \varphi_{0,\lambda}\,
 \frac{(-1)^{\ell-1}(\ell-1)!}{\prod_{j\ge1}m_j!}.
\tag{26}
$$

In particular $\varphi=1$ gives $C_k^\varphi=1/k$. The Gieseker choice gives $N\sigma_{-1}(k)$, with $\sigma_{-1}$ the sum of reciprocals of positive divisors. Formula (25) is regular at the round point $e=0$ for generic $u$. Its value there is $\partial_m^2 Z_k^\varphi|_{m=0}$. Equations (25) and (26) determine this rational function before any coupling Laplacian.

## Why the translation factors survive compactification

By [Finkelberg–Kubrak, §3.1, proof of Proposition 3.1](https://arxiv.org/abs/1212.3051) the diagonal strata of the full space are the symplectic leaves of its Poisson structure. We need two consequences.

1. A local Euler obstruction of a leaf closure is constant along each leaf. Indeed local Hamiltonian flows give analytic isomorphisms of germs preserving the closures and act locally transitively along a leaf. In an affine embedding, lift the finitely many coordinate derivatives of a Hamiltonian field to obtain a local ambient flow preserving the variety. The obstruction is intrinsic and invariant under these isomorphisms. The matrix of obstructions against strata is triangular with diagonal one. Thus $\varphi$ is a linear combination of such obstructions.
2. At any point of a leaf, every limiting tangent space to a larger leaf contains the tangent to the given leaf. For every local regular Hamiltonian its vector field is tangent along the larger leaf and continuous at the point. Its limiting value lies in each limiting tangent plane. These values span the tangent to the given leaf.

Consequently, over $o$ each relevant Nash bundle contains the two directions translating the single punctual cluster, of weights $E,F$. More generally, over a bundle of positive charge together with a nonempty cluster at zero the leaf is locally a product. At a point fixed by a subtorus $H$ the Nash bundle there contains **two** pairs of translations as $H$-modules. For the instanton translation one may use the centre of mass in a faithful representation, given by the two normalized traces of the instanton matrices. Translations change these coordinates by the translating vector. The other pair moves the point of the cluster. Over a fixed point of the base these directions give constant subbundles on the entire Nash fibre. Over a torus orbit they give the associated equivariant subbundles.

In particular, localize each Nash cycle first and then multiply by its mass polynomial. Denominators in the localized fundamental cycle are independent of $M$. This proves the global divisibility

$$
 (M+E)(M+F)\mid Z_k^\varphi(M).
\tag{27}
$$

For the same reason, at a mixed orbit the localized class on the orbit has a factor $(M+F)^2$ after restriction to $H$. This latter statement will be used **only for the residue**.

## Residues without smoothness of the compactification

For a nonzero linear character $L$, localize the coefficient ring at the prime $(L)$ and set $H=(\ker L)^0$. Only $X^H$ is needed there. For clarity, the concentration argument of [Edidin–Graham, §3](https://arxiv.org/abs/alg-geom/9508001) works at this prime. Off $X^H$, stratify by stabilizer and trivialize the quotient torus torsors on successive dense opens. On each piece a character vanishing on the stabilizer but nontrivial on $H$ kills the equivariant Chow groups, including the higher groups. A multiple clears finite stabilizers. These characters are invertible at $(L)$. Localization and induction give the assertion. The same argument applies to the Nash spaces. After inverting all nonzero characters this also shows that possible denominator factors are linear.

By the [fixed-locus calculation](ORBITS.md), for any prime involving framing parameters, $X^H$ off $o$ is either empty or one orbit with coordinate of actual weight
$L=v+pE+qF$. The closure has finite equivariant normalization the line of weight $L$. Its cycle has localized integral $1/L$. Indeed the normalization has degree one on the orbit and its origin pushes to $[o]$. On the punctured orbit the coefficient ring is the localization modulo $L$, the fraction field of the character polynomial ring on $H$. This also holds with a finite component group in the stabilizer. Lift a coefficient of the orbit cycle to the local ring, subtract its multiple of the closure, and the remaining cycle comes from $o$ over the local ring. There is at most a simple pole. Its numerator modulo $L$ is the coefficient on the punctured orbit.

If $k>n_\alpha pq$, this orbit includes a nonempty bubble. To compute the numerator, apply concentration to each Nash fundamental cycle over $X-\{o\}$, restrict the mass polynomial to its $H$-fixed part and push to the orbit. The two translation pairs above apply there. The numerator and its first derivative vanish at $M=-F$. Thus **every** such residue drops out of (25), irrespective of the obstruction coefficients. For $k=n_\alpha pq$ the orbit is smooth in the open instanton space. The self-intersection formula divides the tangent mass polynomial by the Euler class of the normal directions to the orbit. The [tangent computation](TANGENT.md) gives precisely the residue in (25). For $k<n_\alpha pq$ there is no orbit.

For a rotation-only prime the subtorus contains the whole framing torus. The only possible nonzero fixed points are configurations of points on a coordinate axis when $E$ or $F$ vanishes. In particular there is no pole at equal nonzero rotations. Together with (27) this proves regularity of the quotient near $e=\mu=0$ at generic $u$. Since $(M+E)(M+F)=\mu^2-e^2$, the stated second derivative follows. There are no Coulomb walls on the imaginary physical contour near the round point.

## Determining the entire regular part

For generic framing $u$ take $u\mapsto R u$ with $R$ tending to infinity at fixed rotations. The limit of (24) is (24) on the framing-fixed locus $\operatorname{Sym}^k(\mathbb A^2)$ with the **restriction** of $\varphi$. Here is a proof that also rules out polynomial terms growing at infinity.

By equivariant resolution and induction on the dimension of the remaining support, an invariant constructible function is a finite linear combination of proper pushes from smooth varieties. One first resolves each invariant closure on a dense open where the function is constant, then subtracts the push. On a smooth source localize first for the framing torus. Each moving normal Chern root $w$ gives $(M+w)/w$ with limit one. The fixed tangent roots give the mass polynomial for the smooth framing-fixed locus. These operations commute with rotation localization since the fully fixed part is proper over $o$. On each such compact component the positive ordinary Chern degrees are nilpotent and the moving character factors have a nonzero leading coefficient in $R$. Finally the Euler characteristic of a proper torus fibre over a framing-fixed point equals that of its fixed part, by stratifying the complement into positive-dimensional torus orbits with Euler characteristic zero. This proves the restriction assertion.

Put $A=(M+E)(M+F)/(EF)$. The contribution of the indicator of partition $\lambda$ on the symmetric product is

$$
 \frac{A(A-1)\cdots(A-\ell+1)}{\prod_{j\ge1}m_j!}.
\tag{28}
$$

Indeed the map from $\ell$ ordered points allowing coincidences, with the prescribed multiplicities, is finite. Remove the diagonals by inclusion and exclusion before pushing. Every equality partition with $d$ blocks gives $A^d$ by the smooth calculation. The resulting polynomial counts injections when $A$ is a positive integer and hence is the falling factorial. The generic degree for distinct points is the indicated product of factorials. At the mass zero only the coefficient linear in $A$ contributes, giving (26).

As a check, when the pure-bubble values are products of numbers $f_j$ per point of size $j$, the generating series of (28), weighted by these values and including the unit, is
$$
 \left(1+\sum_{\substack{j\ge1\\\text{point multiplicities}}} f_j x^j\right)^A .
$$
For the constant function take $f_j=1$. For the Gieseker push take the number of $N$-tuples of partitions of total size $j$ by [Nakajima–Yoshioka, Theorem 3.8](https://arxiv.org/abs/math/0311058). The two logarithms give respectively $1/k$ and $N\sigma_{-1}(k)$ at order $x^k$ after removing $A$.

The root expression in (25) has no other poles. The apparent unshifted ones are simple and cancel by Weyl symmetry. It tends to zero at generic common infinity. Subtract it from the calculated response. At fixed generic rotations the difference is a polynomial in $u$ bounded on generic rays and therefore constant. The limit just computed fixes it. This proves (25).

## Consequence on the sphere

The [round-limit pairing](ALL.md#the-mass-derivative) of the two orders gives [(10)](SHORT.md). At zero mass every positive-charge coefficient and its first physical mass derivative vanish by (27). Products of nonzero charges in the logarithm, including instanton–anti-instanton products, do not enter. The first term in (25) multiplies a holomorphic phase or its conjugate, annihilated by the coupling Laplacian. The [Gaussian transform](UNITARY.md#reduction-to-one-coordinate) thus gives the lattice Fourier coefficients for **every simple algebra**, with $y$ replaced by $n_\alpha y$ and charge $n_\alpha pq$. The [zero mode](ZERO.md) completes the integrated observable. All assertions about arbitrary $\varphi$ are coefficientwise. The resulting lattice converges for $\operatorname{Im}\tau>0$ even if the chosen unintegrated sequence of bubble weights has no convergent generating function.

This calculation does not constrain arbitrary equivariant insertions on singular strata. In particular the hypotheses do not allow cancelling a translation zero with an inverse mass factor. A physical identification for exceptional groups remains a separate question.
