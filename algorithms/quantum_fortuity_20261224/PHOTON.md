# Why the gaugino has to carry quarks

[The exact Schur weight](SCHUR.md) · [Gauge-invariant polynomials](SQCD.md) · [Matrix checks](schur/photon.py)

## A sign on the Higgs branch

Use the [orthogonal SQCD fields](SQCD.md#charges-and-the-operator) with $n=m+2$. Let $Q$ be the quark matrix and $M=Q^tQ$ its meson. Work where the quarks span a nondegenerate $m$-plane in colour space. The residual $SO(2)$ acts on its orthogonal two-plane. Its Lie algebra is one-dimensional, but a reflection of the two-plane negates its generator. The local abelian gaugino acquires this same sign.

Take the quarks in the positive half of a symplectic flavour basis. Set all their colour entries to zero except the first $m$ diagonal entries, taken to be
$$
 \big(e^{i\theta/2},1,\ldots,1\big),\qquad 0\le\theta\le2\pi .
$$
This solves the complex moment map since the chosen flavour half is isotropic. It solves the real equations since $QQ^\dagger$ is diagonal. The first meson entry winds once, $M_{11}=e^{i\theta}$. To return the quarks at $2\pi$ to their initial frame, negate colour one and colour $m+1$. This transformation has determinant one and acts on the residual gaugino by
$$
 \bar\lambda^1_{\dot+}\big|_{m+1,m+2}
 \longmapsto -\bar\lambda^1_{\dot+}\big|_{m+1,m+2} .
$$
Thus a choice of sign of the photon generator fails to return to itself. The colour volume of the $m$ quarks also changes sign. Their contraction
$$
 B=\big[\epsilon\,\bar\lambda^1_{\dot+}\,Q^m\big]_{\Lambda_0^m F}
$$
is single-valued. Here $F$ is the defining flavour space and the subscript removes symplectic traces. This is the [known residual-vector interpretation](https://arxiv.org/abs/2207.05764) with the transition sign exhibited explicitly.

For $m$ selected quark columns $I$, write $Q_I$ for the corresponding matrix and $\star$ here for colour Hodge duality. The coefficient two-form in the volume contraction is the Hodge dual of their exterior product. The induced bilinear form satisfies
$$
 \left\langle\star\bigwedge Q_I,\star\bigwedge Q_J\right\rangle
 =\det(Q_I^t Q_J)=\det M_{I,J}.
$$
This is the determinant expansion of the induced exterior pairing. It pairs the **coefficients** of two gauginos. The product of the two odd classes in the Hall–Littlewood complex vanishes. On this open set the coefficient line has a trivial tensor square. The displayed loop detects its sign.

In fact the sign line is topologically nontrivial already on the compact flavour orbit of the initial meson. The compact symplectic group acts transitively on this orbit, with stabilizer $O(m)$. Preserving the symmetric unit form on the chosen Lagrangian subspace forces the unitary change of frame there to be real orthogonal. Its action on the dual half is determined. The compact symplectic group is simply connected, so the orbit has fundamental group $\pi_0(O(m))=\mathbb Z_2$. The determinant character is nontrivial on the loop above. A nowhere-vanishing section of the complex line would square to a nonzero complex function in the fixed square trivialization. Every such function has zero winding on every loop because $\mathbb Z_2$ has no nonzero homomorphism to $\mathbb Z$. Its continuous square root would trivialize the sign cover, a contradiction.

## The extra colours and the two chiralities

A Higgs reduction from $n+s$ to $n$ colours orients $s$ further directions by $s$ new quark columns. Setting the new block to $v\,1_s$ multiplies the coefficient form by $v^s$. Its Schur weight is $s/2$. The [affine-current bound](SCHUR.md#the-exact-lower-bound-with-the-old-flavour-group) proves that even if one allows arbitrary operators from the larger interacting theory, an odd state of the same old flavour type cannot pay less weight.

At the free end of the Schur calculation the two chiralities are $b$ and $\partial c$ in the small ghost system of [Beem et al., (3.38)–(3.43)](https://arxiv.org/abs/1312.5344). Pair the highest volume component with the dual lowest component, using distinct isotropic flavours and their partners in matching order. The $m$ quark contractions cost one pole each and the gaugino contraction costs two. The coefficient of the pole of order $n=m+2$ is $n!/2$ times the nonzero contraction for one assignment of colours, including its original volume coefficients. There are $n!/2$ injections of the $m$ distinct flavours into colours. Each leaves exactly one unordered complementary pair. Cross terms vanish, and matching permutations square their signs. This uses no rescaling of the operator.

The matrix calculation checks the determinant identity on maximal isotropic configurations and the number of Wick contractions. The physical all-coupling lower bound uses the refined index. The frame calculation explains why a local photon at a vacuum does not give an operator of weight one at the conformal point.
