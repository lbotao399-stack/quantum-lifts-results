# The physical observable and the two limits

For the [degree-six determinant](README.md) the scalar weight in flavour-first order is $(2,2,2;0,0)_6$. The three scalar charges are $2,2,2$. This is a product of three polarisations of the stress-tensor multiplet primary. The product is taken in the four-dimensional chiral ring, using the chirality compatible with $Q^4_-$. The observable is its squared radial norm divided by the cube of the squared radial norm of $T_{11}$. In particular the answer is independent of a common rescaling of the dimension-two operators.

## Formal obstruction

A positive incoming differential of order $r$ needs both dotted counts $-r$. A positive outgoing differential has total Taylor degree $6-r$ and length $7-r$. The latter exceeds the total degree, since every letter has positive degree. Thus the [one-dimensional scalar class](RADIAL.md) survives every formal order. No restriction on the choice of homogeneous corrections enters this argument.

The classical determinant is a product of stable quadratic traces. It is nonzero already on the Cartan. This example does not give a quantum fortuitous class under the [actual-product definition](../quantum_ring_strict_audit_20261204/QUANTUM_FORTUITY_PROPOSAL.md).

## From the leading harmonic space to a physical product

Use the [weak-cusp physical hypotheses](../schur_products_20261212/README.md) for each group. In particular assume the unitary superconformal Ward algebra with leading interacting charge $g_{\rm YM}Q_0/(4\pi)$ and its radial adjoint, unlifted commuting vacua, the chiral translation Ward identity, clustering and weak limits of canonically normalised protected states and their separated correlators. Allow the limiting subspace to include other field contents with the same physical charges. The argument concerns the primary product at separated points in the chiral ring. A finite change of an arbitrary local composite is not part of its definition.

1. In a supersymmetric commuting vacuum the chiral product has expectation equal to the determinant of the three-by-three matrix of the one-point functions of $T_{ij}$. Translation of a separated factor is exact, so one may separate the factors to infinity and use clustering. Exact operators have zero expectation. The leading value on a commuting scalar background is the ordinary $\det T$, with the common scalar conversion removed as in the [protected-product argument](../schur_products_20261212/README.md). This is nonzero on a generic triple. In this regime the product cannot be removed by an instanton differential. More generally this exclusion applies wherever the three one-point functions retain a nondegenerate Gram matrix on some vacuum. See [Cachazo et al., `2](https://arxiv.org/abs/hep-th/0211170) and [Berenstein, `3](https://arxiv.org/abs/hep-th/0507203).

2. Take a limiting orthonormal frame of the physical harmonic space at these charges along any weak sequence. The leading charge and adjoint kill each limit. Its component in the scalar singlet is a multiple of the [unique harmonic scalar](RADIAL.md), since the leading differential is homogeneous in Taylor charges and lengths. Pair each frame vector at infinity with the three separated half-BPS primaries in the determinant. The exact translation identity leaves the chiral product coefficient. At leading order there are no holomorphic scalar contractions among these primaries. The coefficients are therefore the free Wick pairings against the ordinary $\det T$.

3. Write $P$ for orthogonal projection onto this limiting frame and $H$ for the free harmonic scalar $[\det T]$. The limiting physical product vector is $P\det T=P H$, since classical boundaries pair to zero. The first step forces its scalar restriction to be $\det T$ on every generic commuting triple. Other field contents have zero scalar tree expectation. By uniqueness the scalar harmonic component of $P H$ is exactly $H$. Consequently

$$
\|H\|_0^2=\langle H,P H\rangle_0=\|P H\|_0^2,\qquad
\|(1-P)H\|_0^2=0 .
$$

This proves the weak-limit identification without assuming that there are no equal-charge fermionic operators. It also excludes an order-zero loss of norm from mixing with any such operators. No all-coupling constancy of the norm has been used.

## Consequence for S-duality

Use $\tau$ for the complex coupling with duality map $\tau\mapsto-1/(2\tau)$ for the two non-simply-laced algebras. For this paragraph write the physical ratio as a function of $\tau$ by appending the coupling to each expectation value. An isometry preserving the stress-tensor multiplet and chiral multiplication must identify this ratio at dual couplings. There is a unique dimension-two scalar polarisation multiplet for a simple gauge algebra. Its common phase and scale cancel. Mixing a degree-six operator with another state of the same charges cannot alter the norm of the specified product under a multiplicative isometry.

On the imaginary axis the orthogonal theory at $\tau=i t$ would therefore obey

$$
\begin{aligned}
\lim_{t\to\infty}
\frac{\|[\det T]\|_{SO(7),i t}^2}{\|T_{11}\|_{SO(7),i t}^6}
&=\frac{99}{56},\\
\lim_{t\downarrow0}
\frac{\|[\det T]\|_{SO(7),i t}^2}{\|T_{11}\|_{SO(7),i t}^6}
&=\lim_{t\to\infty}
\frac{\|[\det T]\|_{Sp(3),i t}^2}{\|T_{11}\|_{Sp(3),i t}^6}
=\frac{4950}{2891}.
\end{aligned}
$$

The second equality of limits is a **prediction conditional on S-duality**. The [strict all-rank difference](README.md) gives the same obstruction to a constant ratio for every $n\ge3$. A change in an inner product is distinct from loss of a cohomology class. These endpoint values do not separate perturbative and instanton contributions to the metric.
