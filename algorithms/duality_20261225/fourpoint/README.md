# Instantons in the integrated stress-tensor four-point function

[All charges for SU(N)](UNITARY.md) · [All charges for SO and USp](ALL.md) · [All simple algebras on Uhlenbeck spaces](GEOMETRY.md) · [Blowup equations](BLOWUP.md) · [Question](../FOUR_POINT_TEST.md) · [Zero mode](ZERO.md) · [Charge one](ONE.md) · [Independent residues](CLASSICAL.md) · [Printed factors](SIGNS.md)

For the sphere observable of [Dorigoni and Vallarino, JHEP 09 (2023) 203](https://arxiv.org/abs/2308.15252), write $\tau=\tau_1+i\tau_2$, $y=\pi\tau_2>0$. We compare coefficients of $e^{2\pi i k\tau}$ at positive instanton number $k$ in $\frac14\Delta_\tau\partial_m^2\log Z_G|_{m=0}$, where $m$ is the physical sphere mass and $\Delta_\tau=\tau_2^2(\partial_{\tau_1}^2+\partial_{\tau_2}^2)$. The conjugate mode occurs separately.

* For $SU(N)$ at arbitrary rank, [the instanton pole argument](POLES.md) derives the contribution of every divisor pair. [The Gaussian integral](UNITARY.md) matches every Fourier coefficient with no duality assumption. [Two separate tests](DIAGRAMS.md) compare 148 diagram profiles and 730 complete integrals.
* At every classical rank the [signed contour calculation](ALL.md) derives all orthogonal and symplectic charges from the sphere measure. The two root lengths occur at different instanton numbers. [An independent simultaneous limit](SIX.md) checks the orthogonal answer through six and the symplectic one through thirteen, with the full dependence on generic Coulomb parameters.
* For **all simple algebras**, the [equivariant Chern class calculation](GEOMETRY.md) derives the same formulas at every charge and shows exactly what can depend on the small-instanton extension. The [first short modes](EXCEPTIONAL.md) enter at two for $F_4$ and three for $G_2$. This result for exceptional groups is conditional on the physical measure belonging to the specified class.
* For every compact simple gauge algebra, the perturbative Gaussian integral equals the zero Fourier mode of the lattice sum constructed below. The long and short root contributions exchange under root–coroot duality.
* At charge one and every $y>0$, the long-root formula with the equivariant mass continued to $i m$ gives exactly the positive lattice mode. We derive this equality before summing the odd oscillator levels. The literal right side of (2.52) gives its negative.
* For the classical algebras an independent calculation from the one-instanton measure gives the continued formula up to constants annihilated by $\Delta_\tau$. The exceptional comparison uses a proposed instanton input. The sign discrepancy is internal to the displayed equations. It does not supply a counterexample to duality.

For $SO(9)$ and $USp(8)$ the first nonzero coefficients after removing $e^{2\pi i\tau}$ are respectively $-135/256$ at power $y^0$ and $-945/1024$ at power $y^{-3}$. Equality at the same weak coupling is not the duality test. The two full lattices are exchanged by $\tau\mapsto-1/(2\tau)$. A perturbative function alone cannot meet this identity for varying $\tau_1$. It is independent of $\tau_1$ whereas the imaginary part of the dual coupling ranges over an interval. The weak-coupling coefficient of the zero mode is nonzero. Charge one detects a required nonperturbative effect on this observable. It gives no matrix element of the supercharge between BPS states.

The [comparison with a minuscule line](../defect/README.md) uses the unintegrated pole residues from this calculation. Its mass response probes an additional term at the magnetic equator.

## Finite circle and dimensional reduction

For the theory with an adjoint hypermultiplet the [unity blowup equation](BLOWUP.md) fixes two mass derivatives at every charge under the indicated pole and regularity hypotheses. The [coroot flux calculation](FLUX.md) yields the root selection rule independently of an extension over singularities. The second response agrees with a [finite-circle geometric calculation and all eleven charged sectors in a published $G_2$ spin table](CIRCLE.md). Dimensional reduction gives the same four-dimensional Coulomb terms. The proposed general blowup input and identification with the sphere measure are explicit assumptions.

After restoring the perturbative factor, [two theta identities](STRINGS.md) give the special mass derivatives of every charged string. For [one string at each selected node](SUBSETS.md) the first mass derivative at $\mu=(E-F)/2$ vanishes whenever the subdiagram has two or more edges. An [independent Jacobi argument](JACOBI.md) identifies precisely which [extra information at the other cusp](TWINE.md) is used for non-simply-laced algebras.

## Framed bundles

The [fixed loci](ORBITS.md) select the charge of each orbit by the root embedding index. The [normal weights](TANGENT.md) give the residues from the smooth bundle alone. [Translations at the singular strata](GEOMETRY.md#why-the-translation-factors-survive-compactification) force an extra mass zero for every mixed orbit. The [Cartesian calculation](EXCEPTIONAL.md#reproduction) checks the tangent characters and the first weak-coupling coefficients independently of the divided root product.

## Signed contours

The [root expression](SHORT.md) specifies all the required polar coefficients. Start with [one variable](SP.md), [two variables](DOUBLE.md) and the [odd charge-five integral](FIVE.md). For simultaneous collisions the [chamber construction](CHAMBERS.md) and [degree bound](CURVATURE.md) reduce the [six-variable comparison](SIX.md) to exact polynomial identities.

The [proof for all charges](ALL.md) takes a different limit. [Invariant characters](REGULAR.md) and a [finite Fourier insertion](CHARACTER.md) justify the order of limits. A [mixed second difference](GRIDS.md) leaves two kinds of rectangles. [Their local integrals](STRIP.md) and [regular products](TELESCOPE.md) give the roots and divisors before the sphere limit.

## Reproduction

Python 3.11 or later. The following three checks use the standard library. The [unitary](DIAGRAMS.md), [signed](SIX.md#replay) and [all-charge](ALL.md#checks) replays also use python-flint. From this directory run

~~~sh
set -eo pipefail
for test in marginal classical printed
do
    python3 -BSu "$test.py" | diff -u "$test.txt" -
done
~~~

[Root weights](marginal.py) and [results](marginal.txt) use the [Cartan matrix and orbit generator](../../root_collision_20261224/roots.py). Two regular vectors give the same weights. Independent monomial and Laplace operations give the same rational numerator. The output column “height” counts the odd Hermite components through the largest one. [Classical residues](classical.py) and [values](classical.txt) compare the original Cartesian rational functions with simple-root evaluations. [Printed polynomials](printed.py) and [values](printed.txt) compare eight complete functions. Finite evaluations check the conventions. The proofs below cover unbounded rank.
