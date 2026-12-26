# The first short-root contributions in the exceptional groups

[Geometric derivation](GEOMETRY.md) · [Normal weights](TANGENT.md) · [Calculation](geometry.py) · [Results](geometry.txt)

In the coefficient of $e^{2\pi i k\tau}$ of the integrated four-point function, take the term at $y^0$ in the expansion at $y=\pi\operatorname{Im}\tau\to\infty$. Using the measure [(24)](GEOMETRY.md) the result is

| Algebra | Charge $k$ | Long roots | Short roots | Total |
|---|---:|---:|---:|---:|
| $F_4$ | 2 | $-23827024/43046721$ | $117/512$ | $-7162969931/22039921152$ |
| $G_2$ | 3 | $-5481/8192$ | $63/128$ | $-1449/8192$ |

The short term is the first nonzero mode of the second lattice in [Dorigoni–Vallarino (3.15)](https://arxiv.org/abs/2308.15252). It has the same leading coefficient as the first long mode because the two root systems are self-dual up to scale and rotation. Here the two contributions have been evaluated separately before adding them. The comparison is conditional on the geometric input for the exceptional theories.

## Extraction directly at the poles

Use a generic real test ray $u=\lambda U$. For each ordered divisor pair and signed root evaluate the Euler numerator derivative over the normal Euler denominator at
$\lambda=-(pE+qF)/(\alpha\cdot U)$. Write this quotient as $R(e)$, with $E=1+e$, $F=1-e$. Its contribution to the coefficient of $\lambda^2$ in (25) is
$$
 -\frac{(\alpha\cdot U)^2 R(e)}{e(pE+qF)^3}.
$$
This is just the geometric series of a single simple pole. The sum of the negative powers of $e$ must vanish. For the finite coefficient call the resulting quadratic form $Q(U)$. Weyl invariance and simplicity give $Q(a)=Q(U)|a|^2/|U|^2$. The [sphere Gaussian](ZERO.md) has $\langle|a|^2\rangle=\dim G/(4yn_{\mathfrak g})$ by scaling the discriminant. Substitute $u=ia$. The constant in the Gaussian expansion disappears under the Laplacian. Its next coefficient, at $1/y$, is multiplied by $k$ because
$$
 \frac{\Delta_\tau}{4}\left(\frac{e^{2\pi i k\tau}}{y}\right)
 = e^{2\pi i k\tau}\left(k+\frac{1}{2y}\right).
$$
Thus the desired term is $-k\,\dim G\,Q(U)/(4n_{\mathfrak g}|U|^2)$. The expansion follows by rescaling the Gaussian and using the pole-free neighbourhood of the origin. The remaining integral off that neighbourhood is exponentially suppressed.

Independently, given the kernel $B$ for this orbit, the leading term of the lattice integral for each ordered pair, including simultaneous reversal of its signs, is $2 B(p/q)/q$. Indeed after Poisson summation the exponent is $-n_\alpha y(p^2/t+q^2 t)$ with saddle $t=p/q$ and second derivative of $p^2/t+q^2t$ there equal to $2q^3/p$. The prefactor is $2\sqrt{n_\alpha y/\pi}\,dt/\sqrt t$. The two calculations agree separately at each root length.

## Reproduction

From this directory with Python 3.11 or later and assertions enabled,

~~~sh
set -eo pipefail
python3 -BSu geometry.py | diff -u geometry.txt -
~~~

* The instanton calculation constructs Cartesian roots, taking the $E_7,E_6$ sections of $E_8$ explicitly. For every signed root and each ordered pair of area at most six, multiplication by the two cotangent differences recovers the full adjoint fibre difference of [(30)](TANGENT.md). It checks the dimension and the multiplicities of the orbit and translation weights, and pairs the tangent weights under $w\mapsto E+F-w$.
* All 8,596 orbit products are compared with the discriminant at $e=1/113$. The leading coefficients use the unsimplified Euler factors at $e=0$, cancelling their exact orders before division. The lattice calculation separately uses simple-root reflections and the [oscillator method](marginal.py). The printed kernels of $G_2,F_4,E_6$ are checked as full polynomials.
* For the constant and Gieseker choices, the calculation verifies [(26)](GEOMETRY.md) by enumerating the point partitions through charge 25 for three, four and seven colours. These checks address normalization. The agreement of the integrated observable is independent of those constants.
