# Independent checks of the defect formula

[Result](README.md) · [Exact output and interval enclosures](checks.txt)

Use Python 3.11 or later with assertions enabled, python-flint and SymPy. The recorded run used Python 3.13.2, python-flint 0.9.0 and SymPy 1.14.0. From this directory:

~~~sh
set -eo pipefail
for name in young weak limit cases
do
    python3 -Bu "$name.py"
done | diff -u checks.txt -
~~~

## Finite calculations

* [young.py](young.py) enumerates the [selected Young tuples](FIXED.md#mass-dependence-and-checks) over the integers. The first five rows include every nonempty highest diagram of the indicated width bound with last entry zero. The last three are additional one-row diagrams.
* [weak.py](weak.py) uses ordinary Gaussian moments and the digamma recurrences in [the weak expansion](WEAK.md). The variables in the output are $t=\pi\Re\tau$ and inverse powers of $y=\pi\Im\tau$.
* [limit.py](limit.py) uses [Cartan data](../fourpoint/marginal.py) to find the minuscule nodes and all active long roots. It computes the orders of reflection groups by orbit and stabilizer, using the subsystem orthogonal to the chosen root as its stabilizer. For a subsystem of $d$ positive roots with discriminant $P$, Weyl group $W$ and half-sum of positive roots $\rho$, the Gaussian constant in [equation (18)](LIMIT.md) is
$$
 (4 n_{\mathfrak g})^{-d} P(\partial)P
  =(4 n_{\mathfrak g})^{-d}|W|P(\rho).
$$
The first equality follows by Gaussian integration by parts and harmonicity. For the second apply $P(\partial)$ at the origin to the Weyl denominator formula. This checks the classical table by a different calculation. The exceptional rows record the output of the general formula.
* [cases.py](cases.py) runs 26 comparisons at magnetic couplings $i$ and $1/3+5i/6$. Every bare relative difference encloses zero with absolute bound $10^{-55}$. Every response difference after the stated corrections encloses zero with absolute bound $10^{-29}$. For all six cubic tests the midpoint difference excludes zero. For all 26 tests the electric minus magnetic pole-instanton contribution excludes zero. The shorter printed intervals display the observables, and the script checks the differences **before** display rounding. Finite enclosures test the proof, they do not establish exact equality on their own.

## Direct integration

[sphere.py](sphere.py) uses ordinary Cartesian weights. For $A$ use all differences, discarding the common centre by traceless shifts. For $B,C,D$ take the two pair roots for every pair of coordinates and the positive single-coordinate roots of sizes one, two and absent, respectively. In type $B$ the coordinates are $\sqrt2$ times the common orthonormal coordinates of the proof. The Gaussian in these variables has coefficient $Y=2y$ except $Y=4y$ in type $C$.

On the electric side translate the mean by $\pi\lambda/Y$. On the magnetic side the two polynomial arguments have mean $(-\Re\tau/\Im\tau\pm i)v/2$, where $v$ is the residual charge. Include the exponential from completing each square. For each root $\alpha$ pick the sign giving nonnegative pairing. Write $Y_\alpha=Y/|\alpha|^2$ in the Cartesian variables of the code. Its real integration variable $x$ is centred and has density $\sqrt{Y_\alpha/\pi}\,e^{-Y_\alpha x^2}$. The first root argument is $z=x+\mu+in/2$, where $\mu$ is the real displacement and $n$ is the magnetic pairing, zero for Wilson integration.

Multiply the linear factors of the Weyl discriminant, retaining $z$ as a separate variable. Expand the perpendicular monomials in monic Hermite polynomials and use their Gaussian norms. The resulting polynomial for the product of the two poles is
$$
 \sum_{\substack{j,k\ {\rm odd}\\\mathrm{axial\ powers}}} C_{jk}\,z^j\bar z^k .
$$
Every root must give the same integrated bare norm. This treatment retains the mixed powers, including all shifts of the perpendicular Vandermonde.

[gaussian.py](gaussian.py) evaluates **the original root expression (10)** of [the bulk charge calculation](../fourpoint/SHORT.md), independently of the operator (1), rectangular lattice and contour proof. For sign $\sigma=\pm1$ first replace $z^j$ by $z(z-2i\sigma p)^{j-1}$ and differentiate this polynomial for the term with $W_\alpha'(p)$. Retain both denominators and the phase at the charge determined by the root length. Conjugation supplies the opposite pole. The Coulomb-independent pieces cancel against the vacuum. For the magnetic equator use the number of active steps in the specified path. Types $B,C$ use the composed prescription. Every step of a vector cube is counted among $8^3$ ordered choices. For the spinor cube use independent coordinate signs and permutations of coordinates and factors on all $16^3$ choices.

The cubic correction in (9) is computed from the same perpendicular Gram matrix but **added only after** comparing the two midpoint integrals. For each pairing three, in units of the displaced bare Gaussian, it is
$$
 -8\sqrt{\pi Y_\alpha}\,
 e^{-9Y_\alpha(1+u^2)/4}
 \Re\left[
 e^{Y_\alpha(1+i u)/2}
 \sum_{\substack{k\ {\rm odd}\\\mathrm{axial\ powers}}}
 (-1)^{(k-1)/2}C_{1k}\right],
 \qquad u=\Re\tau/\Im\tau .
$$
In three colours the script checks this value also by integrating a separate perpendicular quartic. With $r$ of variance $1/(24y)$ and mean $-u/4$, that quartic is $9(r+i/4)^2[9(r-i/4)^2+1/4]$. Its two signs have conjugate coefficients. At $u=0$ the result must separately match (10) of [the three-colour test](CUBIC.md).

## Error bounds

For a centred Gaussian as above and $\eta=\operatorname{sgn}(\Re c)$ nonzero, the first inverse moment of $c+i\sigma x$ is
$$
 A=\eta\sqrt{\pi Y_\alpha}\exp(Y_\alpha c^2)
   \operatorname{erfc}(\eta\sqrt{Y_\alpha}\,c).
$$
This follows by the Laplace integral on the appropriate half-plane. The second is $2Y_\alpha(1-c A)$ by differentiation. Cancel powers of $x$ recursively against the denominator. Use complex balls with 336 bits of precision.

For the perturbative terms use [the Barnes series](ROOT.md) and
$$
 H_n(s)=\sum_{\substack{l\in\mathbb Z\\\mathrm{equator\ poles}}}
 \frac1{(l+n/2+i s)^2}.
$$
At pairing two cancel the two singular Barnes terms against the central equator term before integration. At pairing zero the same central term multiplies a polynomial divisible by $s^2$. The script checks the two zero coefficients. After the first 64 terms in each direction evaluate 32 powers of the inverse-square expansion using the Hurwitz zeta function. The constant harmonic term of the pole series cancels with $2/h$ before taking the tail. With $w=(c+i\sigma x)/h$ and $|\Re w|<1/2$ the exact remainder after powers through $m-1$ is
$$
 (-w)^m\left(\frac m{1+w}+\frac1{(1+w)^2}\right).
$$
Thus $(2m+4)|w|^m$ bounds the error even on the unbounded Gaussian interval. Expand the absolute moment with $|x|+|c|$ and bound each odd absolute moment by the mean of its adjacent even ones.

For the instanton tail put $d=\deg_z P$, $q_0=e^{-2Y_\alpha}$ and
$$
 L=\sum_{\substack{j,k\\\mathrm{axial\ powers}}}
 |C_{jk}|\,\mathbb E[(|x|+|\mu|+n/2+2)^{j+k}].
$$
For an unordered pair of area $l=pq$ take $p\le\sqrt l$, $p+q\le 2l$. Both denominators are bounded away from zero by $1/2$ in absolute value for $0\le n\le3$. Bound each shifted power by $(2\sqrt l)^d$ times the corresponding power in $L$ and its derivative with respect to $p$ by an additional $2d$. There are at most $l$ pairs, two signs, and two poles. The absolute sum at area $l$ is bounded by
$$
 4(64+16d)\,2^d L\,l^{d+3}q_0^l.
$$
Use the first omitted area 65 and geometric ratio $0.14(66/65)^{d+3}$, checking $q_0<0.14$ and that the ratio is below one. The code adds all tail bounds to the radii before dividing by the bare integrals.
