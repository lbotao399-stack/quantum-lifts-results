# Independent one-instanton residues for the classical algebras

[Charge one](ONE.md) · [Rational checks](classical.py) · [Results](classical.txt)

The comparison is an identity of rational functions before integration. Use (2.43) of [Dorigoni–Vallarino](https://arxiv.org/abs/2308.15252), (3.1)–(3.7), (3.13)–(3.16) of [Billò et al.](https://arxiv.org/abs/1507.08027) and the even orthogonal measure in Appendix B.3 of [Dorigoni–Green–Wen](https://arxiv.org/abs/2202.05784). Take $\epsilon_1=\epsilon_2=1$, $\epsilon_{3,4}=-1\pm im$. In root evaluations write $u=ia$, absorbing the extra $\sqrt2$ in $u_i=i\sqrt2\,a_i$ for $B_r$ according to (3.5). Thus long roots in the orthogonal coordinate formulas evaluate to $\pm u_i\pm u_j$. For $C_r$ they evaluate to $\pm2u_i$.

## Polar data of the proposed derivative

The continued expression of [the charge-one calculation](ONE.md) has at most simple poles on the unshifted root hyperplanes. Indeed the polynomial factors in each summand use distinct root lines, different from the line in its prefactor. Reflection invariance removes each such pole. On $\alpha\cdot u=-2$ for a long root the residue in $\alpha\cdot u+2$ is

$$
\prod_{\beta\cdot\alpha^\vee=1}\left(1+\frac{1}{\beta\cdot u}\right).
$$

The prefactor contributes $-2/(-2)=1$. Pair $\beta$ with $\alpha-\beta$, a root by reflection and negation. On that hyperplane the two denominators add to $-2$, so their numerator polynomial in $x$ is symmetric about $1$. For any polynomial $h$ symmetric about $1$, $[\operatorname{sech}(\partial_x)h](0)=h(1)$ by applying $\cosh(\partial_x)$ at $1$. This proves the residue formula. The root expression tends to zero under generic common scaling $u\mapsto\lambda u$ at infinity.

It therefore suffices to check the poles of the instanton measures and their scaling limits. A rational difference regular at all generic divisors is a polynomial. A polynomial with a finite generic scaling limit is constant. Its contribution vanishes because $\Delta_\tau e^{2\pi i\tau}=0$.

## Unitary and symplectic families

For $SU(N)$ the physical mass derivative in (2.43) is

$$
-2\sum_{\substack{i=1,\ldots,N\\{\rm colours}}}
 \prod_{j\ne i}\frac{(u_i-u_j-1)^2}{(u_i-u_j)(u_i-u_j-2)} .
$$

The trace part drops out. Symmetry cancels unshifted poles. On $u_i-u_j=-2$, only the $j$ term contributes. Each spectator $\ell$ gives
$(u_j-u_\ell-1)^2/[(u_j-u_\ell)(u_j-u_\ell-2)]$,
the product for $e_i-e_\ell$ and $e_\ell-e_j$. The pole has the required coefficient. The difference from the continued derivative is $-2N$.

For $USp(2r)$, $K=0$ and $\nu=1$ in (3.13)–(3.16). Before taking the flat-space limit this gives

$$
Z_1=-\frac{m^2}{2}\prod_{j=1}^r\frac{a_j^2-m^2}{a_j^2+1},
\qquad
\left.\partial_m^2 Z_1\right|_{m=0}=-\prod_{j=1}^r\frac{u_j^2}{u_j^2-1}.
$$

In $2u_i+2$ at $u_i=-1$ the residue is $\prod_{j\ne i}u_j^2/(u_j^2-1)$, exactly the factors for $e_i\pm e_j$. The difference is $-1$.

The discriminant here is a determinant in odd powers of $a_j$ through degree $2r-1$. Triangular replacement by the odd Hermite polynomials and orthogonality show that the long-root weights are one each at levels $1,3,\ldots,2r-1$. The binomial sum in [the weak-coupling formula](ONE.md) cancels at orders $1$ through $r-1$ of the averaged mass derivative. At order $r$ just the last term of the full binomial sum is absent. The first nonzero coefficient of the correlator is therefore

$$
[y^{1-r}]\, C_{USp(2r)}^{(1)}(y)=-\frac{r}{4^r}\frac{\Gamma(r+3/2)}{\Gamma(3/2)} .
$$

Independently, in the direct expression put $x_j=4y a_j^2$. The density is the squared Vandermonde times $\prod_j x_j^{1/2}e^{-x_j}$. Inserting the leading $\prod_j x_j$ shifts the Laguerre exponent from $1/2$ to $3/2$. The product of monic squared-norm ratios is $\prod_{j=0}^{r-1}(j+3/2)$, giving the same result after the Laplacian.

## Orthogonal families

For $SO(2r+\delta)$, $\delta=0,1$, put $P(z)=z^\delta\prod_j(z^2-u_j^2)$ in the instanton measure (here $P$ denotes the characteristic polynomial). At charge one the mass derivative is $-2$ times the sum of selected residues of

$$
\frac{16\chi^2(\chi^2-1)}{(4\chi^2-1)^2}
\frac{P(\chi)^2}{P(\chi-1)P(\chi+1)} .
$$

The selected poles are $1\pm u_i$ and the double pole at $-1/2$. In the generic formula the latter two poles are $\epsilon_3/2,\epsilon_4/2$, both selected. A single contour around them allows the mass limit after removing the overall $m^2$. The odd characteristic factor replaces $\chi^2-1$ by $\chi^2$ in the rational prefactor.

A collision between selected poles is regular in their sum by a common contour. The same holds for two unselected poles. A moving selected pole can collide with the unselected double pole at $1/2$ when $u_i=\pm1/2$. The quadratic zero $P(1\mp u_i)^2$ cancels the double denominator there. At the reflected collision the selected double residue differentiates a ratio whose numerator vanishes quadratically and whose denominator has a single vanishing moving factor, so it stays finite. A collision with the opposite moving pole of the same colour has $\chi=0$ and the prefactor vanishes at least quadratically. The possible fixed poles at $\pm1$ for odd dimension have already cancelled. Thus only long-root shifts remain.

By signed symmetry take $u_i-u_j+2=0$, $s=1+u_i=u_j-1$ and $P_0(z)=\prod_{\ell\ne i,j}(z^2-u_\ell^2)$. The pole of the moving residue at $\chi=1+u_i$ comes from $P(\chi+1)$. After removing $P_0$ and the odd characteristic factor, its coefficient in $u_i-u_j+2$ is

$$
\frac{16s^2(s^2-1)}{(4s^2-1)^2}
\frac{(2s-1)^2(2s+1)^2}
     {2(s-1)(-4s)\,2(s+1)(4s)}
=-\frac14 .
$$

The moving residue at $1-u_j$ gives the same value at $-s$. Multiplying their sum by $-2$ and restoring the other factors gives

$$
\left(\frac{s^2}{s^2-1}\right)^\delta
\frac{P_0(s)^2}{P_0(s-1)P_0(s+1)} .
$$

This is the required long-root product. The odd factor is supplied by $e_i$ and $-e_j$. At generic infinity each moving residue tends to $1/2$. The fixed residue tends to $1/8-\delta/2$ by differentiating at $-1/2$. The difference of the physical derivative from the continued root expression is $-2r-1/4+\delta$.
