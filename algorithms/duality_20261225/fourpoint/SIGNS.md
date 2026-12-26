# Which displayed formulas agree?

[Method](ONE.md) · [Rational comparison](printed.py) · [Exact output](printed.txt)

The positive mode is the coefficient of $e^{2\pi i\tau}$ alone in (2.16) of [JHEP 09 (2023) 203](https://arxiv.org/abs/2308.15252) or (2.1) of [arXiv:2202.05784v2](https://arxiv.org/abs/2202.05784v2). We remove any displayed $e^{2\pi i\tau}$ before comparing. Count both signed pairs $(1,1),(-1,-1)$ in (3.15) of the first reference. The second lattice at $n_{\mathfrak g}\tau$ has no charge-one contribution for $n_{\mathfrak g}>1$. For the simply laced case combine the two identical terms of the first reference as in its footnote 7. The rational kernels match those in (3.22)–(3.23), (3.43)–(3.47) and (4.28), (4.33)–(4.34) of the respective references.

| Group | Display | Display divided by positive lattice mode | Leading term of positive lattice mode |
|---|---|---:|---:|
| $E_6$ | JHEP (3.24), also (2.55) to the two orders there | $1$ | $-1971567/4194304$ |
| $G_2$ | JHEP (2.61) | $-1$ | $63/128$ |
| $F_4$ | JHEP (2.56) | $-1$ | $117/512$ |
| $SO(5),USp(4)$ | v2 (4.40) | $2$ | $-15/(32y)$ |
| $SO(7)$ | v2 (4.41) | $2$ | $-21/64$ |
| $SO(8)$ | v2 (4.42) | $2$ | $-315/512$ |
| $USp(6)$ | v2 (4.43) | $2$ | $-315/(512y^2)$ |
| $USp(8)$ | v2 (4.43) | $2$ | $-945/(1024y^3)$ |

These ratios are exact for the entire functions. To reproduce them set
$M_j=\int_0^\infty u^j e^{-2u-u^2/(4y)}du$. Integration by parts gives

$$
M_0=\sqrt{\pi y}\,e^{4y}\operatorname{erfc}(2\sqrt y),\qquad
M_1=2y-4yM_0,\qquad
M_j=2y(j-1)M_{j-2}-4yM_{j-1}\quad(j\ge2).
$$

Reduce [the averaged derivative](ONE.md) to two Laurent polynomials multiplying $1$ and $M_0$. Use $M'_0=(4+1/(2y))M_0-2$ and act by $y^2(\partial_y^2/4-\partial_y)$. The code compares both resulting polynomials separately, and then checks an expansion of the printed functions by the erfc series against the independent moment formula.

**Exceptional sign.** For example, the $G_2$ kernel numerator at $1$ is $(63/2)\cdot2(1-11+24-12)=126$. The two signed pairs give $2\cdot126/2^9=63/128$. In (2.62) the coefficient is $-63/128$. To locate the difference before the Gaussian integral, substitute $x=ia_1/\sqrt2$, $z=i\sqrt{3/2}\,a_2$ in (A.15). The two simple roots evaluate to $2x,z-3x$. Formula (2.60) agrees with the literal (2.52). Clearing the six unshifted positive root factors and the three quadratic long-root denominators leaves degree at most ten on each side. The denominator of (2.60) is a constant multiple of this same product of three quadratics. Eleven distinct values in each variable with nonzero denominators thus prove equality by interpolation. Continuing the mass to $i m$ flips (2.52) and brings both $G_2,F_4$ into agreement with the lattice. The printed $E_6$ coefficients in (2.55) already have the lattice sign. The [independent geometric calculation](GEOMETRY.md) gives the continued sign for every extension in (24). Its physical identification for exceptional groups remains open.

**Classical factors.** The same five displayed classical functions occur in [SciPost Phys. 13, 092 (2022)](https://doi.org/10.21468/SciPostPhys.13.4.092), (88)–(91). Their factor of two equals the multiplicity of instanton plus anti-instanton at $\tau_1=0$. At generic $\tau_1$ these have different phases. We cannot assign that interpretation to a formula with a single displayed phase without further input.

There is a second, independent issue. In the coordinates of v2 (B.14) the symplectic Gaussian is $e^{-4y\sum_{j\ {\rm Cartan\ coordinates}} a_j^2}$. The literal expression (2.25) uses $+\tfrac12\prod_j a_j^2/(a_j^2+2)$. The [continued measure](CLASSICAL.md) gives $-\prod_j a_j^2/(a_j^2+1)$. Keeping the Gaussian fixed, the ratio of their first nonzero coefficients is $-2^{-r-1}$ at rank $r$, by the leading homogeneous term. This cannot account for the factor of two in (4.40), (4.43). The journal counterparts are (37) and (134). These comparisons diagnose convention and formula inconsistencies. The physical inference uses the actual continued measure, not a rescaling of a fitted coefficient.
