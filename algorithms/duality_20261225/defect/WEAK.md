# Two weak magnetic coefficients and their normalization

[Sphere identity](README.md) · [Higher powers](weak.py) · [Exact coefficients](checks.txt) · [Published comparison](https://doi.org/10.1103/PhysRevD.110.L121702)

Let $y=\pi\Im\tau$ on the magnetic side. Keep $\Re\tau$ fixed and expand at large $y$. For a minuscule magnetic charge $B$, the active positive roots have $|\alpha\cdot B|=1$. Denote their number by $b$. The inactive roots form the semisimple part of the centralizer $K$. Use the full dimension of $K$, including its centre. In the [sphere convention](ROOT.md) the answer to the first two orders is
$$
 \begin{aligned}
 I_T={}&b(\pi^2-8\log2)\\
 &+\frac1y\left[(84\zeta(3)-\pi^4)(A-I)
                   +12\zeta(3)(I-V)\right]+O(y^{-2}),\\
 V={}&h^\vee_G\dim G/4,\qquad A=h^\vee_G\dim K/4,\qquad
 I=\sum_{\substack{K_j\subset K\\\mathrm{simple\ factors}}}
 \frac{n_j}{n_{\mathfrak g}}\frac{h^\vee_{K_j}\dim K_j}{4}.
 \end{aligned}
 \tag{16}
$$
Here $h^\vee$ is the dual Coxeter number, $n_j$ is half the largest squared root length of the factor **in the ambient metric**, and $\zeta$ is the Riemann zeta function. $I_T$ denotes $\partial_m^2\log\langle T\rangle$ at $m=0$, including the vacuum subtraction.

## Active roots

Use the digamma function $\psi$ and Euler's constant $\gamma$. The series in (1) gives
$$
 G(s)=\psi(1+i s)+\psi(1-i s)+2\gamma
      +i s[\psi'(1+i s)-\psi'(1-i s)] .
$$
The values $\psi(1/2)=-\gamma-2\log 2$ and $\psi(z+1)=\psi(z)+1/z$ give $G(0)=0$, $G(i/2)=-4\log2$. For positive $k$ the coefficient of $s^{2k}$ in $2G(s)$ is $4(-1)^{k+1}(2k+1)\zeta(2k+1)$. In $G(s+i/2)+G(s-i/2)$ multiply this coefficient by $2^{2k+1}-1$, by the same recurrence and the half-integer zeta sum. Adding the equator gives, per active root,
$$
 \pi^2-8\log2+(84\zeta(3)-\pi^4)s^2+O(s^4).
$$
An inactive or vacuum root starts with $12\zeta(3)s^2$.

The shifted discriminants replace each active $s^2$ by $s^2+1/4$. Therefore the leading magnetic Gaussian has only the inactive discriminant squared. The constant active response cancels all corrections to its own probability measure. The theta-dependent linear source is odd and first affects the quadratic moment at order $y^{-2}$ for fixed $\Re\tau$. Gaussian scaling with the inactive discriminant gives $\langle|a|^2\rangle=\dim K/(4 n_{\mathfrak g} y)$ at leading order. The positive root squares sum to $n_{\mathfrak g}h^\vee_G |a|^2$ by the adjoint trace. Applying this also to the separate factors yields $A/y$ for all roots, $I/y$ for inactive roots and $V/y$ in the vacuum. This proves (16). The Taylor expansion has Gaussian remainder bounds by restricting first to a fixed neighbourhood of zero. The other saddle corrections from the pole instantons decay exponentially.

## Three colours

For the defining weight the centralizer has dimension four and simple part of type $A_1$. Hence
$$
 (b,V,A,I)=(2,6,3,3/2),\qquad
 I_T=2\pi^2-16\log2+
 \frac{72\zeta(3)-3\pi^4/2}{y}+O(y^{-2}).
 \tag{17}
$$
For an independent calculation let $s$ be the difference of the two unshifted eigenvalues and $r$ their mean. The third is $-2r$. Write $t=\pi\Re\tau$. In the bare Gaussian the variances are $1/(2y),1/(24y)$ and the magnetic mean of $r$ is $t/(6y)$ up to orientation. The active roots are $3r\pm s/2$. With zero mean for the vacuum and the indicated mean for the defect, the polynomial expectations have ratio
$$
 \frac{\left\langle s^2\prod_{\pm}[(3r\pm s/2)^2+1/4]\right\rangle_{\rm magnetic}}
 {\left\langle s^2\prod_{\pm}(3r\pm s/2)^2\right\rangle_{\rm vacuum}}
 =1+Y+Y^2/6,\qquad Y=y+t^2/y.
$$
The vacuum denominator is $3/(16y^3)$. [weak.py](weak.py) multiplies both polynomials by the corresponding responses before averaging. It gives (17) and the next four powers. For instance the coefficient of $y^{-2}$ is
$$
 2\pi^6-6\pi^4+540\zeta(3)-1485\zeta(5)
       +t^2[42\zeta(3)-\pi^4/2].
$$

## The factor in equation (34)

In [Phys. Rev. D 110, L121702 (2024)](https://doi.org/10.1103/PhysRevD.110.L121702), also [arXiv:2410.02377](https://arxiv.org/abs/2410.02377), equations (4) and (17) use the logarithmic response and the ordinary associated Laguerre denominator. Set $a_0=2\pi^2-16\log2$, $a_1=72\zeta(3)-3\pi^4/2$. With $L_2^1(-Y)=3+3Y+Y^2/2$, the displayed right side of (34) gives
$$
 \frac{3}{L_2^1(-Y)}
       [a_0 y^2+(6a_0+a_1)y+O(1)]
 =6a_0+6a_1/y+O(y^{-2}).
$$
Thus **both printed terms are six times the direct result**. Keeping the bracket, the prefactor required by (17) here is $1/[2L_2^1(-Y)]$. A constant normalization of the trace cancels in the logarithmic derivative. The calculation compares the literal displayed expansion with the shifted measure. It does not locate the source of the factor in an intermediate lattice calculation.

## Why the pole instantons matter

On the imaginary magnetic ray, setting the equator response to zero changes the leading answer by $b\pi^2$. In fact the omitted integral is strictly positive at every $y>0$ for a nontrivial minuscule line, since the shifted measure is positive and the added kernel is positive.

Now keep the magnetic equator but omit instantons on **both** sides. The magnetic result has the finite limit in (16). At the dual electric coupling put $y'=\pi^2/(n_{\mathfrak g} y)$. For a Wilson weight $\lambda$ the Cartan Gaussian shifts to centre $\pi\lambda/(2n_{\mathfrak g}y')$. Active electric root coordinates then have scale $1/y'$ while vacuum and inactive coordinates have scale $1/\sqrt{y'}$. On rescaling by the Gaussian width the normalized polynomial density converges to the one with only the inactive discriminant, by a finite expansion. The real digamma formula gives $G(s)=2\log|s|+O(1)$ at large $|s|$ and a bounded function at zero. The logarithmic singularity in the scaled vacuum or inactive variable is integrable against any of the Gaussian polynomial densities. On an active line the region closer to zero than half the absolute displacement has an exponentially small Gaussian bound. Consequently the electric perturbative response is $2 b\log(1/y')+O(1)$, including both poles and the vacuum subtraction. This proves failure of the purely perturbative comparison. The [direct integration](CHECKS.md) resolves a nonzero instanton difference also at finite couplings.
