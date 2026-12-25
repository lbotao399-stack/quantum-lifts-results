# The integrated four-point function for every instanton number in SU(N)

[Question](../RECTANGLE_TEST.md) · [Partition function proof](POLES.md) · [Zero mode](ZERO.md) · [Independent checks](DIAGRAMS.md)

Use the localized sphere observable and physical mass of [Chester et al., (3.1), (B.1)](https://arxiv.org/abs/1912.13365), and the lattice conventions of [Dorigoni–Vallarino, (3.1), (3.15)](https://arxiv.org/abs/2308.15252). At each finite $N$ the zero mode and **every** positive and negative instanton coefficient agree with the lattice with the [perturbative kernel](ZERO.md). The equality below starts from the instanton residues. It requires no duality assumption. As a statement about the physical theory it uses sphere localization, including its prescribed sum over instanton sectors. It concerns one integrated correlator.

For positive charge $k$, take one unordered pair $p\le q$ of positive divisors with $pq=k$. In this proof $q$ is the second divisor, and we write the instanton phase out in full. Set $h=p+q$, $d=q-p$. Use $u_i=ia_i$ for the Coulomb parameters. Only differences occur. Define the following rational function, keeping $h,k$ independent when differentiating,

$$
T(h,k)=-\frac{k}{h}\sum_{\substack{i=1,\dots,N\\{\rm colours}}}
 \prod_{j\ne i}\left(1+\frac{k}{(u_j-u_i)(u_j-u_i+h)}\right).
$$

The [pole proof](POLES.md) gives the second sphere mass derivative in sector $k$ as a sum over these unordered pairs, with contribution

$$
\frac{4(h^2-2k)+2h(h^2-4k)\,\partial_h|_k}{k^2(1+\delta_{pq})}\ T(h,k).
\tag{1}
$$

Here $\delta_{pq}$ is one for a square and zero otherwise. The operator differentiates $T$ only. The proof identifies the entire rational sum, including its constant at infinity. No assertion about assigning individual Young diagrams to divisors is needed.

## Reduction to one coordinate

Write $P(u)=\prod_{i<j}(u_i-u_j)$, the unitary discriminant. For a root $\alpha=e_i-e_j$ with $v=u_i-u_j$, the factor
$vP(u+p\alpha)/[(v+2p)P(u)]$ is regular in $v$ at both $0$ and $-2p$ with the other differences generic. At $v=-h$ it gives exactly the spectator product in the residue of $T$, since

$$
\frac{(u_i-u_\ell+p)(u_j-u_\ell-p)}
{(u_i-u_\ell)(u_j-u_\ell)}
=1+\frac{k}{(u_i-u_\ell)(u_i-u_\ell+h)}.
$$

Thus

$$
T(h,k)=-\frac{Nk}{h}+\frac{k^2}{h^2}
\sum_{\alpha\in\Delta}
\frac{v}{(v+h)(v+2p)}
\frac{P(u+p\alpha)}{P(u)},\qquad v=\alpha\cdot u.
\tag{2}
$$

Indeed the residues at $v=-h$ coincide, all unshifted poles are at most simple and vanish by permutation symmetry, and the difference has zero generic limit at infinity. This argument also holds at $p=q$ after the indicated cancellation. The constant gives a holomorphic term killed by $\Delta_\tau$.

For the Gaussian integral along $\alpha$ put $s=\alpha\cdot a$, so $v=is$. In the [diagonal Hermite decomposition](ZERO.md), let $n=2j+1$ and write $H(s)=H_n(\sqrt y\,s)$. In (2) the second factor in the Hermite inner product, including the rational prefactor but omitting $k^2/h^2$, becomes

$$
-i\frac{s}{s-ih}\,\frac{H(s-2ip)}{s-2ip}.
$$

On dividing the numerator by $s-ih$, the polynomial quotient is orthogonal to $H$. The remaining numerator is $h H(id)/(id)$, with the derivative at zero when $d=0$. Use
$1/(s-ih)=i\int_0^\infty e^{-h x-isx}\,dx$
and the [Hermite transform](ONE.md), and count both signs of the root. The entire nonconstant part of $T$ in this component is

$$
\frac{2k^2}{h}\!
\sum_{\substack{0\le \ell\le j\\{\rm Hermite\ terms}}}
\frac{d^{2j-2\ell}}{(4y)^\ell\,\ell!\,(2j-2\ell+1)!}
\int_0^\infty x^{2j+1}e^{-h x-x^2/(4y)}\,dx.
\tag{3}
$$

## Generating function of the odd levels

Weight (3) by $z^{2j+1}$ and sum over $j\ge0$ for real $|z|<1$. The power series is absolutely integrable by the Gaussian bound. For $b=(1-z^2)/(4y)$ put
$L(c)=\int_0^\infty e^{-cx-bx^2}\,dx$.
The sums give $\sinh(dzx)/d$ and $\exp(z^2x^2/(4y))$ in the integral. Therefore the generating function is

$$
\frac{k^2}{hd}\,[L(h-dz)-L(h+dz)] .
$$

Apply (1). At fixed $k$, $\partial_h d=h/d$, and the undifferentiated term cancels exactly since $2(d^2+h^2)=4(h^2-2k)$. We obtain

$$
\frac{2}{1+\delta_{pq}}
\big[(d-hz)L'(h-dz)-(d+hz)L'(h+dz)\big].
\tag{4}
$$

The divided difference prior to differentiation is analytic in $d^2$. Thus the expression has the stated square limit with the factor $1/2$ accounting for equal divisors.

## Lattice comparison before the Laplacian

For positive $A,B$ the following integral identity holds,

$$
\begin{aligned}
&\sqrt{y/\pi}\int_0^\infty
\frac{e^{-y(q^2t+p^2/t-2k)}}{At+B}\frac{dt}{\sqrt t}\\
&\hspace{1cm}=\int_0^\infty
e^{-(qB+pA)x-ABx^2/(4y)}\,dx .
\end{aligned}
\tag{5}
$$

Insert $1/(At+B)=\int_0^\infty e^{-\xi(At+B)}d\xi$, use the elementary integral of $t^{-1/2}\exp(-a t-b'/t)$, and set $\sqrt{yq^2+A\xi}=\sqrt y q+Ax/(2\sqrt y)$. The Jacobian cancels the inverse square root.

With $D=t\partial_t$ the operator $D+1/2$ on $1/(At+B)$ is $(A\partial_A-B\partial_B)/2$. This leaves $AB$ fixed. The odd sum of the Laplace transforms in [the kernel](ZERO.md) is

$$
\sum_{\substack{n\ {\rm positive\ odd}\\{\rm oscillator\ levels}}} z^n A_n(t)
=\frac12\left(\frac1{(1-z)t+1+z}-\frac1{(1+z)t+1-z}\right).
$$

Consequently (4) equals the generating function of

$$
\frac8{1+\delta_{pq}}\sqrt{y/\pi}\int_0^\infty
 e^{-y(q^2t+p^2/t-2k)}(D+\tfrac12)A_n(t)\frac{dt}{\sqrt t}.
\tag{6}
$$

The differentiated identity follows under the integral on compact subintervals of $|z|<1$ by decay at both ends. It proves equality for each odd $n$ separately. Only finitely many $n$ have nonzero weight at fixed rank.

## Each ordered divisor and both signs

Set $w=q^2t+p^2/t-2k$. Then $(Dw)^2=w(w+4k)$ and $D^2w=w+2k$. Thus

$$
\Delta_\tau(e^{2\pi i k\tau}\sqrt y\,e^{-yw})
=e^{2\pi i k\tau}\sqrt y\,(D^2-\tfrac14)e^{-yw}.
$$

The [same adjoint calculation](ONE.md) converts (6), after applying $\Delta_\tau/4$ and removing the phase, to

$$
\frac4{1+\delta_{pq}}\sqrt{y/\pi}\int_0^\infty
 e^{-y(q^2t+p^2/t-2k)}B_n(t)\frac{dt}{\sqrt t}.
$$

Inversion of $t$ exchanges the two divisor orders. The multiplicity counts $(p,q),(-p,-q)$ and, if distinct, $(q,p),(-q,-p)$. The same finite root weights as at zero frequency now give exactly the positive Fourier mode. Complex conjugation gives negative charge.

At mass zero the positive sectors vanish and the first mass derivative is zero. Thus taking the logarithm of the sphere partition function introduces no cross terms of positive and negative charge at this order. Absolute convergence of the correlator series follows also from the last integral. The kernel is bounded and replacing it by its supremum bounds the integral including $\sqrt{y/\pi}$ by that supremum divided by $q$. The factor $e^{-2ky}$ makes the sum absolutely convergent on compact subsets of the upper half-plane. Combined with [the zero mode](ZERO.md), this proves the lattice expression with its $SL(2,\mathbb Z)$ invariance in the localized prescription. No nonperturbative correction to a BPS differential is inferred.
