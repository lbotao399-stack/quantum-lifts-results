# The zero mode from one root coordinate

[Scope](README.md) · [Charge one](ONE.md) · [Root calculation](marginal.py)

Use (2.1)–(2.20) and Appendix A of [JHEP 09 (2023) 203](https://arxiv.org/abs/2308.15252). The squared long-root length is $2n_{\mathfrak g}$, where $n_{\mathfrak g}$ is the ratio of the squared lengths, equal to one in the simply laced case. The Cartan integral has weight $P(a)^2 e^{-2yn_{\mathfrak g}|a|^2}$, with Weyl discriminant $P(a)=\prod_{\beta\in\Delta^+}\beta\cdot a$. For a long root $\alpha$, the coordinate $s=\alpha\cdot a$ has Gaussian $e^{-ys^2}$. For a short root replace $y$ by $n_{\mathfrak g}y$ throughout the one-dimensional calculation.

## Finite decomposition

The Laplacian preserves the Weyl sign representation and lowers the degree by two. Every alternating polynomial vanishes on every reflecting hyperplane and is divisible by $P$. Thus $P$ is harmonic. In Gaussian coordinates $b=\sqrt{2yn_{\mathfrak g}}\,a$, the Hermite expansion of $P(b)$ contains only total Hermite degree $|\Delta^+|$. Indeed $e^{-\partial_b^2/4}$ takes each monomial to the corresponding monic Hermite polynomial and fixes $P$. In the direction of $\alpha$, write the expansion in physicists' $H_n(\sqrt y\,s)$, using the long-root case for definiteness. Reflection forces $n$ odd. The perpendicular coefficients have distinct total Hermite degrees $|\Delta^+|-n$ and hence are orthogonal.

Consequently, integrating the perpendicular coordinates in a product of two copies of $P$ gives a diagonal sum even when the second copy has its argument shifted along $\alpha$. At zero shift the marginal is a convex combination of

$$
\frac{\sqrt{y}\,e^{-ys^2}H_n(\sqrt y\,s)^2}{\sqrt{\pi}\,2^n n!}\,ds.
$$

Denote the weights **summed** over positive roots of one length by $w_n$. They can be obtained without integration. If $R_\alpha(z)$ scales just the component parallel to $\alpha$ by $z$, then at any regular $a$

$$
\sum_{\substack{n\ {\rm odd}\\{\rm oscillator\ levels}}} w_n z^n
=\sum_{\substack{\alpha\in\Delta^+\\{\rm chosen\ length}}}
 \frac{P(R_\alpha(z)a)}{P(a)} .
$$

In fact the sum of the numerators is alternating, since root lines of this length are permuted. Its degree is that of $P$, so it is a scalar multiple of $P$. Pair with $P$ in the Gaussian inner product. In the top Hermite degree the substitution multiplies the degree-$n$ line component by $z^n$, by its leading monomial. Lower degrees are orthogonal to $P$. This proves the formula including normalization. The weights add to the number of positive roots of that length. The short weights are the dual algebra's long weights since the coroot lines coincide and the two discriminants differ only by an overall factor under the orthogonal identification.

## Kernel

The diagonal oscillator expectation of $\cos(2\omega s)$ is $I_n(x)=e^{-x}L_n(2x)$ with $x=\omega^2/y$ and ordinary Laguerre polynomial $L_n$. Expanding the Gaussian integral of the two Hermite generating functions gives the factor $e^{-x}\exp(2uv+2i\sqrt{x}(u+v))$ in variables $u,v$. Taking the equal powers gives this claim. The Laplace transform and the contribution to the lattice kernel are, with $D=t\partial_t$,

$$
A_n(t)=\int_0^\infty e^{-tx}I_n(x)\,dx=\frac{(t-1)^n}{(t+1)^{n+1}},
\qquad
B_n(t)=\frac12 D(D+1)(D+\tfrac12)A_n(t).
$$

Twice integrating by parts, or acting on $e^{-x}x^j$ for each monomial, gives

$$
B_n(t)=-\frac{t}{2}\int_0^\infty e^{-tx}x^{3/2}
 \partial_x[x^{3/2}\partial_x I_n(x)]\,dx .
$$

For odd $n$, $A_n(1/t)=-tA_n(t)$ and $B_n(1/t)=tB_n(t)$. Also

$$
\int_0^\infty B_n(t)\,dt=\tfrac12[tD(D+\tfrac12)A_n(t)]_0^\infty=\tfrac14,\qquad
\int_0^\infty B_n(t)\frac{dt}{\sqrt t}
=\tfrac12[\sqrt t\,D(D+1)A_n(t)]_0^\infty=0 .
$$

The positive-root sum $\sum_{n\ {\rm odd\ levels}}w_n B_n$ for long roots weights the lattice with exponent $-\pi t|m+n'\tau|^2/\tau_2$, $(m,n')\in\mathbb Z^2$. Use the short-root sum at $n_{\mathfrak g}\tau$. In (3.1) the simply laced case writes two identical lattices, each with half of our combined kernel. In the other cases our two kernels are $B_{\mathfrak g}$ and $B_{{}^L\mathfrak g}$. Inverting the argument of a lattice exchanges its two integer labels up to sign. Thus the two-lattice expression for $\mathfrak g$ at $\tau$ equals that for its dual at $-1/(n_{\mathfrak g}\tau)$.

## Exact Gaussian comparison

Poisson summation in $m$ gives zero Fourier frequency on the two axes. The origin integrates to zero by the second moment above and the two axes coincide by inversion. For one oscillator component the result is

$$
4\sqrt{y/\pi}\sum_{\substack{r>0\\{\rm lattice\ axis}}}
\int_0^\infty e^{-r^2yt}B_n(t)\frac{dt}{\sqrt t}.
$$

Invert $t$ and use the integral for $B_n$. With $c=r\sqrt y$ the $t$ integral is

$$
\int_0^\infty t^{1/2}e^{-tx-c^2/t}\,dt
=\frac{\sqrt\pi}{2x^{3/2}}(1+2c\sqrt x)e^{-2c\sqrt x}.
$$

An integration by parts in $x$ gives

$$
-2y^{3/2}\sum_{\substack{r>0\\{\rm lattice\ axis}}}r^2
\int_0^\infty x^{3/2}I_n'(x)e^{-2r\sqrt{xy}}\,dx .
$$

Independently, (2.17)–(2.20) followed by the Laplacian give
$-\int_0^\infty \omega\, y^2\partial_y^2 I_n(\omega^2/y)\,d\omega/\sinh^2\omega$.
Use $\sinh^{-2}\omega=4\sum_{r>0\ {\rm exponential\ terms}} r e^{-2r\omega}$,
$y^2\partial_y^2I_n=(x^2I_n')'$ and integrate once by parts. The result is the same integral. All operations are absolutely convergent for fixed $y>0$. In particular after the $t$ integral the absolute sum of $(1+2c\sqrt x)e^{-2c\sqrt x}$ is bounded near zero by a constant times $x^{-1/2}$, multiplying a derivative bounded by a constant times $\sqrt{x}$. At infinity the Laguerre functions have exponential decay. The original lattice also converges absolutely since $B_n$ vanishes linearly or faster at zero and decays at least quadratically at infinity.
