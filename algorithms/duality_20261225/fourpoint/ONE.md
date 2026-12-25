# The charge-one coefficient at every coupling

[Zero mode and notation](ZERO.md) · [Classical measure](CLASSICAL.md) · [Sign checks](SIGNS.md)

## The mass derivative

In [JHEP 09 (2023) 203](https://arxiv.org/abs/2308.15252), (2.44)–(2.52), the Euler generating function at argument $1/2$ makes the printed derivative
$+2[\operatorname{sech}(\partial_x)G(x,2;ia)]_{x=0}$.
If the equivariant mass in (2.47) is $i m$ in terms of the real sphere mass $m$ of (2.43), its second derivative instead gives

$$
-2[\operatorname{sech}(\partial_x)G(x,2;ia)]_{x=0},
\quad
G(x,2;ia)=\sum_{\alpha\in\Delta_L}
\frac{1}{(i\alpha\cdot a)(i\alpha\cdot a+2)}
\prod_{\beta\cdot\alpha^\vee=1}\left(1+\frac{x}{i\beta\cdot a}\right).
$$

Here $\Delta_L$ contains long roots of both signs, $\alpha^\vee=2\alpha/|\alpha|^2$, and the differential operator terminates on the polynomial. This continuation is the input in what follows. Its sign is fixed independently in the [classical calculation](CLASSICAL.md).

For each long root, all Cartan pairings with $\alpha^\vee$ outside $\pm\alpha$ are $0,1,-1$ by integrality and the length bound. Taking $s=\alpha\cdot a$ converts the summand to

$$
\frac{P(a-i x\alpha^\vee)}{P(a)(is+2)(is+2x)} .
$$

The factor from $\alpha$ in the discriminant ratio is $(is+2x)/(is)$. The shift changes only $s$, to $s-2ix$. Multiplication by the Gaussian measure cancels one copy of $P(a)$, and perpendicular integration gives the diagonal components in [the zero-mode proof](ZERO.md).

## A polynomial residue

For odd $n=2k+1$ set $p(s)=H_n(\sqrt y\,s)$ and $f(s)=p(s)/s$. The continued integrand for a single signed root in this component, with Gaussian integration still to do, is

$$
2p(s)\frac{\sec(2\partial_s) f(s)}{s-2i}.
$$

The denominator $is+2x$ has been cancelled before applying the Euler operator. Divide $\sec(2\partial_s)f$ by $s-2i$. Its polynomial quotient has degree less than $n$, so pairing with $p$ kills it. Its remainder equals $p'(0)$, since for even $f$

$$
[\sec(2\partial_s)f](2i)
=[\cos(2\partial_s)\sec(2\partial_s) f](0)=f(0).
$$

Indeed $\cos(2\partial_s)$ averages the shifts by $2i$ and $-2i$. Both signed roots give the same integral after reflection. Using

$$
\begin{aligned}
\frac{1}{s-2i}&=i\int_0^\infty e^{-2u-isu}\,du,\\
\int_{\mathbb R}e^{-ys^2-isu}p(s)\,ds
&=\sqrt{\pi/y}(-iu/\sqrt y)^n e^{-u^2/(4y)},\\
p'(0)&=2(-1)^k\sqrt y\, n!/k!,
\end{aligned}
$$

and dividing by $\sqrt{\pi/y}\,2^n n!$, the mass derivative averaged for the root pair, before the Laplacian and with the instanton exponential omitted, is

$$
F_k(y)=\frac{4}{4^k k! y^k}
\int_0^\infty u^{2k+1}e^{-2u-u^2/(4y)}\,du.
$$

All terms are absolutely integrable. The original apparent hyperplane poles in the weighted integral cancel before this projection.

## Conversion to a lattice mode

Use $e^{-2u}=\pi^{-1/2}\int_0^\infty v^{-1/2}e^{-v-u^2/v}\,dv$, integrate over $u$ first and set $v=yw$. This gives

$$
F_k(y)=8y\sqrt{y/\pi}\int_0^\infty
 \left(\frac{w}{4+w}\right)^{k+1}e^{-yw}\frac{dw}{\sqrt w}.
$$

Set $w=t+t^{-1}-2$ with $t\ge1$. Since
$(w/(4+w))^{k+1}/\sqrt w=\sqrt t A_{2k+1}(t)$ on this branch, integrate by parts, then use $A_n(1/t)=-t A_n(t)$ to extend the integral to $t>0$:

$$
F_k(y)=4\sqrt{y/\pi}\int_0^\infty
 e^{-y(t+t^{-1}-2)}(D+\tfrac12)A_{2k+1}(t)\frac{dt}{\sqrt t}.
$$

There is no endpoint at $t=1$ because $A_n(1)=0$. With $q=e^{2\pi i\tau}$,

$$
\Delta_\tau(q\sqrt y\,e^{-yw})
=q\sqrt y\,(D^2-\tfrac14)e^{-yw}.
$$

Both operators give the factor $y^2 w(w+4)-y(w+2)-1/4$. For $dt/\sqrt t$, the adjoint of $D$ is $-D-\tfrac12$, hence the adjoint of $D^2-\tfrac14$ is $D(D+1)$. Exponential decay removes both boundary terms. Consequently

$$
\frac1{4q}\Delta_\tau(q F_k(y))
=2\sqrt{y/\pi}\int_0^\infty
 e^{-y(t+t^{-1}-2)}B_{2k+1}(t)\frac{dt}{\sqrt t}.
$$

This is exactly the contribution of $(1,1)$ and $(-1,-1)$ after Poisson summation. For $n_{\mathfrak g}>1$ the dual lattice gives only multiples of $n_{\mathfrak g}$. Weighting the formula by the same $w_{2k+1}$ as in the zero mode proves the comparison. The method does not assume the lattice expression for the physical correlator.

## Weak-coupling checks

Let $f_j$ denote the coefficient of $y^{-j}$ in the long-root sum of the $F_k$. Expanding the Gaussian in the $u$ integral to any finite order, with the Taylor remainder bounded by the next power integrated against $e^{-2u}$, gives

$$
f_j=\frac{(2j+1)!}{16^j}
\sum_{\substack{0\le k\le j\\{\rm odd\ levels}\ 2k+1}}
\frac{(-1)^{j-k}w_{2k+1}}{k!(j-k)!}.
$$

The coefficient of $y^{-j}$ in the charge-one correlator is
$(j+1)f_{j+1}+j(j+1)f_j/4$.
Equivalently its first coefficient is twice the combined long kernel at $t=1$, from the stationary Gaussian at $t=1$. These are independent implementations in [marginal.py](marginal.py).
