# The signed lattice and the double pole

[Fourier calculation](FOURIER.md#poisson-transformation)

With $D_r$ the signed rectangular point measure of (4), $A_0=\operatorname{sgn}(x)/y-\operatorname{sgn}(y)/x$, $Y(x)=\coth(\pi x)$ and $X(x)=x/\sinh^2(\pi x)$, the required distribution identity is
$$
\begin{aligned}
 \frac12\int_0^\infty\frac{4(r^2-1)}{(r^2+1)^2}
 \left[D_r+\operatorname{pv}\cot(\pi x/r)\operatorname{pv}\cot(\pi r y)\right]dr
 = A_0+\pi^2[X(x)Y(y)-Y(x)X(y)] .
\end{aligned}
\tag{7}
$$
All poles on the real axes are taken in the symmetric principal value. It suffices to pair with real Schwartz functions odd in each variable and extend by linearity, since every distribution in (7) has those parities.

For $\Im z>0$ set
$$
 k(z)=4(z^2-1)/(z^2+1)^2,\qquad C(z)=\cot(\pi x/z)\cot(\pi z y).
$$
Pairing first in $x,y$ makes $C$ holomorphic. The central poles are removed by the odd tests. As $z$ tends to $r>0$ from the upper half-plane, the first cotangent has boundary value
$$
 \operatorname{pv}\cot(\pi x/r)+i r
 \sum_{\substack{p\in\mathbb Z\\\mathrm{lattice\ sites}}}
 \operatorname{sgn}(p)\,\delta(x-pr).
$$
The second has the same formula with spacing $1/r$ and opposite imaginary sign. This follows either from the simple pole at each nonzero site or the absolutely damped Fourier series in the upper half-plane. The variables are separate. Thus the real part of the product is precisely the bracket on the left of (7).

## Endpoints of the contour

The following expansions after pairing are uniform on the closed upper half-plane, with boundary values on the rays:
$$
 k(z) C(z)=
 \begin{cases}
 -4i\operatorname{sgn}(x)/(\pi z y)+O(1),&z\to0,\\
 -4i\operatorname{sgn}(y)/(\pi z x)+O(|z|^{-2}),&|z|\to\infty .
 \end{cases}
$$
For example, at small $z$ the first cotangent is
$$
 i\operatorname{sgn}(x)
 \left(1+2\sum_{\substack{l\ge1\\\mathrm{Fourier\ modes}}}
 e^{-2\pi i l|x|/z}\right).
$$
Two integrations by parts on each half-axis bound the $l$th integral by a Schwartz seminorm times $|z|^2/l^2$, since the test vanishes at zero. For the other factor subtract $1/(\pi z y)$ and use the Taylor bound $O(|z y|)$ on $|z y|\le 1/2$. Outside $|z y|\le1/4$ use a smooth cutoff and the damped series with frequencies $l z$, bounding the sum by a seminorm times $1+|z|^{-2}$. The seminorm of the cutoff tail decays faster than any power. The bounds also apply with derivatives and weights in the other variable. This justifies the expansions, convergence of the real part and the boundary integrals. The large-$z$ estimate follows by exchanging variables and replacing $z$ by $-1/z$.

Use the upper half annulus with small radius tending to zero and large radius tending to infinity. The two real rays together give twice the real part on the positive ray, because $C(-\bar z)=\overline{C(z)}$. The small clockwise arc contributes $-4\operatorname{sgn}(x)/y$, and the large counterclockwise arc contributes $4\operatorname{sgn}(y)/x$. Their sum is $-4 A_0$.

## Interior pole

The only interior pole comes from
$$
 k(z)=\frac{2}{(z-i)^2}+\frac{2}{(z+i)^2}.
$$
At $i$ the two cotangents are $iY(x),-iY(y)$ and their derivatives are $\pi X(x),\pi X(y)$. Hence
$$
 2\pi i\,\operatorname{Res}_{z=i}k(z)C(z)
   =4\pi^2[X(x)Y(y)-Y(x)X(y)] .
$$
Move the arcs to the other side and divide by four. This gives (7), including the sign of the endpoint term.
