# Long and short root contributions at higher charge

[Question](../SHORT_TEST.md) · [Sphere integral](UNITARY.md) · [Symplectic test](SP.md) · [Code](signed.py) · [Geometric derivation](GEOMETRY.md)

Use the discriminant and coordinates of [the zero mode](ZERO.md) with $u=ia$. For each root $\alpha$, let $n_\alpha$ be the long squared length divided by its squared length. At instanton number $k$ the root contributes only if $n_\alpha$ divides $k$. For each unordered positive pair $p\le q$ with $pq=k/n_\alpha$ put $h=p+q$, $d=q-p$, $v=\alpha\cdot u$. The polynomial in $p$

$$
W_\alpha(p)=\frac{v}{v+2p}\frac{P(u+p\alpha^\vee)}{P(u)}
=\prod_{\substack{\beta\in\Delta^+\\\beta\ne\pm\alpha}}
\left(1+\frac{p\,\beta\cdot\alpha^\vee}{\beta\cdot u}\right)
$$

uses all positive root lines except the axial one. Consider the proposed contribution to the second physical mass derivative from this **signed** root,

$$
\frac1{1+\delta_{pq}}\left[
\frac{8pq\, W_\alpha(p)/h^2-2d p\, W_\alpha'(p)/h}{v+h}
-\frac{2d^2 W_\alpha(p)}{h(v+h)^2}
\right].
\tag{10}
$$

The prime differentiates the polynomial in $p$. This follows by applying (1) of [the unitary proof](UNITARY.md) to $(pq)^2 W_\alpha(p)/[h^2(v+h)]$, holding $pq$ fixed. Indeed $dp/dh=-p/d$ for distinct divisors. For $p=q$ the derivative part in (1) is absent. For a general root the same calculation of the Gaussian integral applies, since the shift changes $v$ by $2p$ and fixes the orthogonal complement. Replace $y$ by $n_\alpha y$ and use the Fourier phase $e^{2\pi i pq n_\alpha\tau}$. The Laplacian is invariant under $\tau\mapsto n_\alpha\tau$. Thus integrating (10) and summing over both signs gives exactly the proposed lattice contribution of the corresponding orbit. For charge one the comparison with [the continued Euler formula](ONE.md) also follows by their identical generic residues and vanishing limits at infinity.

## Test by principal parts

For a fixed root line, the Weyl discriminant with its axial factor removed at fixed perpendicular coordinates is an even polynomial $P_\perp(t)$ in the axial variable $t$. Thus $W_\alpha(p)=P_\perp(v+2p)/P_\perp(v)$. For each positive pole $v=h$ define

$$
S=\frac{P_\perp(d)}{P_\perp(h)},\qquad
L_t=\frac{P_\perp'(t)}{P_\perp(t)} .
$$

At $v=h$ the polar part of (10) from the opposite signed root is

$$
-\frac{S}{1+\delta_{pq}}\left[
\frac{2d^2}{h(v-h)^2}
+\frac{8pq/h^2+2d L_d-2d^2 L_h/h}{v-h}
\right].
\tag{11}
$$

In particular a square gives just $-S/(v-h)$. The unshifted poles are at most simple and cancel in the Weyl sum. The sum tends to zero at generic common infinity. These properties make (11) sufficient to compare rational functions modulo an additive constant. They include the effects of all spectators, including roots with Cartan integers two and three. This is a proposed generalization to be checked against the independent measure in each family and charge. The lattice argument alone does not establish that input.
