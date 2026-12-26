# The two-contour sectors for every orthogonal and symplectic rank

[Root prediction](SHORT.md) · [Contour reduction](PINCH.md) · [Exact checks](double.txt)

For the same classical instanton measures as in [the charge-one calculation](CLASSICAL.md) and [the symplectic calculation](SP.md), the physical mass derivative minus the rational root sum (10) is constant at these charges.

| Algebra | Charge | Difference | Divisor pairs on long roots | Divisor pairs on short roots |
|---|---:|---:|---|---|
| $B_r$ | 2 | $-3r+1/8$ | $(1,2)$ | $(1,1)$ |
| $D_r$ | 2 | $-3r-3/8$ | $(1,2)$ | none |
| $C_r$ | 4 | $-3r-5/8$ | $(1,4),(2,2)$ | $(1,2)$ |

The constants vanish under the Laplacian after the holomorphic phase is restored. Thus all three positive Fourier coefficients agree with the two-lattice prediction at every coupling. Here $B_r$ uses $u_i=i\sqrt{2}a_i$ and $C_r,D_r$ use $u_i=ia_i$ as in the one-contour calculation.

## One residual variable

The [two-contour reduction](PINCH.md) gives the following mass derivative. Put $P(x)=\prod_i(x^2-u_i^2)$. Near $h=3$ take $p+q=h$, $pq=2$ with $p=1,q=2$ at the evaluation point. Set $d=q-p$. The three choices of parameter $z$, contour sign $\lambda$ and coefficient $\gamma$ are

| | $z$ | $\lambda$ | $\gamma$ |
|---|---|---:|---:|
| $B_r$ | $d$ | $-1$ | $-1$ |
| $D_r$ | $h$ | $-1$ | $0$ |
| $C_r$ | $d$ | $+1$ | $1/2$ |

Let $J(h)$ be the sum of the residues at $w=h\pm2u_i,\lambda p,\lambda q$ of

$$
\frac{w^2(w^2-z^2)}{(w^2-p^2)(w^2-q^2)}
\frac{P((w+d)/2)P((w-d)/2)}
{P((w+h)/2)P((w-h)/2)} .
\tag{12}
$$

The mass derivative is

$$
\left.\left(-\frac54-\frac38\partial_h\right)J(h)\right|_{h=3}
+\gamma\frac{P(0)}{P(2)} .
\tag{13}
$$

## Pair hyperplanes

Hold the sum $s=u_i+u_j$ fixed and approach $v=u_j-u_i=h$. Put $P_0(x)=\prod_{\ell\ne i,j}(x^2-u_\ell^2)$. Two moving residues have poles, at $w=h+2u_i$ and $h-2u_j$. In their sum the residue in $v-h$ is

$$
\frac{4(pq)^2}{h^2}
\frac{(s^2-p^2)(s^2-q^2)}{s^2(s^2-h^2)}
\frac{s^2(s^2-z^2)}{(s^2-p^2)(s^2-q^2)}
\frac{P_0((s+d)/2)P_0((s-d)/2)}
     {P_0((s+h)/2)P_0((s-h)/2)} .
$$

For example the two removed colours in $P(u_i+p)P(u_i+q)$ give $(pq)^2(s^2-p^2)(s^2-q^2)$ at the pole. The denominator uses $P'(u_i)=-2u_i h s P_0(u_i)$ and the linear term of $P(u_i+h)$ is $-2u_j h s P_0(u_j)(v-h)$. The factor two from the change of integration variable and the second moving residue give the prefactor displayed above.

After cancellation the expression is $16 S/h^2$ for $S=P_\perp(d)/P_\perp(h)$ in [the root test](SHORT.md). The extra factor $(s^2-d^2)/(s^2-h^2)$ is exactly the axial dependence of the two single-colour lines for $B,C$. Applying (13) to $16 S/[h^2(v-h)]$ gives (11) with $(p,q)=(1,2)$, including the derivative of $S$ and the double pole. Sign symmetry treats every pair. These roots are short for $C_r$ and long for $B_r,D_r$.

## Single-colour hyperplanes

In the sum of residues collisions on the same side are regular. At opposite moving poles of the same colour the numerator $w^2$ removes the singularity at $w=0$, also before differentiating $h$. For the two fixed poles use the residues at $+p,+q$,

$$
R_p(h)=\frac{p(p^2-z^2)}{2(p^2-q^2)}
 \frac{P((2p-q)/2)}{P((2p+q)/2)},\qquad
R_q(h)=R_p(h)\big|_{p\leftrightarrow q}.
$$

The selected fixed residues are $\lambda R_p,\lambda R_q$. When a fixed and moving pole collide across the contour, reflection and a contour enclosing the whole collision show that the full singular part is twice that of the selected fixed residue. For $\lambda=-1$ such collisions would be at $2u_i=h-p$ or $h-q$ and their negatives. The simplified $R_p,R_q$ have no such poles. For $B_r$ the extra term $-P(0)/P(2)$ alone gives the required simple pole at $u_i=2$ with residue $-\prod_{\ell\ne i}u_\ell^2/(u_\ell^2-4)$. The short coroot is twice a coordinate direction in these evaluations. For $D_r$ there is no single-colour pole.

For $\lambda=+1$ the collisions occur at $2u_i=h+p,h+q$ and their negatives. At $h=3$ the scalar in $R_p$ is zero and its derivative is $4/3$. Twice its contribution in (13) plus the extra term is $-P(0)/(2P(2))$ for the purpose of the principal part at $2u_i=4$. The residue in $2u_i-4$ is $-P_0(0)/P_0(2)$, now with $P_0$ omitting just colour $i$. This proves (11) for $(2,2)$.

The scalar in $R_q$ is one and its derivative is $-5/3$. Put $L=P'/P$. Through the singular orders at $2u_i=5$ the answer is

$$
-2\frac{P(3/2)}{P(5/2)}
 \left[\frac58+\frac{15}{16}L(3/2)-\frac9{16}L(5/2)\right].
$$

Writing $\delta=2u_i-5$ and $L_0=P_0'/P_0$, its principal part is

$$
-\frac{P_0(3/2)}{P_0(5/2)}
\left[\frac{18}{5\delta^2}
+\frac{32/25+3L_0(3/2)-9L_0(5/2)/5}{\delta}\right],
$$

which is (11) for $(1,4)$. This exhausts the possible divisors of (12).

## Constants

At generic common infinity each moving residue tends to $2pq/h$. The sum of the two positive fixed residues tends to $(p^2+pq+q^2-z^2)/(2h)$, hence $3/h$ for $B,C$ and $-1/h$ for $D$. Inserting their contour signs and $\gamma$ in (13) gives the constants in the table. Since the rational difference has no poles, this completes the comparison at arbitrary rank.
