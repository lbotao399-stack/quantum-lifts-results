# The positive coefficient of the physical bound

Use the [current hypotheses](../n4_current_20261221/README.md), the [harmonic graph and radial metric](../su3_window_20261221/PHYSICAL.md#complete-harmonic-spaces), and the [full singlet rank calculation](README.md). The leading divided charge is $Q_0$. Its first action on classical cohomology, in the physical charge $Q=Q^4_-$, is
$$
[g_{\rm YM}^2]Q_{\rm induced}=-\frac{i}{32\pi^2}d_1 .
$$
At power two the [current leg equations](../g2_current_20261220/CURRENT.md#connected-terms) permit only two active inputs and two outputs, with shift one. The [two-input determination](../n4_current_20261221/PAIR.md) includes two curvature letters, even when a rational lift of a trial vector uses more packets than its reduction. A finite change of frame equal to the identity at the origin adds a classical commutator, which vanishes on cohomology.

Write $E$ for the cusp energy, $J_L$ for the left spin component and $R_i$ for the three internal charges. At $j=36$ the equations are $E+J_L=18$, $R_i+J_L=6$, $2J_L=d-Y$ for Taylor degree $d$ and length $Y$. Both dotted spins vanish.

| Diagram | $d$ | $Y$ | $E$ | $J_L$ | Each $R_i$ |
|---|---:|---:|---:|---:|---:|
| $(6,6,6)$ | 18 | 11 | $29/2$ | $7/2$ | $5/2$ |
| $(5,5,5,2)$ | 17 | 11 | $15$ | $3$ | $3$ |

In the free radial form different field numbers are orthogonal. So are distinct Taylor summands, by the mutually adjoint shears and compact rotations. There is no incoming first map to the zero-dot space. The first image in the second row has no outgoing map by nilpotence. The indicated Taylor summand in the second row can receive an image only from the first row. Thus there is one positive singular value in this channel, even with the other same-charge columns retained.

Take $O_0$ to be the first [rational column](README.md#the-two-columns-and-all-corrections) and $z$ the $(5,5,5,2)$ component of its native $Q_1$ image. Let $B_S$ consist of the first 1657 independent incoming classical columns at the source **and** one cycle spanning the stable line modulo them. Equivalently append a representative from the kernel of the class map on the two trial columns, fixing its second coordinate to one. Let $B_V$ consist of the first 30911 independent incoming classical columns at the destination. Take the free Wick Gram matrix $G$ on the displayed lists, with the same factor $(k-1)!/(p!q!)$ on a size-$k$ letter of dotted degrees $p,q$ as in the [radial calculation](../g2_current_20261220/README.md#physical-pair).

The Schur complement of $G(B_S)$ gives the norm squared of $O_0$ perpendicular to the full first kernel. The Schur complement of $G(B_V)$ gives the norm squared of the harmonic image. Hence for both members of this pair, with $\Delta=2\{Q,Q^\dagger\}=E-2J_L-R_1-R_2-R_3$,
$$
[g_{\rm YM}^2]\Delta=0,\qquad
\boxed{
[g_{\rm YM}^4]\Delta
=\frac{\det G(B_V,z)\,\det G(B_S)}
{512\pi^4\,\det G(B_V)\,\det G(B_S,O_0)}>0 .
}
$$
Here $2/32^2=1/512$. Independence of all four lists follows from the class rank and the positive radial form. This expression uses the full native image, including the common colour and Taylor factors removed in the modular rank test. The determinants are left unevaluated.
