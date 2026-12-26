# Every instanton coefficient for the classical signed groups

[Question](../GRID_TEST.md) · [Sphere integral](UNITARY.md) · [Independent finite-charge calculation](SIX.md) · [All groups](README.md)

For the integrated stress-tensor four-point function in $\mathcal N=4$ super Yang–Mills, the [signed instanton measure](CHAMBERS.md) gives the proposed long- and short-root lattice modes at **every positive instanton charge and every classical rank**. We use the sphere localization prescription, including [the symplectic zero weights](SP.md) and the continuation $\mu=i m$. The following is a calculation from this measure, without a duality assumption. It does not derive the measure from a construction of the physical path integral.

At charge $k$ let $\sigma_{-1}(k)$ be the sum of the reciprocals of its positive divisors, and take this sum to be zero at a noninteger argument. The difference between $\partial_m^2 Z_k$ at zero mass on the round sphere and the sum of [(10)](SHORT.md) is

| Algebra | Difference at rank $r$ |
|---|---:|
| $B_r$ | $(-2r+3/4)\sigma_{-1}(k)-\sigma_{-1}(k/2)$ |
| $C_r$ | $(-2r+3/4)\sigma_{-1}(k/2)-\sigma_{-1}(k)$ |
| $D_r$ | $(-2r-1/4)\sigma_{-1}(k)$ |

These terms are independent of the Coulomb parameters. After the phase is restored the coupling Laplacian kills them. The proof also determines the normalized response at the non-round massless line, before the limit to equal rotations.

## Derivation in five steps

1. [Regularity of invariant characters](REGULAR.md) and [transfer to the finite residues](CHARACTER.md) exclude poles in the initial sum-zero restriction and in both small variables near the round point. This justifies the subsequent path to the mass derivative.
2. [A mixed second difference](GRIDS.md) reduces the response at $\mu=e$ to moving and centred rectangles. The moving area is $k$ for $B,D$, or $k/2$ for even $C$. The fixed area is $2k$ for $B,D$ and $k$ for $C$.
3. [The local chamber integral](STRIP.md) determines the weight of each rectangular array, including the two independent equivariant displacements at the central square.
4. [Four-corner cancellation](TELESCOPE.md) gives (18) and the table of fixed terms for generic rotations.
5. We now assemble these formulas by root lines and take the regular round limit.

## A residual integral for every ordered pair

Let $E=1+e,\ F=1-e$ and $s=pE,\ t=qF,\ h=s+t,\ d=t-s$ for an ordered positive divisor pair. First take $pq$ equal to the moving area, omitting this step in odd $C$. The sum of (18) over the signed colours is $(t^2-s^2)/(4e s^2t^2)$ times the sum of the moving residues of
$$
\frac{w^2(w^2-z^2)}{(w^2-s^2)(w^2-t^2)}
\frac{P((w+d)/2)P((w-d)/2)}
{P((w+h)/2)P((w-h)/2)},\qquad
z=\begin{cases}h&D,\\ d&B,C.\end{cases}
\tag{19}
$$
Here $P(x)=\prod_j(x^2-u_j^2)$ and the selected moving poles are $w=h\pm 2u_i$. Include also the residues at **negative** fixed poles $-s,-t$ in a sum denoted by $J_-$. Thus to recover just the moving part we add back the residues at $+s,+t$.

For $+s$ the residue including its multiplier is
$$
\frac{1}{8est}
\begin{cases}
2s+t&D,\\
t-2s&B,C
\end{cases}
\frac{P((2s-t)/2)}{P((2s+t)/2)} .
$$
The $+t$ term exchanges $s,t$ and reverses the sign. These terms have the characteristic arguments of the fixed rectangles with ordered sides $(2p,q)$ and $(p,2q)$. For each doubled area, a mixed-parity rectangle has one parent and an even-even rectangle has two. Adding the [fixed table](TELESCOPE.md#reflected-product) gives the following accounting.

* In $D$ mixed parities cancel and the two parents of an even-even rectangle cancel each other.
* In $C$ the result on every fixed rectangle is $(t-s)P(d/2)/(2e st P(h/2))$ using **its own** $s,t$. For odd charge this comes directly from the odd-odd row.
* In $B$ mixed parities cancel. The even-even result before halving both sides is $(t-s)P(d/2)/(e st P(h/2))$. On halving, the area is $k/2$ and the arguments double relative to the new sides.

Thus besides $J_-$ the only contributions are
$$
\frac{t-s}{2e st}\frac{P(j_*d/2)}{P(j_*h/2)}
\quad\begin{cases}
j_*=1,\ pq=k & C,\\
j_*=2,\ pq=k/2 & B\text{ at even charge}.
\end{cases}
\tag{20}
$$

## All Coulomb poles at generic rotations

Use $W_\alpha(s)$ and $v=\alpha\cdot u$ from [the root calculation](SHORT.md). The sum in the following identity is over both signs of every pair root,
$$
J_-=(4r-\gamma)\frac{st}{h}
-\frac{4s^2 t^2}{h^2}
\sum_{\alpha\ \text{pair root}}\frac{W_\alpha(s)}{v+h},
\qquad
\gamma=\begin{cases}-1/2&D,\\3/2&B,C.\end{cases}
\tag{21}
$$
Indeed the calculation of [the two colliding residues](DOUBLE.md#pair-hyperplanes) is algebraic in the two sides. At $v=h$ it gives $4s^2t^2/h^2$ times the ratio of the perpendicular discriminant at $d,h$. The factor involving the other pair coordinate $u_i+u_j$ is one in $D$ and $((u_i+u_j)^2-d^2)/((u_i+u_j)^2-h^2)$ in $B,C$. This is exactly the axial part of the discriminant. These residues match the second term of (21).

There are no additional poles. A collision between two poles on the same side is regular in the sum of residues. At a collision of opposite moving poles of one colour the factor $w^2$ removes the singularity at zero. The negative fixed poles can collide across the contour with a moving pole only at $2u_i=\pm(h-s),\pm(h-t)$. The simplified fixed residues above have no such poles. By reflection the principal part of the other selected residue is the same, since the two colliding residues at each point sum to a regular function. Unshifted poles of the root sum cancel by Weyl symmetry. At generic common infinity each moving residue tends to $2st/h$ and the two positive fixed residues together tend to $(s^2+st+t^2-z^2)/(2h)=\gamma st/h$. This proves (21).

For the single-coordinate roots, $v=\pm 2u_i/j_*$. The identical rational comparison gives
$$
\frac{P(j_*d/2)}{P(j_*h/2)}
=1-\frac{2st}{h}\sum_{\alpha\ \text{axial root}}\frac{W_\alpha(s)}{v+h}.
\tag{22}
$$
The pole at $v=h$ has residue $2st/h$ times the spectator ratio $P_0(j_*d/2)/P_0(j_*h/2)$, where $P_0$ omits that colour. The generic limit is one. Both sums of fractions in (21) and (22) are invariant under $s\leftrightarrow t$, also by the residue test.

## The mass derivative

Restoring the multiplier of (19) in (21) and using (20)–(22), the nonconstant part of $2Z_k/(e^2-\mu^2)$ at $\mu=e$ is
$$
\sum_{\alpha\in\Delta}
\sum_{\substack{p,q>0,\ pq=k/n_\alpha\\\text{ordered divisors}}}
\frac{s-t}{e(s+t)}\frac{W_\alpha(s)}{v+s+t},
\tag{23}
$$
where $n_\alpha$ is the ratio of a long squared length to the squared length of the root. This charge selection has followed from the reflected rectangles. The constants per ordered pair are $(t-s)/(2e st)$ times $2r-\gamma/2$ for the pair sector and times one for the axial sector. Summing the ordered pairs of any area gives $-\sigma_{-1}(\text{area})/(1-e^2)$ before these multipliers. This proves the table.

For $p\le q$ pair the two orders using the exchange symmetry of the root sum. The limit in (23) is twice the derivative at zero of $(s-t)W_\alpha(s)/[h(v+h)]$, divided by $1+\delta_{pq}$ to count squares once. Here $s'=p,\ t'=-q,\ h'=p-q$. Writing $h=p+q,\ d=q-p$ at the evaluation point yields
$$
\frac{1}{1+\delta_{pq}}\left[
\frac{8pq\,W_\alpha(p)/h^2-2dp\,W_\alpha'(p)/h}{v+h}
-\frac{2d^2W_\alpha(p)}{h(v+h)^2}
\right],
$$
precisely (10). The derivative is an identity after summing over each orbit. There is no assumption of exchange symmetry for a single signed root.

By [divisibility](GRIDS.md#orbit-count-and-specialization) the coefficient of the logarithm at this order has no products of positive charges, or of positive and negative charges. The sphere Gaussian calculation [along each root](UNITARY.md#reduction-to-one-coordinate) with the [short-root rescaling](SHORT.md) gives the corresponding lattice mode for all $y=\pi\tau_2>0$. The lower half follows by conjugation. Together with the [zero mode](ZERO.md) this gives the duality transformation of this integrated observable in the localization prescription. The argument does not identify an instanton differential on local operators, and the [exceptional geometric measure](GEOMETRY.md) is a separate construction.

## Checks

Use Python with python-flint and assertions enabled, from this directory.

~~~sh
set -eo pipefail
for name in character grid rectangles
do
    python3 -Bu "$name.py" | diff -u "$name.txt" -
done
~~~

* [Character checks](character.txt) test the trace identity, the rank-one argument and the passage to a finite residue.
* [291 local evaluations](grid.txt) use affine partial fractions in all signed orders at three independent choices of displacements.
* [4,150 products](rectangles.txt) multiply the unsimplified factors at generic rotation parameters, including the original signs and zero-site factors. There are 576 full comparisons to the generic root formula and 288 round-limit checks against a separate direct evaluation of (10). The largest charges in the latter tests are 48 for the orthogonal families and 96 for the symplectic family.
* [The original computation](SIX.md) takes a simultaneous limit in independent directions and compares full principal parts up to six integration variables. It does not assume the classification at $\mu=e$ or the character argument.
