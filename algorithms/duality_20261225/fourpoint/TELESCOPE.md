# From the local grid to the rational residues

[Orders](GRIDS.md) · [Chamber integral](STRIP.md) · [Root comparison](ALL.md) · [Direct products](rectangles.py)

Take an ordered $p$ by $q$ grid with $s=pE,\ t=qF,\ h=s+t,\ d=t-s$, where $E=1+e,\ F=1-e$. The origin of an uncentred grid is the site $1$ and its full list $Y$ is $1+iE+jF$ for $0\le i<p,\ 0\le j<q$. A centred grid uses $Y-h/2$. In the following calculation evaluate regular parts at $\mu=e$, using a bar to mean that each zero **linear** factor is omitted. The linear factors of a quadratic are monic in its argument. The missing factors have already been integrated in [the local calculation](STRIP.md).

After using the signed orbit multiplicity and dividing by $(e^2-\mu^2)/2$, the scalar multiplying the local result at $a=1,b=-1$ is
$$
\frac{(-1)^{K+\nu}2^{K+1-\nu}(2e)^{K+\nu-1}}{(EF)^{2K+\nu}} .
\tag{16}
$$
The characteristic factor of the odd site stays with the product below. In a moving grid include the corner half in the local result.

## Four-corner cancellation

Put
$$
R(x)=\frac{x^2-e^2}{x^2-1},\quad
S(x)=\frac{x^2(x^2-\zeta^2)}{(x^2-E^2/4)(x^2-F^2/4)},\quad
\zeta=\begin{cases}1&D,\\ e&B,C.\end{cases}
$$
The interaction and single factors obey
$$
V(w)=\frac{R(w+e)R(w-e)}{R(w+1)R(w-1)},\qquad
\frac{S(x)^2}{V(2x)}=R(x)^\sigma ,
$$
where $\sigma=1$ for $B,C$ and $-1$ for $D$. For a site $y=1+iE+jF$, the shifts $y+e,y-e,y+1,y-1$ are the four corners of its elementary cell. Cancelling interior edges gives
$$
\prod_{y\in Y}R(w+y)=\frac{(w+s)(w+t)}{w(w+h)},\qquad
\prod_{y\in Y}V(w+y)=\frac{R(w+s)R(w+t)}{R(w)R(w+h)}.
$$
Consequently
$$
\prod_{y,y'\in Y}V(w+y-y')
=\frac{w^4(w^2-h^2)(w^2-d^2)}{(w^2-s^2)^2(w^2-t^2)^2}.
$$

Order the sites first by horizontal, then by vertical coordinate. Let $D_{pq}$ denote the regular product of $V(y'-y)$ over $y<y'$. The diagonal value is $\overline V(0)=(4e/(EF)^2)^2$. Reversing an argument at a simple numerator zero changes the regular sign, but there are $2(p-1)(q-1)$ such pairs. Taking the regular part at $w=0$ thus gives $D_{pq}^2$. The signed answer is
$$
D_{pq}=(-1)^{p-1}\frac{s^2-t^2}{s^2t^2}
\left(\frac{(EF)^2}{4e}\right)^{pq}.
\tag{17}
$$
Indeed choose $0<F$ so small that $E>(q+2)F$. Negative factors occur at differences $E$ and $E-F$, with counts $(p-1)q$ and $(p-1)(q-1)$. The result then holds rationally.

## Moving product

For the moving argument $x=v+y$, $v=\pm u_i$, the full characteristic product becomes
$$
\frac{P(v+s)P(v+t)}{P'(v)P(v+h)} .
$$
The derivative comes from dropping the single corner zero. For the product of the $S(x)$ and the pair sums $V(x+x')$, square the product and use the two identities above at $w=2v+h$. The square root with limit one at infinity is
$$
\frac{w^2(w^2-z^2)}{(w^2-s^2)(w^2-t^2)},\qquad
z=\begin{cases}h&D,\\ d&B,C.\end{cases}
$$
The moving local result is $(-1)^{p(q-1)}/2$. Multiplying by (16) and (17) gives the complete moving contribution
$$
\frac{t^2-s^2}{2e s^2t^2}
\frac{w^2(w^2-z^2)}{(w^2-s^2)(w^2-t^2)}
\frac{P(v+s)P(v+t)}{P'(v)P(v+h)},\qquad w=2v+h .
\tag{18}
$$

## Reflected product

Take the positive half in lexicographic order of the centred grid, omitting the middle zero. Denote these $K$ coordinates by $x$. The characteristic factors, including $P(e)/P(1)$ when $\nu=1$, combine by four-corner cancellation into $P(d/2)/P(h/2)$. For instance the two signs at a nonzero site are supplied by the two factors $R(x-u_i),R(x+u_i)$, while at zero a single $R(u_i)$ suffices.

Let $U$ be the remaining regular product of $S(x)$, the interactions $V(x)^\nu$ with the middle zero and all pair sums and differences in this half. In the full grid, distinct independent pairs occur twice and each reflected self-pair once. Therefore
$$
U^2=D_{pq}\,2^c\left(\prod_x\overline R(x)\right)^\sigma,\qquad
c=\begin{cases}
0&p,q\text{ odd},\\
-2&p+q\text{ odd},\\
2&p,q\text{ even}.
\end{cases}
$$
Here $c$ is the sum of the orders of $V(2x)$ at the reflected self-pairs. For a mixed-parity grid there is a single edge of order $-2$. Two even sides give two diagonals of order one. These factors of two arise from the argument $2x$ in the regular-part operation. Our lexicographic choice makes the difference across either diagonal point to the right, as required for the local numerators.

The product of the regular $R$ factors on the half-grid is
$$
\prod_x\overline R(x)=(-1)^{p-1}\frac{s-t}{h}\,e^{-\nu}.
$$
To see the square, evaluate the full product at $w=-h/2$ by continuation, removing $R(0)=e^2$ when present. For two even sides the opposite signs at the two positive singular sites $e,1$ give an even total sign in the full product. To fix the half sign take $E>(q+2)F>0$. The only negative $\overline R$ is at $E/2$ for even-odd or $e$ for even-even. Thus
$$
U=\eta\,2^{c/2}
\frac{1}{st}
\begin{cases}s+t&D,\\s-t&B,C\end{cases}
\left(\frac{(EF)^2}{4e}\right)^K
\left(\frac{EF}{2e}\right)^\nu .
$$
The sign $\eta$ can be checked in the same region. From (17) the count of negative interactions, after deleting the self-pairs and halving, is
$$
\frac{(p-1)(2q-1)-\mathbf 1_{p\ {\rm even}}}{2}.
$$
Add one for the single factors exactly when $p$ is even and either $q$ is odd in $D$ or $q$ is even in $B,C$. These are respectively the negative regular values of $S$ at $E/2$ and at $e$. The parity of the resulting count gives $\eta$.

Multiplication by (16) and the reflected local result yields the following **complete** fixed contribution. Multiply each table entry by $P(d/2)/(e st P(h/2))$.

| Ordered sides | $B$ | $C$ | $D$ |
|---|---:|---:|---:|
| odd, odd | absent | $(t-s)/2$ | absent |
| odd, even | $(s-t)/4$ | $(t-s)/4$ | $(s+t)/4$ |
| even, odd | $(s-t)/4$ | $(t-s)/4$ | $-(s+t)/4$ |
| even, even | $(t-s)/2$ | $0$ | $0$ |

[The independent product test](rectangles.py) evaluates (16) times the local integral and every remaining monic linear factor in the original variables, before any squaring or simplification.
