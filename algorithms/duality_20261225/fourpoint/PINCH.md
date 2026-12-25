# Reducing the two-variable instanton integral

[Result and polar comparison](DOUBLE.md) · [Code](double.py) · [Values](double.txt)

Use the contours of [Billò et al., (3.1)–(3.7), (3.13)–(3.16)](https://arxiv.org/abs/1507.08027) with the [symplectic gauge prefactor](SP.md). For $D_r$ omit the single zero weight in the orthogonal characteristic polynomial. Write $\epsilon_1=1+e,\epsilon_2=1-e,\epsilon_3=-1+\mu,\epsilon_4=-1-\mu$ and $\mu=i m$. Denote $e^2-\mu^2$ by $b$ in this calculation. As usual, choose the contour labels before substituting these parameters. Use $P$ from [the rational comparison](DOUBLE.md).

In the three cases of that comparison the instanton coefficient has the same form,

$$
Z=\frac{b^2}{2(1-e^2)^2(1-\mu^2)^2}\ I,\qquad
I=\int\frac{dx\,dy}{(2\pi i)^2}\,F(x)F(y)V(x+y)V(x-y).
$$

Here $x,y$ are both integration variables. The interaction is

$$
V(w)=\frac{w^2(w^2-4)(w^2-(e+\mu)^2)(w^2-(e-\mu)^2)}
{\prod_{j=1}^4(w^2-\epsilon_j^2)} .
$$

Its selected poles are $c=\epsilon_1,\ldots,\epsilon_4$. The single-variable factor is

$$
F(x)=\frac{P(x+\mu)P(x-\mu)}{P(x+1)P(x-1)}
\frac{H(x)}{\prod_{a\ {\rm fixed}}(x^2-a^2)} .
$$

The selected moving poles are $1\pm u_i$. The remaining data are

| | $H(x)$ | Selected fixed $a$ | Common limit of $2a$ |
|---|---|---|---|
| $D_r$ | $x^2(x^2-1)$ | $\epsilon_3/2,\epsilon_4/2$ | $-1$ |
| $B_r$ | $x^2(x^2-\mu^2)$ | $\epsilon_3/2,\epsilon_4/2$ | $-1$ |
| $C_r$ | $(x^2-(e+\mu)^2/4)(x^2-(e-\mu)^2/4)$ | $\epsilon_1/2,\epsilon_2/2$ | $+1$ |

## Contour identity

Each even rational factor is one plus a sum of its selected residues times $(x-a)^{-1}-(x+a)^{-1}$. For initially independent poles in the upper half-plane this last factor equals $i\int_{\mathbb R}e^{ia|t|-itx}dt$. Use only terms spanning both integration directions. Terms with a free direction have zero iterated finite residue. Those that span are absolutely integrable on the initial real contours. The identities so obtained are rational identities and allow continuation of the prescribed labels.

Let $f_a,v_c$ be the selected residues of $F,V$ and $f,v$ their respective sums. The exact expression implemented in [double.py](double.py) is

$$
\begin{aligned}
I={}&f^2+4fv+\tfrac12 v^2\\
&+4\sum_{\substack{a,c\\{\rm selected\ poles}}} f_a v_c
\left[2\left(\sum_{b'\ {\rm in}\ F}\frac{f_{b'}}{a+b'+c}\right)
\left(\sum_{d'\ {\rm in}\ V}\frac{v_{d'}}{2a+c+d'}\right)
-\sum_{b'\ {\rm in}\ F}\frac{f_{b'}}{a+b'+c}
-\sum_{d'\ {\rm in}\ V}\frac{v_{d'}}{2a+c+d'}\right].
\end{aligned}
$$

For two factors the Fourier constraints give the inverse absolute determinant of the two covectors. For three they leave one signed coordinate, giving $-2/(a+b'+c)$ or $-2/(2a+c+d')$. For four they leave the two coordinates of the interaction factors. Split their plane along the axes and both diagonals. Each cone has unit determinant. The four-factor integral is

$$
2\left(\frac1{a+b'+c}+\frac1{a+b'+d'}\right)
 \left(\frac1{2a+c+d'}+\frac1{2b'+c+d'}\right).
$$

This also specifies the prescription for terms with nonzero constant limit at infinity.

## Contour change

Let $\lambda$ be the sign in the last column of the table. For a reference contour select the poles of both $V$ factors near $\lambda$, reflecting the two original poles near $-\lambda$. Denote the original poles which were reflected by the set $T$ and the reference integral by $I_0$. Use $z=x+y,\ w=x-y$ with absolute Jacobian $1/2$. Switching a reflected pole back to $c$ adds the residue $v_c$ times the sum of the integrand evaluations at $c,-c$ with that factor removed. This follows first with independent pole labels and small shifts of the other contours, and then by rational continuation. Changing one and then both interaction factors gives

$$
I=I_0+2\sum_{c\in T}v_c\,G(c)
 +2\sum_{c,d'\in T}v_c v_{d'}F((c+d')/2)F((c-d')/2),
$$

where

$$
G(c)=\int\frac{dw}{2\pi i}V(w) F((w+c)/2)F((w-c)/2)
$$

selects the reference poles of $V$ and the poles $2a\pm c$ of the other factors. The argument $c$ can be negated without changing $G$.

The reference integral is regular at the origin of the parameter plane for generic Coulomb parameters. In the Fourier formula, after the sign changes, none of the three-factor denominators vanishes there. In particular two fixed poles have the same limiting sign as the chosen interaction pole. Repeated poles on one side are handled by combining residues within small fixed circles, equivalently by divided differences. Thus $bI_0$ has zero limit.

## One changed contour

The four potential small poles in $G(c)$ from the two fixed factors at $w=0$ cancel **exactly** against $(w^2-(e+\mu)^2)(w^2-(e-\mu)^2)$ in $V$. All other collisions are on the same side for generic Coulomb parameters. Hence the constant and first derivative of $G$ at the limiting positive argument $1$ can be computed on fixed circles about the nonzero clusters. The undeformed factors are even in $e,\mu$ separately. The required first variation is only that of the argument.

For $B,D$, $c=1\pm e$ and

$$
b\,v_{1\pm e}=\mp\frac{3}{32e}
 \left(1\pm\frac{10}3 e+\text{terms of total degree at least two}\right).
$$

For $C$ negate the argument, use the odd sign of the residue under reflection and exchange $e,\mu$. The exchange also reverses $b$, so the same expansion holds with $\mu$ in place of $e$. Summing the two poles removes the denominator by a divided difference. The limit of the term in $bI$ is $-5G(1)/4-3G'(1)/8$.

To identify $G(1),G'(1)$, multiply the two characteristic ratios in $F$. At $c=1$ they telescope to the ratio in (12). Their logarithmic derivative in $c$ equals the logarithmic derivative in $h$ of that ratio at $h=3$, since $d'=3$ there. The rational prefactor at $c=1$ including $V$ reduces to $w^2/(w^2-4)$ for $B,C$ and $w^2(w^2-9)/[(w^2-1)(w^2-4)]$ for $D$. Its logarithmic derivative in $c$ is respectively

$$
\frac{8}{w^2-4}-\frac{8}{w^2-1},\qquad
\frac{8}{w^2-4}-\frac{2}{w^2-1}-\frac6{w^2-9}.
$$

These are the logarithmic derivatives in $h$ of the prefactor in (12) because $p'=-1,\ q'=2$. The surviving selected poles are at $3\pm2u_i,\lambda,2\lambda$. Any simple cancellations at $w=1\pm 2u_i$ persist through first order since two numerator zeros cancel a single denominator. This proves the claimed correspondence with $J(3),J'(3)$.

## Two changed contours

For $D$ this term vanishes since $F(0)=F(1)=0$. For $B$ only the two unequal choices survive. The leading terms of $F(e),F(1)$ are
$16e^2 b P(0)^2/P(1)^2$ and $16P(1)^2/[9P(0)P(2)]$.
The product $v_{1+e}v_{1-e}$ has leading term $-9/(1024 e^2 b^2)$. Including $2b$ and both orders gives $-P(0)/P(2)$.

For $C$, the equal choices use $F(0)$ and the unequal choices $F(\mu)$. Their degree-four parts are respectively
$b^2 P(0)^2/P(1)^2$ and
$(\mu^2-e^2)(9\mu^2-e^2)P(0)^2/P(1)^2$.
The difference is $8\mu^2 b P(0)^2/P(1)^2$. The other factor has the same limiting value $F(1)$ as for $B$. With the squared leading residue $9/(1024\mu^2 b^2)$ the result is $P(0)/(2P(2))$. This limit is regular in both variables. In fact each small-argument factor is divisible by $b$, and after extracting this factor and the explicit $\mu^{-2}$ from the residues the remaining numerator is even in $\mu$ and zero at $\mu=0$ by cancellation of equal and unequal choices.

Thus $bI$ is regular. At $e=0,\mu=im$, $b=m^2$, so the physical second mass derivative of $Z$ is exactly the value of $bI$ at the origin. This proves (13).

## Replay

The two-variable calculation uses the full Fourier expression above in rational power series, compared against a separate evaluation of (12)–(13) and (10). Three slopes $\mu/e=2,3,4$ and two rational Coulomb points per rank give 114 comparisons across 19 algebras, with no terms below second order in $Z$. The code uses Python with python-flint.

~~~sh
set -eo pipefail
python3 -Bu double.py | diff -u double.txt -
~~~
