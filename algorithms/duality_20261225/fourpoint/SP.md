# USp(2r) at charges two and three

[Root test](SHORT.md) · [Charge one](CLASSICAL.md) · [Exact evaluations](signed.txt)

In the symplectic sphere coordinates let $u_i=ia_i$ and $P(z)=\prod_j(z^2-u_j^2)$ denote the characteristic polynomial. Write $L(z)=P'(z)/P(z)$. With the instanton measure specified below, the positive-charge mass derivatives differ from the sum of (10) by

| Charge | Constant for arbitrary $r$ | Roots contributing |
|---:|---:|---|
| 1 | $-1$ | Long |
| 2 | $-2r-3/4$ | Long and short |
| 3 | $-4/3$ | Long |

The constants are killed by the Laplacian. In particular charge two detects the second lattice directly.

## Measure and signs

In the classical instanton formula write $k=2K+\nu$, $\nu=0,1$. There are $K$ contour variables. Use [Nekrasov–Shadchin (41)](https://arxiv.org/abs/hep-th/0404225) for the gauge measure and the adjoint weights of [Billò et al., Table 3, (3.13)–(3.16)](https://arxiv.org/abs/1507.08027) for the matter factors. In particular the gauge prefactor before its characteristic polynomial and pair terms is

$$
\frac{(-1)^{K+\nu}(\epsilon_1+\epsilon_2)^K}
{2^{K+\nu}K!\,(\epsilon_1\epsilon_2)^{K+\nu}} .
$$

This resolves an ambiguity in the display after (3.13), which uses $k$ where the numbers of integration variables and instantons differ, even for (3.16). The matter prefactor is $[(\epsilon_1+\epsilon_3)(\epsilon_1+\epsilon_4)]^{K+\nu}/(\epsilon_3\epsilon_4)^K$. The powers count zero weights of the symmetric and antisymmetric tensors of the orthogonal instanton group. Use $\epsilon_{1,2}=1$, $\epsilon_{3,4}=-1\pm\mu$, $\mu=i m$, after selecting the poles with the prescription (3.3). Factors from selected poles coalescing with each other are computed by enclosing the entire cluster in one contour. The singularity from a collision with unselected poles is retained.

## Charge two

At $K=1,\nu=0$ the physical mass derivative is $-2$ times the selected residues of

$$
\frac{16\chi^4}{(4\chi^2-1)^2}
\frac{P(\chi)^2}{P(\chi+1)P(\chi-1)}
$$

at $1\pm u_i$ and the double pole $1/2$. The power $\chi^4$ is from the symmetric tensor weights $\pm 2\chi$ in the matter numerator.

On a short-root hyperplane $u_i-u_j=-2$, put $s=1+u_i=u_j-1$ and $P_0(z)=\prod_{\ell\ne i,j}(z^2-u_\ell^2)$. The two moving residues are those in [the even orthogonal calculation](CLASSICAL.md) multiplied by $s^2/(s^2-1)$. Together the coefficient in $u_i-u_j+2$ is

$$
\frac{s^2}{s^2-1}\frac{P_0(s)^2}{P_0(s-1)P_0(s+1)} .
$$

This is precisely the short-root square of (11) reflected to the negative pole. The extra factor comes from the two long lines $2e_i,2e_j$. In particular the short term is generically nonzero.

For a long root put $v=2u_i=3+\delta$, and now $P_0(z)=\prod_{\ell\ne i}(z^2-u_\ell^2)$ with $L_0=P_0'/P_0$. The selected moving pole $\chi=1-u_i$ approaches the unselected $-1/2$. By evenness its reflected collision contributes the same principal part from the selected fixed pole. Thus the singular terms are those of

$$
-4\frac{(1+\delta)^3}{2\delta^2(3+\delta)}
\frac{P_0((1+\delta)/2)^2}
{P_0((3+\delta)/2)P_0((1-\delta)/2)} .
$$

With $S=P_0(1/2)/P_0(3/2)$ this gives

$$
-\frac{2S}{3}\left[\frac1{\delta^2}
+\frac{8/3+3L_0(1/2)/2-L_0(3/2)/2}{\delta}\right],
$$

which is (11) for $(p,q)=(1,2)$ and $P_\perp(t)$ proportional by a $t$-independent factor to $P_0(t/2)$. The other possible collisions either occur on the same side of the contour or at $\chi=0$ where the numerator removes them. At generic infinity each moving residue tends to $1/2$ and the fixed one to $3/8$.

## Charge three

At $K=\nu=1$ the selected residues are multiplied by $\mu^4 P(\mu)/[2(1-\mu^2)P(1)]$. Their integrand is

$$
\frac{(4\chi^2-\mu^2)^2}{(4\chi^2-1)^2}
\frac{P(\chi+\mu)P(\chi-\mu)}{P(\chi+1)P(\chi-1)}
\frac{\chi^2(\chi^2-4)(\chi^2-\mu^2)^2}
 {(\chi^2-1)^2(\chi^2-(1+\mu)^2)(\chi^2-(1-\mu)^2)} .
$$

Only the selected double pole at $1$ and the selected pair at $-1\pm\mu$ can give a negative power of $\mu$. By evenness and regularity of a contour enclosing an entire cluster, their singular parts add to twice that of the double pole. Multiplying by $(\chi-1)^2$ gives at $\chi=1$ the coefficient $P(1)^2/[3P(0)P(2)]$ of $\mu^{-2}$. Its logarithmic derivative in $\chi$ has limit $2+2L(1)-L(2)$. In particular the two nearby denominator factors together contribute $-4/(4-\mu^2)$ to that derivative. With $\partial_m^2=-\partial_\mu^2$, the result is

$$
-\frac23\frac{P(1)}{P(2)}[2+2L(1)-L(2)] .
$$

All poles from $P(1)$ cancel. At $2u_i=4+\delta$, expansion of the single removed factor gives
$(1-u_i^2)/(4-u_i^2)=3/(2\delta)+13/16$ through order zero and $4/(4-u_i^2)=-2/\delta+1/4$ through order zero. The principal part is

$$
-\frac{P_0(1)}{P_0(2)}
\left[\frac2{\delta^2}+\frac{3/2+2L_0(1)-L_0(2)}{\delta}\right],
$$

exactly (11) for $(1,3)$. At infinity the result tends to $-4/3$.

[The script](signed.py) compares both contours and the first derivative calculation at charge one with the root sum at three rational points per rank through ten. It also tests the unitary reduction through charge eight. Run it with the standard library.

~~~sh
set -eo pipefail
python3 -BSu signed.py | diff -u signed.txt -
~~~
