# Independent unitary checks

[Proof from generic poles](POLES.md) · [Gaussian integral](UNITARY.md)

## Before integration

[diagrams.py](diagrams.py) sums the original fixed points in [Chester et al., Appendix B](https://arxiv.org/abs/1912.13365). It takes the physical mass derivative first, without using the special mass path, residue theorem or rectangular dominance. In the box formula $E-1=z+b e$ with $e=(\epsilon_1-\epsilon_2)/2$ at $\epsilon_1+\epsilon_2=2$. The box contributes

$$
\frac{(z+b e)^2+m^2}{(z+b e)^2-1}.
$$

For distinct colours we choose $u_i=ia_i$ at rational separations avoiding integer differences. The common trace can be subtracted without changing the answer. Only same-colour boxes can have $z=0,\pm1$. For each partition the code verifies directly that the order of the mass-zero product in $e$ is at least one. Each $z=0$ contributes two to the order and each $z=\pm1$ subtracts one. Any total order greater than two vanishes after the second derivative and specialization, so only one or two occupied colours need evaluation. For order one or two only $z=0$ boxes can contribute to the derivative, multiplying the mass-zero product by $2/(b^2 e^2)$ per differentiated box. The code computes the leading coefficient and the next one by the logarithmic derivative of the regular factors.

The pole cancels. The finite contributions at one occupied colour are grouped by the multiset of box diagonal labels. Every rectangular profile agrees separately with (1) of [the unitary proof](UNITARY.md). The other one-colour profiles cancel in aggregate, as do all two-colour terms, checked separately at each charge.

| Gauge group | Charges tested | Unordered pairs | Two-colour diagram tuples |
|---|---:|---:|---:|
| $SU(3)$ | 1–36 | 73 | 172620 |
| $SU(4)$ | 1–24 | 44 | 49392 |
| $SU(5)$ | 1–18 | 31 | 24240 |

[Exact counts](diagrams.txt) give the rank parameter $N$, charge, partition count, partitions of order at most two, number among these without a rectangular profile, two-colour tuples evaluated, divisor pairs and cumulative pairs. Each rank uses one rational point. This finite check of 148 profiles supplements the all-rank proof.

## After integration

[gaussian.py](gaussian.py) uses no generating series over oscillator levels. For each of the 73 divisor pairs through charge 36 and each odd $n$ through 19 it compares the entire integral as two rational Laurent polynomials multiplying $1$ and $\sqrt{\pi y}\exp(h^2 y)\operatorname{erfc}(h\sqrt y)$, for $h=p+q$.

On the sphere side integrate (3) with $M_j(h)=\int_0^\infty x^j e^{-h x-x^2/(4y)}dx$,
$M_1=2y-2hy M_0$ and $M_j=2y(j-1)M_{j-2}-2hyM_{j-1}$ for $j\ge2$. Apply (1) using $\partial_h M_j=-M_{j+1}$ and then use $y^2(\partial_y^2/4-pq\partial_y)$.

On the lattice side expand $B_n$ in partial fractions $(1+t)^{-r}$. Denote the integral of this fraction against $\sqrt{y/\pi}\,e^{-y(q^2t+p^2/t-2pq)}dt/\sqrt t$ by $J_r$ and its integral with one further $1/t$ by $K_r$. Then $J_0=1/q$, $K_0=1/p$ and $J_1=M_0(h)$ by (5). Integration of the derivative of $t^{1/2}(1+t)^{-r}e^{-y(q^2t+p^2/t-2pq)}$ gives

$$
K_r=K_{r-1}-J_r,\qquad
r J_{r+1}=(r-\tfrac12)J_r+yq^2(J_{r-1}-J_r)-yp^2 K_r .
$$

The code compares both divisor orders as well. [Result](gaussian.txt).

~~~sh
set -eo pipefail
python3 -BSu diagrams.py | diff -u diagrams.txt -
python3 -BSu gaussian.py | diff -u gaussian.txt -
~~~
