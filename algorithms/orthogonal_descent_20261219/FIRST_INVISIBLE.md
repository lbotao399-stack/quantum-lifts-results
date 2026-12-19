# Every first Cartan-invisible orthogonal power is hit

Let $N\ge9$ be the defining dimension, and let $p=\lfloor N/2\rfloor+1$. In the relative holomorphic jet complex of undeformed four-dimensional $\mathcal N=4$ SYM the class of $S^p$ is nonzero classically and is hit **by** the following order:
$$
 \boxed{2\left\lceil\frac{N-p-2}{2}\right\rceil-1.}
$$
This proves the [orthogonal conjecture D014](../../RESEARCH_DISCUSSION.md#d014--2026-11-22--dot--orthogonal-first-invisible-glueball-conjecture) about existence. The inequality alone permits an earlier hit. The conclusion is formal, under the original relative-complex and kernel hypotheses. No inference about instantons or untwisted anomalous dimensions is required.

Indeed, the pure terminal weight contains $p$ first jets of each dotted sign. Any relation in the reflection-even sector requires $2p\le6+2(2p-N-1)$ by the [whole-weight argument](../higher_lifts_20261211/ORDERED_RELATION_PROOF.md), hence $p\ge N-2$. At the power in the theorem $p<N-2$. In stable traces the ordered quotient has the one basis vector $S^p$, since either repeated gaugino vanishes within a trace and length-one traces are zero. The full finite pure class is therefore nonzero. It restricts to zero on Cartan, where there are just $p-1$ independent planes. A colour-reflection-odd source cannot hit the even line.

## Elimination at the first invisible power

Set $c=N-p-2$, $a=\lceil c/2\rceil$ and $d=2p-N$. Thus $d=1$ or $2$. Take rows $a\le r\le 2a-1$ and columns $s=0,2,\ldots,2a-2$ in [the full trace identity (4)](RESOLVENT.md). Each row has $2r-c\ge0$ and $p-r-3\ge0$, using $p-2=c+d$. Put
$$
 M_{r,s}=[x^{r-s}](1+2x)^{2r-c}(1+x)^{p-r-3}
 =[t^{r-s}]\frac{(1+t)^{2r-c}}{(1-t)^{d+s}} .
$$
The equality follows by $x=t/(1-t)$ in the coefficient residue, including the Jacobian. Hence
$$
 M_{r,s}=\sum_{\substack{c-r\le h\le r\\\mathrm{binomial\ convolution}}}
 \binom{2r-c}{r-h}\binom{d+h-1}{d+s-1}.
$$
Here $c-r\ge0$. Group the two terms $h,c-h$. For $h\ge a$ the resulting coefficient matrix from row $r$ to node $h$ is lower triangular with diagonal one. At the fixed point $h=c/2$ use just one term. Consequently invertibility is equivalent to that of the following evaluations at $h=a,\ldots,2a-1$, allowing an extra factor of two on the fixed row:
$$
 \binom{d+h-1}{d+2k-1}+\binom{d+c-h-1}{d+2k-1},
 \qquad 0\le k<a .
$$
These are polynomials of degree $k$ in $(h-c/2)^2$. Their leading coefficients are
$$
 \frac{2}{(2k)!}\quad(d=1),\qquad
 \frac{2(1+c/2-k)}{(2k)!}\quad(d=2).
$$
For $d=2$ expand the product from $h+1$ through $h+1-2k$. The sum of its offsets from $h-c/2$ is $(2k+1)(1+c/2-k)$. Both leading coefficients are positive. The squared distances are distinct, proving invertibility by the Vandermonde determinant.

Let $\alpha_r$ be the unique row combination giving one in column zero and zero in every other column. Multiply the row for $r$ by $\alpha_r\hbar^{2a-1-r}$ and add. Then
$$
 \sum_{\substack{a\le r\le 2a-1\\\mathrm{Pfaffian\ rows}}}
 \frac{\alpha_r(p-r-3)!}{2^{p-r-3}D_r}
 \hbar^{2a-1-r} R_r
 \equiv \frac{\hbar^{2a-1}}4 S^p
 \pmod{\operatorname{im}(Q_0+\hbar Q_1)}.
$$
All $R_r$ are identically zero at the stated colour. Every use of the congruence is a sum of actual primitive equations, with arbitrary first-jet spectators as proved in the trace calculation. At each fixed weight these equations are finite, since each scalar interchange correction removes three scalar letters. Thus there is a native primitive for $\hbar^{2a-1}S^p$. It starts in the allowed filtration. A surviving class on page $2a$ would preclude this primitive.

For any higher power multiply the terminal identity by the additional pure factors. Those factors cannot be selected by $Q_1$, and every higher bare kernel still vanishes by the one-second-jet bound. Thus **every classically nonzero Cartan-invisible orthogonal pure power is hit**. Lower powers have nonzero Cartan restriction and survive under the [pagewise Cartan-image hypotheses](../pro_discovery_20261211/CARTAN_IMAGE_THEOREM.md). All pure powers have zero outgoing maps since they have no flavour slots.
