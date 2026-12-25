# The sharper upper bound at every orthogonal power

For the original $S=\operatorname{Tr}_N(\lambda_+\lambda_-)$ and defining dimension $N\ge9$, the incoming order for **every** $N/2<p<N-2$ is at most
$$
2\left\lceil\frac{N-p-2}{2}\right\rceil-1.
$$
This uses $p$ itself, even above the first Cartan-invisible power. We work in the [same relative holomorphic complex](RELATIONS.md), with the original marked-product and kernel hypotheses. The argument gives an upper bound. The [fourth-order family](../so_d4_20261220/PROOF.md) gives a strict inequality for every $p=N-7$ with $N\ge17$. The [prospective equality](PREDICTIONS.md) fails on this family.

For $p\ge N-2$ put $r=0$ in the [full trace identity (4)](RESOLVENT.md#native-determinant-extraction). Then $R_0$ vanishes at finite colour and its ordered value times the displayed nonzero prefactor is $S^p/4$. There are no positive kernels at this grade. This proves classical vanishing. For $p<N-2$ the [whole-weight bound](../higher_lifts_20261211/ORDERED_RELATION_PROOF.md) excludes any pure ordered relation. For $2p\le N$ the distinct Cartan planes detect the class, giving survival under the [Cartan-image hypotheses](../pro_discovery_20261211/CARTAN_IMAGE_THEOREM.md).

## Two adjacent determinants

Keep $c=N-p-2$, $d=2p-N$, $a=\lceil c/2\rceil$ as in the [first invisible calculation](FIRST_INVISIBLE.md). Now **both** $c$ and $d$ may be arbitrary positive integers. The Pfaffian rows $a\le r\le2a-1$ have $2r-c\ge0$ and $m=p-r-3=c+d-1-r\ge0$. The coefficients at even remaining grades $s=0,2,\ldots,2a-2$ are
$$
 M_{r,s}=[x^{r-s}](1+2x)^{2r-c}(1+x)^{c+d-1-r}
 =\sum_{\substack{c-r\le h\le r\\\mathrm{binomial\ convolution}}}
 \binom{2r-c}{r-h}\binom{d+h-1}{d+s-1}.
$$
The second equality uses $x=t/(1-t)$ in the residue. Negative extraction degrees give zero. Pair $h$ with $c-h$ in this sum, retaining a fixed point just once. The change from the paired evaluations at $a\le h\le 2a-1$ to the rows of $M$ is lower triangular with diagonal one.

The pairing evaluates the coefficient $[t^{d+s-1}]$ in $z^{d-1}(z^h+z^{c-h})$ at $z=1+t$, using $z^h$ alone at the fixed point. Before multiplying by $z^{d-1}$, the paired polynomials are monic of increasing degrees $a,\ldots,2a-1$ and reciprocal about $c/2$. For $c=2a$ they have zero constant coefficient. Hence either of the following lists in its respective parity is a unit triangular change of basis, by successive cancellation of the highest degree and its reciprocal partner. The index $i$ runs from zero through $a-1$.
$$
\begin{array}{ll}
c=2a: & z^{a-i}(z-1)^{2i},\\
c=2a-1: & z^{a-1-i}(z+1)(z-1)^{2i}.
\end{array}
$$
After multiplying and substituting, write $b=d+a-1$ and denote these rows by
$$
 E_i=t^{2i}(1+t)^{b-i},\qquad
 O_i=(2+t)t^{2i}(1+t)^{b-i-1}.
$$
Direct differentiation gives
$$
 (2b-t\partial_t)E_i
 =(b-i)t^{2i}(1+t)^{b-i-1}(2+t)=(b-i)O_i .
$$
If $\Delta_c(d)$ denotes the determinant of the original $M$, coefficient extraction therefore gives
$$
 \Delta_{2a-1}(d)
 \prod_{\substack{0\le i<a\\\mathrm{rows}}}(d+a-1-i)
 =
 \Delta_{2a}(d)
 \prod_{\substack{0\le k<a\\\mathrm{columns}}}(d+2a-1-2k).
$$
All factors outside the determinants are positive. It suffices to prove nonvanishing of one of the two determinants for each $d$.

## One odd determinant for each pair

* If $d$ is odd, reduce $E_i$ modulo two and set $l=(d-1)/2$. Then
  $$
  E_i=(1+t^2)^l t^{2i}(1+t)^{a-i}.
  $$
  In the variable $u=t^2$ its even coefficients form $(1+u)^l u^i(1+u)^{\lfloor(a-i)/2\rfloor}$. The polynomials after removing the common factor are a basis of degrees at most $a-1$, by their distinct lowest degrees and unit lowest coefficients.
* If $d$ is even, use $O_i$ modulo two and set $l=(d-2)/2$. Then
  $$
  O_i=t(1+t^2)^l t^{2i}(1+t)^{a-i}.
  $$
  Read the odd coefficients after removing $t$. The same polynomials occur.

In both cases the test reads the coefficients at $u^l,\ldots,u^{l+a-1}$. A nonzero polynomial times $(1+u)^l$ has degree at least $l$, and the degree here is at most $l+a-1$. Thus the tested matrix is invertible modulo two. The adjacent-determinant identity proves **both** determinants nonzero over the rationals. This reduction is only on integer binomial coefficients. No gauge-theory operation is performed in characteristic two.

## The native relation

Let $\alpha$ be the first row of $M^{-1}$. Its last component is nonzero. Indeed delete the last row and first column. If $a=1$ the minor is empty. Otherwise the remaining last column is zero except for the bottom entry one, at $r=s=2a-2$. Removing this row and column gives the empty determinant if $a=2$. For $a\ge3$ subtract two from the remaining grades $r,s$. The result is precisely the matrix for $(c-4,d+2)$, already proved invertible.

With $D_r=r!(r+1)!(r+2)!/2$ the native determinant derivative factor, [the trace identity](RESOLVENT.md) now yields
$$
 \sum_{\substack{a\le r\le2a-1\\\mathrm{Pfaffian\ rows}}}
 \frac{\alpha_r (p-r-3)!}{2^{p-r-3}D_r}
 \hbar^{2a-1-r}R_r
 \equiv \frac{\hbar^{2a-1}}4 S^p
 \pmod{\operatorname{im}(Q_0+\hbar Q_1)}.
$$
Every left-hand row vanishes at finite colour. The elimination cancels the entire remaining-grade columns, including their higher corrections. The exchanges give actual one-second-jet primitives. This proves the order bound. The first possible grade is $a$ by the [path bound](RELATIONS.md#the-path-filtration). Nonvanishing of the last component of $\alpha$ concerns this particular elimination. It does not exclude lower incoming sources outside the displayed rows.

[The exact check](check_all_powers.py) compares direct coefficient extraction, both reciprocal reductions, the derivative identity, the parity proof, the last cofactor and the native rational elimination. The three [prospective cases](PREDICTIONS.md) are recorded as **upper bounds only** while their complete earlier-image tests are open.
