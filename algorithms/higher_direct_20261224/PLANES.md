# Carrying a delayed image to a larger orthogonal group

[Examples](README.md) · [Direct coefficient](DIRECT.md) · [Rational checks](planes.py)

Use the [terminal complex](../so_d4_20261220/PROOF.md#terminal-complex), [paired resolvent](../orthogonal_descent_20261219/RESOLVENT.md#native-determinant-extraction) and [marked paths](../power_rule_20261220/MARKED.md#marked-rows), under their stated formal hypotheses. In defining dimension $N$ let $S=\operatorname{Tr}_N(LM)$ for the divided first ghost jets $L=\lambda_+$ and $M=\lambda_-$. Fix an integer $N/2<p<N-2$ with $N\ge9$. Write $c=N-p-2$ and $d=2p-N$. A finite identity at grade $j$ in the pure calculation has $j$ copies of each flavour and dotted counts $p-j,p-j$.

## Two new slots per free plane

Take $k\ge0$. In dimension $N+2k$, keep $p$ unchanged. Use the same pencil $P$ with scalar marker matrix $X$, column order $H,E,F$, six single markers $\eta_H,\eta_E,\eta_F,\xi_H,\xi_E,\xi_F$, mixed marker $t$ and marked path $\rho(U_HLM-MLU_H)/2$. Write $W_{j,w}^{(k)}$ for the coefficient of the six single markers in this order, $\rho^w t^m$ with $m=p-j-3-w$, and use
$$
 \det(\partial_X)^j\partial_{1E}^{\,k}\partial_{1F}^{\,k}
 \quad\text{at }X=0,\qquad v=1.
$$
The two extra derivatives select the first scalar $\Phi=x_1$. There is no change of trace or of jet factorials. At $k=0$ these are precisely the original rows. For $0\le w\le j$ and $m,\delta=2j-c-w\ge0$ the pencil degree is
$$
 3j+2k+6+m=N+2k+1+\delta .
$$
Every selected coefficient is a finite-colour identity.

For the transposed determinant calculation set
$$
 D_{j,k}=\frac{j!(j+1)!(j+2k+2)!}{(2k+2)!}.
$$
Multiplication by $\det X$ is adjoint to $\det(\partial_X)$ in the ordinary derivative pairing at zero. For $j>0$,
$$
 \det(\partial_X)\left((\det X)^j X_{1E}^kX_{1F}^k\right)
 =j(j+1)(j+2+2k)(\det X)^{j-1}X_{1E}^kX_{1F}^k .
$$
The term without a hit on the extra monomial is the ordinary Cayley identity. At most one derivative hits that monomial. The two-row complementary derivative on $(\det X)^j$ gives $j(j+1)(\det X)^{j-1}$ times the signed remaining entry by the two-row minor identity, or by differentiating the determinant twice. Cofactor signs cancel. Euler differentiation on the monomial gives $2k$. Thus the pairing of $j-s$ determinant factors contributes $D_{j,k}/D_{s,k}$.

## The same elimination in every larger dimension

Use the spectral variable $u$ of the [marked residue](../power_rule_20261220/MARKED.md#full-columns-and-the-native-primitive). In its notation $H(u)=v'P(v)$ with the six single markers, no extra paths, $v=u+2\hbar(\det X)a$, and $b$ is the shifted even variation of the $H$ column divided by $u^2a$. Here $\hbar$ is the relative supercharge parameter. In dimension $N+2k$ define the same remaining columns with the two new derivatives,
$$
 C_{s,i}^{(k)}
 =\frac{\det(\partial_X)^s\partial_{1E}^{\,k}\partial_{1F}^{\,k}}{D_{s,k}}
 [u^{-1}\eta_H\eta_E\eta_F\xi_H\xi_E\xi_F]\,
 H(u)a^{p-s-3}u^{d+s-1}b^i\big|_{X=0}.
$$
The exponent of $u$ still uses $d=2p-N$ because the residue starts with $v^\delta$ and the mixed count $m$ is unchanged. The series $H(u)$ starts at $u^{N+2k}$. Its parity is $(-1)^N$. Thus odd $s$ again vanish. The shifted variation starts at two $H$ slots and the extra derivatives use neither of them. The cutoff $2i\le s$ is unchanged. In these columns all powers of $a$ in the denominators cancel.

For $x=\hbar(\det X)a/u$, the original residue and the new derivative pairing now give, modulo the **whole** stable terminal equations,
$$
 \frac{w!m!}{2^m D_{j,k}}W_{j,w}^{(k)}
 \equiv
 \sum_{\substack{0\le s\le j,\ s\ \mathrm{even}\\
                    0\le 2i\le s,\ s+i\le p-3\\
                    \mathrm{remaining\ columns}}}
 \hbar^{j-s} C_{s,i}^{(k)}
 [x^{j-s}b^i]\,(1+2x)^\delta(1+x)^m(b-x-2x^2/3)^w . \tag{1}
$$
The coefficient matrix is independent of $k$. No equality of finite-rank cohomologies has been assumed.

Suppose a row vector has product $(1,0,\ldots,0)$ with this matrix, first column $(s,i)=(0,0)$, and uses grades through $r$. Multiply each row of (1) by its entry and $\hbar^{r-j}$. Subtract $\hbar^r C_{0,0}^{(k)}$ from the sum. At each grade take the [symmetric sorting primitive](../so_d4_20261220/PROOF.md#corrections-and-the-page-quotient) of the remainder and subtract its $Q_0+\hbar Q_1$ variation. This gives a specified finite chain. Indeed the leading ordered remainder vanishes by (1) and stable freeness, and the primitive lowers length by one. On finite specialization all $W$ terms vanish, giving residual $-C_{0,0}^{(k)}$ at order $r$ modulo $Q_0$. Every source and correction has one second jet. Bare $Q_j$ for $j\ge2$ cannot act there since $j+2<3j$. The target has only first jets, so it has no outgoing differential.

## The surviving coefficient

At $s=i=0$ only $X_{1E},X_{1F}$ occur. Here $\det X=0$ and $v=u$. There is no quantum correction in this column since only one scalar flavour occurs. At $k=0$ the six-marker determinant gives $C_{0,0}^{(0)}=S^p/4$.

Restrict to a single free plane plus $SO(N+2k-2)$, for $k>0$. Let $t_c$ be its scalar coordinate with eigenvalues $t_c,-t_c$, and initially discard all other free letters. The plane in the Pfaffian contributes
$$
 u^2-X_{1E}X_{1F}t_c^2 .
$$
There are no free gauginos in the extracted coefficient, so $a$ stays in the retained block. Taking the two exceptional derivatives gives
$$
 [t_c^2]\,C_{0,0}^{(k)}=-k^2 C_{0,0}^{(k-1)}. \tag{2}
$$
The [filtered restriction](../centralizer_20261222/RANK.md) acts by ordinary substitution on the leading page and commutes with each page differential. The free letters have zero differential and cannot occur on an active colour edge, so extracting their coefficients also commutes with all page operations. Iterating (2) gives $(-1)^k(k!)^2 S^p/4$ on $SO(N)$.

In particular, if $S^p$ first receives a differential of order $r$ and the combination in (1) works at that order, the larger targets also first receive order $r$. Write $V$ for the leading primitive just constructed. For $q\ge r+1$ use the [marked product](../centralizer_20261222/CHAIN.md#marked-multiplication) with $q$ copies of the closed quadratic translate $D$. The leading polynomial is $D^qV$ and the induced image is $-[D^q C_{0,0}^{(k)}]$. In the last plane retain also the field-strength coordinate $f_c$. Its contribution to $D$ is $2t_c f_c$ after setting the other free letters to zero. For $k\ge1$ equation (2) gives
$$
 [t_c^{q+2} f_c^q]\,d_r[D^qV]=2^q k^2[C_{0,0}^{(k-1)}]\ne0 .
$$
This is a test after **all** earlier images, since any earlier image would restrict to one. A trivial source on page $r$ would have trivial image there. The chain therefore certifies both endpoints. On the same leading representatives the [direct calculation](DIRECT.md) proves the necessity of $Q_r$ for closure independently of the earlier corrections.

## Unbounded orders without a minimality assumption on (1)

Let $a=\lceil c/2\rceil$ now denote the lower order bound. The [unmarked elimination](../orthogonal_descent_20261219/ALL_POWERS.md) uses $w=0$ at grades $a,\ldots,2a-1$. By (1) it works for every $k$. Let $r_k$ be the **actual first** incoming order of $C_{0,0}^{(k)}$. This target is classically nonzero by (2) and the original power bound. Equation (2), the full earlier-image quotient and the unmarked elimination give
$$
 a\le r_0\le r_1\le\cdots\le r_a\le 2a-1 .
$$
There are $a+1$ entries and only $a$ available integers. Some $1\le k\le a$ has $r_k=r_{k-1}$. Take any incoming primitive of order $r_k$ with target $-C_{0,0}^{(k)}$ on that page. Its Taylor excess over the length is one, including all earlier corrections, so the [direct proof](DIRECT.md) still applies even when the primitive uses different rows. The preceding free-plane test proves the product image nonzero at precisely $r_k$.

For instance take $a\ge3$, $c=2a-1$, $d=1$, so $N=4a+3$ and $p=2a+2$. One obtains a necessary direct term of order in $[a,2a-1]$ in defining dimension at most $6a+3$. With $q=r_k+1$ its level satisfies
$$
 j=6p+4k+8q\le 32a+12 .
$$
This gives unbounded orders with a linear bound on level and dimension. It does not specify every integer in the interval.
