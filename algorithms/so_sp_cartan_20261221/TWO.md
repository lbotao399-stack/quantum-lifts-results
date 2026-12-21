# Two fixed Cartan axes in all degrees

Take the compact groups $SO(2n+1)$ and $Sp(n)$, $n\ge3$, with the [paired coordinate axes](../so7_sp3_protected_pairings/README.md). Let $A$ be the Cartan block of the adjoint action as in the [three-direction calculation](THREE.md). For arbitrary real Cartan coordinates $x,y$ and all nonnegative integer powers $a,b$ the two Haar averages of

$$
(x^{\mathsf T}A e_1)^a (y^{\mathsf T} A e_2)^b
$$

are equal. Here $e_1,e_2$ select distinct columns. This proves equality of every joint moment of those columns by polarisation. Odd powers vanish by their independent Weyl sign reversals.

## Remove the first column

In the orthogonal group the first column of $A$ is obtained from a random oriented real two-frame. In the symplectic group it is obtained from a random quaternionic unit vector. Remove that plane or quaternionic line. Conditional on it, the remaining frame is Haar in the complement.

For one column at rank $m$ and coordinates $y$, use a real Gaussian pair of columns in dimension $2m+1$, or a quaternionic Gaussian column with $m$ entries. Each real entry in the first construction has variance one. Each complex entry in the second has mean squared modulus one. These are integration variables. Dividing by the oriented-frame area or the squared quaternionic length gives precisely the [matrix entry](THREE.md#the-three-orientation-patterns).

For each real two-by-two block with columns $p,q$, write

$$
t_i=(|p|^2+|q|^2)/2,\qquad
v_i=((|p|^2-|q|^2)/2,p\cdot q),\qquad d_i=\det(p,q).
$$

For each quaternionic entry with complex coordinates $\alpha,\beta$ use

$$
t_i=|\alpha|^2+|\beta|^2,\qquad
v_i=(2\operatorname{Re}(\alpha\beta),2\operatorname{Im}(\alpha\beta)),\qquad
d_i=|\alpha|^2-|\beta|^2 .
$$

In either case the Gaussian integral with scalar arguments $u,w$ and two-vector argument $v$ is

$$
\mathbb E e^{u t_i+v\cdot v_i+w d_i}
=\frac{1}{(1-u)^2-|v|^2-w^2}.
$$

Indeed the four real coordinates, scaled to unit variance, have a quadratic matrix with eigenvalues $u\pm\sqrt{|v|^2+w^2}$, each twice. The one extra real row has $d_0=0$ and contributes $((1-u)^2-|v|^2)^{-1/2}$.

Write $L$ for the area in the first construction and the squared length in the second. It is independent of the normalised frame. For every nonnegative integer $k$,

$$
\mathbb E L^k=\frac{\Gamma(2m+k)}{\Gamma(2m)} .
$$

The real calculation uses the product of two independent chi variables in dimensions $2m+1,2m$ and the gamma duplication identity. The quaternionic calculation uses the sum of $2m$ independent unit-mean exponentials. Thus the moment of order $b$ for one column is

$$
\frac{b!\,\Gamma(2m)}{\Gamma(2m+b)}
[s^b]\prod_{\substack{i=1,\ldots,m\\\text{Cartan axes}}}(1-s^2y_i^2)^{-1}.
$$

Here $[s^b]$ extracts a series coefficient. Apply this formula at $m=n-1$ to the compression of the second Cartan element to the complement of the first column. The product is the reciprocal determinant of the compressed $1-s H$, with $H$ the Hermitian Cartan matrix of eigenvalues $\pm y_i$ and one additional zero in the orthogonal case.

## Compression and moments

Let $U$ be the unnormalised two real columns or the unnormalised complex pair consisting of the first column and its symplectic conjugate. Then $\det(U^\dagger U)=L^2$. The block determinant formula gives

$$
\frac1{\det((1-sH)|_{\rm compressed})}
=\frac1{\det(1-sH)}
\frac{L^2}{\det\big(U^\dagger(1-sH)^{-1} U\big)} .
$$

Write $c_i=1/(1-s^2y_i^2)$ and $b_i=s y_i c_i$, with $c_0=1,b_0=0$ for the extra row. For a coefficient list $f$ use $t(f),v(f),d(f)$ for the weighted sums of $t_i,v_i,d_i$ over the independent row blocks with weights $f_i$. In the real group the two-by-two matrix has scalar part $t(c)$, symmetric traceless part $v(c)$ and imaginary skew part with coordinate $d(b)$. In the symplectic group the real scalar part is $t(c)$ and the three traceless Hermitian coordinates are $v(b),d(b)$ up to fixed orthogonal signs. Hence its determinant is respectively

$$
t(c)^2-|v(c)|^2-d(b)^2,\qquad
t(c)^2-|v(b)|^2-d(b)^2 .
$$

Denote the relevant determinant by $D(s)$. The quotient $D(s)/L^2$ has constant term one and is even. Through degree $b=2m$ its inverse is

$$
\sum_{\substack{k=0,\ldots,m\\\text{binomial expansion}}}
(-1)^k {m+1\choose k+1}\big(D(s)/L^2\big)^k .
$$

Both $D(s)/L^2$ and $d(x)/L$ depend only on the normalised frame. For each summand the required expectation is therefore

$$
\mathbb E\left[(d(x)/L)^a (D(s)/L^2)^k\right]
=\frac{\Gamma(2n)}{\Gamma(2n+a+2k)}
\mathbb E[d(x)^a D(s)^k] .
$$

## Angular substitution

Use $z$ as the source for $d(x)$, $u$ for $t(c)$, $w$ for $d(b)$ and a transverse source of squared length $\rho$ for the two entries of $v(c)$ or $v(b)$. The Gaussian formulas give

$$
\begin{aligned}
SO:\quad&
\frac{1}{\sqrt{(1-u)^2-\rho}}
\prod_{\substack{i=1,\ldots,n\\\text{Cartan planes}}}
\frac{1}{1-2u c_i+(u^2-\rho)c_i^2-(z x_i+w b_i)^2},\\
Sp:\quad&
\prod_{\substack{i=1,\ldots,n\\\text{quaternionic rows}}}
\frac{1}{1-(2u-\rho)c_i+(u^2-\rho)c_i^2-(z x_i+w b_i)^2}.
\end{aligned}
$$

The second denominator uses $c_i^2-b_i^2=c_i$. To recover $D(s)^k$, apply the $k$-th power of $\partial_u^2-\Delta_v-\partial_w^2$, where $\Delta_v$ differentiates the two transverse source coordinates. Set these sources to zero and take $a![z^a]$.

Continue the two transverse variables to imaginary arguments. The first two terms of this differential operator become the real three-dimensional Laplacian. On a sphere of radius $R<1$, $\rho=u^2-R^2$ and the angular average has measure $du/(2R)$ on $[-R,R]$ after integration over the azimuth. In the symplectic integral substitute

$$
\xi=u-\tfrac12(u^2-R^2),\qquad
d\xi=(1-u)\,du,\qquad
1-2\xi+R^2=(1-u)^2 .
$$

The endpoints are fixed. Every denominator becomes the orthogonal one at $\xi$, while $du=d\xi/\sqrt{1-2\xi+R^2}$ supplies exactly the extra real row. The equality holds near zero in the remaining sources. On the sphere the coefficient of $R^{2j}$ in the mean is the $j$-th Laplacian at zero divided by $(2j+1)!$, by integrating the Taylor series. Thus every required power, including all $w$ derivatives, agrees. This proves the identity in every degree.

## Independent checks

[conditional.py](conditional.py) implements the expansion with $\rho=4r$ as a series variable. The transverse Laplacian to power $h$ contributes $(h!)^2[r^h]$. [frames.py](frames.py) uses two different integrations.

* In the real group expose columns one and three first. Project the two skew images of these vectors to their common complement. Conditional on these columns integrate column four on a sphere of dimension $2n-3$ and column two on a sphere of dimension $2n-2$ in that order. These are sphere dimensions, one less than their ambient dimensions. Products of $2k$ real coordinates on the unit sphere in dimension $D$ give the Gaussian pairings divided by $D(D+2)\cdots(D+2k-2)$. To contract the first and third columns, substitute the third Gaussian vector plus a scalar times the first for the third argument. Its term of degree $2k$ in that scalar has coefficient multiplier $(-1)^k(2k-1)!!$ from the removed rank-one covariance. The remaining Gaussian contractions use the same sphere denominators.
* In the symplectic group expose the first complex column. Insert the orthogonal projector off the column and its symplectic conjugate after every factor of the second diagonal matrix. The permutation formula for complex sphere moments uses a trace for each cycle and denominator $(2n-2)(2n-1)\cdots(2n-3+b)$. Integrating first-column phases discards monomials with unequal holomorphic and antiholomorphic exponents. If the remaining occupations are $k_i$ and their total is $k$, the factor is $\Gamma(2n)\prod_{\substack{i=1,\ldots,2n\\\text{complex coordinates}}}k_i!/\Gamma(2n+k)$.

The [record](receipt.txt) gives all four results for each prospective pairing. The degree-two, four and six controls use the fundamental tensor method of [three.py](three.py) as well.
