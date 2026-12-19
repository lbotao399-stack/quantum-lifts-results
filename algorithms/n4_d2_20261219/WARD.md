# The reverse Taylor identity at arbitrary jet order

In the repository's relative complex the single two-input operation $\bar P_1$ below satisfies

$$
\{Q_0,\bar P_0\}=0,\qquad
\{Q_1,\bar P_0\}=-\{Q_0,\bar P_1\},\qquad
\boxed{\{Q_2,\bar P_0\}=-\{Q_1,\bar P_1\}} .
$$

There is no Taylor-degree cutoff. Braces denote the odd anticommutator. The proof at orders one and two uses the native kernels in [the original calculation](../su3_second_reverse_ward_20261207/second_reverse_ward.py). For the [ordered fan action](../pure_jet_orders_20261205/FANS.md) the same calculation gives $\{Q_n,\bar P_0\}=-\{Q_{n-1},\bar P_1\}$ for every $n\ge1$. The latter assertion concerns that specified action. Identifying it with a physical renormalized operator requires the original comparison hypotheses.

## The line integral

First allow the constant ghost. Use the native odd generating series $\Psi(Z)$ at $Z=(z,\theta)$, with two commuting coordinates $z^+,z^-$ and three anticommuting coordinates in the code order $0,1,2$. Its coefficients are the divided Taylor letters. Use $\Psi_X=\kappa(X,\Psi)$ for a colour test vector $X$, with the supplied invariant pairing $\kappa$. The classical rule is $Q_0\Psi=\tfrac12[\Psi,\Psi]$. Select the reverse shear which lowers the plus degree and inserts flavour 1. With $\eta=\theta_1$ and left odd derivatives,

$$
\bar P_0\Psi(Z)=z^+\partial_\eta\Psi(Z).
$$

This acts on a letter with flavour set $S$ by the sign $(-1)^{\#\{j\in S:j>1\}}$ if the plus degree is positive and $1\notin S$, and gives zero otherwise. The classical identity follows by the derivation rule.

At two arguments put $W_{12}=(\theta_{1,0}-\theta_{2,0})(\theta_{1,2}-\theta_{2,2})$, with vertex first and flavour second. The required two-input rule, extended over all unordered pairs with the native Koszul sign, is

$$
\bar P_1(\Psi_X(Z_1)\Psi_Y(Z_2))
=2 W_{12}\int_0^1 (\partial_-\Psi_{[X,Y]})((1-t)Z_1+tZ_2)\,dt .
$$

Here $\partial_-$ differentiates the output in its second commuting coordinate. For inputs $(a,b,S),(i,j,T)$, the output dotted orders are $(a+i,b+j+1)$. Flavour multiplicities are those of $S,T$ together minus one of each of $0,2$. Invalid multiplicities give zero. The coefficient, with the exterior sign from the displayed product, is

$$
\frac{2(a+i)!(b+j+1)!}{a!b!i!j!}
\int_0^1(1-t)^{a+b+\mathbf1_{1\in S}}t^{i+j+\mathbf1_{1\in T}}\,dt .
$$

The two other flavours are identified by $W_{12}$. The integral with exponents $r,s$ is $r!s!/(r+s+1)!$. This recovers the entire nine- and twelve-slot tables, including their gauge rows. In the rotation convention of those tables a gauge row is minus the pair coefficient with the empty letter first, by invariance of $\kappa$.

## The ordered integral

Label the $n+1$ input colours in path order $X_1,\ldots,X_{n+1}$. For the two distinguished output variations with test colours $X,Y$, use the iterated bracket

$$
T=\kappa([\cdots[[X,X_1],X_2],\ldots,X_{n+1}],Y).
$$

The colour contraction of the positive-order path is $(-1)^n T$. Indeed the first endpoint gives $[X,X_1]$, each middle vertex replaces a carried vector $A$ by $[X_j,A]$, and the last pairing uses $[Y,X_{n+1}]$. Expand the ordered exterior differences with $u_i=\eta_i-\eta_{i+1}$, $U=u_1\cdots u_n$ and $W=W_{12}\cdots W_{n,n+1}$. Their product in native flavour order is $(-1)^n WU$. Swapping two input labels changes the sign of the product of the three incidence determinants and the sign of the two odd inputs. These signs cancel.

Use $a,b$ as the two lists of barycentric weights on the inputs, each nonnegative with total one. Write $Z_a,Z_b$ for the corresponding affine combinations. Let $F$ be the ordered product of the two output superfields at those arguments, tested by the indicated colour operation. Dotted derivatives on the two outputs are denoted $p_+,p_-$ and $q_+,q_-$. Write $\Omega=p_+q_--p_-q_+$. Derivatives commute with evaluation when applied to the output fields before substitution. Each labelled path contributes the following integrand, with $T$ understood in $F$,

$$
(-1)^{n+1}2^n WU\,\Omega^n F(Z_a,Z_b),
\qquad a_i b_{i+1}\ge a_{i+1} b_i\quad (1\le i\le n).
$$

Integrate in the product of the two ordinary coordinate simplexes, omitting one redundant barycentric coordinate on each. With labelled output variations one takes every input order. Equivalently, on the unpolarized product one takes each path modulo reversal, as in the native code. At $n=0$ the polarized colour coefficient is $-T=\kappa(X_1,[X,Y])$.

At $n=1$ the domain is $0\le a_2\le b_2\le1$. For an undifferentiated first input and second input of total dotted degree $m$, distributing $k$ derivatives to the first output gives the relative weight

$$
2\int_0^1 b_2^{m-k}\,db_2\int_0^{b_2} a_2^k\,da_2
=\frac{2}{(m+2)(k+1)} .
$$

Translation gives the general first-input rule. At $n=2$ the four native variables obey $0\le t_i\le1$, $t_3+t_4\le1$. The code's two endpoint arrays are exactly

$$
\begin{aligned}
a&=(1-t_1+t_1(1-t_2)(1-t_3),\ t_1t_2(1-t_3),\ t_1t_3),\\
b&=((1-t_2)t_4,\ t_2t_4,\ 1-t_4).
\end{aligned}
$$

The absolute Jacobian in $(a_2,a_3,b_1,b_2)$ is $t_1t_2t_4$. In the interior the inverse is

$$
t_4=b_1+b_2,\quad t_2=b_2/t_4,\quad
t_1=a_3+a_2/t_2,\quad t_3=a_3/t_1 .
$$

Thus $t_1\le1$ and $t_3+t_4\le1$ are precisely the two ordered inequalities. The constant two-loop coefficient is

$$
-4\int_0^1t_1\,dt_1\int_0^1t_2\,dt_2
\int_0^1 t_4(1-t_4)\,dt_4=-\frac16 .
$$

For general $n$, let $s_i=t_{2i-1}$ and $v_i=t_{2i}$ denote the native interval variables, with $s_n+v_n\le1$. Use the cumulative weights $B_i=b_1+\cdots+b_i$. The right endpoints in [routes](../pure_jet_orders_20261205/fan_moments.py) give $B_n=v_n$, $b_i=v_{i-1}B_i$ for $2\le i\le n$, and $b_{n+1}=1-v_n$. At fixed $b$ introduce the nonnegative differences

$$
x_i=B_i\left(\frac{a_i}{b_i}-\frac{a_{i+1}}{b_{i+1}}\right)
\quad(1\le i\le n),\qquad
x_{n+1}=\frac{a_{n+1}}{b_{n+1}} .
$$

They total one by telescoping. The left endpoints give
$$
x_i=s_1\cdots s_{i-1}(1-s_i)\quad(i<n),\qquad
x_{n+1}=s_1\cdots s_n/b_{n+1},\qquad
x_n=s_1\cdots s_{n-1}(1-s_n/b_{n+1}).
$$

Conversely $a_i/b_i=x_i/B_i+\cdots+x_{n+1}/B_{n+1}$. These triangular substitutions cover the interior bijectively. Their absolute Jacobians for $v\mapsto b$, $s\mapsto x$ and $x\mapsto a$ at fixed $b$ are respectively

$$
v_n^{n-1}\prod_{i=1}^{n-1}(1-v_i)^{i-1},
\qquad \frac{1}{b_{n+1}}\prod_{i=1}^{n-1}s_i^{n-i},
\qquad \prod_{i=2}^{n+1}\frac{b_i}{B_i}
=b_{n+1}\prod_{i=1}^{n-1}v_i .
$$

Their product is the original fan measure. In particular the $(n+1)!$ orders of $a_i/b_i$ partition the two simplexes up to measure zero, giving volume $1/((n!)^3(n+1))$ for each path.

## The boundary calculation

Write $c_n=(-1)^{n+1}2^n$ for the factor just derived. For any list of commuting scalars $h_i$, take $N_i$ to be the coefficient of $h_i$ in the contraction of $U$,

$$
\sum_{\substack{1\le i\le n+1\\\mathrm{vertices}}}N_i h_i
=\sum_{\substack{1\le j\le n\\\mathrm{edges}}}
(-1)^{j-1}(h_j-h_{j+1})u_1\cdots\widehat u_j\cdots u_n.
$$

The hat omits that factor. The $N_i$ total zero. Substituting $\eta_i$ on the **right** gives $n(-1)^{n-1}U$, by moving the restored $u_j$ past the remaining $n-j$ factors. Multiplication by $W$ identifies the other two odd coordinates at every vertex.

The input shear acts as minus the external odd derivative on the kernel, since it crosses the odd $Q_n$. The output shear differentiates the two superfields. Terms where the derivatives pass through $p_+,q_+$ cancel their input counterparts, except for differentiating the two affine plus coordinates inside the shear. Thus the integrand of $\{Q_n,\bar P_0\}$ is

$$
\begin{aligned}
&-c_n W\Omega^n
 \left(\sum_{\substack{1\le i\le n+1\\\mathrm{vertices}}}N_i z_i^+\right) F
 +(-1)^n c_n WU n\Omega^{n-1}
 (q_-\partial_{\eta_a}-p_-\partial_{\eta_b})F\\
&=-c_n W\Omega^{n-1}
 \sum_{\substack{1\le i\le n+1\\\mathrm{vertices}}}
 N_i(q_-\partial_{a_i}-p_-\partial_{b_i})F .
\end{aligned}
$$

Here $\eta_a,\eta_b$ are the interpolated odd arguments. The last equality follows from the two contraction identities and $q_- p_- -p_- q_-=0$. The vector field is tangent to both affine hyperplanes. The identity holds coefficientwise on polynomials.

At order two the vector is $(u_2,-u_1-u_2,u_1)$. The four outward fluxes below include the sign in the last display. In every row evaluate $F$ on the indicated facet. The common factor is $4W\Omega\,dr\,ds\,dt$ with $0\le r\le s\le1$ and $0\le t\le1$. On an internal facet write $\eta_t=(1-t)\eta_i+t\eta_{i+1}$ for the collapsed edge.

| Facet | $a$ | $b$ | Coefficient of $F$ |
|---|---|---|---|
| $a_3=0$ | $(1-r,r,0)$ | $((1-t)(1-s),(1-t)s,t)$ | $-u_1(1-t)q_-$ |
| $b_1=0$ | $(t,(1-t)(1-r),(1-t)r)$ | $(0,1-s,s)$ | $u_2(1-t)p_-$ |
| $a_1b_2=a_2b_1$ | $((1-r)(1-t),(1-r)t,r)$ | $((1-s)(1-t),(1-s)t,s)$ | $-(\eta_t-\eta_3)((1-r)p_-+(1-s)q_-)$ |
| $a_2b_3=a_3b_2$ | $(1-r,r(1-t),rt)$ | $(1-s,s(1-t),st)$ | $(\eta_1-\eta_t)(rp_-+sq_-)$ |

For example on the third row, put $a_1+a_2=1-r$, $b_1+b_2=1-s$. If $x=a_2/(1-r)$, $y=b_2/(1-s)$, the inequality is $x\le y$. The coordinate density is $(1-r)(1-s)$. Differentiating $x-y$ on the vector field and multiplying by this density gives the displayed coefficient at $x=y=t$. The same cancellation of the two denominators works on every internal facet.

For completeness, the signs of the four terms from $\{Q_{n-1},\bar P_1\}$ follow directly from ordered slots.

* At an internal equality merge vertices $i,i+1$ with common fraction $t$. Denote the merged barycentric entries by $A=a_i+a_{i+1}$, $B=b_i+b_{i+1}$ and the product of the remaining odd differences after interpolation by $U'$. The contraction $(1-t)N_i-tN_{i+1}=(-1)^{i-1}U'$ gives flux $c_n(-1)^{i-1}U'(A p_-+B q_-)$ after removing $W\Omega^{n-1}$. In $Q_{n-1}\bar P_1$ the new odd field passes $i-1$ odd fields. The bracket $[X_i,X_{i+1}]$ expands into the difference of the two orders by Jacobi. The derivative on the merged vertex gives $A p_-+B q_-$. The coefficient is $2c_{n-1}(-1)^{i-1}$ in the displayed order, and $2c_{n-1}=-c_n$.
* At $a_{n+1}=0$, write $b_{n+1}=t$ and divide the remaining $b$ entries by $1-t$. The flux is $c_n(-1)^n u_1\cdots u_{n-1}(1-t)^{n-1}q_-$. In $\bar P_1 Q_{n-1}$ combine the right output with the last input. Crossing the $n-1$ odd differences and restoring output order gives $(-1)^{n-1}(-1)$. Invariance carries the final bracket to the right end of $T$. Each of the $n-1$ dotted determinants contributes $1-t$. The coefficient is $2c_{n-1}(-1)^n$.
* At $b_1=0$, put $a_1=t$. The flux is $-c_n u_2\cdots u_n(1-t)^{n-1}p_-$. Bring the last $n$ inputs to the front, cross their $n-1$ odd differences, and move the untouched first input across one output. This gives $(-1)^n(-1)^{n-1}(-1)=1$. The bracket at the left end has the reverse order $[X_1,X]$. Thus the coefficient is $-2c_{n-1}$.

These are all codimension-one faces. Vanishing of an intermediate coordinate forces either another coordinate to vanish or an endpoint face. If $\bar P_1$ consumes both outputs of $Q_{n-1}$ for $n>1$, its two output derivatives are multiples of the same derivative on one interpolated field. Their determinant vanishes. For $n=1$ the coincident odd differences in $W_{12}$ vanish. Disjoint insertions cancel by odd parity. This proves the identities on the unrestricted series.

## Relative complex, nilpotence and the page map

Only $Q_0$ can produce a constant ghost. On a polynomial in positive jets its constant-ghost part is simultaneous infinitesimal gauge rotation. The operations preserve invariants, so the identities restrict to the relative complex. All maps act on actual colour polynomials and preserve every finite-colour equality.

There is also a direct nilpotence check. Write $Q$ for the formal fan sum with parameter $\hbar$. The coefficient of $\hbar^r$ in $Q^2$ is the sum of the ordered composites at total order $r$. At order zero it vanishes by Jacobi. If all earlier coefficients vanish, its commutator with $\bar P_0$ is zero by $[Q^2,\bar P_0+\hbar\bar P_1]=0$. The same holds for every reverse shear by covariance. Disjoint pairs of insertions cancel, so the maximum number of active input letters is $r+1$.

For clarity, the generation argument needs only the tensor-power form of Schur–Weyl duality for two even and three odd Taylor slots. At fixed total degree a product of $k$ letters is a quotient of tensor products of $k$ graded symmetric powers, allowing degree zero. Polarizing, the permutation module on assignments of slots to the $k$ letters is a sum of row permutation modules with at most $k$ rows. Young's rule gives only diagrams with at most $k$ rows. Colour contractions and graded symmetrization commute with the Taylor action. In a covariant diagram the highest weight in the dotted-first order has odd entries equal to the first three column heights below row two, with zero for a shorter column. The simple covariant summand is generated from that weight by even lowerings and reverse shears. This uses the ordinary semisimple decomposition of tensor powers of the natural superspace into covariant Schur modules, without any semisimplicity assumption on arbitrary supermodules.

For $k\le r+1$ each such odd entry is at most $r-1$. The order-$r$ composite consumes $r$ of each flavour. It therefore vanishes on the highest vectors, hence on their even rotations and all reverse descendants. By the active-input bound this proves vanishing on every product. In particular

$$
Q_0 Q_1+Q_1 Q_0=0,\qquad Q_0 Q_2+Q_2 Q_0=-Q_1^2 .
$$

The same argument on the difference of two candidate $Q_2$ operators of arity at most three and the specified charges shows uniqueness once the two lower operations, the line operation and all the reverse identities are fixed.

For $Q_0 O_0=0$ and $Q_1 O_0+Q_0 O_1=0$ the transformed chain starts with $\bar P_0 O_0,\bar P_1 O_0+\bar P_0 O_1$. Its second residual is

$$
Q_2\bar P_0 O_0+Q_1(\bar P_1 O_0+\bar P_0 O_1)
=-\bar P_0(Q_2 O_0+Q_1 O_1)-Q_0\bar P_1 O_1 .
$$

This holds for every homogeneous correction. The filtered anticommutator also transports boundaries. Together with the forward shears (a shift of the dotted arguments by odd coordinates, identified across each edge by its three odd differences) it gives the Taylor selection rule on each page. For the forward shears the two endpoint displacements agree on the odd diagonal, and dotted derivatives commute with the shifts.

In particular the first two rows of a target of $d_2$ must both have length at least five. The source highest weight needs two of each odd flavour, hence two full rows of length three below the first two. The first two source rows each gain two boxes and those two full rows disappear. This is a necessary condition on the induced map. Neither the nonzero coefficient $-1/6$ nor the selection rule alone certifies a lift.
