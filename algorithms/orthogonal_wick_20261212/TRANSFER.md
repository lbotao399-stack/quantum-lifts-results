# Exact propagation of orthogonal Pfaffian coefficients

Use the native $H=\operatorname{diag}(1,-1)$, $E=e_{12}$, $F=e_{21}$
and six odd-marker order of
[the original coefficient routine](../structural_uniform_20261204/orthogonal_glueball_first_pair.py).
The scalar letters and $\mathcal T$ are as in [WICK.md](WICK.md).
Let $A_1,A_2,A_3$ be traceless matrices whose rows of coordinates
in $H,E,F$ form $M$. Let $B,C$ be the traceless matrices of odd
coefficients in that same basis, in the order $B_H,B_E,B_F,C_H,C_E,C_F$.
They multiply the odd colour letters from the left. Write $P_s$ for
the original coefficient with order $s$ and $q_s=p-s-3$ double paths.
Explicitly use the formal trace expression
$$
 \exp\left(\frac12\operatorname{Tr}_{2,N}\log
 \left(aI+A_1X+A_2Y+A_3Z+BU+CV+zI(UV-VU)\right)\right).
$$
Here the products between auxiliary and colour matrices mean tensor
products and $a$ is set to one for the coefficient. The displayed
expression is the normalized Pfaffian, by squaring and matching its
constant term. Use the top six-marker coefficient, $[z^{q_s}]$, and
$\det(\partial_M)^s$ at $M=0$. The six markers contribute the sign
$(-1)^{15}$ when moved past the odd colour letters. This prescription
uses ordinary exponential multiplicities and works also beyond the
scalar radix of the old routine. The Pfaffian degree is
$$
 3s+6+q_s=p+2s+3.
$$
Thus $P_s$ is a genuine finite relation if $p+2s+3>N$ and $q_s\ge0$.

Write $P_s^{\rm ord}$ for the ordinary graded-commuting trace image.
It is zero for odd $s$ by skew reversal and odd total length.
For $q_s\ge0$ the exact identity in the full stable ordered space is
$$
\begin{aligned}
 \mathcal T(P_s)
 &=\sum_{\substack{0\le t\le s\\t\ {\rm even}}}
       \hbar^{s-t} C_{s,t}P_t^{\rm ord},\\
 C_{s,t}
 &=\left(\prod_{i=0}^2\frac{(s+i)!}{(t+i)!}\right)
    \frac{q_t!}{q_s!}\left(-\frac12\right)^{s-t}
    [x^{s-t}](1+2x)^{N-2p-t}(1+x)^{q_s},\\
 P_0^{\rm ord}&=\frac{2^{p-5}}{(p-3)!} S^p.
\end{aligned}
$$
Negative powers use the binomial series at zero. The whole ordered
image, including all trace signatures, is retained. This is a transfer
identity for a specific family of relations.

## Wick expansion on plane sets

Prove the generating identity at sufficiently large even $N=2m$.
On a Cartan plane $i$ use $x_i,y_i,z'_i,u_i,v_i$ for the entries of
$X,Y,Z,U,V$, and put $b_i=u_iv_i$, $w=2z$,
$L_i=A_1x_i+A_2y_i+A_3z'_i+Bu_i+Cv_i$. The classical plane factor is
$$
 \det((a+w b_i)I+L_i)=a^2+2aw b_i-\tfrac12\operatorname{tr}(L_i^2).
$$
One may first set $B=C=0$. Indeed for $\det M\ne0$ the term $BU+CV$
is restored by shifting the three scalars by odd multiples of $U,V$.
This is an exact substitution in the Wick formula. The only possible
change in a covariance is killed by
$$
 \frac{a'(U)a'(V)}{a'(X)+\alpha a'(U)+\beta a'(V)}
 =\frac{a'(U)a'(V)}{a'(X)}
$$
for any root $a'$ and odd $\alpha,\beta$. Polynomiality restores the
identity on the full marker space.

Group the Wick expansion of the Pfaffian by connected components on
the set of planes. Every contraction pairs two off-diagonal entries
between the same two planes. Terms on disjoint sets multiply, since
with cross entries set to zero the normalized Pfaffian is the product
of the normalized block Pfaffians. The connected contribution on a
fixed set is a polynomial. Subtract from its full Wick evaluation
the products for all partitions into smaller nonempty sets, and use
induction and the pole cancellation of [WICK.md](WICK.md).

A connected set of $l$ planes with $k$ contractions has $2l-2k$
remaining Pfaffian entries, all diagonal. Each contraction supplies
one denominator of degree one in $x$. With ghost pairs and constants
permitted on diagonal slots, the scalar degree is at most $2l-3k$.
As $k\ge l-1$, only two- and three-plane sets can contribute beyond
the classical factors, and then $k=l-1$. On three planes both
remaining entries are scalar entries. In fact they are both $X$
entries since the degree in $x$ must be nonnegative.

## Two planes

For $i>0$, $j$ positive or negative with $|j|\ne i$, take the root
$e_i-e_j$ with $x_{-j}=-x_j$, $u_{-j}=-u_j$, $v_{-j}=-v_j$.
Write $D_i=(a+w b_i)I+L_i$. The mixed second derivative in this
root and its opposite, with matrices $A_2,A_3$, equals
$$
 -\operatorname{tr}(\operatorname{adj}D_i\, A_2\,
                    \operatorname{adj}D_j\, A_3).
$$
Indeed differentiating the half trace log once gives zero on
off-diagonal directions. Its mixed derivative gives minus one half
of the sum of $\operatorname{tr}(D_i^{-1} A_2D_j^{-1} A_3)$ and
$\operatorname{tr}(D_{-j}^{-1} A_2D_{-i}^{-1} A_3)$. They are equal
by symplectic transpose, since each $A_i$ changes sign. The two
classical plane determinants convert inverses into adjugates.

Take the trace without its overall minus sign and subtract the
expression interchanging $A_2,A_3$. Terms with zero or two $L$'s
cancel by cyclicity and reversal. Using $\operatorname{tr}(HEF)=1$,
$\operatorname{tr}(HFE)=-1$, the linear terms give
$$
\begin{aligned}
 &-(a+w b_i)\operatorname{tr}(A_2 L_j A_3-A_3 L_j A_2)
 -(a+w b_j)\operatorname{tr}(L_i A_2 A_3-L_i A_3 A_2)\\
 &=2\det M\big((a+w b_i)x_j-(a+w b_j)x_i\big).
\end{aligned}
$$
Multiply by $2\hbar(u_i-u_j)(v_i-v_j)/(x_i-x_j)$. As
$(u_i-u_j)(v_i-v_j)b_i=(u_i-u_j)(v_i-v_j)b_j=b_i b_j$,
summing over the two choices of sign of $j$ gives the contribution
for the unordered pair of planes
$$
 D\left(a(b_i+b_j)+w b_i b_j\right),\qquad D=-8\hbar\det M.
$$

## Three planes

A connected triple has scalar degree zero and ghost degree four.
Independent plane sign changes imply it is a sum of the three
$b_i b_j$ terms. To compute one, call the third plane $c$ and put
$x_c=u_c=v_c=0$, keeping $x_i,x_j$ distinct and nonzero with
$x_i\ne -x_j$. This lies off every root wall. All $y,z'$ can be
set to zero. If the tree has $c$ as a leaf, its remaining diagonal
entry on that plane must be $X$ and is zero. For the tree centered
at $c$, use the skew Schur complement to eliminate planes $i,j$.
The remaining Pfaffian on $c$ is a quadratic polynomial in
$aI+K_i+K_j$, where each $K_i$ is quadratic in the entries of
the edge from $i$ to $c$, including its inverse leaf block.
Explicitly, eliminating an invertible skew block $A$ from
$\left(\begin{smallmatrix}A&B\\-B^t&C\end{smallmatrix}\right)$
gives $\operatorname{Pf}(A)\operatorname{Pf}(C+B^t A^{-1} B)$ by
a triangular congruence. The $K$'s here are written after removing
the fixed metric on the central block.

The two independent edges in the mixed quadratic term may be
averaged separately. The mean of $K_i$ times its leaf determinant
is scalar. The contractions are invariant under the full $O(2)$
on the zero central plane, so this mean is the identity there
times an auxiliary matrix. As the central skew block is the fixed
skew metric times that matrix, the latter is symplectically
self-adjoint in dimension two and hence scalar. The linear term in
the central Pfaffian $(a+\lambda)^2$ gives twice $a$ times this
scalar. The two-plane computation gave $D a b_i$, so the weighted
scalar is $D b_i/2$. The mixed quadratic term therefore gives
$2(D b_i/2)(D b_j/2)=D^2 b_i b_j/2$. This determines all three
coefficients by permutation.

## Generating differential and coefficient extraction

Introduce variables $\alpha,\beta$ in the classical product
$$
 \prod_i\left(\alpha+\beta b_i-\tfrac12\operatorname{tr}L_i^2\right).
$$
At $a=1$ apply the following normally ordered exponential and then
set $\alpha=1$, $\beta=4z$.
$$
 :\exp\left[D\left(\partial_\alpha\partial_\beta
                +\frac{\beta}{4}\partial_\beta^2\right)
          +\frac{D^2}{4}\partial_\alpha\partial_\beta^2\right]:
$$
Normal ordering here holds every explicit $\beta$ in the operator
constant during differentiation. Multiaffinity forces the selected
sets of planes to be disjoint. The first operator selects
$b_i+b_j$ on each unordered pair. The second selects
$2(\beta/4)b_i b_j=w b_i b_j$ there. The last selects
$2(D^2/4)b_i b_j$ on a triple for each choice of the two marked
planes. Exponential factorials remove the ordering of identical
components. This proves the generating identity.

At power $D^k$ write $t=s-k$. The remaining scalar degree is $3t$
and the six single markers supply six more letters in $L_i$.
Every quadratic factor in $L_i$ uses one plane. The contributing
classical term therefore has powers
$$
 \beta^{q_t}\alpha^A,\qquad A=m-q_t-(3t+6)/2=(N-2p-t)/2.
$$
Odd $t$ cannot occur. Choose $c$ copies of the first derivative
operator, $b$ of the second, $e$ of the third, with $c+b+2e=k$.
The net $\beta$ exponent drops by $k$. Comparing with the classical
coefficient at $[z^{q_t}]$ gives the ratio
$$
 \frac{q_t!}{q_s!}\,4^{-k}
 \sum_{c+b+2e=k}
 \frac{A(A-1)\cdots(A-c-e+1)}{c!\,e!\,4^e}
 \binom{q_s}{b}4^{-b}.
$$
The sum equals
$$
 [x^k](1+x+x^2/4)^A(1+x/4)^{q_s}
 =4^{-k}[x^k](1+2x)^{N-2p-t}(1+x)^{q_s}.
$$
With $D^k=(-8\hbar)^k\det(M)^k$, the scalar multiplier is now
$(-\hbar/2)^k$. The determinant differential contracts against
$\det(M)^k$ by adjunction in the factorial pairing of monomials.
The three by three Cayley identity gives
$\det(\partial_M)\det(M)^s=s(s+1)(s+2)\det(M)^{s-1}$.
For example equivariance fixes the form of this identity, and
at the identity matrix the six permutations give $s^3+3s^2+2s$.
Iterating supplies the stated factorial product. The formula is
polynomial in $N$ at each fixed grade and hence holds also at odd
$N$ as in [WICK.md](WICK.md).

Finally at scalar grade zero a plane contributes
$1+(4z+2B_H C_H+B_E C_F+B_F C_E)b_i$.
The cube of the odd-marker bilinear has ordered top coefficient
$12$, since three interchanges moving the $C$'s past the $B$'s
and the interchange of $C_E,C_F$ give sign $+1$.
Using $S=2\sum_i b_i$ gives
$$
 \frac{12\binom p3 4^{p-3}}{2^p p!}=\frac{2^{p-5}}{(p-3)!}.
$$

The same transfer derivation works with $2j$ single ghost markers
instead of six and $q_s=p-s-j$. The exponent $A$ is unchanged.
This variant does not assert the same grade-zero normalization.
Products with scalar-independent closed $S$ factors follow by
multiplicativity, with $p$ reduced by the number of these factors.

## Checks against the lower-order calculations

The first-order chain has the opposite sign to the relation image.
The formula gives
$$
 -C_{1,0}P_0^{\rm ord}
 =\frac{3\cdot 2^{p-5}}{(p-4)!}(2N-3p-4)S^p.
$$
For $N=p+5$, $p\ge6$, the third-order elimination gives
$$
\begin{aligned}
 C_{3,0}-C_{3,2}C_{2,0}
 &=-360(p-5)(p-4)(p-3)(p-2)(p^2-7p+9),\\
 -(C_{3,0}-C_{3,2}C_{2,0})P_0^{\rm ord}
 &=\frac{720\cdot2^{p-6}}{(p-6)!}(p-2)(p^2-7p+9)S^p .
\end{aligned}
$$

## Higher first-hit upper bounds

With $N=19$, $p=10$ the first grade-four image of $P_5$ is exactly
$2520 P_4^{\rm ord}$. After cancelling it, the next nonzero ordered
component is
$$
 [\hbar^3]\mathcal T(P_5-2520\hbar P_4)=-385560000 P_2^{\rm ord}.
$$
The latter is nonzero. For instance in the maximal bilinear signature
with no mixed scalar and ghost trace, the scalar generating factor is
the exponential of $-\tfrac14\sum_{ij}\operatorname{tr}(A_i A_j)
\operatorname{Tr}_N(\phi_i\phi_j)$. Its three diagonal quadratic
terms have nonzero determinant-square contraction because the Gram
matrix of $H,E,F$ is nonsingular. The remaining ghost factor is the
nonzero grade-zero coefficient at power $p-2$.
The full seventh-order identity is
$$
\begin{aligned}
 &\mathcal T\left(
 P_7-3528\hbar P_6+\frac{93647232}{17}\hbar^2 P_5
                  -\frac{45555229440}{17}\hbar^3 P_4\right)\\
 &\qquad=-\frac{11614343086080000}{17}\hbar^7 P_0^{\rm ord}.
\end{aligned}
$$
For $N=25$, $p=13$ the identity is
$$
\begin{aligned}
 &\mathcal T\left(
 P_9-16830\hbar P_8+\frac{3591442800}{31}\hbar^2 P_7
       -\frac{10253747750400}{31}\hbar^3 P_6
       +\frac{9147463857100800}{31}\hbar^4 P_5\right)\\
 &\qquad=\frac{37254166882910208000000}{31}\hbar^9 P_0^{\rm ord}.
\end{aligned}
$$
For $N=26$, $p=14$ one obtains
$$
\begin{aligned}
 &\mathcal T\left(
 P_9-26730\hbar P_8+260243280\hbar^2 P_7
       -987222297600\hbar^3 P_6
       +1126028339251200\hbar^4 P_5\right)\\
 &\qquad=1229387507136036864000000\,\hbar^9 P_0^{\rm ord}.
\end{aligned}
$$
Every displayed input has Pfaffian degree greater than $N$. The
kernel construction gives native chains with the indicated pure
endpoints, up to the sign of subtracting the finite relation.
These are upper bounds on first-hit orders. Exact earlier-page
exclusion requires all preceding finite relations.

