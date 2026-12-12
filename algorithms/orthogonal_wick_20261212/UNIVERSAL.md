# Uniform finite upper bound from the Pfaffian family

Let $d=N-p\ge5$, $p>d$, and let
$$
 n=\left\lfloor\frac{d-3}{2}\right\rfloor,\qquad
 \delta=2n+4-d\in\{0,1\}.
$$
In the relative jet model the pure target $S^p$ is hit by order
$$
 r=2n+1=\begin{cases}d-2& d\text{ odd},\\d-3& d\text{ even}.\end{cases}
$$
This statement is an upper bound. It is independent of any
classification of earlier sources.

Take the six-marker Pfaffian coefficients of [TRANSFER.md](TRANSFER.md)
at grades $s=n+1+i$, $0\le i\le n$. All are finite identities, since
$2s+3\ge2n+5>d$. Their mixed-path counts satisfy
$p-s-3\ge p-2n-4\ge0$. At the common order $r$ use $\hbar^{r-s}P_s$.
Every possible ordered term is then a multiple of
$\hbar^{r-2j} P_{2j}^{\rm ord}$ with $0\le j\le n$.
It suffices to prove the coefficient matrix invertible even if
some ordered terms could be dependent.

The factorials and powers of $-1/2$ in the transfer identity are
products of nonzero row and column factors. After removing them
the entries are
$$
 [x^{s-2j}](1+2x)^{d-p-2j}(1+x)^{p-s-3}.
$$
In the coefficient residue substitute $x=u/(1-2u)$. The differential
adds $(1-2u)^{-2}$, the inverse power of $x$ adds
$(1-2u)^{s-2j+1}$, and the remaining factors add
$(1-2u)^{p+2j-d-(p-s-3)}$. The resulting exponent is
$2s+2-d=2i+\delta$. Replace $u$ by $-u$, removing the row sign
$(-1)^s$. The entry becomes
$$
 [u^{n+1+i-2j}](1+2u)^{2i+\delta}(1+u)^{p-n-4-i}.
$$
All coefficients with negative index mean zero.

The crucial row operation follows by writing this last expression
as the constant term
$$
 [u^0]\,
 u^{2j-n-1}(1+2u)^\delta(1+u)^{p-n-4}
 \left(\frac{(1+2u)^2}{u(1+u)}\right)^i.
$$
The parenthesis is $4+1/(u(1+u))$. Replace row $i$ by the sum
of the original rows $b=0,\ldots,i$ with coefficients
$\binom ib(-4)^{i-b}$. This is unit lower triangular. The new matrix is
$$
 [u^{n+1+i-2j}](1+u)^{p-n-4-i}(1+2u)^\delta .
$$

For a direct determinant proof, use time running from $0$ to
$p-n-4+\delta$. A path at each step moves horizontally or raises
its height by one. Every edge has weight one except that for
$\delta=1$ the up-step at the last time has weight two.
Row $i$ starts at time $i$ and height $-n-1-i$. Column $j$ ends
at the final time at height $-2j$. The total weight of paths
between these endpoints is precisely the displayed entry.

In the determinant expansion any intersecting family cancels by
exchanging two tails at the first intersection, choosing the
lexicographically first meeting pair there. This preserves weight
and reverses the permutation sign. Earlier sources are strictly
higher when each later source starts. The allowed steps cannot
reverse their order without a common vertex. Only the identity
permutation can survive. It has a vertex-disjoint family. Path $i$
takes its first $n+1-i$ steps upward and all remaining steps
horizontally. The time available suffices since
$p-n-4+\delta\ge n+1$. During their common rising interval the
heights of consecutive paths differ by two. They reach their
respective final heights simultaneously at time $n+1$.
Thus the transformed determinant is strictly positive.

Consequently the original transfer matrix has a rational inverse.
Multiplying its row combination for the first coordinate by
$(p-3)!/2^{p-5}$ gives the pure ordered endpoint
$\hbar^r S^p$. The kernel construction in [WICK.md](WICK.md)
then gives the actual finite chain. This proof uses no numerical
cases, fitted recurrence, or finite range in $p$ or $d$.

