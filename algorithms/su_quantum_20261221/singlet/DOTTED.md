# One ordered pair with arbitrary spectator dots

Use [the ordered integral](../../n4_d2_20261219/WARD.md#the-ordered-integral) and [ordinary polarization of the divided letters](../../g2_d2_20261219/KERNEL.md#signs-and-ordinary-polarization). In transposed Taylor slots every $i$-slot letter is an exterior block with parity $i-1$ in the auxiliary calculation. The three flavour basis elements are even and the two dotted elements are odd in that exterior algebra.

## Coefficients

At ordered sizes $i,j$ take $c$ slots from the first and $d=3-c$ from the second for the alternating evaluation on the three flavours. In this local formula $d$ counts extracted slots. The remaining sizes are $n=i-c$, $m=j-d$. Send $f$ of the first and $g$ of the second to the first endpoint, giving $\ell=f+g$ and $t=n+m-\ell$ survivors on the endpoints. Order the blocks inside the alternating input averages by the sizes
$$
(f,n-f,c)\quad(g,m-g,d).
$$
The slot permutation groups them as $(f,g)\ (n-f,m-g)\ (c,d)$. Its parity exponent is $cm+(n-f)g$ modulo two. The field and exterior extraction signs in [the divided convention](../../g2_d2_20261219/KERNEL.md) add $i+j+(i+1)j+d+(\ell+1)(t+1)$. With the new dotted determinant placed first in the two output blocks [dotted.hpp](dotted.hpp) therefore uses
$$
\begin{aligned}
&(-1)^{i+j+(i+1)j+d+(\ell+1)(t+1)+cm+(n-f)g}
\binom{i}{c}\binom{j}{d}\binom{n}{f}\binom{m}{g}\\
&\qquad{}\times
2\int_0^1dv\int_0^vdu\,
(1-u)^f(1-v)^{n-f}u^g v^{m-g}.
\end{aligned}
$$
For extraction of the surplus flavour slots, multiplication by the three odd differences identifies the two odd arguments. In particular the surplus may be interpolated with the same endpoint weights as the dotted slots. This explains why the integral uses the complete surplus sizes. For $\ell>t$ move the two surplus groups past one another, multiplying by $(-1)^{\ell t}$, and exchange the two output colours. Keep the inserted horizontal pair symmetric in the transposed convention.

The [colour calculation](../../su3_d1_20261221/COMPONENTS.md#colour-and-order) uses the Casimir difference and its output exchange. With $C_A=9\lambda$ the factor multiplying the difference array is $\lambda/2$. Carry the vertical triple and horizontal pair through all remaining blocks by the same adjacent strip exchanges used for the classical split. Equal sizes on input have the unordered binomial multiplicity, unequal sizes the product of the two multiplicities. For an active single average the last corner over the tableaux of the prefix. Moving a letter of size $i$ past one of size $k$ contributes $(-1)^{(i-1)(k-1)}$.

## Common Taylor coefficient

Removing a vertical triple from CCCBBB and retaining width at most two forces removal of the third box from each of the first three rows. Inserting the horizontal dotted pair in BBBBBB to reach BBBBBBB forces both new boxes into the last row. Both branchings are simple. On the top of CCCBBB, each flavour has count three. In each of the three columns the even flavours can occur at most once each. Hence the short third column contains the three flavours, with nonzero alternating evaluation. In the two remaining columns the flavour entries fill the first three rows and the lower rows give the cube of the dotted determinant. The additional alternating dotted labels multiply this by the determinant again. The fourth power has nonzero coefficient on the monomial with all plus labels in the first column and all minus labels in the second. This gives the nonzero highest-line matrix element $\alpha$ used in [the reduction](README.md#reduction-of-the-actual-cycle).

## Independent labelled test

The two active blocks have $i\le j\le6$ from the six input rows and $i+j\le15-7=8$ since at least seven other letters remain. [labelled.py](labelled.py) takes every subset of flavours and every pair of dotted multiplicities at each of these sizes, including pairs where no evaluation is possible. It evaluates the permuted alternating averages with rational binomial moments. The second calculation expands the raw three differences, distributes each old dot independently and uses the gaps $u,v-u,1-v$ with moment
$$
2\int_0^1dv\int_0^vdu\,u^i(v-u)^j(1-v)^k
=\frac{2i!j!k!}{(i+j+k+2)!}
$$
for nonnegative exponents $i,j,k$. Restoring divided-letter factorials gives agreement on 4,869 ordered-by-size inputs, 1,148 active inputs and 20,500 nonzero labelled entries. At both primes [action.cpp](action.cpp) checks $Q_0Q_1+Q_1Q_0=0$ after the indicated strip projection on all nine primitives and on a test vector with nonzero separate terms.
