# Source dimensions and independent index checks

[Result](README.md) · [Enumeration](counts.py) · [Two Weyl calculations](index_check.py)

At the source let $H$ denote all diagonal cochains and let $W=S_3$, $W'=S_2$ permute the three colours or the first two, respectively. Write $L$ for the block complex. The [comparison](POLYNOMIAL.md) and the [diagonal decomposition](WALLS.md) in the preceding and current length give
$$
 \dim H^{3}(G)
 =\dim H^3(L)+\dim(H^W)^3-\dim(H^{W'})^3 .
$$
Here cochain degree three means $h=Y-\theta_1=3$, with charges $(k+10,8,8;0,0)$. The block summand with odd simple length supplies 125 dimensions by the basis count in the [first-map calculation](README.md#full-source-and-both-incident-first-maps). The other three quantities determine the opposite sign.

## The two diagonal counts

For a letter with ordered index set $J$ use a monomial recording its three indices and one factor of the length variable. An even letter contributes symmetric powers of the two-dimensional diagonal plane, an odd letter exterior powers. The three columns below are character values for the identity, a transposition and a three-cycle. Their eigenvalues are $(1,1)$, $(1,-1)$ and the two primitive cube roots of unity.

| Power | Identity | Transposition | Three-cycle |
|---|---:|---:|---:|
| Symmetric degree $n$ | $n+1$ | $\mathbf1_{n\ \mathrm{even}}$ | $(1,-1,0)_{n\bmod 3}$ |
| Exterior degrees $0,1,2$ | $(1,2,1)$ | $(1,0,-1)$ | $(1,-1,1)$ |

Extract the coefficient of the source from the product over the seven nonempty $J$. With the first scalar suppressed there are 760 monomials at the identity, including both diagonal components. For $k\ge24$ every remaining first degree is nonnegative since each other letter costs at least one of the 16 residual indices. Restoring the first scalar therefore gives an affine identity trace, a parity-periodic transposition trace and a three-periodic cycle trace. [Exact coefficient extraction](counts.py) gives
$$
 (21200+760(k-24),\ 0,\ (-1,3,-2)_{k\bmod 3}).
$$
Average with multiplicities $1,3,2$ for $W$ and $1,1,0$ for $W'$. At $k=24$ this gives 3,533 and 10,600.

For the even-length part of the traceless block use its [leading diagonal monomials](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/80e37571ef9e3e5f15d2292c3cfa5f3610c4165a/subject/physics/bps/tower/chart.md#leading-cartan-monomials), with arbitrary central spectators. In the traceless part let $f$ count field strengths, $o$ count fermions and $x$ count scalars of flavours two and three. If the exponent of the first scalar there is $d$, the diagonal monomial has even length and the leading terms require
$$
 x+d=f+o+2c,\qquad c\ge0 .
$$
In addition, when $f=c=0$ and $o=1$, omit one diagonal trace pivot, for instance $x_1x_{23}$. The two other diagonal pairings survive as independent differences. For fixed remaining letters let $\epsilon$ be $x+f+o$ modulo two. There are
$$
 \max\big(0,(f+o-x-\epsilon)/2\big)
$$
forbidden exponents of parity $\epsilon$. All these fit in the available first degree at $k=24$ and hence for every larger $k$. Counting the remaining letters gives 910 excluded monomials and four copies of the missing trace. Specifically the central letters for the trace pivot have residual charges $(7,7)$ and $h=2$. Without $x_{23}$ one has one each of $x_2,x_3$ and equal occupancies of $x_{12},x_{13}$. With $x_{23}$ there is one scalar of flavour two or three and the opposite choice of $x_{13}$ or $x_{12}$. The central field strength and first scalar fill the remaining slots uniquely in each case.

Thus the opposite sign has dimension $\dim(H^W)^3-914$. At level 100 this is $3533-914=2619$. At fixed $h=3$ the two signs together have
$$
 \dim E_1=\frac{21200+760(k-24)+2(-1,3,-2)_{k\bmod3}}{6}-789 .
$$
Subtract 34 at $E_2$ and one more at $E_3$.

## Independent test from the three-colour adjoint

For an index check the same classical argument applies to all $0\le h\le16$. The maximum required shift of the three-colour terms in the comparison is bounded by $\lfloor(58+h-1)/2\rfloor\le36$. At every cochain degree $i$ needed for diagonal interpolation the number $n$ of non-first letters is at most $\min(16,\lfloor(20+i)/2\rfloor)$, so $34+i\ge3n-4$. At negative cochain degrees the terms vanish. This proves the hypotheses of both formulas at every length in [the check](bounds.py).

Compute the Euler traces directly on **cochains** with the sign $(-1)^h$. For each colour eigenvalue use symmetric or exterior powers as above, assigning a minus to each letter lacking index one. Truncate the other two charges at eight. The first scalar can be inserted last. With root variables $z,w$, the ordinary adjoint eigenvalues are $1,1,z,z^{-1},w,w^{-1},zw,(zw)^{-1}$. Take constant term with the Weyl numerator $(1-z)(1-w)(1-zw)$.

For the charge-conjugation trace let $J$ reverse the three coordinates. The outer action is $X\mapsto-JX^{\mathsf T}J^{-1}$ followed by conjugation by $\operatorname{diag}(z,1,z^{-1})$. The eigenvalues are
$$
 1,-1,z,-z,z^{-1},-z^{-1},-z^2,-z^{-2} .
$$
For completeness the averaging rule follows from conjugation of antiunitary matrices. The square of a generic antiunitary on three colours has one conjugate pair of simple eigenvalues and the remaining eigenvalue one. Choose eigenvectors on the pair exchanged by the antiunitary up to phases and choose a fixed vector on the line. Adjusting phases gives the displayed torus times $J$ and complex conjugation, up to an overall phase immaterial to the adjoint. Passing from unitary to special unitary conjugations changes only that phase. The angular derivative of conjugation off the fixed line is one minus this adjoint action. Its determinant is $2(1-z^4)(1-z^{-4})$. Generic multiplicity is constant, with interchange of the pair and choice of square root. Normalizing the integral on the constant function and using inversion symmetry therefore gives constant term with $1-z^4$. Equivalently one computes the trace of charge conjugation times the projection onto invariant tensors.

On cohomology let $e_h,o_h$ count the even and odd simple lengths with their central spectators and compatibility imposed. Charge conjugation acts by $(-1)^{k+h}$ on the first and $-(-1)^{k+h}$ on the second. Thus the two direct computations must give
$$
 \sum_{\substack{0\le h\le16\\\mathrm{cochain\ degrees}}}(-1)^h(e_h+o_h),
 \qquad
 (-1)^k\sum_{\substack{0\le h\le16\\\mathrm{cochain\ degrees}}}(e_h-o_h).
$$

| $k$ | Ordinary | With charge conjugation |
|---:|---:|---:|
| 24 | $-1$ | $109039$ |
| 25 | $2$ | $-112798$ |
| 26 | $-2$ | $116562$ |
| 27 | $-1$ | $-120319$ |

All eight values match [direct adjoint extraction](index_check.py). These sums test the length counts jointly. They do not determine the differential ranks.
