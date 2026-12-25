# Matching the diagonals at the three double roots

[Polynomial comparison](POLYNOMIAL.md) · [Second differential](README.md)

Keep the notation of the comparison. The first scalar has diagonal entries $t+a,t-a,-2t$. The wall $a=0$ is fixed by $W'$. For every other diagonal letter the direction fixed by $W'$ is central in the block. The opposite direction, called traceless below, is the line of $\operatorname{diag}(1,-1,0)$. The three walls are the lines fixed by the three transpositions of $W$.

## What needs to be lifted

In the following spaces we claim
$$
 H^{W'}=H^W+\delta\big(\ker(d_1:H^\bullet(L)\longrightarrow H^\bullet(L))\big)
$$
at the indicated weights. Here $d_1$ is the first induced differential. In fact the second summand can use products admitting closed completions. The first three rows remove the three possible classical kernels in the exact sequence of [the comparison](POLYNOMIAL.md#restriction-and-the-three-eigenvalue-choices). The first-image row also handles the full first-correction freedom. The last row will give the total dimension of the source.

| Role | $(\theta_2,\theta_3;n_+,n_-)$ | $h$ | $Y$ | Largest allowed $n$ | Required $Y$ |
|---|---|---:|---:|---:|---:|
| Before source | $(8,8;0,0)$ | 2 | $k+12$ | 11 | 29 |
| Before first image | $(7,7;1,1)$ | 3 | $k+12$ | 12 | 32 |
| Before second image | $(6,6;2,2)$ | 3 | $k+11$ | 13 | 35 |
| Source | $(8,8;0,0)$ | 3 | $k+13$ | 11 | 29 |

Indeed $n$ counts letters other than $\Phi$. Cost-one letters without index one number at most $h$. The two odd types $x_{12},x_{13}$ together have four diagonal components and the dotted first scalar costs one dot per first derivative. Thus $2n\le P+h+4+2u$ with $u=n_+=n_-$. The last column is $3n-4$ at the largest allowed $n$. Each row meets its requirement for $k\ge24$.

Fix $n$ and the species of the other letters. Write $D=Y-n$ for the scalar degree. A diagonal monomial contains $m$ traceless factors among these $n$ letters and a coefficient $t^{D-d}a^d$. Reflection invariance requires $d+m$ even. For $d\ge m$ the monomial can be matched modulo terms with strictly more than $n$ non-$\Phi$ letters.

To see this, keep the central letters and $t$ as free spectators. Use $s=\operatorname{tr}(\phi')^2/2$ for every extra pair of $a$'s. For a traceless jet $y$ containing index one, apply its remaining odd translations and dotted derivatives to $s$. The terms with all operations on one field give $\operatorname{tr}(\phi' y)$ with the sign of ordering. For $y$ without index one choose one of its slots, either an odd index or a dot. The corresponding singleton $z$ is a scalar or a first derivative of the ghost. Start with $\operatorname{tr}(\phi' z)$ and apply the remaining translations. In both cases the displayed leading trace restricts to twice $a$ times the diagonal coefficient of $y$, with a possible exterior sign. Every other term has two non-$\Phi$ factors. The nonzero leading coefficient can be divided out. This covers higher ghost derivatives as well.

The quadratic starting terms are closed. The split vanishes relatively, the first fan has too few odd slots and higher fans have too few letters. Translations preserve closure by simultaneous translation of the [ordered kernels](../su_quantum_20261221/SATURATION.md#lowering-on-the-ordered-kernels). Use the [marked product](../centralizer_20261222/CHAIN.md#marked-multiplication) for their completions. Its leading value is the ordinary product just used. Thus every such correction to diagonal data is $d_1$-closed.

## Simultaneous interpolation

It remains to match just the coefficients with $d<m$ by a $W$-invariant polynomial. We prove this for $D\ge2n-4$ in the table. Work on the two-dimensional diagonal plane. Polarize the other $n$ letters, leaving the scalar variable of degree $D$ unchanged. The coefficient tensor is a direct sum, with multiplicities, of
$$
 \operatorname{Sym}^r\otimes\det^i,\qquad r=n-2i,\qquad 0\le2i\le n
$$
on the plane of linear coordinates. This is the two-dimensional tensor-power decomposition. It respects the weight $m$ since it intertwines diagonal changes of scale of the two coordinates. Symmetric and exterior species project by slot permutations, which also preserve $m$. One can interpolate before this projection.

In one such summand use a second plane variable of degree $r$. If $b$ of its factors are in the central coordinate, then $m=r-b+i$. In local coordinates at the point
$$
 (\text{wall direction of the scalar},\ \text{traceless direction of the second variable})
 \quad\text{in }\mathbb P^1\times\mathbb P^1 ,
$$
the term has order $d+b$. Since $d+m$ is even, $d<m$ means $d+b\le r+i-2$. Thus the missing data are Taylor coefficients of total order less than $M=r+i-1$. An empty set of coefficients imposes no condition. Transport the prescribed data by $W$ to the other two points. They are consistent because the stabilizer is $W'$.

All three points lie on the smooth graph of the orthogonal-line map of the trace pairing. Its equation $B$ is the pairing of the two variables, of bidegree $(1,1)$. A polynomial of bidegree $(D,r)$ restricts on the graph to an arbitrary binary form of degree $D+r$. This follows by changing the second coordinates to make the graph diagonal and factoring degree-$D+r$ monomials. To prescribe the jets, first match the terms along the graph. Subtract, then match the remaining data divisible by the local equation $B$, and continue. At step $j$ use $B^j$ times a form of bidegree $(D-j,r-j)$. The required one-variable interpolation at the three points is possible if
$$
 D+r-2j\ \ge\ 3(M-j)-1 .
$$
Indeed the kernel on the line consists of multiples of the product of the three distinct linear factors to power $M-j$. The inequality holds already at $j=0$ since $3M-1-r=2n-i-4\le D$, and becomes weaker with $j$.

For clarity, there can be residual data when $M>r+1$. Use coordinates along the scalar line and a local *affine* coordinate in the second variable. Trivialize each degree by a fixed nonvanishing coordinate in each factor near the point. Then $B$ is affine linear in that second coordinate with invertible slope. Both the data (from actual polynomials) and every correction are polynomials of degree at most $r$ in this transverse coordinate, equivalently in $B$ with local coefficients on the first line. Hence matching through $j=r$ exhausts the data even in this case. The table has $D\ge r$ at every step.

Average over $W$, with the determinant action included, and project back to the specified species. The prescribed data are unchanged. Subtract this $W$ polynomial. All remaining terms at the chosen $n$ have $d\ge m$, so apply the block products above. Iterate in increasing $n$ until the cost bound terminates the construction. This proves the stated decomposition without inverting a scalar on the original space.

## Injectivity on the second target

Write $E_1=H(Q_0)$ and $E_2=\ker d_1/\operatorname{im}d_1$. Ordinary block restriction is the leading map of the [filtered polynomial restriction](../centralizer_20261222/RANK.md). It therefore induces maps on these pages commuting with their differentials. Use the decomposition and the exact sequence of the [polynomial comparison](POLYNOMIAL.md). On the source, first image and second image, $E_1(G)\to E_1(L)$ is injective. On the first correction its image contains **every** class whose diagonal is $W$-invariant.

Suppose a second-target cycle $\eta$ restricts in $E_1(L)$ to $d_1\xi$, where $\xi$ is any block class in the first-correction space. Decompose $\delta\xi=b+\delta\zeta$ with $b\in H^W$ and $d_1\zeta=0$ by the first-image row. Then $\xi-\zeta$ lifts to a class $\chi$ in $E_1(G)$. The restriction of $\eta-d_1\chi$ is zero, hence $\eta=d_1\chi$. This proves
$$
 E_2(G)_{\rm second\ image}\ \hookrightarrow\
 E_2(L)_{\rm second\ image}.
$$
Thus a vanishing block obstruction implies vanishing in the polynomial theory even after the target quotient. No restriction on the homogeneous correction or on the outgoing target is required.
