# A marked obstruction and its order at every scalar orbit

[Prediction](POWER_TEST.md) · [Local comparison](VACUA.md) · [All orthogonal orders](../power_rule_20261220/RULE.md) · [Checks](powers.py)

Let $\lambda_\pm$ be the two odd first dotted jets and $S=\operatorname{Tr}(\lambda_+\lambda_-)$ the quadratic defining trace. Work in regular cohomology over the power series ring in the loop parameter $\hbar$. At a commuting semisimple scalar triple take the completed complex of [the local calculation](VACUA.md). For $SO(2r+1),Sp(r)$ let $s$ count the pairs whose triple is zero, including all $r$ pairs at the origin.

The first power of $S$ equal to zero is

| Theory | Regular cohomology | After inverting $\hbar$ |
|---|---:|---:|
| $SO(2r+1)$ | $r+1+\max(0,s-2)$ | $r+1$ |
| $Sp(r)$ | $r+1$ | $r+1$ |
| $SU(N)$ | $N$ | $N$ |

At the origin the same answer holds on polynomial classes without completing in the fields. For the signed pair the **excess** orthogonal class $[S^{r+k}]$ for $1\le k\le r-2$ has a nonzero germ precisely when
$$
s\ge k+2 .
$$
This condition has codimension $3(k+2)$ on the ordered scalar base and after the finite Weyl quotient. The first case gives codimension nine, since each zero pair imposes three independent equations. This is a test on individual completed germs. It does not require an identification of the full cohomology with global sections over the scalar base.

## From the classical power to a regular class

All positive coefficients of the product of pure dotted inputs vanish. Each positive order consumes the corresponding positive number of each odd flavour. Thus the powers in the question have ordinary representatives. The restriction map acts on the quadratic generator by [ordinary substitution](CHAIN.md#values-on-single-traces). Its scalar translation adds zero.

At power $p$ the native weight in dotted-first order is $(p,p;0,0,0)$ and the length is $2p$. This is the last length. Its classical quotient is the invariant polynomial algebra on the two odd matrices $L=\lambda_+,M=\lambda_-$ with
$$
L^2=M^2=LM+ML=0.
$$
Indeed the predecessor contains exactly one second jet, whose split gives one of these relations. Invariance is exact by reductivity. For a simple factor the [classical two-odd-matrix theorem](../../notes/Gram_determinants_commuting_schemes.tex) gives first vanishing power the dual Coxeter number. For the classical groups see also [Cachazo–Douglas–Seiberg–Witten](https://arxiv.org/abs/hep-th/0211170) and [Witten](https://arxiv.org/abs/hep-th/0302194). Here this is a fact about the displayed classical quotient. No four-dimensional nonperturbative chiral relation is substituted into the jet differential.

For example in the symplectic case $K=LM$ is self-adjoint for the skew form with matrix $J$ since reversing the two odd matrices supplies a minus sign and $ML=-LM$. Also $K^2=0$. For a commuting variable $x$,
$$
\left(\frac{\operatorname{Pf}(J(1+xK))}{\operatorname{Pf}J}\right)^2
=\det(1+xK)=\exp(x\operatorname{Tr}K).
$$
The square root with constant one is $\exp(xS/2)$ and the Pfaffian has degree at most $r$. Hence $S^{r+1}=0$. The first $r$ powers are nonzero on diagonal jets.

If the classical class vanishes, take a pure dotted invariant predecessor. No $Q_n$ with $n>0$ can act on it. Thus the relation is exact already in the regular quantum complex. If it is nonzero classically, reduction modulo $\hbar$ excludes a regular primitive. At the origin the same homogeneous test works on completed primitives by projecting to the required native grade.

The largest nonzero classical exponents are $2s-2$ for $\mathfrak{so}(2s+1)$ at $s\ge2$, $s$ for $\mathfrak{sp}(s)$, and $m-1$ for $\mathfrak{sl}(m)$. The orthogonal exponent is one for a single zero pair and zero for the absent factor. A free centre of dimension $b$ has maximal exponent $b$ by exterior multiplication with its nondegenerate trace pairing. For direct sums the exponents add. At the sum of the maxima the only contributing term is their product times the nonzero multinomial coefficient. It is nonzero in the classical tensor product. At a larger exponent each term vanishes in some factor.

Thus each common $\mathfrak{gl}(m_i)$ contributes $m_i$, totalling $r-s$. In the unitary case with $l$ blocks the result is
$$
\sum_{\substack{1\le i\le l\\\mathrm{eigenvalue\ blocks}}}(m_i-1)+(l-1)=N-1.
$$
Diagonal evaluation detects all powers through the rank, now by [the regular chain map to the Cartan](RANK.md). It also detects them after inversion of $\hbar$.

## Exact torsion order

For $s\ge k+2$ the least $n$ with $\hbar^n[S^{r+k}]=0$ is the first incoming order of the pure power
$$
SO(2s+1),\qquad p=s+k,\qquad c=s-k-1,\qquad d=2k-1 ,
$$
where $c=N-p-2$, $d=2p-N$ for defining dimension $N=2s+1$. For $s\ge4$ use the [polynomial rule](../power_rule_20261220/RULE.md#first-incoming-order-from-polynomials-at-fixed-n-p-2). Its primitive ends with the pure power. No higher correction to this target exists since its three flavour counts are zero. Conversely a smaller annihilator gives an earlier incoming relation by comparing the coefficients of a primitive. At $s=3$ only $k=1$ occurs. The [full native table](../so7_sp3_29_20261221/data/native.csv.gz) at $(4,4;0,0,0)_8$ gives orthogonal dimension one, incoming first rank one, and symplectic dimension zero. This last classical orthogonal line is spanned by $S^4$ by the same quotient calculation.

To prove the assertion including mixed boundaries, write the restricted trace as the sum of its zero-block part $S_0$ and its part on the other blocks. The latter has maximal regular exponent $r-s$. Thus every term surviving in the power has at least $s+k$ copies of $S_0$. The annihilator of $[S_0^{s+k}]$ annihilates them all by the product identity.

In the reverse direction restrict just the nonzero blocks further to their diagonal algebras by [constant restriction](RANK.md). It is continuous since the order-$n$ term changes length by $-n$. On these free factors write $\lambda_{i,+},\lambda_{i,-}$ for the entries on one side of pair $i$. Taking the coefficient of their product, ordered in adjacent pairs, gives
$$
\left[\prod_{\substack{1\le i\le r-s\\\mathrm{nonzero\ planes}}}
\lambda_{i,+}\lambda_{i,-}\right]
\left(S_0+2\sum_{\substack{1\le i\le r-s\\\mathrm{nonzero\ planes}}}
\lambda_{i,+}\lambda_{i,-}\right)^{r+k}
=\frac{2^{r-s}(r+k)!}{(s+k)!}\,S_0^{s+k}.
$$
The free factors have zero differential, so this coefficient of a primitive would be a primitive on the zero block. The coefficient is nonzero. This proves equality of the orders, even allowing all homogeneous corrections and all mixed terms. In particular inversion of $\hbar$ removes exactly the excess powers.

## Four distinct positive orders for one operator

Take $SO(21)$, $r=10$, $k=2$. Each row concerns the same class $S^{12}$ in a different completed complex. The second column gives the first annihilating power of $\hbar$. Zero means the germ is zero before multiplication.

| Zero pairs $s$ | Order | Residual $c$ | Order test |
|---|---:|---|---|
| $0,1,2,3$ | 0 | — | Classical vanishing |
| $4,5$ | 1 | $1,2$ | [First and last possible orders coincide](../power_rule_20261220/RULE.md) |
| $6,7$ | 3 | $3,4$ | [No earlier column](../power_rule_20261220/receipt.txt), [order-three bound](../orthogonal_descent_20261219/ALL_POWERS.md) |
| $8$ | 4 | $5$ | [The $SO(17)$ fourth differential](../so_d4_20261220/README.md) |
| $9,10$ | 5 | $6,7$ | [The two fifth-order families](../power_rule_20261220/MARKED.md) |

Thus the least codimensions for a nonzero germ of $\hbar^n[S^{12}]$ are respectively $12,18,18,24,27$ at $n=0,1,2,3,4$. The fifth multiple is zero everywhere. For $Sp(10)$ the class itself vanishes everywhere.

## Obstruction even without choosing a trace dictionary

At the origin, for either simple signed group of rank $r\ge3$, the component of the regular ring at $(E;R_1,R_2,R_3;J_L,J_R)=(3;1,1,1;0,0)$ is a free line generated by $[S]$. Here $E$ is energy, $R_i$ are the three internal charges, and $J_L,J_R$ the spin components. Indeed the [charge equations](../../guide/reference.md#conventions) permit only $(1,1;0,0,0)_2$ and $(0,0;1,1,1)_3$. The first is the unique quadratic contraction. In the second the only invariant trilinear form is the bracket paired with the invariant metric. The defining pair contractions give the two orders of the triangle, related by transpose, and there is no cubic symmetric invariant. Its evaluation is the split of the mixed second flavour jet paired with the remaining scalar. Hence there is only one classical class. The Cartan image of $S$ excludes torsion, and subtracting a multiple of $S$ and a boundary recursively at each order proves generation.

A charge-preserving isomorphism of the regular cohomology rings would therefore send $[S]$ to a unit multiple. At $s=r$ their nilpotence indices $2r-1$ and $r+1$ differ for every $r\ge3$. Such a regular graded isomorphism is impossible. This obstruction disappears on this subalgebra after inverting $\hbar$. In particular it does not disprove S-duality at inverse physical couplings.
