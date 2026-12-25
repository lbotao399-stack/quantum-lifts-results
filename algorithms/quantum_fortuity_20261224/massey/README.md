# How two vanishing products can give a new BPS operator

[Quantum fortuity](../README.md) · [Anomaly calculation](ANOMALY.md) · [Spin doublets](SPIN.md) · [The second differential](SECOND.md) · [Full ranks and replay](CHECKS.md)

Take the $\mathcal N=1$ sum-of-cubes interaction $\bar W=\operatorname{Tr}(X^3+Y^3+Z^3)/3$ with four colours. Even when three BPS operators each have a higher-colour ancestor, the **relations between their products** can be special to four colours. A state constructed from those relations can be primitive and quantum fortuitous.

For a scalar bilinear $J$ from the six traces of two scalars and the differentiated ghost $L_\pm=\partial_{+\dot\pm}c$, put $S=\operatorname{Tr}(L_-L_+)$. The physical gaugino is represented by $-L_\pm/2$. In the [native ordered complex](../CUBIC.md#the-operator) with loop parameter $\hbar$ and triangle factor $c_1$ there is a [short operator](ANOMALY.md#the-two-boundaries) $\widehat L_J$ obeying
$$
 \mathbf Q\widehat L_J=32\hbar c_1 J S .
$$
At every colour dimension from five on, $JS$ is nonzero even after inverting $\hbar$. At four colours the generalized Konishi anomaly makes $JS$ a boundary after this inversion. The regular class is killed by exactly one power of $\hbar$. The two factors themselves survive.

Take a second bilinear $K$. Use $\star$ for the prescribed marked product. Then
$$
\begin{aligned}
 \mathbf Q(\widehat L_J\star K)&=32\hbar c_1 JS K,\\
 \mathbf Q(J\star\widehat L_K)&=32\hbar c_1 JS K,\\
 \mathbf Q(\widehat L_J\star K-J\star\widehat L_K)&=0 .
\end{aligned}
$$
The endpoints in the first two lines have only scalars and ghost jets. Their marked products are ordinary products by the slot count below. The two inputs separately pair with the same operator. A difference survives. Taking every unordered pair of distinct bilinears gives
$$
 \binom{6}{2}=15
$$
independent primitive fortuitous singlets. The [rank test](CHECKS.md) includes all alternative factorizations, translations, colour identities, boundaries and corrections.

## What the operation measures

For a differential $d$ obeying the graded product rule, take three closed elements $a,b,c$ and primitives $u,v$ with $du=ab$, $dv=bc$. With $|a|$ the fermion parity, the triple Massey product is represented by
$$
 u c-(-1)^{|a|}a v .
$$
Its differential is $(ab)c-a(bc)$. Changing either primitive adds a product of closed elements. On the successive pages of the ordered complex the multiplication is induced from ordinary multiplication and each induced differential $d_r$ is a derivation. This follows by taking the first unsolved coefficient in the marked chain identity. On the classical cohomology page with differential $d_1$, the leading singlet above represents $32c_1\langle J,S,K\rangle_{d_1}$. Its nonzero primitive projection rules out a zero value within the indeterminacy.

There is a stronger test on the full complex for **specified** closed endpoint representatives. Require their two parenthesizations to agree as cochains. In the applications here every endpoint and every intermediate product of endpoints has at most one scalar slot per letter. At order $r>0$ a [marked forest](../../centralizer_20261222/CHAIN.md#marked-multiplication) has $2r$ edges and can use at most $2r$ insertion letters. It would need $3r$ scalar slots. Thus there are no positive corrections to these endpoint products. This argument requires no choice of a strictly associative product on arbitrary cochains.

Choose higher-colour word lifts of the endpoints which are closed before identities. Write $I$ for the ideal of identities and $u,v$ now for word lifts of the two primitives. Allow different orders $s\ge r$ in their variations and nonzero coefficients $\alpha,\beta$,
$$
 \mathbf Q u=\hbar^r\alpha\,a b+\rho,\qquad
 \mathbf Q v=\hbar^s\beta\,b c+\sigma,\qquad
 \rho,\sigma\in I .
$$
The exact [connecting class](../TRACE.md) at four colours is computed by
$$
\begin{aligned}
 x &= \hbar^{s-r}\beta\, u\star c-(-1)^{|a|}\alpha\,a\star v,\\
 \delta[x]&=\left[\hbar^{s-r}\beta\,\rho\star c-\alpha\,a\star\sigma\right]\in H(I).
\end{aligned}
$$
It is enough that the endpoint associativity hold already on the word lifts. A different finite primitive changes $x$ by products of survivors in Laurent cohomology. A different lift changes the displayed obstruction by an identity boundary. A nonzero result after removing torsion in $H(I)$ excludes extension. One further divides by the obstructions of proper survivor products and translations to test primitivity.

This is a source of examples for the same [rank definition](../README.md#which-states-owe-their-existence-to-finite-rank). If both primitives can be chosen universally, the obstruction vanishes modulo products. If a relation exists only at finite rank, the resulting obstruction **can** be nonzero. A rank calculation is essential. At [level 15](SPIN.md) nine of the eighteen scalar–gaugino expressions still reduce to products. In the [two-loop example](SECOND.md) the first and second orders differ. The missing information in some leading terms is recovered by the next coefficient.

## Results at fixed energy and spins

Use $E$ for radial energy and $J_L,J_R$ for the two spins of the highest state. The level is $j=2(E+J_L)$. Each right-spin multiplet counts once. The last column gives the rank of the operations constructed here inside the primitive quotient.

| $j$ | $(E,J_L,J_R)$ | All survivors | Extending | Fortuitous | Primitive fortuitous | From the three endpoints |
|---|---|---:|---:|---:|---:|---:|
| 14 | $(13/2,1/2,0)$ | 153 | 81 | 72 | 36 | 15 |
| 15 | $(7,1/2,1/2)$ | 376 | 304 | 72 | 20 | 11 |
| 18 | $(8,1,0)$ | 797 | 403 | 394 | 105 | 16 |

The level-14 row here has six letters at zero derivatives. The [earlier level-14 row](../MULTIPLETS.md) at $(6,1,0)$ has five. At level 18 the last column comprises the nine [two-loop failures of leading extension](../BIRTH.md) and seven [later components](SECOND.md#when-the-scalar-trace-contains-the-active-flavour) of specified completed operations. The seven do not increase the number of leading classes first losing extension at two loops.

In a radial realization a product that is a supercharge image has no harmonic projection. The same image can be reached from two operators. The combination orthogonal to the pairing can supply a short multiplet, even if the parents of the two products both recombine. Here the word calculations prove precisely which closed combinations survive the other possible pairings. Their physical interpretation requires matching to radial states, the product and the colour comparison. No instanton protection or finite-coupling spectrum follows from the formal ranks.
