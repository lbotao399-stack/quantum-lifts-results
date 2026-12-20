# First incoming order from polynomials at fixed $N-p-2$

Use $N\ge9$, $L=\lambda_+$, $M=\lambda_-$, $K=LM$ and $S=\operatorname{Tr}_N K$ with the native relative supercharge conventions. All statements use the [same formal comparison hypotheses](../so_d4_20261220/PROOF.md#terminal-complex), including the closed quantum products and the [pagewise Cartan argument](../pro_discovery_20261211/CARTAN_IMAGE_THEOREM.md). The order is an order of the filtered supercharge. The parameter of that filtration is $\hbar$.

The [classical and Cartan tests](../orthogonal_descent_20261219/ALL_POWERS.md) dispose of the two outer ranges. For $p\ge N-2$ the classical power vanishes. For $0\le 2p\le N$ the power survives to every order, including the unit. In the remaining range put
$$
 c=N-p-2,\qquad d=2p-N,\qquad p=c+d+2,\quad N=2c+d+4 .
$$
Both $c,d$ are positive integers and $2c+d\ge5$. Define the first and last grades in the test by
$$
 a=\lceil c/2\rceil,\qquad R=2a-1.
$$

**Theorem.** For each $c$ there is a finite list of explicitly specified univariate integer polynomials, constructed below with no input $d$. The following rule gives the first order at **every** allowed $d$. It also classifies the whole infinite sequence of powers at that $c$ with a finite exceptional set. Its matrix dimensions and the number of scalar slots used in its construction are independent of $d$.

For $a\le r\le R$ form the polynomial matrix of the [coefficient prescription](#polynomial-entries) through grade $r$. Call its positive-scalar columns $A_r$ and its pure column $b_r$. Use the auxiliary variable $t$ in the two integer polynomials
$$
 \begin{aligned}
 F_r(t,d)&=\det(1+t A_r A_r^{\mathsf T}),\\
 G_r(t,d)&=\det(1+t(A_r A_r^{\mathsf T}+b_r b_r^{\mathsf T})).
 \end{aligned} \tag{1}
$$
The listed univariate polynomials are the coefficients in $t$. Evaluate at the given integer $d$ **before** reading the degrees in $t$. The answer is
$$
 \boxed{\displaystyle
 a+\#\{r\in\{a,\ldots,R-1\}:\deg_t G_r(t,d)=\deg_t F_r(t,d)\}.} \tag{2}
$$
Equivalently stop at the first strict increase in degree upon including the pure column. This formula uses only finitely many sums, products and integer tests on $c,d$. No source cohomology, page ranks, unknown operator coefficients or group-specific tables enter the polynomials.

For the infinite-sequence version, use (2) over $\mathbb Q(d)$ first. For each polynomial in (1) with $r<R$ take the leading nonzero coefficient in $t$ and strip off every initial power of $d$. Multiply the resulting polynomials and let $B_c$ be the absolute value of their product at zero, taking $B_c=1$ for an empty product. The generic order holds unless $d$ divides $B_c$. **All exceptional parameters** are obtained by taking the positive divisors of $B_c$ with $2c+d\ge5$, retaining exactly those where (2) differs from the generic order, with their orders again given by (2). One may instead use the positive integral roots of the individual nonconstant factors. The proof is the integer root test and the fact that a degree can drop only when its leading coefficient vanishes. Thus this is an arithmetic rule with possibly large finite polynomials. A single elementary parity expression would miss the [fourth-order counterexample](../so_d4_20261220/README.md).

## Why a fixed number of slots suffices

Grade $k$ has native weight $(p-k,p-k;k,k,k)$ and length $2p+k$ on the terminal side. A primitive has length $2p+k-1$, with exactly one second jet. The active-slot bound $k'+2<3k'$ for $k'\ge2$ excludes every higher bare kernel. All first jets are closed. The [stable equation theorem](../orthogonal_descent_20261219/RELATIONS.md#passing-to-stable-equations) identifies the ordered quotient of the $Q_0+\hbar Q_1$ equations before finite identities with the free module on products of graded symmetric traces. Exchanges with a gaugino have no quantum correction, and the [cross-trace joins vanish](../orthogonal_descent_20261219/RESOLVENT.md#the-equations-and-multiplication-by-spectators) modulo such exchanges.

Recall the exact finite-colour step. Average a proposed primitive under colour reflection, since the target is even. Lift it to stable defining traces by the orthogonal first fundamental theorem. At consecutive grades the errors are arbitrary first-jet identities $I_k$. Conversely any combination of such identities equal to the desired pure term modulo the stable equations gives a finite primitive. The orthogonal [second fundamental theorem and path presentation](../structural_reduction_20261204/SFT_STRAIGHTENING.md) express the errors as endpoint minors and products with closed traces. An identity $Q_0J_k$ from a one-second-jet identity can be replaced by $-\hbar Q_1J_k\subset\hbar I_{k-1}$. Therefore exchanges **within** each path or closed spectator are allowed, provided all lower grades are kept. None across endpoints are used in listing the paths. Each path has at most one $L$ and one $M$.

Use the [polarized Pfaffian description of these minors](../orthogonal_descent_20261219/RELATIONS.md#the-path-filtration). An odd-length open path has a traceless auxiliary coefficient in the span of $H,E,F$ of the native two-by-two pencil. An even-length open path has the identity coefficient. Symmetrize the scalar positions of each path, place any gauginos at the end in the indicated order and take the self-adjoint path projection before assembling the Pfaffian. This gives the same graded path modulo $Q_0J_k$. In particular an unmarked mixed path is $LM-ML$ with the original coefficient, equal to $2K$ in the terminal equations. Closed spectator traces of odd length are zero after internal symmetrization.

Here is a finite list depending solely on $c,k$. Use three scalar labels in the original flavour order, and $k$ copies of each. Retain $j$ copies of each gaugino apart from the unmarked mixed paths. Use
$$
 0\le j\le 2k-c+3 .
$$
Partition these letters in all ways into nonempty open paths and nonempty closed spectators as above. Use **no** open mixed path consisting of just $L,M$ at this step. Allow the closed spectator $S$. Include all auxiliary choices for odd open paths and require
$$
 q\ge c+k+3+j \tag{3}
$$
for the number $q$ of retained open paths. Repeated identical odd terms in the pencil give zero because their marker is exterior. In particular there are at most six bare gaugino paths. Repetitions of even paths may be separately polarized. This only multiplies an ordinary repeated coefficient by a nonzero integer.

To see completeness, let $h=p-k-j$ be the number of removed mixed paths. The finite identity condition is $q+h\ge N+1$, exactly (3). Conversely the retained paths together with those $h$ paths give a finite identity whenever $h\ge0$. Since $q\le3k+6$ by counting scalar slots and bare gauginos, (3) implies the stated bound on $j$. The stronger bound $q\le 3k+2\min(3,j)$ gives $2k\ge c$ by optimizing in $j$. No finite generators are omitted at grades below $a$. These arguments work on the whole weight without singlet selection. The largest retained letter count is at most $3R+2(2R-c+3)$.

## Polynomial entries

For a fixed retained list, write $A$ for the sum of its open-path terms with separate markers in the auxiliary pencil, and $A_{\rm sc}$ for those with no gaugino. Let $P_0$ be the normalized Pfaffian with increment $A$, i.e.
$$
 P_0=\exp\big(\tfrac12\operatorname{Tr}_{2N}\log(1+A)\big).
$$
Use $T$ for the product of the closed spectators. In this calculation $\tau_K$ means the defining colour trace with $K$ appended, and $\langle\cdot\rangle$ is the auxiliary half trace. Put
$$
 g=\tau_K\langle(1+A_{\rm sc})^{-1}\rangle .
$$
In a single trace with an unmarked mixed insertion no other gaugino can occur. Cyclicity removes the logarithmic denominator for that insertion. Hence for the ordinary mixed marker $z$ the full Pfaffian in the stable terminal quotient is
$$
 P_0\exp(2zg).
$$
In particular $g-S$ has positive scalar marker degree. All series here truncate in the indicated markers. No analytic convergence is needed.

Take the coefficient of the retained open markers in their labelled order. Each marker has the parity of its path and precedes that path. Use the following polynomial in place of extracting $z^h$:
$$
 T P_0
 \sum_{\substack{0\le l\le 3k\\\mathrm{nonconstant\ mixed\ factors}}}
 \frac{(p-k)_{\underline{j+l}}}{2^j l!}\,(g-S)^l . \tag{4}
$$
Here the falling factorial has successive factors $p-k,p-k-1,\ldots,p-k-j-l+1$, with empty product one. In evaluating (4), first remove the constant term of $g$, then set $S=1$ in all traces. This sets no physical trace value. At fixed remaining scalar grade and fixed nonempty scalar trace labels the number of missing $K$ pairs is uniquely determined. Deleting $S$ factors is thus injective on that homogeneous basis. Substitution is made in the **stable** ordered space.

Indeed, multiplying the original coefficient by $(p-k)!/2^{p-k}$ gives
$$
 \frac{(p-k)!}{2^j h!}(S+(g-S))^h .
$$
Its $l$-th binomial term, after omitting $S^{h-l}$, is (4). When $h<0$ all coefficients in (4) vanish automatically since $p-k\ge0$. This handles small $d$ as well. Every retained list is consequently a polynomial row in $d$ with the exact specializations required. Constant row operations for integer denominators do not alter the physical coefficients.

For explicit expansion use the [native cut table](../orthogonal_descent_20261219/RESOLVENT.md#the-equations-and-multiplication-by-spectators) in the original three scalar coordinates. In a trace move the gauginos to the end. Write the trace of a scalar word as the symmetric average plus its differences from each permutation averaged over the permutations. Telescope differences into adjacent swaps. Each swap of different scalar labels $i,j$ uses all cuts at the third label, with coefficient $-2$ times the orientation of the triple and the four trace rules in that table. For example with $K$ present each cut leaves a product of two $K$ traces. In the unmarked rule keep the two single-gaugino terms and the signed orthogonal reversal term. The empty unmarked trace is $N=2c+d+4$. Each cut removes exactly one copy of each scalar. The coefficient of a final monomial of grade $s$ therefore carries the unique factor $\hbar^{k-s}$. The symmetric averages of odd total length vanish by skew reversal. Single-gaugino traces anticommute. These instructions specify every coefficient by finite sums on labelled scalar words. At most $k$ cuts occur in any term. There are at most $k$ empty unmarked trace factors, so each entry has degree at most $j+3k+k$ in $d$.

Take the union of these rows at grades $a,\ldots,r$, aligning each grade $k$ by $\hbar^{r-k}$. Index columns by the final ordered trace monomial with $S$ omitted. Retain all its scalar labels and its gaugino insertions. Its scalar counts specify its grade $s$, so common powers $\hbar^{r-s}$ may be read off, including the pure column at $s=0$. Clear constant rational denominators on each row. This is the matrix for (1).

## Why the rule gives the first page

The Gram determinant coefficient at degree $i$ is the sum of the squares of all $i$-row, $i$-column minors, by Cauchy–Binet. Over the rationals it is nonzero exactly when some such minor is nonzero. The same holds for rational polynomials by evaluation on real numbers. Thus the increase in degree in (1) means that some rational combination of the rows annihilates all positive columns with nonzero pure coefficient. All such combinations are detected. Row weights can be constructed by solving on the first nonzero minor and reversing the indicated nonzero row multipliers.

By the finite identity argument this is equivalent to hitting $S^p$ by order $r$. More explicitly, subtract the resulting pure term from the weighted relation sum in stable traces. The remainder belongs to the terminal equations. Take the [native sorting primitive](../so_d4_20261220/PROOF.md#corrections-and-the-page-quotient) of its leading coefficient, subtract its entire variation and repeat in increasing order of $\hbar$. Each next leading ordered part is zero by stable independence. This is a finite formula for a native source and all corrections. Specialize to colour $N$, where every listed relation vanishes. The induced coefficient is the negative of the pure pairing. At the first strict increase both source and target are nonzero on that page by filtered nilpotence. No earlier or homogeneous choice can change that result.

The row sets are nested, hence the strict increase persists. It occurs by $R$ by the [two reciprocal determinants](../orthogonal_descent_20261219/ALL_POWERS.md). This proves (2), including the endpoint $a=R$. The finite polynomials can be expensive as $c$ increases. The [marked calculation](MARKED.md) evaluates the rule by much smaller certificates on the three new cases.
