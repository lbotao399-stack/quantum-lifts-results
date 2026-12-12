# A Wick formula for the complete orthogonal terminal quotient

Use the native dotted-first grading. The three scalar letters are denoted $X,Y,Z$ in this order and the odd first jets are $U=\lambda_+$ and $V=\lambda_-$. In particular $S=\operatorname{Tr}_N UV$. We work throughout over characteristic zero in the relative holomorphic jet complex. For even defining dimension the calculation concerns reflection-even inputs. Reflection commutes with the differential and the target has even reflection. All epsilon pairs reduce to trace diagrams.

The [source and kernel count](../so19_first_image_20261208/SOURCE_ORDER_SUPPORT.md) is used without the optional Taylor-Ward refinement. At fixed $p$, the first-jet part of grade $s$ has weight $(p-s,p-s;s,s,s)$ and length $2p+s$. Its predecessors have one second jet and all other jets are first jets. Every allowed correction remains of that form. No higher bare term on $k+1$ slots can consume $3k$ scalar slots when $k\ge2$, since $k+2<3k$. All first-jet words themselves are closed. Thus the full map to these terminal spaces is $Q_0+\hbar Q_1$ on the indicated predecessors. The argument uses the native differential and its formal applicability hypotheses. It makes no comparison with a renormalized microscopic current.

## The contraction

Keep the orthogonal colour rule $\sum_C(T_C)_{ij}(T_C)_{kl}=\delta_{il}\delta_{jk}-\delta_{ik}\delta_{jl}$. Its inverse pairing on skew matrices is $(A,B)=\operatorname{Tr}(AB)/2$. For the calculation take large even dimension $2m$ and a null basis indexed by $\pm i$, $1\le i\le m$, with metric pairing $i$ with $-i$. Roots $a=e_i-e_j$ use signed indices, $e_{-i}=-e_i$, $|i|\ne|j|$. Choose one presentation of each opposite pair, with root vectors $E_a=e_{ij}-e_{-j,-i}$, $E_{-a}=e_{ji}-e_{-i,-j}$ in matrix units. Then $(E_a,E_{-a})=1$ and $H_a=[E_a,E_{-a}]$. The sums over $a$ below include both signs exactly once.

Restrict $X,U,V$ to diagonal matrices with entries $x_i,u_i,v_i$ and their negatives. The $u_i,v_i$ are exterior variables. The diagonal parts of $Y,Z$ are similarly $y,z$. For root components of $Y,Z$ use the finite algebraic Wick expansion, with zero mean and sole nonzero contraction
$$
 \langle Y_a Z_{-a}\rangle=-2\hbar w_a,\qquad
 w_a=\frac{a(U)a(V)}{a(X)},\qquad w_{-a}=-w_a .
$$
Explicitly, $\partial_{Y,a}$ is the directional derivative along $E_a$ and likewise for the other matrices. Apply
$$
 \exp\left(-2\hbar\sum_a w_a\partial_{Y,a}\partial_{Z,-a}\right)
$$
and then set the root components to zero. The exponential terminates on polynomials. This is an evaluation formula, with no choice of measure, contour or analytic continuation in a coupling.

## Exact Ward identity

Consider the second jet on scalar labels 2 and 3, with adjoint-valued coefficient $F$, putting the second jet first. Gauge invariance means $F$ is equivariant. In [the native classical rule](https://github.com/lbotao399-stack/quantum-lifts-results/blob/ee4585bc41bc4fd8e2e06567b2e6139b019ab47a/algorithms/su3_independent_prime_20261118/runtime/work/cluster-next-v2.nosync/work/so8-bmn/vendor/fortuity/full/letters.py) its split is $[Y,Z]$. The [native pair rule](https://github.com/lbotao399-stack/quantum-lifts-results/blob/ee4585bc41bc4fd8e2e06567b2e6139b019ab47a/algorithms/su3_independent_prime_20261118/runtime/work/cluster-next-v2.nosync/work/so8-bmn/vendor/fortuity/full/q1.py) for this jet and $X$ is
$$
 -\sum_C [T_C,U]\otimes[T_C,V]+\sum_C[T_C,V]\otimes[T_C,U].
$$
On the two root legs $a,-a$ its coefficient is $a(U)a(V)-a(V)a(U)=2a(U)a(V)$. No diagonal derivative contributes. These signs include the order of the two output odd letters. Cyclic rotation of the scalar labels has positive determinant. The split $[X,Y]$ in the third equation gives $\sum_a a(X)Y_a(E_a,F)$. Its contraction against any $F$ is exactly $-2\hbar\sum_a a(U)a(V)\langle(E_a,\partial_{Z,-a}F)\rangle$. The split $[Z,X]$ works with the opposite skew contraction. The other second jets impose ghost commutations or squares. The pure diagonal ghost equations vanish directly. A commutation with an off-diagonal variable gives $a(U)w_a=0$ or $a(V)w_a=0$, so all these equations also vanish with arbitrary spectators.

For the remaining split $[Y,Z]$, put $c=-2\hbar$. The Wick expectation of its pairing with $F$ is
$$
\begin{aligned}
 &c\sum_a w_a\left\langle
 (H_a,F)-\sum_{T=Y,Z}a(T_{\rm diag})(E_a,\partial_{T,-a}F)
 \right\rangle\\
 &\qquad -c^2\sum_{a,b} w_a w_b
 \left\langle([E_a,E_b],\partial_{Y,-b}\partial_{Z,-a}F)\right\rangle .
\end{aligned}
$$
The first line uses the contraction of $Y_a$ with $Z_{-a}$ and the two possible contractions with $F$. The second line uses both contractions with $F$, with opposite signs. By equivariance in direction $E_{-a}$,
$$
 a(X)\partial_{X,-a}F=[E_{-a},F]-
 \sum_{T=Y,Z,U,V}\partial_{T,[E_{-a},T]}F.
$$
The derivative along a variable vector here means directional derivative holding that vector fixed. On multiplication by $w_a$, the $U,V$ terms vanish. Pairing with $E_a$ gives $(H_a,F)$ from the first term. Thus the quantum correction
$$
 -c\sum_a w_a\,a(X)\langle(E_a,\partial_{X,-a}F)\rangle
$$
cancels the whole first line. The remaining part is
$$
 c\sum_{a,b}w_a\left\langle
 (E_a,Y_b\partial_{Y,[E_{-a},E_b]}F
     +Z_b\partial_{Z,[E_{-a},E_b]}F)\right\rangle .
$$
Contract $Y_b$ and $Z_b$ against $F$. Equivalently collect the coefficient of $\partial_{Y,-b}\partial_{Z,-a}$ for fixed $a,b$ in this expression and the preceding second line. When $a+b$ is a root, the $Y$ term involves $[E_{-a-b},E_a]$ with component $(E_{-a-b},[E_a,E_b])E_{-b}$. The $Z$ term involves $[E_{-a-b},E_b]$ with opposite component on $E_{-a}$ and the opposite contraction sign. The sum is therefore
$$
 c^2\{w_{a+b}(w_a+w_b)-w_aw_b\}
 \left\langle([E_a,E_b],\partial_{Y,-b}\partial_{Z,-a}F)\right\rangle=0.
$$
Indeed in $w_{a+b}w_a$ only the numerator $b(U)b(V)$ from the first factor survives, and in $w_{a+b}w_b$ only $a(U)a(V)$ survives. The common numerator is multiplied by
$$
 \frac{1}{(a+b)(X)a(X)}+\frac{1}{(a+b)(X)b(X)}
 -\frac{1}{a(X)b(X)}=0.
$$
The opposite-root and Cartan-derivative cases contain $w_a^2$ or $w_aw_{-a}$ and vanish. Other absent root brackets give zero. This proves that the evaluation kills the complete differential on all allowed coefficients.

## Polynomiality and the dimension parameter

The factors $a(X)$ in the denominator cause no pole on invariant inputs. Along a generic root wall there can be only a simple pole, since $w_a^2=0$. Its residue contains $a(U)a(V)$, so one may set $a(U)=a(V)=0$ in the rest of the expression. At $a(X)=0$ the Wick operator on the other root spaces is invariant under the root $\mathfrak{sl}_2$. Indeed along each string of these other roots all three eigenvalues of $\operatorname{ad}_X,\operatorname{ad}_U,\operatorname{ad}_V$ coincide, and the inverse metric pairs opposite strings. The operator is zero on the centralizer of $X$. After applying that regular operator and restricting $Y,Z$ to the centralizer, the result is invariant in the two $\mathfrak{sl}_2$ triplets. Their invariant polynomials are generated by the three quadratic inner products, by the two-vector orthogonal invariant theorem. At the diagonal pair of triplets the antisymmetric mixed derivative
$$
 \partial_{Y,a}\partial_{Z,-a}-\partial_{Y,-a}\partial_{Z,a}
$$
kills all three products and every polynomial in them, since each first root derivative vanishes there. This proves zero residue. The argument applies coefficient by coefficient in the exterior algebra. Cancelling all the distinct linear poles gives a polynomial. It is invariant under signed permutations of the planes, using the reflection-even hypothesis.

For fixed trace input the Wick result has a finite expansion in sums over distinct planes, with coefficients polynomial in $m$. To see this directly, group each trace and contraction expansion by the set of plane labels used. Each set contribution is polynomial by inclusion and exclusion on subsets, using the preceding pole proof for each subset. Only boundedly many labels occur because the number of slots and contractions is bounded. For any monomial with $q$ occupied planes, the unused labels in a set of size $q+k$ contribute $\binom{m-q}{k}$. Each occupied plane carries even total degree by independent sign reversal. Distinct-plane sums equal products of power sums plus lower counts, by inclusion and exclusion on coincident planes with Koszul signs. Here the power sum is the restriction of half the defining trace of the corresponding even monomial. Repeated identical odd factors vanish. Thus the result is a unique polynomial in $N=2m$ in the stable graded-commuting trace space. The same argument applies when the input coefficients are already polynomial in $N$.

At order zero this is the ordinary stable terminal quotient. In detail, the second-jet images allow each adjacent graded interchange in each trace, including the relations killing repeated odd letters. Skew reversal then kills every odd-length trace. Distinct graded multisets of the remaining even traces are independent on sufficiently many planes by their top distinct-plane terms. This proves both the stable basis and its exact classical kernel.

The native differential on formal traces is polynomial in $N$ by the orthogonal completeness tensor, with a factor $N$ for an empty loop. The Ward identity just proved at large even dimensions is therefore a stable polynomial identity in $N$, and specializes also at odd integers. This continuation is in the coefficients of formal traces. It is never an assertion that Cartan restriction at a fixed small rank is faithful.

## Using the map to exhibit actual chains

Write $\mathcal T$ for this stable map with $N$ specialized in its coefficients. Suppose a finite series of first-jet trace polynomials $B$ has $\mathcal T(B)=0$. At the lowest present order its ordered trace reduction vanishes. Grade-sort adjacent letters as above and telescope the differences, replacing the swapped pair by its native second jet with the preceding Koszul sign. For equal odd letters use the native square split. To eliminate an odd-length sorted trace use half the difference from graded reversal, realized by the same adjacent swaps. This gives a literal $Q_0$ primitive. Subtract its full $Q_0+\hbar Q_1$ image from $B$, and repeat with the next coefficient. The exact Ward identity keeps the remaining series in the kernel at every step. At grade zero the primitive has no scalar slots, so it has no $Q_1$ image. This terminates and proves exactness with an executable finite-sum prescription for every chain coefficient. Any other classical primitive differs by a stable cycle, whose subsequent quantum image has zero evaluation by the same Ward argument.

At finite colour let $I$ be the specialization ideal in the stable trace spaces. Every reflection-even native cochain lifts by orthogonal invariant theory. Taking the stable derivative of any finite chain introduces only a series of elements of $I$ in addition to the displayed endpoint. Conversely the preceding kernel argument constructs a finite chain from any such series with the desired evaluation. Thus a first-hit test at order $r$ is the question whether one can match the pure endpoint $\hbar^r S^p$ by
$$
 \mathcal T\left(\sum_{s=0}^r\hbar^{r-s} B_s\right),
 \qquad B_s\in I\ \text{in first-jet grade }s .
$$
For a **lower-page exclusion** one must span all these possible contributions, including every relation and correction. An explicit matching series alone establishes an upper bound on the first hit. No smaller order is excluded by its existence.

## Multiplicativity and choice of scalar axis

A surviving set of contraction roots is linearly independent. Their
$a(U)$ factors occur in an exterior product. At a Cartan point the
directions differentiated in **each** gauge-invariant input factor
sum to weight zero. Each contraction brings one root and its opposite,
so linear independence puts both legs in the same factor. The Wick
exponential therefore evaluates a product of invariant factors as
the product of their evaluations. This argument is valid also for
odd invariant factors in their given order. The stable identity follows
by polynomial continuation.

Products of the single traces
$$
 \operatorname{Tr}_N\big((b_1 X+b_2Y+b_3 Z)^k U^e V^f\big),
 \qquad e,f\in\{0,1\},\quad k+e+f\text{ even},
$$
span the stable ordered quotient by polarization. Their evaluations
are exactly classical. Indeed the two derivatives with respect to the
same linear combination commute, so the summands for $a,-a$ cancel.
It follows by the kernel construction that a change of scalar basis
of determinant one does not change the map. Both maps agree on these
lifts of the ordered basis and kill the same differential, since the
native alternating tensor is unchanged. Any input reduces successively
to a series of such lifts modulo that differential.

For instance a substitution
$Y\mapsto Y+\epsilon X^k U^eV^f$ with graded symmetrization of the
inserted path of odd total length commutes with the evaluation, the
right-hand side acting by ordinary substitution on the ordered output.
Here $\epsilon$ has the parity required to make the added term even.
The inserted matrix is diagonal when $X,U,V$ are diagonal and no Wick
derivative acts on it. By scalar basis independence this also applies
to any two distinct adapted axes. In particular the coefficient of
$\epsilon$ cannot contribute to an ordered output consisting entirely
of bilinear traces if $k+e+f>1$.

