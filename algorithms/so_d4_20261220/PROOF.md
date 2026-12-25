# Exact fourth obstruction for $p=N-7$

## Terminal complex

Use the repository's native divided jets in the relative invariant complex of undeformed four-dimensional $\mathcal N=4$ SYM. The order-$k$ operation $Q_k$ is the [ordered fan](https://github.com/lbotao399-stack/All-loop-holomorphic-kernels/blob/dcab65c7d758aef018b61e0b71ce398dca20c4d4/main.tex#L4547). The [Taylor identities and nilpotence proof](../n4_d2_20261219/WARD.md#relative-complex-nilpotence-and-the-page-map) apply to the invariant trace pairing. In particular at each total order through four the sum of the ordered composites is zero. We use the [pagewise Cartan theorem](../pro_discovery_20261211/CARTAN_IMAGE_THEOREM.md) with its discriminant identity, quantum product, derivation and closed-completion hypotheses. Using these kernels as the physical perturbative differential assumes the holomorphic comparison with its original filtration, pairing and absence of additional inequivalent counterterms. The result is a differential in this complex. An untwisted energy coefficient would require a separate channel comparison.

Put $L=\lambda_+$, $M=\lambda_-$, $K=LM$ and $S=\operatorname{Tr}_N K$. At defining dimension $N\ge17$ take $p=N-7$, so $d=2p-N=p-7\ge3$. Grade $r$ has weight $(p-r,p-r;r,r,r)$, level $6p$ and maximal length $2p+r$. Every incoming coefficient has length $2p+r-1$. Its Taylor degree is $2p+r$, so it contains one second jet and all other jets are first jets. This includes every distribution of the derivatives. A kernel $Q_k$ with $k\ge2$ requires $3k$ flavour entries on $k+1$ inputs, whose total degree is at most $k+2<3k$. Thus these bare kernels vanish throughout the chain and its entire incoming quotient. All first-jet expressions are closed. The required equations use $Q_0+\hbar Q_1$.

We use the [stable terminal presentation](../orthogonal_descent_20261219/RELATIONS.md#passing-to-stable-equations). Its elementary relations are the classical graded exchanges plus $\hbar$ times the native action on their merged jet. Exchanges involving $L$ or $M$ are exact without corrections. In particular one may move them to the end in each trace, with $L^2=M^2=0$ and $ML=-K$ there. [Joins of distinct traces vanish](../orthogonal_descent_20261219/RESOLVENT.md#the-equations-and-multiplication-by-spectators) modulo these exchanges. Consequently the terminal equations admit multiplication by arbitrary first-jet spectators.

Choose the graded symmetric average inside every trace as section. Before finite-colour identities the ordered trace monomials are free over the formal parameter. Indeed a first nonzero ordered error would give a Cartan-detectable incoming map at arbitrarily large even defining dimension, by assigning independent diagonal planes to the factors. The Cartan theorem excludes it. Each fixed reduction coefficient is polynomial in the empty trace $N$, giving the identity at every $N$. Thus all equalities of ordered coefficients below lift to stable equations without dividing by $\hbar$.

## Finite relations

Use the [native pencil](../orthogonal_descent_20261219/FIRST.md#pfaffian-hessian) at $v=1$. In the auxiliary order $H,E,F$ these matrices are $\operatorname{diag}(1,-1)$ and the matrix units in positions $(1,2),(2,1)$. The column combinations $U_H,U_E,U_F$ of the three scalars have marker matrix $X$. Write $\eta,\xi$ for the two triples of odd markers in that order, and $t$ for the ordinary mixed marker. Then
$$
 P=\exp\left(\tfrac12\operatorname{Tr}_{2N}
 \log\left(1+\sum_{\substack{i\in\{H,E,F\}\\\mathrm{auxiliary}}}
 i\otimes (U_i+\eta_i L+\xi_i M)
 +t\,1_2\otimes(LM-ML)\right)\right).
$$
In this sum $i$ denotes the indicated auxiliary matrix. Odd markers precede the colour letters. This is the normalized Pfaffian of degree at most $N$ in pencil entries. $R_r(p)$ means apply $\det(\partial_X)^r$ at zero and extract the ordered six single markers, then $t^{p-r-3}$. The determinant pairing is
$$
 D_r=\det(\partial_X)^r(\det X)^r=r!(r+1)!(r+2)!/2 .
$$
To obtain $W_4$ make the change
$$
 U_H\longmapsto U_H+w(U_H LM-MLU_H)/2
$$
in $P$ and take the order-four determinant derivative, the same six markers and $w^3t^{d-3}$. This is an ordinary coefficient with no $3!$ multiplier. Skew transposition sends $U_H LM$ to $MLU_H$, so the extra path is skew **before** imposing any relations. After the exact gaugino exchanges its increment is $wU_HK$.

The pencil degrees are
$$
 \begin{array}{c|ccc}
 &R_3(p)&S R_3(p-1)& W_4\\ \hline
 \text{degree in the Pfaffian}&9+6+d+1&9+6+d&12+6+d-3\\
 &N+2&N+1&N+1 .
 \end{array}
$$
Each vanishes in the physical finite-colour space. At $N=17$ the three degrees are $19,18,18$.

## All earlier images

The [orthogonal determinant presentation](../structural_reduction_20261204/SFT_STRAIGHTENING.md) spans all finite identities in the reflection-even space. The reflection average preserves the pure right-hand side, and pairs of epsilon tensors reduce to ordinary contractions. In the notation of [the complete finite relation proof](../orthogonal_descent_20261219/RELATIONS.md), $I_r$ denotes first-jet identities and $J_r$ identities with one second jet. Lifting a finite primitive to stable traces gives errors in $I_r$ at each grade, and conversely. Modulo the terminal equations $Q_0J_r$ only adds $-\hbar Q_1J_r\subset\hbar I_{r-1}$. This keeps the whole earlier-image space, including stable cycles.

For an exclusion one may apply the [six corrected reverse shifts followed by the six strict forward shifts](../orthogonal_descent_20261219/RELATIONS.md#which-taylor-components-are-needed) to the putative equation. The resulting pure right-hand side is a nonzero multiple of the original since $p\ge3$. The positive reverse corrections on that side have negative final flavour counts. They are retained on the primitive. Averaging over the two special linear groups before applying the forward shifts then restricts the errors to the sixfold image of singlets. This argument does not assume that the primitive is a single highest-weight word.

By the [whole-weight path bound](../higher_lifts_20261211/ORDERED_RELATION_PROOF.md) a determinant of size $D\ge N+1$ has defect
$$
 0\le e=p+2r+3-D\le p+2r+2-N=2r-5 .
$$
Hence through grade two the reduced error space is zero. At grade three only $e=0,1$ occur. For clarity, the [congruence bound](../orthogonal_descent_20261219/RELATIONS.md#bounding-the-entire-quotient-from-above) eliminates closed spectators in favour of open paths and larger determinants. In the chart with invertible scalar columns, translation removes the two gaugino-linear vectors. Positive traceless congruences leave the mixed parameter and higher even path tensors. A higher component with $n$ scalar and $g=0,1,2$ gaugino slots, $n+g\ge4$ even, costs $n+g/2-2$. At cost zero there is only the elementary pencil. At cost one there is only a two-scalar component with both gauginos, with a unique scalar trace contraction. A single odd component would cost at least $3/2$. Consequently there are at most **two** earlier directions. Restriction to this chart bounds polynomial identities because the determinant of the scalar columns is a non-zero-divisor, including on the exterior coefficient ring.

Both grade-three rows are in this sixfold image. Start with the unshifted scalar columns and shift the three underlying scalars. The two triples of induced markers on the columns are obtained with $X$ on each triple. Extracting all six thus inserts $(\det X)^2$. The determinant pairing of order five on the shifted expression is $D_5/D_3$ times the order-three pairing on the six marked columns. The unshifted coefficient is a finite relation of exactly the same Pfaffian degree. $S$ is fixed by all forward shifts. Hence both rows belong to the space just bounded.

The two grade-three rows above attain the bound. Their independent grade-two values are exhibited below. Thus no linear combination of earlier errors can be a nonzero pure class, even if arbitrary homogeneous solutions are added at every lower step. In particular $[S^p]$ is a nonzero class through page four.

## What the grade-two calculation must retain

Write $\tau,\tau_L,\tau_M,\tau_K$ for ordinary colour traces of scalar words with the indicated insertion appended, using $\tau$ for no insertion. The six-marker coefficients are invariant under further translations of the scalars by odd multiples of $L,M$. Indeed the six shifts already take the top exterior coefficient. Replacing a scalar in the extra $w$ path by either gaugino gives zero by exact gaugino exchanges. The symmetric-average section commutes with the shifts by moving each inserted gaugino to the end. Thus this invariance holds separately at each ordered grade.

Localize the stable polynomial ring temporarily at $S$ to translate $\tau_L(\phi^i),\tau_M(\phi^i)$ to zero for each flavour $i$. The translation matrix has cross entries $\pm S$. Localization is injective since $S$ is a free even generator before finite specialization. At remaining grade two the scalar determinant tensor has two columns of height three. Any symmetrized trace with more than two scalar slots is killed by antisymmetry in a column. Skew reversal kills all odd total trace lengths after ordering. Only the two symmetric forms $G,Y$ given by $\tau(\phi^i\phi^j)$ and $\tau_K(\phi^i\phi^j)$ remain besides $S$. At fixed weights substituting $S=1$ simply extracts its required power.

By scalar congruence take $G$ to the identity and $Y$ diagonal on the dense set where $G$ is nonsingular and $G^{-1}Y$ has distinct eigenvalues. The expression is symmetric in the three eigenvalues, and at most linear in each since each flavour occurs twice. Its four elementary symmetric coefficients are therefore separated by $Y=yG$, which gives $1,3y,3y^2,y^3$. All identities on this slice lift by polynomiality. Odd remaining grades vanish by the same trace reversal, since their total lengths are odd.

For an integer $m\ge0$ let the grade-two column with exponent $m$ be the classical six-marker coefficient of
$$
 P\big|_{t=0}\, g^m,\qquad
 g=\tau_K\big((1-U_H^2-U_EU_F)^{-1}\big)
$$
under $\det(\partial_X)^2/D_2$. The two columns used below have exponents $d+2$ and $d+1$, the latter multiplied by $S$. In this classical formula all scalar words are symmetrized. For the explicit coefficient test use the auxiliary half trace form $B$ on $H,E,F$, of determinant $-1/4$. With $G=1$, put $Z=X^{\mathsf T}X B$, $q=\operatorname{tr}Z$, and let $e_2(Z)$ be the sum of its principal minors of order two. Terms with scalar moments above two have already been excluded. The ordinary log is $-q/2$, $g=1+yq$, and the two-marker matrix is $B((1+yq)1_3+2yZ)$ by two derivatives of the $K$ log. Moving the three minus markers after the plus markers gives the negative determinant. The column is therefore the degree-six pairing of
$$
 \frac14 e^{-q/2}(1+yq)^m
 \left((1+yq)^3+2yq(1+yq)^2+4y^2 e_2(Z)(1+yq)+8y^3\det Z\right).
$$
The three pairings on $q^3,q e_2(Z),\det Z$ are
$$
 \frac{\det B}{144}\,(6\cdot6\cdot8,9\cdot24,144)
 =(-1/2,-3/8,-1/4).
$$
Indeed for the identity auxiliary form the first test has six permutations of three distinct squares, with multinomial coefficient six. In the second each of the nine squared minors pairs with its complementary square, giving $8+8+8$. The last test is the squared determinant. Congruence restores $\det B$. Hence the column with exponent $m$ begins with $1/384$ and $-(m+5)y/64$. The determinant for exponents $d+2,d+1$ in the constant and linear tests is $1/24576$.

## Calculation of the three relations

For displaying the elimination multiply a row of determinant order $r$ and mixed exponent $m$ by $m!/(2^mD_r)$. This operation on rows is undone in the final primitive. In the two grade-two columns above and the pure column $S^p/4$, the result is
$$
\begin{array}{c|ccc}
 &d+2&d+1\ \text{with }S&\text{pure}\\ \hline
 R_3(p)&d+3&0& d(d+1)(d+5)/6\\
 S R_3(p-1)&0&d&d(d-1)(d-2)/6\\
 W_4&-1/6&1/6&-(d-1)/6 .
\end{array} \tag{1}
$$
In a grade-$r$ row the first two columns carry $\hbar^{r-2}$ and the last carries $\hbar^r$. The grade-three first actions follow from the [root Hessian](../orthogonal_descent_20261219/FIRST.md) with sign reversed for the relation, or from the coefficient of $x$ in [the all-order identity (4)](../orthogonal_descent_20261219/RESOLVENT.md#native-determinant-extraction). The two factors are $(1+2x)(1+x)^{d+1}$ and $(1+x)^d$. In particular the two earlier rows are independent on their leading ordered grade.

### The three marked paths

Write $\zeta=\hbar\det X$ with the **positive** sign in the original scalar columns. In the half trace-log a marked path can occur only once in a trace, and never with another gaugino. Its coefficient $J$ is the $H$-count of the half trace-log with a $K$ insertion. Thus $w^3$ gives $J^3/6$. At order zero each $J$ uses at least two $H$ slots, because the auxiliary determinant depends on $U_H^2$. Six such slots exceed the available four. The leading ordered grade of $W_4$ is zero.

Each $J$ contains at least one $H$ slot. At order two the only possible distribution of four slots is $1,1,2$ and permutations. Three single-slot factors would already have order at least three. For a single slot, rotate the marked letter to the front and use alternation of $E,F$ in a nonzero auxiliary trace. This gives
$$
 \frac12\sum_{\substack{k\ge1\\\mathrm{alternating\ auxiliary\ words}}}
 \tau_K\left(U_H\left((U_EU_F)^k-(U_FU_E)^k\right)\right).
$$
Telescope the two powers with one $[U_E,U_F]$ between them. The [native $K$ cut](../orthogonal_descent_20261219/THIRD.md#trace-calculation) at the unique complementary $U_H$ contributes $-2\zeta$ times the two traces of the arcs. The resulting single-slot factor to order one is
$$
 -\zeta\,\tau_K\big((1-U_EU_F)^{-1}\big)^2 .
$$
The order-zero two-slot factor supplies $-\tau_K(U_H^2)$, since its longer symmetric moments vanish in grade two. With the $H$ slots saturated one can extend the transverse geometric series to $g$. The determinant extraction and all other factors are invariant under rotations of the auxiliary trace form, so the average of $\tau_K(U_H^2)$ is $\tau_K(U_H^2+U_EU_F)/3=(g-S)/3$ in this projection. Consequently the required factor, including the three choices of two-slot trace, is
$$
 \frac3{3!}\,(-\zeta)^2g^4\left(-\frac{g-S}{3}\right)g^{d-3}
 =-\frac{\zeta^2}6\big(g^{d+2}-Sg^{d+1}\big).
$$
Pairing $(\det X)^2$ takes the divided determinant pairing of order four to the divided pairing of order two by the Cayley identity. This proves the entire grade-two part of the third row.

### Pure entries

For these entries set all nonempty symmetric scalar moments to zero, $S=1$, and the empty unmarked trace to $N$. No moment omitted this way can feed a pure coefficient in the ordered section. The [scalar and marked cut equations](../orthogonal_descent_20261219/THIRD.md#trace-calculation) with zero symmetric mean at each positive order give the following series. $A$ is the ordinary half trace-log, $C$ the multiplier of the two-marker half trace form, $g$ the half trace of the inverse with $K$, and $J$ the marked variation. The symbol $g$ here retains its positive-order terms.
$$
 \begin{array}{c|rrrr}
 [\zeta^j]&A&C&g&J\\ \hline
 0&0&1&1&0\\
 1&4-2N&4&3&-1\\
 2&32-10N&28&20&-20/3\\
 3&(928-224N)/3&240&168&-56 .
 \end{array}
$$
For a reproducible finite sum for each entry, enumerate the words with $j$ copies of each auxiliary letter. Multiply their ordered trace by the auxiliary trace of the word. With $n=3j>0$ the ordinary log factor is $(-1)^{n+1}/(2n)$, the inverse factor is $(-1)^n/2$ using the $K$ trace, and the $H$ count multiplies the $K$ log by $j$. This gives $J_j=-g_j/3$ at positive order. For $C$ insert one auxiliary $H$ at the front and another in each of the $n+1$ gaps with factor $(-1)^n/2$ and the $K$ trace. The unmarked split is linear in the unmarked trace with an additional $K$ reversal term. Hence $A$ is affine in $N$ and the other series are independent of $N$. [The replay](verify.py) checks the cut sums at $N=17,18$.

Six markers give $-\det B\, C^3=C^3/4$. The mixed variable contributes $\exp(2tg)$. Thus the three entries in the pure column, after removing $1/4$, are
$$
 \begin{aligned}
 [\zeta^3]\exp(A)C^3g^{d+1}&=d(d+1)(d+5)/6,\\
 [\zeta^3]\exp(A)C^3g^d&=d(d-1)(d-2)/6,\\
 [\zeta^4]\exp(A)C^3g^{d-3}J^3/6
 &=-\big(4-2N+12+3(d-3)+20\big)/6=-(d-1)/6 .
 \end{aligned}
$$
For instance with $m=d+1$ or $d$ the first three log coefficients of $\exp(A)C^3g^m$ are $16-2N+3m$, $92-10N+31m/2$, and $(2272-224N)/3+117m$. Adding the cubic of the first divided by six, the product of the first two and the third gives the displayed coefficients. The fourth-order extraction needs only the linear term of the common factor and the first two positive coefficients of $J$.

## Corrections and the page quotient

Add $\hbar/6$ times the first row of (1) divided by $d+3$ and subtract $\hbar/6$ times the second divided by $d$ from the third. The positive grades cancel and the pure pairing is
$$
 \frac{\hbar^4 S^p}{4}
 \left(-\frac{d-1}6+\frac{d(d+1)(d+5)}{36(d+3)}
                    -\frac{(d-1)(d-2)}{36}\right)
 =\frac{\hbar^4 S^p}{12(d+3)}.
$$
Undoing the third row multiplier gives a stable equation with leading term $W_4$. The grade-three combination to use is
$$
 \frac{5(d-2)(d-1)d(d+1)}{4(d+3)}R_3(p)
 -\frac{5(d-2)(d-1)}2 S R_3(p-1).
$$
At $N=17$ this proves the exact congruence
$$
 W_4+5\hbar\big(R_3(10)-S R_3(9)\big)
 -14400\hbar^4 S^{10}
 \in\operatorname{im}(Q_0+\hbar Q_1). \tag{2}
$$

Here is a finite-sum prescription for the primitive $h$ used in [the chain](README.md#the-chain). For each trace, subtract its graded symmetric average by averaging the differences from every permutation of the labelled positions. Move each next required position to the left by adjacent interchanges. At each difference replace the adjacent pair by its divided second jet with the sign for its classical graded commutator, including the graded prefix sign of $Q_0$ and all previous interchanges. For identical odd letters the difference is twice the square, so use twice the divided square primitive. For a product telescope the replacement of one trace at a time, in the written order. This gives $Q_0h$ equal to the identity minus the symmetric section. Traces zero by reversal are zero in that section. In particular the construction uses only rational sums of specified native words.

Use $h$ on $W_4$, then on the displayed grade-three combination minus $Q_1O_0$, then on $-Q_1O_1$ and $-Q_1O_2$. These give $O_0,O_1,O_2,O_3$. At each step the classically ordered part is zero by taking the leading coefficient of the remaining stable equation. At the end the pure term with a minus sign minus $Q_1O_3$ is a classical boundary by the same argument. Specialization kills the three finite relations. Thus the first three obstructions vanish, and
$$
 d_4[O_0]=[Q_1O_3]
 =-\frac{2^{d-3} D_4}{12(d+3)(d-3)!}[S^p].
$$
For $d=3$ the derivative factors are $D_3=8640$ and $D_4=1036800$. In particular (2) gives the sign of the induced differential opposite to the unsubtracted relation pairing.

Differences of choices with the same leading representative start one order later and give only earlier incoming images on the pure line. Conversely the finite identity argument above allowed every such chain. The pure line is nonzero on page four, so this obstruction cannot be removed. If the source were zero on that page, subtracting the appropriate earlier boundaries and their filtered primitives would remove its leading term by nilpotence, giving an earlier hit on $S^p$. Equivalently a zero class maps to zero on the well-defined fourth page. This proves nontriviality of both endpoints without assuming that every grade-four relation is generated by $W_4$.

## Two exact checks

For $N=17$ the rows with **only** $D_r$ divided out in the original order are

| Relation | $1$ | $y$ | $y^2$ | $y^3$ | Pure |
|---|---:|---:|---:|---:|---:|
| $R_3(10)$ | $1/96$ | $-5/8$ | $45/4$ | $-60$ | $8/3$ |
| $S R_3(9)$ | $1/96$ | $-9/16$ | $9$ | $-42$ | $1/3$ |
| $W_4$ | $0$ | $1/384$ | $-3/32$ | $3/4$ | $-1/12$ |

The earlier minor is $1/1536$. Adding the difference of the first two rows divided by $24$ to the third gives $(0,0,0,0,1/72)$. An exploratory auxiliary determinant with the common six-marker minus sign stripped gave $-1/72$. Both published calculations restore the ordered marker coefficient and then take the negative for the differential.

[The first computation](verify.py) uses the closed grade-two polynomial above and the independent shear solution for pure coefficients. It tests 13,232 scalar word values and the rational elimination at 79 specializations. The formula in $d$ follows algebraically above.

[The second computation](native.py) uses the literal $Q_0$ split and $Q_1$ action on a merged jet. It solves the trace values by adjacent differences and zero mean within each content. At order one a cut can leave at most two factors of at most two scalar slots each. Consequently the nonzero input lengths with positive order for that test are $3,5,7$, containing all three flavours. At orders two and three only the pure parts are needed, with balanced lengths $6,9$. For $W_4$ at grade two each contributing factor has at most order one by the $H$ count. For its pure fourth entry a single trace can use at most order two since the other two marked factors cost at least one each. The code checks cyclicity, signed reversal and all adjacent differences, then expands $H,E,F$ literally and performs both determinant derivatives on the Gram monomials. It uses 2,718 distinct native pair actions, 7,464 scalar word values and 18,504 adjacent checks. The two replays share the earlier-image proof and the sufficient coefficient test.
