# No first eighth differential on a pure orthogonal power

[Examples](README.md) · [A mixed target reached at order eight](MIXED_EIGHT.md) · [New residue](SEVENTH.md) · [Replay](eighth.py)

In the [relative terminal problem](../so_d4_20261220/PROOF.md#terminal-complex) of $SO(N)$, $N\ge9$, take $S=\operatorname{Tr}_N(\lambda_+\lambda_-)$. **No $[S^p]$ first receives a differential at order eight.** This concerns pure powers. It places no such restriction on general targets.

For $N/2<p<N-2$ put $c=N-p-2$, $d=2p-N$. In particular the following three changes in the first order are exact for every $d\ge3$.

| $c$ | $N$ | $p$ | First order |
|---:|---:|---:|---:|
| 10 | $24+d$ | $12+d$ | [7](SEVENTH.md) |
| 11 | $26+d$ | $13+d$ | 9 |
| 12 | $28+d$ | $14+d$ | 9 |

The [outer ranges](../power_rule_20261220/RULE.md) are Cartan-visible or classically zero. For $c\le8$ the [unmarked bound](../orthogonal_descent_20261219/ALL_POWERS.md) is at most seven. For $c=9$, $d\ge3$, use [the marked seventh order](../power_rule_20261220/MARKED.md). At $c=10$, $d=1,2$, use the [two complete ninth-order tests](../orthogonal_descent_20261219/NINTH.md).

## Reduction of grade eight

Use the [six shifts and all finite identities](../orthogonal_descent_20261219/RELATIONS.md). A hit by order eight requires a combination of relation rows with zero positive-grade ordered value and nonzero pure value. A relation that is the classical derivative of a one-second-jet identity can be pushed down one grade. Its first variation is a lower identity, kept in the problem. Homogeneous corrections therefore remain available. The terminal Taylor excess excludes bare operations from $Q_2$ onward in these primitive equations.

At grade $j$ the maximum defect is $2j-c$. The [full upper and ordered lower counts](../orthogonal_descent_20261219/cartan_rank.py) at grade eight are as follows. The mixed count before higher components is $m=p-11$.

| $c$ | $m$ | Upper counts by increasing defect | Ordered dimension |
|---:|---:|---|---:|
| 9 | 1 | $1,1,1,5,4,21,8,78$ | 119 |
| 9 | 2 | $1,1,3,5,16,20,81,63$ | 190 |
| 11 | 3 | $1,1,3,8,16,45$ | 73 |
| 11 | 4 | $1,1,3,8,20,45$ | 76 |
| 11 | $\ge5$ | $1,1,3,8,20,50$ | 80 |
| 12 | $\ge4$ | $1,1,3,8,20$ | 33 |

In the first two rows and the last, ordering is injective. The last row also applies through any smaller maximum defect at $c>12$, with no grade if $c>16$. Thus in these cases every possible grade-eight relation reduces to lower grades. For the ranges of $m$, check $m$ at the endpoint and one beyond it. There are at most five gaugino pairs on higher components at defect five, four at defect four. Beyond these counts the quadratic-label tail has positive length for every type. The rotated upper complement and the disjoint lower component of the [skew character](../power_rule_20261220/MARKED.md#exclusion-of-every-earlier-image) are then independent of $m$. The bound on poles at defect five is given below.

### The possible excess at $c=11$

Only defect five has a gap. Work with the [normalized rows](SEVENTH.md#full-residue) including $w!m'!/2^{m'}$ for the actual remaining mixed power $m'$ and the divided determinant. In the subscript indicate the grade. Inside parentheses list the markers to extract, writing $\rho$ for the linear mark, $s$ for the pure cubic change $X_H\mapsto X_H+sX_H^3$ and $\delta,\alpha,\beta$ for the mixed cubic and odd pair in [the new identity](PAIRED.md). Each separate row is divided before taking combinations. Use
$$
\begin{aligned}
 A&=(\rho^3s)_8-3(\rho^2\delta)_8+12(\rho^4)_8,\\
 B&=(\rho^2\delta)_8+(\rho^2\alpha\beta)_8+9(\rho^4)_8,\\
 E&=(\rho^5)_8 .
\end{aligned}
$$
At $m=3$ use only $B-3A/4$, canceling the unavailable $\rho^4$ terms before evaluation. At $m=4$ use $A,B$. At $m\ge5$ use all three.

Their leading symbols vanish. For $B,E$ this follows from the six-slot bound in [equation (1)](PAIRED.md) and the two slots of $b$. For $A$ differentiate the entire coefficient of $\rho^3$. On varying one of the three $J$ factors the multiplier is $i-3$ on a term of the mixed cubic with $i$ original $H$ letters. At total axial degree eight only $i=4$ contributes, so these terms cancel $3(\rho^2\delta)_8$. Varying the mixed resolvent costs at least four slots in addition to the six in $J^3$. On the six-marker part the first relative variation is $-12 J_2/g_0$ by the [zero-cut calculation](CUTS.md#grade-six-and-cutoff-checks), where the subscripts keep the indicated axial degree. The last summand of $A$ cancels that value. The cancellation at $m=3$ can equivalently be made after inverting $S$ in this leading calculation.

To see that this suffices, take a functional on the grade-eight identity quotient annihilating the indicated rows. At defect five there are respectively $47,47,52$ contractions before the pole test. There are at most ten scalar slots. The terms with all ten along the first axis are indexed by
$$
 s_4^2 k_2,\quad s_4 a_3 b_3,\quad
 s_4 k_2^3,\quad a_3 b_3 k_2^2,\quad k_2^5
$$
in the normalized norm polynomial. Here $s_4$ is the pure quartic, $a_3,b_3$ carry one gaugino each and $k_2$ carries both. The last monomial requires $m\ge5$. Complete each by the remaining mixed power. These axis evaluations are independent across their types. Each has a nonzero contraction by taking all scalar slots along one direction and the two odd entries in their given order.

On the [corank-one slice](../orthogonal_descent_20261219/RELATIONS.md#regularity-test) let the first linear direction be $h X+\eta L+\xi M$, take the quadratic $X^2+tLM$ and the free cubic $fX^3$. Substitute $(X-\eta L-\xi M)/h$ for $X$. The quartic before substitution is the linear direction times $fX^3$ minus the square of the quadratic. Thus
$$
 \begin{aligned}
 s_4&=-h^{-4}+fh^{-3},&
 (a_3,b_3)&=(4h^{-4}-3fh^{-3})(\eta,\xi),\\
 k_2&=-2t h^{-2}+(12h^{-4}-6fh^{-3})\eta\xi,&
 t'&=t-2h^{-2}\eta\xi .
 \end{aligned}
$$
For the second and first monomials above, in that order, multiply by $(t')^{m-1}$. In the $\eta\xi t^{m-1}$ term the coefficients of $h^{-12}$ and $fh^{-11}$ are
$$
 \begin{pmatrix}-16&4m+8\\40&-8m-22\end{pmatrix},
 \qquad \det=32(1-m)\ne0 .
$$
Both poles must vanish after allowing the determinant power $h^{10}$. These equations on the full contraction space have independent restrictions to the displayed two types. In particular two dimensions are lost for every allowed $m$.

Annihilating $A,B,E$ at the top defect tests respectively the third, fourth and fifth axis monomials. Indeed the normalized norm changes by twice each linear variation and the mixed quartic has coefficient $2(\delta+s\rho-\alpha\beta)$. The mixed quartic cancels in both subtractions, including the factor three from the divided rows. Lower-defect terms do not change these leading equations on the associated graded space. The extra conditions are thus independent of the two pole equations, including the single combination at $m=3$. The quotient by the specified rows now has upper dimension $73,76,80$ respectively, already attained by ordering. This proves the required spanning statement even if some of the rows were themselves derivatives of identities.


## Grade six and the scalar quartic

At $c=11$ there are no identities below grade six. Grade six has two directions, the unmarked row and the single linear mark. Grade seven has upper counts $1,1,3,8$ through defect three. In grade six its first values have **thirteen** independent tests. In the [root Hessian argument](../orthogonal_descent_20261219/NINTH.md#root-calculation-for-these-substitutions) replace the former defect ceiling four by three. If $b'$ is the number of gaugino pairs in higher components, the multiplier for the ordered symbol of a null-direction substitution and closed spectators is now
$$
 (3-e+(d+3-b')/2)(d+4-b') .
$$
This follows by the same mixed differentiation with remaining mixed degree $p-10-b'$. It is positive since $e\le3$, $b'\le3$. All tensor types through this defect have at most six scalar indices. The [angular polarization](../orthogonal_descent_20261219/ninth_checks.py) has ranks adding to $1,1,3,8$ in these four defects.

Use the centered ordinary trace coordinates with $S=1$, ordinary scalar second moments equal to the identity and the two linear single-gaugino moments zero. Count a moment with $n$ scalars and $g$ gauginos by $n+g/2-2$, with $S$ assigned zero. The tests just used can be implemented by all matching graphs through weight three. Indeed [the passage to separate planes](../orthogonal_descent_20261219/AXIAL.md#a-sufficient-test-for-the-grade-six-subtraction) cannot lower this cutoff. When uncentering a slot the loss is at most one. Every nonzero group containing an introduced linear single-gaugino moment must merge at least two factors, regaining $2(l-1)\ge l$ for $l$ nonbasic factors. These graph tests therefore detect all thirteen directions.

For the grade-eight combination involving the scalar cubic take $A$ at $d\ge2$, and $B-3A/4$ at $d=1$. Add the following divided lower rows to it. All grade-$j$ rows carry $\hbar^{8-j}$. A blank entry denotes zero.

| Grade | Markers | $d=1$ | $d\ge2$ |
|---:|---|---:|---:|
| 6 | $1$ | $-9/4$ | $54/((d+2)(d+5))$ |
| 6 | $\rho$ | $-55/12$ | $6(47d^2+321d+420)/(d(d+2)(d+3)(d+5))$ |
| 7 | $\rho^2$ | $-1/4$ | $18(7-d)/(d(d+3))$ |
| 7 | $s$ | $1/8$ | $-3/((d+2)(d+5))$ |
| 7 | $\delta$ | $-13/12$ | $3/(d+2)$ |
| 7 | $\rho s$ | $3/4$ | $-3/(d+2)$ |
| 7 | $\alpha\beta$ | $-1/3$ | |
| 7 | $\rho^3$ | $-13/2$ | $6(2d+7)/d$ |

All grade-six tests through weight three vanish on this corrected row. Retain also the grade-four tests with just the elementary scalar form and with one ordinary scalar quartic contracted internally twice. Use the [symmetric trace section](../orthogonal_descent_20261219/AXIAL.md#computing-the-ordered-coefficients) with the common marker minus removed. On the corrected row the second test plus ten times the first gives
$$
 \begin{cases}
 -1/92160,&d=1,\\[2pt]
 1/(11520(d+5)),&d\ge2 .
 \end{cases} \tag{2}
$$
Here is a finite coefficient calculation for the table and (2). Use the [two word reductions](../orthogonal_descent_20261219/axial_moments.cpp) with the first and last adjacent inversions. In each trace record the number of cuts and the multiset of remaining symmetric moments. Append $K$ for the basic splitting equation. For one ordinary or single-gaugino factor differentiate the splitting equation in that moment, adding the signed orthogonal reversal term for an ordinary trace. The negative mixed derivative for two single-gaugino moments uses their exterior order $L,M$. Each cut has factor $-2$ in the $H,E,F$ basis. The empty ordinary trace is $26+d$.

Form the three- and four-direction determinants of [the trace-log calculation](../orthogonal_descent_20261219/AXIAL.md#computing-the-ordered-coefficients). Multiply by the exponential of the ordinary half trace-log and by $J^w g^{m'}$, where $g$ is the mixed resolvent at $v=1$. For $s$ differentiate the entire expression once. For $\delta$ insert the scalar cubic derivative of the mixed log. For $\alpha\beta$ use the fourth direction. The outer product of the single-gaugino first derivatives can occur at most once at the tested weights. Project each moment by all complete scalar matchings. The projection differentiates the Gram determinant, checked against the original nine marker variables in [the angular test](../orthogonal_descent_20261219/AXIAL.md#exact-projection-and-duals).

Grade six requires at most two cuts. At weight through three the possible nonempty lists per trace are contained in the [low-order lists](../orthogonal_descent_20261219/AXIAL.md#degree-bounds-for-the-replay). At grade four no nonconstant mixed moment is used. An undifferentiated $J$ then costs a cut. At least two such factors remain on every grade-eight row, including when the cubic derivative hits one of three $J$ factors. Thus an individual log needs at most three cuts, and a scalar quartic from the ordinary log has balanced transverse degrees. In the exponential after removing the elementary Gaussian every nonconstant term costs a cut or at least two units of weight. Five terms beyond the constant suffice. These restrictions leave all coefficients of the stated tests.

After multiplication by $d(d+2)(d+3)(d+5)$ the tabulated weights at $d\ge2$ have degree at most four. Every empty ordinary trace costs a cut. A nonconstant factor of $g$ costs a cut or at least one unit of weight, also when one such factor is differentiated and counted by its exponent. Thus at grade six the added degree is at most $2+2+3=7$. At grade four at most four cuts and no positive-weight mixed moments give an added degree at most eight. The cleared identity has degree at most twelve. The [replay](eighth.py) checks $d=2,\ldots,16$ and the separate $d=1$ case.

## Why the quartic decides this direction

The other columns still available at grade eight are $B$ if $d\ge2$ and $E$ if $d\ge3$. By [the residue formula](SEVENTH.md#full-residue) both have their grade-eight column identically zero and can be reduced using full residue columns. At grade six these columns have $(i,h)=(0,0),(1,0),(2,0),(3,0),(0,1)$ for the powers of $b,C$. They are also spanned by the grade-seven rows
$$
 (1)_7,\quad(\rho)_7,\quad(\rho^2)_7,\quad(\rho^3)_7,\quad
 (\delta)_7+(\alpha\beta)_7 .
$$
The leading matrix is triangular with diagonal $d+9,d+6,d+3,d,d+2$.

For clarity the five classical symbols are independent in the stated weight cutoff. For $b^i$ turn on only the mixed bilinear beyond the basic moments. The lowest power of its scale is $i$, with nonzero pairing of the $i$ axial quadratic factors against the grade-six Gaussian. This follows by rescaling the axial quadratic in the Gaussian, giving the third power of that rescaling. For $C$ the coefficient of the two single-gaugino cubic moments at six axial slots is nonzero. With all higher mixed moments off, the fourth first derivatives give their product with coefficient $-1$ on the two cubes in the $H$ direction. All other terms there have more slots or no such moments. A common rank-one tensor on these two cubic slots has nonzero sixth angular moment. The same scale argument proves independence for $b^i$ at grades four and two with $2i$ at most the grade.

It follows that after canceling the indicated grade-six projections, any residual choice of lower rows for $B,E$ and the two grade-six directions can be made in these five grade-seven rows. The thirteen independent tests exclude any remaining freedom at grade seven modulo pushdown to grade six. This argument uses only the tested projections of the corrected scalar-cubic row. Any untested part of that row at grade six could only add a condition.

After that elimination the grade-four values of the other rows involve just the three grade-four residue columns. On these, the combination of tests in (2) vanishes. The two columns containing $b$ have a higher mixed moment. For the constant column a rank-one scalar quartic inserts minus one quarter of the squared rank-one quadratic, with Gaussian ratio $8$ from the [fourth determinant calculation](SIXTH.md#all-earlier-images). A double internal pairing gives five times the rank-one value by the fourth angular moment in three dimensions. Hence the ratio is $-10$. Equation (2) therefore forces the coefficient involving $A$ to vanish.


## Remaining matrix at $c=11$

Use, in order, the two grade-six rows, the five grade-seven rows just listed, then $B$ at $d\ge2$ and $E$ at $d\ge3$. The positive outputs have $(s,i,h)$ in lexicographic order through grade six, $s>0$, $h=0,1$, $2i+6h\le s$. Vanishing of the positive ordered values forces the coefficients of these columns to be zero by the triangular argument above, in descending grade. This removes the internal higher-order terms of each column as well.

At $d=1,2$ the first seven positive coordinates on the first seven rows give determinants $80,505120/9$. At $d=2$ the remaining dependence is
$$
 (-1,-10,1,10,28,76,-1,4).
$$
It kills the pure coordinate too. At $d\ge3$ the first nine positive coordinates give determinant
$$
 -\frac{d(d-2)(d+2)^2(d+3)}{405}
 \left(6d^7+189d^6+1828d^5+6292d^4+
       3218d^3-18031d^2-17862d+8100\right).
$$
The bracket has strictly positive coefficients in $d-3$. The [degree bound](SEVENTH.md#the-determinant-and-the-chain) is fourteen for this minor, so checking $d=3,\ldots,17$ is sufficient. This excludes every pure hit through order eight at $c=11$ and completes the proof of the absence of an eighth first hit.

## Two ninth-order families

At $c=12$ grade eight is injective as above. At grade seven the largest defect is two. The same five angular directions through defect two have positive multipliers since $p-10=d+4$ and at most two pairs are inserted. Grade six has just the elementary row. Its leading column overlaps only the unmarked grade-seven direction after choosing the independent basis to include that row. The remaining grade-four coefficient is
$$
 [x^3](1+2x)^2(1+x)^{d+4}-
 (d+8)[x^2](1+x)^{d+5}
 =-\frac{(d+4)(d^2+11d+27)}3 .
$$
The elementary column is nonzero. This excludes every earlier hit here as well.

For $d\ge3$, in [equation (1) of the plane construction](PLANES.md#the-same-elimination-in-every-larger-dimension) take the following linear marked rows. At each grade take $w$ from zero through the stated maximum. Use every output column $s=0,2,4,6,8$, $0\le i\le s/2$ in that order.

| $c$ | Grade 6 | Grade 7 | Grade 8 | Grade 9 | Determinant at $d=3$ | Degree bound |
|---:|---:|---:|---:|---:|---:|---:|
| 11 | 1 | 3 | 5 | 2 | $-4524784320$ | 30 |
| 12 | 0 | 2 | 4 | 5 | $242278400$ | 33 |

The [exact check](eighth.py) evaluates the determinants at every integer from 3 up to the start of the constant-sign forward differences, respectively 8 and 22, then checks those differences through the degree bound. No determinant vanishes. Use the first inverse column as the weights on the divided rows, with output coordinates indexing the matrix rows. The [native primitive](SEVENTH.md#the-determinant-and-the-chain) with final grade nine gives $d_9[V]=-[S^p]/4$ in both families.

For the direct-action examples take $d=3$, transfer one plane and multiply by $D^9$. The [free coefficient](PLANES.md#the-surviving-coefficient) is $128[S^p]$ in each case. The [mixed-input test](SHORTER.md) has $N+2-2(p-9)=17$ in both.

| Group | Level | Weight and length map | $p$ |
|---|---:|---|---:|
| $SO(31)$ | 172 | $(29,18,18;7,7)_{60}\to(20,9,9;16,16)_{52}$ | 16 |
| $SO(33)$ | 178 | $(29,18,18;8,8)_{62}\to(20,9,9;17,17)_{54}$ | 17 |
