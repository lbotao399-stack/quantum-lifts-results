# First hit of the SO(19) tenth power

In the relative complex, in the original defining trace with $S=\operatorname{Tr}_{19}(LM)$,
$$
 \boxed{\displaystyle d_7[h(R_7)]=
 \frac{73741860864000}{17}[S^{10}]\ne0.}
$$
Here $R_7$ and the odd-trace primitive $h$ are those of [the original source](FIRST.md), with $p=10$ and no unmarked mixed paths. We give the earlier-image calculation below. The [upper certificate](upper.json) gives the continuation by eliminating the full trace columns. This is an induced seventh differential. On this terminal chain all bare kernels starting with $Q_2$ vanish.

## Exhaustion before the hit

The cutoff $p-3=7$ and the reduction to the sixfold image are proved in [the relation-space calculation](RELATIONS.md). Grades zero through three have no finite first-jet identities in the **whole** weight. The following are dimensions or bounds after dividing the finite relations by the classical derivatives of finite identities with one second jet. They do not count the cochains.

| Grade $r$ | Dotted counts | Upper bounds in ascending deficiency $e$ | Ordered lower bounds | Total upper |
|---:|---:|---|---|---:|
| 4 | 6,6 | 1,1 | 1,1 | 2 |
| 5 | 5,5 | 1,1,3,4 | 0,0,0,0 | 9 |
| 6 | 4,4 | 1,1,1,5,3,16 | 1,1,1,5,3,16 | 27 |

For grade six, every earlier chain requires zero ordered leading value. The equality of the two counts forces its relation to be a derivative of a finite relation, which can be pushed down to grade five. For grade five **all** the leading values are zero by reversal. These relations must be continued. For grade four all finite rows are retained. Thus there are at most eleven rows in the final test.

## Explicit spanning pencils

Write the Pauli scalar vector as $U=X^{\mathsf T}x$ in this calculation. The auxiliary basis is the one used in [the resolvent proof](RESOLVENT.md), so the native determinant variable in this basis is $\zeta=2\mathrm i\hbar\det X$. The norm and polarization of the final seventh-order source always use the original $H,E,F$ basis. Allow the two odd shifts $\widehat U_i=U_i+\eta_iL+\xi_i M$. Use the Pauli pencil $v+\sigma\cdot\widehat U+2tK$. A product with $K$ in a path means the marked path in the original order, with graded reversal in the self-adjoint pencil. Thus $2K$ represents $LM-ML$. Any change of order internal to a path is accounted for at lower grades by [the complete filtration](RELATIONS.md).

For the following row list all scalar and dotted parameters are extracted as in the original generating function. The six shifts can be made before changing scalar coordinates. Extracting all six then multiplies the coefficient by $(\det X)^2$, so after changing coordinates the determinant derivative has order $r$ instead of $r+2$, up to the common nonzero derivative pairing factor. A row with $b$ gaugino pairs in the displayed extra factors has $m_r=7-r-b$ unmarked mixed paths. Its Pfaffian degree is $13+2r-e$.

Use the following symmetric matrices in the auxiliary indices:
$$
 G_{ij}=\tau(\widehat U_i\widehat U_j),\qquad
 Y_{ij}=\tau_K(U_i U_j).
$$
For a constant traceless symmetric three-by-three matrix $B$, vary the pencil by replacing $U$ by $U+\rho B U K$. It adds one marked path in place of a linear path. The logarithmic variation is the contraction of $B$ with the traceless symmetric matrix $J$ defined by
$$
 \operatorname{tr}(BJ)=D_B\big(\tau_K\langle\log(v+\sigma\cdot U)\rangle\big),
 \qquad D_B U=B U .
$$
This formula uses the ordered position of the insertion and cyclicity. Any other gaugino in the same trace is killed, including one from the shift. A pair of such variations acts by the product of the two logarithmic variations since a repeated $K$ in one trace vanishes. Contract pairs using the ordinary traceless symmetric projector. Thus $J$ in the table specifies actual coefficients in a deformed Pfaffian, with no division by that Pfaffian in the polynomial representatives.

| Column | Extra factor or path operation | $e$ | $b$ |
|---:|---|---:|---:|
| 1 | $1$ | 0 | 0 |
| 2 | $S$ | 1 | 1 |
| 3 | $S^2$ | 2 | 2 |
| 4 | $\operatorname{tr}(J^2)$ | 2 | 2 |
| 5 | $\operatorname{tr}G$ | 2 | 0 |
| 6 | $\operatorname{tr}Y$ | 3 | 1 |
| 7 | $S\operatorname{tr}G$ | 3 | 1 |
| 8 | $\sum_{\substack{i=1,2,3\\\mathrm{auxiliary}}}\tau_L(\widehat U_i)\tau_M(\widehat U_i)$ | 3 | 1 |
| 9 | $\operatorname{tr}(JG)$ | 3 | 1 |

Use columns 1 and 2 in grade four and all nine in grade five. Scalar degrees in these operations reduce the number of linear scalar paths by the same scalar degree. A new marked path counts once, a closed trace counts zero times. In particular the $J$ variation keeps the scalar count of its linear path.

To verify spanning, pair a putative missing functional with the normalized polynomial of [the upper bound](RELATIONS.md). At fixed size, a closed spectator with monomial $f$ acts by the scalar congruence on the pencil. On the invariant $W$ this multiplies by a nonzero multiple of $f$, so its first higher component is $f$ times the quadratic norm $q=x_1^2+x_2^2+x_3^2$. The $J$ variation gives the traceless quadratic times $K$. With two variations the highest number of higher components uses separate insertions. A coincident insertion only contributes to one longer component already tested first. The same statement follows by applying the two infinitesimal congruences successively.

At $e=0,1$ this tests the constant and the trace of the quadratic with $K$. At $e=2$ one gets its two quadratic pairings, the square of the trace and the traceless norm, and the trace of the scalar quartic. At $e=3$, $m=2$ excludes three quadratic $K$ components. The sole one-component contraction is the double trace of the quartic with $K$, tested by column 6. The scalar quartic and the quadratic with $K$ have two joint contractions, their spin-zero and spin-two pairings, tested by 7 and 9. The two single-gaugino cubics have a pairing of their traces tested by 8. The only remaining candidate is the pairing of their traceless cubic parts.

This last functional alone cannot be regular. On the corank-one test of [the relation calculation](RELATIONS.md), set $d_2=x_1^2+tLM$ and the cubic variation to zero. The two cubics of $W$ after translation and normalization have terms $4\alpha x_1^3/h^4$ and $4\beta x_1^3/h^4$ from the negative square of $d_2$. The traceless projection of the real cubic $x_1^3$ has positive squared norm. Its two-copy pairing, multiplied by the one remaining $t$ and the scalar determinant power $h^7$, has a nonzero $\alpha\beta t/h$ coefficient. Thus annihilation of the displayed rows implies the functional is zero. The rows span in each successive degree and therefore in the full filtered quotient.

## Reduction to three even columns of trace polynomials

Use [equations (1)–(4)](RESOLVENT.md) with $v=u+2\zeta a$ and $g_v=a(u+\zeta a)$. The six shift parameters in the present Pauli basis have the same orientation in both dotted triples. Any spectator is independent of $v$. For $J$ the tracelessness of $B$ keeps $\zeta$ fixed. Differentiating the two equations for $v,g_v$ at fixed $v$ gives
$$
 v'\,D_B g_v=u\,D_B a,\qquad
 \frac{d}{du}\operatorname{tr}(BJ)=u\,D_B a .
$$
The right side is odd in $u$ and the constant term of $J$ is zero. Thus $J$ is even in $u$, which is essential for a marked path.

For a column of cost $(e,b)$ the row after the same determinant pairing now has the coefficient
$$
 M_{r,s}(e,b)=[x^{r-s}](1+2x)^{2r-7-e}(1+x)^{7-r-b}
$$
on the common remaining grade $s=0,2,4$. In applying the residue use the exponent $2p+s-1-N-e-b$ on $u$ and the power $p-s-3-b$ of $a$. These follow by direct expansion of $v^{2r-7-e}(2g_v)^{7-r-b}$. Each complete row carries its unmarked mixed factorial, determinant norm and the same change of basis as in the proof of (4). In a test of the linear span, divide each row by its nonzero common prefactor and its power $(2\mathrm i)^r$, and multiply each coefficient functional at grade $s$ by the inverse change $(2\mathrm i)^s$. The six Pauli markers supply a common minus sign, since their two triples give the negative determinant of the mixed-marker matrix. These operations are invertible on rows and tests. They never change $Q_1$, the trace normalization or the relative coefficients within a native primitive.

## Eleven exact tests

The pure test uses $S=1$ and every other positive symmetrized trace zero. At terminal scalar grade two use two tests. On elementary scalars set the symmetric bilinear traces to the unit form, and set the bilinears with $K$ to $y$ times that form. Use the constant and the linear coefficient at $y=0$. At grade four choose eight isotropic moment lists given by [the packet](first_hit.json). All tests set traces with one gaugino to zero and extend to arbitrary words by the exact exchanges. A symmetric trace of degree $2k$ in the direction $x$ is assigned $(2k-1)!!$ times its listed scalar or mixed entry times the $k$th power of the unit form. Here $(2k-1)!!$ multiplies the odd integers through $2k-1$. We test only the coefficient at the requested ghost and scalar counts. Under the scalar change of basis the unit form becomes $X^{\mathsf T}X$.

The following check is needed because the even trace columns in (4) may contain quantum corrections. At the pure test, through order four, and for the two linear tests, through order two, let $B_0$ denote the transformed scalar bilinear and $B_1=yB_0$. Write $F=\tau\langle\log(v+\sigma\cdot U)\rangle$. In these evaluations
$$
\begin{aligned}
 a &= u^{-2}+u^{-4}\operatorname{tr} B_1,\\
 F &=19\log u-\log v' -\operatorname{tr}(B_0)/(2u^2),\\
 J &=-u^{-2}\left(B_1-\tfrac13\operatorname{tr}(B_1)1_3\right),\\
 \operatorname{tr} C&=a-u a',
 \qquad C_{ij}=\tau_K\langle R_v\sigma_i R_v\sigma_j\rangle .
\end{aligned}
$$
The equalities at positive scalar degree are modulo $y^2$. For the pure test take $B_0=B_1=0$. The last trace equality is the diagonal identity for $T$. At $y=0$, $C=u^{-2}1_3$ by auxiliary rotations. Thus its trace suffices to first order in $y$ in the determinant and inverse trace. In $\operatorname{tr}(JC^{-1})$ the linear term is zero.

Here is a finite derivation of the other identities. At $v=1$ write $b_1,b_2$ for coefficients of the first two diagonal entries of $B_1$. In the auxiliary trace log with $K$ the coefficients in the first three columns below multiply $1,b_1+b_2,(b_1+b_2)^2$. For the unmarked log with $B_0=0$ use the last two columns. A dash means the order is unnecessary.

| Power of $\zeta$ | $K$ constant | $K$ linear | $K$ quadratic | Unmarked constant | Unmarked linear |
|---:|---:|---:|---:|---:|---:|
| 1 | $-1$ | $-2$ | $-1$ | $-34$ | $-30$ |
| 2 | $-10/3$ | $-14$ | $-18$ | $-158$ | $-396$ |
| 3 | $-56/3$ | — | — | $-3328/3$ | — |
| 4 | $-132$ | — | — | $-9276$ | — |

[Direct evaluation](low_moments.py) sorts the scalar words and subtracts their symmetric mean. It checks all adjacent differences by cyclic rotation, reversal and all 80506 word coefficients used, including the two independent quadratic monomials. Rotation invariance recovers the general linear form and the two quadratic coefficients from the two entries. The part of $F$ linear in the assigned scalar trace $B_0$ is the directional derivative of the $K$ logarithm with respect to its assigned bilinear $B_1$, in direction $B_0$. Indeed the first two products in the unmarked exchange rule are its linearization, and the reversal term is independent of $B_0$. This also proves there are no higher powers of $B_0$ in $F$. Differentiation in $v$ restores $g_v$ with weight $-(3j+2k)$ for a log coefficient of order $j$ and bilinear degree $k$. The constant $S\log v$ restores $1/v$. Expanding $v=u+2\zeta a$ at infinity now gives the displayed identities coefficientwise. The $J$ equation uses the traceless variation of the linear column. [Exact coefficient comparison](so19.py)

It follows that the transformed coefficients used by these tests have **no additional** $\zeta$ dependence at the orders needed. In particular a column of remaining grade four has zero intrinsic order-two value in the grade-two tests, and zero intrinsic order-four value in the pure test. The grade-two columns have zero intrinsic order-two value in the pure test. Grade-four functionals need only the ordinary ordered projection.

## Ordered angular calculation

For the classical evaluation take eigenvalues $b_i$ of $X^{\mathsf T}X$. Put $q=U_1^2+U_2^2+U_3^2$. With the six markers temporarily set to zero use
$$
 g=\tau_K(1-q)^{-1},\qquad
 A=\tfrac12\tau\log(1-q),\qquad
 C_{ii}=g+2\tau_K(U_i^2(1-q)^{-2}).
$$
All these place $K$ at the end of the colour trace where appropriate. The traceless diagonal matrix $J$ is the traceless part of $-\tau_K(U_i^2(1-q)^{-1})$. Diagonal entries of $G$ before shifting and $Y$ are $b_i$ times the first scalar and mixed moments. Including the six markers gives a common factor
$$
 \exp(A)\det(C)\,g^{7-s-b}.
$$
Use the table with $G$ replaced by $G-2C^{-1}$ in the scalar traces. Column 8 contributes $\operatorname{tr}(C^{-1})$, since only the two shifted parts survive. These formulas follow by extracting the coefficient of the six markers in $\exp(\eta^{\mathsf T}C\xi)$ with the relevant insertions. The common sign has been removed.

The [angular calculation](projection.py) integrates no floating point values. For the homogeneous component of degree $3s/2$ in the $b_i$ we need the determinant differential divided by $D_s$. On symmetric eigenvalue polynomials the operator
$$
 \mathcal D=\sum_{\substack{i=1,2,3\\\mathrm{eigenvalues}}}
 b_i^2\partial_i^2+
 \sum_{\substack{i\ne j\\\mathrm{ordered\ eigenvalue\ pairs}}}
 \frac{b_i^2}{b_i-b_j}\partial_i
$$
is self-adjoint for the coefficient pairing in $X$. Indeed on functions of $X^{\mathsf T}X$ invariant by orthogonal conjugation, let $E_{ij}$ replace column $j$ by column $i$ infinitesimally. Its adjoint is $E_{ji}$. At a diagonal matrix, $E_{ii}^2=4b_i^2\partial_i^2+4b_i\partial_i$, while for $i\ne j$ the second variation in $E_{ij}E_{ji}$ uses the eigenvalue shift $b_ib_j(\partial_i-\partial_j)/(b_i-b_j)$ and the diagonal displacement. Summing gives
$$
 \tfrac14\sum_{\substack{i,j=1,2,3\\\mathrm{column\ generators}}} E_{ij}E_{ji}
 = \mathcal D
$$
in three dimensions. This can also be checked on a symmetric monomial mean by the two-variable difference quotient. Its diagonal value at partition $(t_1,t_2,t_3)$ is $\sum_{\substack{i=1,2,3\\\mathrm{parts}}} t_i(t_i+1-i)$. For positions $i<j$ and $k=t_i-t_j$ the other terms transfer $1,\ldots,k-1$ units from $i$ to $j$ with coefficient $k/2$ each. The most balanced triple $(s/2,s/2,s/2)$ has unique smallest eigenvalue $3s^2/4$. Its monomial is $(\det X)^s$ and has normalized value one. Self-adjointness therefore determines every value by triangular substitution.

## Final pairing and native coefficient

For each test at grade $s$ multiply its nine values by $M_{r,s}(e,b)$ and retain the eleven columns in order, first the two grade-four rows, then the nine grade-five rows. The pure row is
$$
 (2,0,8,0,0,0,0,0,0,0,0).
$$
The other ten rows have rank ten. Their common nullspace is spanned by
$$
 (21/2,-217/4,-21/8,63/4,-7,-9,7/48,5/2,-7/12,0,-1).
$$
Its pure value is $21-21=0$. Equivalently, the [rational dual](first_hit.json) assigns value one to $S^{10}$ and zero to every earlier finite relation. Stable boundaries are already annihilated. Therefore $S^{10}$ survives through page seven.

The [full-trace elimination](FIRST_INVISIBLE.md) at grade seven gives in native order $4,5,6,7$ the relation coefficients
$$
 \left(\frac{427}{2764800},-\frac{79}{248832000},
 \frac{17}{83607552000},-\frac{17}{294967443456000}\right).
$$
Use the powers $\hbar^3,\hbar^2,\hbar,1$ on these four coefficients. In the terminal quotient the combination is $\hbar^7 S^{10}/4$. To obtain a primitive, subtract this last term and perform the adjacent exchanges in the [trace proof](RESOLVENT.md), recording their second jets. Equivalently first eliminate the leading odd term by the specified primitive $h(R_7)$ times its coefficient, then use the symmetric-average sorting primitive successively at every lower grade. The sorted remainder at each step vanishes by the full identity and independence of the ordered symbols. Every recorded equation is a native equation including its cross-trace terms. Specialize the four relations to zero in dimension 19 and divide the resulting primitive by its leading coefficient. The remaining coefficient is
$$
 -\frac14\left(-\frac{17}{294967443456000}\right)^{-1}
 =\frac{73741860864000}{17}.
$$
Nonzero pairing after all earlier images also proves the leading source survives and is nontrivial. This argument uses the original page and product hypotheses specified in [the reduction](RELATIONS.md).
