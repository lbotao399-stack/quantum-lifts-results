# Where the leading class can survive

[Scalar power theorem](POWER.md) · [Four colours](DRESSING.md) · [Six colours](SIX.md) · [Eight colours](EIGHT.md) · [Exact scalar support](LOCUS.md) · [Trace verification](support.py) · [Mixed spectator](contrast.py)

In the cubic theory take $N=2q\ge4$ and a scalar $X$ with trace-dual fermion $A$. With the [original phases](CUBIC.md#the-operator) write
$$
 \begin{aligned}
 t&=\operatorname{Tr}X^2,\qquad a=t/N,\qquad
 U=-\operatorname{Tr}(XAA),\qquad O_0=-\operatorname{Tr}(X^2AXA),\\
 R_X&=O_0+aU=-\operatorname{Tr}\big((X^2-a1)AXA\big).
 \end{aligned}
$$
The second term has a universal quantum completion. It can therefore be subtracted or added when deciding whether the leading term has *any* extending completion. On every ordinary solution of the scalar F-term equations $R_X$ evaluates to zero, even with the fermions left formal. Yet in tree cohomology
$$
 \boxed{\quad [t^{q-2}R_X]\ne0,\qquad
 [t^{q-2}R_X\,\operatorname{Tr}(XV)]=0\quad}
$$
for every traceless even test matrix $V$ with vanishing tree variation modulo gauge. The relation holds with a free matrix slot. The coefficient of each component of $V$ gives a boundary. Equivalently, **every entry of $X$ kills this last nonzero class** before taking invariants. At any earlier nonnegative power, taking $V=X$ gives a nonzero class by [the power theorem](POWER.md).

This is a statement about the tree coefficient. There is no assertion here that ordinary multiplication by $X$ annihilates an entire quantum series. In particular one cannot cancel the factor of $t$ from a class at six colours.

## The spectator experiment

Take the other two flavours $Y,Z$. For either spectator $Y$ and every integer $k\ge0$ one has
$$
 [t^{q-2}R_X(\operatorname{Tr}Y^2)^k]\ne0.
$$
To see this in the full tree complex, specialize $Z=-X$ with its dual equal to $A$, put $Y$ diagonal with $q$ entries of each sign $+1,-1$, and set its dual and the gauge antifield to zero. The commutators in the variation of the gauge antifield cancel. The split of the dual of $Y$ vanishes, and the displayed class becomes $N^k[t^{q-2}R_X]$ in the one-flavour test. Exactness in the full complex would imply exactness there. This also explains why a scalar expectation value in a *different* flavour can be harmless.

For each $X$ multiply $t^{q-2}O_0$ by any of the six scalar bilinears. The table concerns leading classes in the ordered quantum complex. The first row has an alternative completion by surviving factors, from the boxed relation. The second and third rows distinguish the three ranks.

| Bilinear | $N=4$, level 18 | $N=6$, level 22 | $N=8$, level 26 |
|---|---|---|---|
| $\operatorname{Tr}X^2,\operatorname{Tr}(XY),\operatorname{Tr}(XZ)$ | Extends | Extends | Extends |
| $\operatorname{Tr}Y^2,\operatorname{Tr}Z^2$ | Primitive fortuitous | Primitive fortuitous | Lifts at order three |
| $\operatorname{Tr}(YZ)$ | Primitive fortuitous | Lifts at order two | Lifts at order three |

All entries in the first row are nonzero. Use the [two opposite eigenvalues](POWER.md#why-the-replacement-is-nonzero), setting the second participating scalar equal to $X$ and its dual equal to $-A$. Use the same two-flavour assignment for the square. In the second and third rows the nonzero classes with $R_X$ substituted for $O_0$ follow from [four colours](DRESSING.md), [six colours](SIX.md), [eight colours](EIGHT.md) or the nonzero differential below. The six bilinears have distinct cube-root characters. Thus the first row is the **entire bilinear annihilator** of $[t^{q-2}R_X]$ at all three ranks.

At six colours the [mixed calculation](contrast.py) gives, for the [level-14 partner](FERMAT.md#a-two-loop-cancellation-in-a-surviving-state) $P$ and the tree and triangle factors $c_0,c_1$,
$$
 d_1[tO_0\operatorname{Tr}(YZ)]=0,\qquad
 d_2[tO_0\operatorname{Tr}(YZ)]
   =8\frac{c_1^2}{c_0}[tP\operatorname{Tr}(YZ)]\ne0.
$$
This is the phase $(0,1,1)$, with negative charge conjugation and positive $Y,Z$ exchange. On the two correction rows of [the level-22 test](SIX.md#survival-and-alternatives), there are 16,764 and 6,761 columns. The rank before identities is 12,061. Subtracting eight times the displayed target from the triangle on the source gives a column in this span. The 19 independent identities in the last output add 17 to the rank. Including the 402 in the middle output brings this increment to 228. The target adds one more. The source and all possible corrections have too few active slots for a direct $Q_2$ contribution.

The last two rows have identical behaviour under the tree annihilator test. At six colours their partners have different first preimages. At eight colours only the distinct spectators permit [a cancellation with the trace difference](EIGHT.md#repeating-the-spectator-flavour) in the two-source test. Hence deciding where a classical class can be seen on scalar backgrounds does not decide quantum fortuity.

## Which ordinary vacua can support it?

Before taking invariants, regard tree cohomology as a module over scalar polynomials. Its localization at a point allows denominators nonzero there. The split of each trace-dual fermion kills multiplication by the corresponding traceless scalar square on cohomology. The boxed identity kills all the entries of $X$ on this particular class. Its support therefore lies in
$$
 X=0,\qquad Y^2=\tfrac1N\operatorname{Tr}(Y^2)1,\qquad
 Z^2=\tfrac1N\operatorname{Tr}(Z^2)1 .
$$
This restriction is nonempty even for the mixed leading term with a square spectator. At $X=Z=0$ and $Y$ equal to the diagonal matrix in the spectator experiment, any scalar polynomial nonzero there restricts to a nonzero constant plus terms containing $X$. Its product with the restricted class is that constant times the class. Thus no allowed denominator kills the class. If a primitive existed after the specialization without gauge invariance, averaging it over $SU(N)$ in the one-flavour target would give an invariant primitive as well.

Every ordinary D-flat background on this locus leaves a continuous gauge group. Indeed, for a common invariant subspace put $Y,Z$ in block upper triangular form using an orthonormal basis. The trace on the first block of $[Y,Y^\dagger]+[Z,Z^\dagger]=0$ is the sum of squared norms of the two upper off-diagonal blocks. Both blocks vanish. Repeat until the representation is a direct sum of irreducibles. Since $YZ+ZY$ commutes with both matrices, it is scalar on each irreducible. Choose a nonzero eigenvector $v$ of $Y$ on that block. Since $YZv=(YZ+ZY)v-ZYv$ and $Z^2$ is scalar, the span of $v,Zv$ is invariant under both generators. Irreducibility forces the block to have dimension at most two. At least $q$ blocks are needed. Independent unitary phases of the blocks subject to the determinant condition give
$$
 \operatorname{rank}(\text{unbroken gauge group})\ge q-1 .
$$
The bound is sharp on the displayed scalar locus. In block $i$ take $Y=\operatorname{diag}(1,-1)$ and $Z$ real symmetric with diagonal $(\cos\theta_i,-\cos\theta_i)$ and off-diagonal entries $\sin\theta_i$. Choose distinct $\theta_i$ in $(0,\pi)$. The blocks are irreducible and inequivalent by their anticommutator eigenvalues $2\cos\theta_i$. This proves sharpness for the locus. The [local cohomology calculation](VACUA.md) further proves that the reduced class itself has a nonzero germ at every point of this locus. For the [earlier powers](LOCUS.md) the allowed matrix ranks of $X$ are larger.

In particular the six-colour leading class with the extending product removed is invisible to evaluation on ordinary scalar solutions. It can remain nonzero **near** a solution with unbroken gauge symmetry. The distinction is between substituting the field equations and taking cohomology of their supercharge variations.

## The alternative product on a fully broken background

The class $[t^{q-1}O_0]=-[t^q U]/N$ at the next power can be seen even when no continuous gauge symmetry remains. This gives a useful comparison at six colours. The protected $t_X^2 O_X$ and the exchange-even combination $t_X(t_Y O_Y+t_Z O_Z)$ in [the six-colour test](SIX.md#what-a-scalar-background-can-detect) have the same charges and discrete characters. The latter can be represented, after subtracting extending products, by a polynomial vanishing on every ordinary scalar solution. The former has the following nonzero value.

Use cyclic block labels $i=1,\ldots,q$ and basis vectors $e_i^+,e_i^-$ in each two-plane. Let $D$ act by the indicated signs. Let $Z$ exchange the two basis vectors of each block, and $X$ exchange $e_i^+$ with $e_{i+1}^-$ for each $i$. On block $i$ take
$$
 Y=\cos\theta_i\,Z+\sin\theta_i\,D
$$
with distinct $\theta_i$ in $(0,\pi)$. The scalars are traceless Hermitian involutions. Both the F and D equations hold. On the $i$th block $YZ+ZY$ is $2\cos\theta_i$ times the identity. Commuting with $Y,Z$ forces an endomorphism to be scalar on each block. Commuting also with $X$ equates all these scalars. Only the centre remains in $SU(N)$.

Use independent odd variables $\xi,\eta$. Define an odd matrix $H$ with zero diagonal blocks and, from block $j$ to block $i$ for $i\ne j$,
$$
 H_{ij}=-\frac{\xi (XD)_{ij}}{\cos\theta_i-\cos\theta_j}.
$$
The subscripts label blocks. Choose the trace-dual fermions
$$
 A=\xi D+\eta XD,\qquad B=ZH+HZ,\qquad
 C=YH+HY-\eta ZD .
$$
All three are traceless. Since $DX=-XD$ and $DZ=-ZD$,
$$
 [Y,B]+[Z,C]=[YZ+ZY,H]-2\eta D=-2\xi XD-2\eta D=-[X,A].
$$
This also kills the tree variation of the gauge antifield. Setting the remaining letters to zero tests every undotted boundary. Now $A^2=-2\xi\eta X$ and
$$
 U=2N\xi\eta,\quad O_0=-2N\xi\eta,\quad
 t^{q-1}O_0=-2N^q\xi\eta.
$$
For $SU(6)$ the last value is $-432\xi\eta$. The test concerns a fermion coefficient over an ordinary scalar background. It is not a fermionic vacuum expectation value.

## A closed trace identity with one free slot

For the proof work in rational columns as in [the trace reduction](POWER.md#reducing-the-two-fermion-traces), so that the split is $D_0 A=X^2-a1$. In the following argument $V$ is an independent traceless even matrix. Write $F$ for the fundamental trace identity on $N+1$ blocks with all unlisted blocks equal to $X$. It is the sum over permutations, with the permutation sign, of the product of traces along their cycles. Include the exterior sign for the reordering of odd arguments. Thus $F$ is graded symmetric. Each such column vanishes at $N$ colours. Work first in universal words at parameter $N$.

Put $K=2XA-AX$ and use the odd column
$$
 W=XVA-2XAV+2VXA-2VAX+AXV.
$$
The combination needed is
$$
 I(V)=(N-1)F([X,K],A,V)+F(W,A)-2F(XAA,V).
$$
It is closed **before** imposing trace identities. In fact, writing $D=X^2-a1$, we have
$$
 D_0[X,K]=0,\qquad D_0W=X[V,D],\qquad [K,V]+W=[X,VA].
$$
Invariance of the trace expression under commutation with $K$ gives
$$
 (N-1)F([X,K],D,V)=F([K,D],V)+F(D,[K,V]).
$$
Consequently
$$
 D_0I(V)=-F([D,A]X,V)-F([X,VA],D)+F(X[V,D],A)=0 .
$$
The middle term vanishes by commutation with $X$. For the last term commute with $D$ to get $F(XV,[D,A])$. Moving the initial $X$ past the intervening copies of $X$ on each trace cycle gives $F(V,[D,A]X)$. For separate cycles the same equality follows since a trace of $[D,A]$ times any power of $X$ vanishes.

## Reduction to a scalar coefficient

In universal trace words linear in $V$, cut its trace at $V$. This leaves an open word in $X,A$ and a product of closed traces. Tracelessness of $V$ removes the empty open word. In the closed factors the variables $\operatorname{Tr}(X^i A)$ for $i\ge1$ split to $\operatorname{Tr}(X^{i+2})-a\operatorname{Tr}(X^i)$. These are independent polynomial coordinates other than $a$, by triangular substitution. Each odd variable paired with its split contracts out. At two fermions this substitution is legitimate directly on the subcomplex with at most two fermions in any closed trace. The two-fermion traces are closed there. One may subsequently add the three-fermion boundaries of [the trace reduction](POWER.md#reducing-the-two-fermion-traces).

For the open word, its cohomology over the polynomial ring in $a$ at fermion number $k$ is spanned by
$$
 [X,A]^k,\qquad X[X,A]^k .
$$
To see this, count weight one for $X$, two for $A$ and zero for $a$. The part preserving weight sends $A$ to $X^2$. Words starting with $A$ or $XX$ form a contractible subcomplex by replacing the initial $XX$ with $A$. Apart from the empty word and $X$, the quotient consists of $XA$ followed by any word. Its differential is minus the differential of the suffix. Induction supplies the two displayed representatives, using $[X,A]$ for the initial $XA$ modulo the contracted part. They remain closed under the full split. Subtract the highest-weight representatives and boundaries and repeat at lower weight. Quotienting by the empty word removes only the first representative at $k=0$.

Counting powers of $X$ now leaves only three possibilities for $[I(V)]$,
$$
 a^{q-1}U\operatorname{Tr}(VX),\qquad
 a^{q-2}R_X\operatorname{Tr}(VX),\qquad
 a^{q-1}\operatorname{Tr}\big(V[X,A]^2\big).
$$
The first and last coefficients vanish. Indeed, evaluate the identity on the diagonal $X$ with $q$ entries of each sign and $A=\xi E_{12}+\eta E_{21}$ across opposite signs, with independent odd $\xi,\eta$ and matrix units $E_{ij}$. Every boundary and $R_X$ vanish. Choose a traceless diagonal $V$ supported on another opposite pair to isolate the first term. A diagonal difference on the original pair detects the last term. This argument also works at $q=2$.

To fix the remaining coefficient set $V=X$ in the **universal** expression. The alternating sum becomes
$$
 I(X)=F((2N+1)X^2A-(3N+1)XAX+NAX^2,A)-2F(XAA).
$$
Use $T_{ij},b_r,\kappa_s,B_q$ from [the power theorem](POWER.md#reducing-the-two-fermion-traces). In the first term, summing the lengths $i,j$ of the two runs of $X$ between the displayed blocks gives
$$
 \sum_{\substack{i+j=l\\\text{ordered runs}}}
 \big((2N+1)T_{i+2,j}-(3N+1)T_{i+1,j+1}+NT_{i,j+2}\big)
 =-(N+1)\frac{l(l+1)}2\kappa_l .
$$
Here $T_{ij}=-T_{ji}$ and $T_{i+2,j}-aT_{ij}=(i-2j)\kappa_{i+j}$. The remaining cycles give the coefficients of $(1-az^2)^q$ in the determinant expansion. The separate cycles with one odd block have zero contribution by the closed-trace reduction. The two-block term has positive sign after extracting $(N-1)!$, since the sign of the two-block cycle and $(-1)^{N-1}$ cancel. For $l=2r-1$ the factor $l(l+1)\kappa_l/2$ equals $r(b_r-b_{r-1})a^{r-1}\kappa_1$. Pascal's identity gives
$$
 \sum_{\substack{0\le i<q\\\text{determinant coefficients}}}
 (-1)^i\binom qi(q-i)(b_{q-i}-b_{q-i-1})=qB_q .
$$
The one-block contribution after extracting $(N-1)!$ is $-2N B_q a^{q-1}\kappa_1$. Using $\kappa_1=-R_X/2$ gives
$$
 [I(V)]=\frac{(N-1)!\,q(N+5)B_q}{2N^{q-1}}
 [t^{q-2}R_X\operatorname{Tr}(XV)],\qquad
 B_q=(-1)^{q-1}\frac{(3)_{q-1}}{(9/2)_{q-1}}\ne0 .
$$
The [universal independence](POWER.md#excluding-earlier-relations) of $U$ and $R_X$ before identities makes this coefficient unambiguous. Evaluation at $N$ colours kills the left side. The [independent finite checks](support.py) verify the exact universal difference by splitting three-fermion words at $N=4,6,8,10,12$ and the determinant sum through $q=64$.
