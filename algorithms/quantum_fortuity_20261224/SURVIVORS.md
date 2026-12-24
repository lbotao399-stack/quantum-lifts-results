# Quantum fortuity in all three rank families

[Rank criterion](RANK.md) · [Three colours at level 24](CARTAN.md) · [Exact projected family](THRESHOLD.md) · [Checks](survivors.py)

Here every claimed outside direction survives **all** powers of the loop correction and remains outside **every** divided marked product. The rank estimates concern independent cosets. They include products with spectators.

## Two sets of charges

Take $k\ge0$ extra first scalars. Both families have $j=24+2k$ and right spin component zero. In the first family the leading counts and doubled physical charges are
$$
 (2+k,2,2;2,2)_{7+k},\qquad
 (2E;2R_1,2R_2,2R_3;2J_L)=(21+2k;5+2k,5,5;3).
$$
The second family uses
$$
 (4+k,4,4;0,0)_{7+k},\qquad
 (2E;2R_1,2R_2,2R_3;2J_L)=(19+2k;3+2k,3,3;5).
$$
The native entries give three flavour counts, both dotted counts and length. Other components at the same physical charges remain in the complexes. Write $p_s(d)$ for the number of partitions of $d$ with all parts at most $s$, including the empty partition. For $s=0$ only degree zero is allowed.

**Three coincident colours.** At the first charges there are at least the following dimensions for every integer $d\ge0$.

| Group | Spectators $s$ | Added degree $k$ | Lower bound |
|---|---:|---:|---:|
| $SU(N)$, $N\ge4$ | $N-3$ | $102s+d$ | $p_s(d)$ |
| $SO(2r+1),Sp(r)$, $r\ge3$ | $r-3$ | $204(s+1)+1+2d$ | $\sum_{\substack{0\le i\le d\\\mathrm{spectator\ half\ degrees}}}p_s(i)$ |

The seed is the [first $SU(3)$ singlet](CARTAN.md). For instance $SU(4)$ has at least one direction at every even level starting at 228 in this family. These are sufficient levels from clearing denominators. The independently known [first $SU(4)$ example](../su_quantum_20261221/FIRST.md) occurs much earlier at 28.

**A double eigenvalue.** At the second charges count only the projection to zero dotted orders modulo zero-dotted stable classes, as in [three colours](THRESHOLD.md). Write $m_+$ for the number of positive roots, $N(N-1)/2$ for $SU(N)$ and $r^2$ for the two signed groups. Use $K=66(m_+-1)$. With $u$ counting added scalar degree, define the series of invariant functions on the distinct root hyperplanes modulo their stabilizers,
$$
\begin{aligned}
 SU(N),\quad N\ge3:\qquad
 &\prod_{i=1}^{N-2}(1-u^i)^{-1},\\
 SO(2r+1),Sp(r),\quad r\ge2:\qquad
 &\prod_{i=1}^{r-1}(1-u^{2i})^{-1}
 +(1-u^2)^{-1}\prod_{i=1}^{r-2}(1-u^{2i})^{-1}.
\end{aligned}
$$
An empty product is one. At $k=K+d$ the coefficient of $u^d$ is a lower bound for the projection and hence for the full quantum quotient. In particular the two different hyperplane types give two independent directions at $k=K$ for each signed group.

Moreover the Hilbert series of the projected dimensions differs from the displayed **unshifted** series by a rational series of a signed difference of modules supported in codimension at least two in the scalar base. At gauge rank $l$ its coefficients eventually form a quasipolynomial of degree at most $l-3$, with negative degree meaning eventual zero. Thus the leading coefficients in every residue class agree, including between $SO(2r+1)$ and $Sp(r)$. At rank two there is eventual exact equality. This assertion is about the projection.

## Lifting a polynomial class from a block

Here is a uniform way to keep the denominators finite through every required correction. Use the [classical polynomial slice](../root_collision_20261224/SLICE.md) for the Levi under consideration. As in the [block construction](BLOCKS.md#a-polynomial-bound-for-an-individual-block), $G,L$ are the global and Levi complexes, $A,B$ their first-scalar invariant rings, $W,W_L$ their Weyl groups and $R$ the product of the positive complementary roots. A free centre is retained. The transverse cost is $P=\theta_2+\theta_3+n_++n_-$ and the cochain degree is $h=Y-\theta_1$. We require a **cokernel** estimate in degree $h$.

Choose a homogeneous free $A$-basis of $B$. Let $D$ be a direct sum of shifted copies of $G$, one for each basis element. On the copy labelled by $b$ use corrected restriction followed by marked multiplication by $b$ in $L$. Together these give a chain map $f:D\to L$ inducing
$$
 \Phi:H(G)\otimes_A B\longrightarrow H(L).
$$
This works also on every loop truncation. In this construction the cochain tensor product over $A$ is only used at order zero.

There is a simultaneous lift of multiplication by $R$ on the comparison cone. On $L$ take marked multiplication by $R$. On $D$ write the matrix of ordinary multiplication by $R$ on $B$ in the chosen free basis and act by marked multiplication by its entries in $A$. Denote the two chain maps by $R_L,R_D$. Their defect satisfies
$$
 fR_D-R_L f=\mathbf Q H+H\mathbf Q,\qquad H\bmod\hbar=0 .
$$
Indeed use a separating scalar in the **second** flavour. A first-scalar invariant has no background terms in this direction, and its shifted restriction is ordinary scalar restriction on cochains. The latter follows from the [single-trace calculation](../centralizer_20261222/CHAIN.md#values-on-single-traces) or the missing other flavour. Take the constant term in the [shifted product homotopy](../centralizer_20261222/CHAIN.md#marked-multiplication) with such a first input. The other factor is unrestricted. Then use the [associativity homotopy on arbitrary inputs](../centralizer_20261222/FACTORS.md#regrouping). Both homotopies start at positive order, since the zeroth products and restriction already commute strictly and the marked associativity homotopy starts at one. Project to the required homogeneous operation. This proves the formula with the input-differential term included.

Use cone pairs $(x,y)$ of degrees $h+1,h$ in $D,L$, with differential
$$
 (x,y)\longmapsto(\mathbf Qx,fx-\mathbf Q y).
$$
The lift $(x,y)\mapsto(R_D x,R_L y+Hx)$ commutes with this differential. It reduces to ordinary multiplication by $R$ and on pairs $(0,y)$ induces the required scalar multiplication.

Classically, a closed pair can be killed by $R^{2P-h}$. Restrict $x$ to the slice and subtract the split of the constant extension of $y$. The result is closed, in the kernel of further restriction, and has at least $h+1$ letters other than $x_1$. Multiply by $R^{P-h}$ and use the [adjugate contraction](../root_collision_20261224/SLICE.md#the-second-map). Adding the extension back to the primitive gives a primitive for the multiplied $x$ restricting exactly to the multiplied $y$. Multiplication by another $R^P$ brings this primitive to $D$ by the [coroot-weight bound](../root_collision_20261224/SLICE.md#denominators-of-the-first-map). Injection on the first map finishes the cone equation.

Modulo $\hbar^a$, the $a(2P-h)$-th power of the lift kills cone cohomology in these degrees. Apply the classical bound, subtract a lifted boundary and divide the pair by $\hbar$. It is closed one truncation shorter. Iterate, using the chain lift above. Thus the cokernel of $\Phi$ modulo $\hbar^a$ is killed by $R^{a(2P-h)}$.

For a homogeneous block cycle choose $a=1+\min(\theta_2,\theta_3)$ at its leading term. Project the resulting preimage, its equality and its primitive to the same homogeneous shift in length and Taylor charges as the cycle. A term at order $n$ has each flavour count lowered by $n$ and both dotted counts raised by $n$. At $n\ge a$ a negative flavour count is required. Hence the polynomial preimage is a full cycle and the class equality holds in the untruncated cohomology. The two exponents are
$$
 \begin{array}{c|cccc}
 &P&h&a&a(2P-h)\\ \hline
 \text{three colours}&8&5&3&33\\
 \text{two colours}&8&3&5&65 .
 \end{array}
$$
This argument produces a polynomial class at a finite charge. No assertion about convergence of an expansion around a broken vacuum is needed.

## Detecting the triple after descent

Use a Levi with one three-colour block and one remaining block, of sizes $3,s$ in type $A$. In the signed families separate three equal nonzero eigenvalues and retain the rank-$s$ zero block. The degrees of $R$ are respectively $3s$ and $6(s+1)$. Put the closed $X_7$ on the simple three-colour factor and the identity elsewhere. The inherited form on this factor is twice the defining form in the signed case. Transport the seed and all tests by the [dotted change of variables](../centralizer_20261222/VACUA.md#the-first-two-zero-blocks), which preserves closed products and division orders. Choose the negative charge-conjugation part.

The [two-coefficient functional](CARTAN.md#a-two-coefficient-test) on the selected simple charge kills every marked product over the entire Laurent field. Its reduction also kills multiplication of any state by a positive simple first-scalar invariant. Such a state would come from below level 24 where all classes are marked. Restrict to the refined Levi which separates all spectators, retain on its centre only the first scalar, and apply the functional on the simple block. The output is a polynomial in the central scalar values, with loop coefficients. For a global marked product it vanishes identically by the single-trace restriction rule. In fact the test factors through restriction to the global Cartan by [transitivity](../centralizer_20261222/RANK.md#two-independent-scalar-directions), since the simple detector itself uses only diagonal jets.

Choose $U$ with $\Phi(U)=R^{33}X_7$ by the preceding comparison. For a scalar $f\in B$ take the ordinary finite trace on the extended cohomology,
$$
 Z_f=(1\otimes\operatorname{Tr}_{B/A})(R f\,U).
$$
Read the preceding functional on $Z_f$ modulo $\hbar$ at a Cartan element $H$ with three entries equal to $t$ and generic distinct spectator entries. In type $A$ the sum is zero. In the signed types take distinct nonzero squares except for the triple. The use of $H$ for this evaluation is local to the scalar trace calculation.

Expand the trace as the sum over $W/W_L$, with one term per assigned triple and also a choice of signs on it in the signed types. In each scalar coefficient we may evaluate at $H$ after the corresponding permutation and sign changes. Indeed, on restriction to the refined Levi the difference from the central value contains a positive simple invariant killed by the test. For the sum of scalar coefficients this uses only the invariant trace in $A$, so terms which do not extend individually need no separate restriction map.

* A split of the actual triple between blocks makes the explicit factor $R$ vanish. So does a sign split within a selected actual triple.
* If the selected triple lies wholly in the spectators, the refined Levi is contained in the conjugate intermediate Levi. Use [transitivity](../centralizer_20261222/RANK.md#two-independent-scalar-directions). The assigned $X_7$ restricts on spectator lines. The retained simple factor gets only scalar invariants and has zero coefficient in the test. For these cosets the scalar coefficients do restrict individually to the refined Levi.
* The correct assignment gives one term in type $A$ and two in signed types. Reversal on the simple three-colour factor is charge conjugation. Its minus sign must be compensated by an odd factor in $f$.

Thus up to the same nonzero scalar evaluation on $X_7$, the answer in type $A$ is $R(H)^{34}f(H)$. Use all symmetric spectator polynomials of degree $d$. The trace constraint fixes $3t$ as minus their first power sum. They have dimension $p_s(d)$. In signed types use the trace of the selected three entries times an arbitrary degree-$d$ polynomial in $t^2$ and the elementary symmetric functions of spectator squares, with each square of degree one for this count. Extend $t$ by the block mean. The answer is $2R(H)^{34}f(H)$, since both sign changes cancel. This gives the second lower bound. The common factors are nonzero polynomials. Independence modulo $\hbar$ of the output polynomials implies independence over the Laurent field by clearing the least valuation in any relation.

## Detecting each root hyperplane

For a simple root $\alpha$ use the Levi $\mathfrak{sl}_2\oplus\ker\alpha$ and the [completed threshold](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/80e37571ef9e3e5f15d2292c3cfa5f3610c4165a/subject/physics/bps/tower/spectrum.md) $O_0$. In the zero-dotted projection its positive first scalar square multiple is zero by the odd basis. Its coefficient kills all stable products there, since their simple components have even length. The simple algebra and the assertion are unchanged on a signed coordinate hyperplane, where the remaining signed rank-one block has the same Lie algebra with its inherited form.

Use the lift of $R^{65}O_0$ and put $Rf$ in the trace again. Here $R$ omits just the root $\alpha$. For the stabilizer $N_\alpha$ of the hyperplane in $W$, take any polynomial $f$ on $\ker\alpha$ invariant under $N_\alpha$, extended by projection along the coroot. At a generic point of any root hyperplane, the explicit $R$ kills every assignment except those selecting that hyperplane. On the matching one we can evaluate factors there because the simple square kills the detected line. Every automorphism of the simple factor is inner, and the even exponent eliminates root signs. The coefficient at the selected hyperplane is
$$
 |N_\alpha/W_L|\, (R|_{\ker\alpha})^{66} f .
$$
It vanishes on every other hyperplane orbit. This proves the finite-charge lower bound. In type $A$ the $N-2$ remaining eigenvalues are freely permuted and determine the repeated one by trace zero. For a signed coordinate wall the $r-1$ others have freely permuted squares. For a signed equality wall the common square is independent of the $r-2$ permuted spectator squares. These give the two series above.

## Upper bound to leading order

Work over the Laurent field. The projected quotient is a submodule of the zero-dotted classical quotient, finitely generated over $A$ with coefficients extended to that field. Indeed the [polynomial covariants](../root_collision_20261224/SLICE.md#ordinary-polynomials) at fixed residual cost are finite over $A$, and the zero-dotted projection commutes with multiplication by first-scalar invariants. Its target divides by all the classical stable columns, which have marked lifts. Off the discriminant the quotient vanishes by [diagonal reconstruction](../so_sp_product_map_20261221/LOCALIZATION.md).

At the generic point of a root hyperplane apply the [classical slice](../root_collision_20261224/SLICE.md#page-maps-and-fibres) after labelling the ordered roots. There $R$ is invertible. The classical stable columns become the full stable block algebra including the central jets. To verify the last statement, use the [characteristic-polynomial recovery](BLOCKS.md#recovering-block-products-without-dividing-by-a-zero-divisor) at order zero. For a signed coordinate wall the single rank-one block contributes $z^2-\lambda^2$ after the fixed zero root is removed if present. Vary its coefficient $\lambda^2$ as the independent invariant. The Jacobian relative to ordered eigenvalues cancels the single factor $2\lambda$ in the signed determinant. All other factors are units. For a double nonzero eigenvalue use the two coefficients of its ordinary quadratic factor as in the block calculation. Thus every simple quadratic and every free central letter needed here is recovered.

The even simple sector is stable by the [even chart](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/80e37571ef9e3e5f15d2292c3cfa5f3610c4165a/subject/physics/bps/tower/chart.md). In the odd sector the two remaining counts four and four and $h=3$ leave just $O_0$ with arbitrary central first scalars, exactly as in the [three-colour proof](THRESHOLD.md#two-sources-of-a-possible-excess). The transverse invariant is the square of the root up to a nonzero scalar. It kills the line. Hence the local quotient has length at most one, and the lower bound attains one.

Restriction to the detected coefficients therefore gives a homogeneous map from the projected quotient to the direct sum of the stated hyperplane invariant rings. Each is the normalization of its component by [finite Weyl descent](../root_collision_20261224/TRANSFER.md#the-whole-detected-module). The kernel and cokernel are supported in codimension at least two, since the map is an isomorphism at the generic point of every component. The graded Hilbert theorem gives the claimed error degree. None of these upper bounds discards the possible kernel of the original projection on dotted states.
