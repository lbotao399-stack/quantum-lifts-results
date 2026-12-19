# First incoming order at the thirteenth and fourteenth powers

Use the [native Pfaffian](FIRST.md) and the [terminal trace quotient](RESOLVENT.md). Work in the relative perturbative complex under the [same hypotheses and Taylor reduction](RELATIONS.md). With the original odd-trace primitive $h$ and $S=\operatorname{Tr}_N(\lambda_+\lambda_-)$, the results are
$$
\begin{aligned}
 SO(25)\qquad d_9[h(R_9)]&=-\frac{2628159921192960000}{31}[S^{13}],\\
 SO(26)\qquad d_9[h(R_9)]&=-15768959527157760000[S^{14}].
\end{aligned}
$$
Both targets are nonzero through page nine. The maximal admissible incoming orders are $13-3=10$ and $14-3=11$, respectively. The source and each correction have one second jet. Thus all the bare kernels from $Q_2$ on vanish. These are higher differentials obtained by continuing the native $Q_0,Q_1$ equations.

## The chain

In both cases $N=p+12$. For grades $r=5,\ldots,9$ let $m=p-r-3$. Multiply $R_r$ by
$$
 \frac{m!}{2^m D_r}\hbar^{9-r},
 \qquad D_r=\frac{r!(r+1)!(r+2)!}{2}.
$$
On the common even trace coefficients of [equation (4)](RESOLVENT.md), in order $0,2,4,6,8$, the matrices and left coefficients are
$$
\begin{aligned}
 &\begin{pmatrix}
 1&10&5&0&0\\4&41&26&1&0\\16&168&129&11&0\\64&688&620&85&1\\256&2816&2912&560&17
 \end{pmatrix},
 &&(50521,-47570,16795,-2635,155),\\
 &\begin{pmatrix}
 6&20&6&0&0\\24&85&34&1&0\\96&360&180&12&0\\384&1520&912&99&1\\1536&6400&4480&688&18
 \end{pmatrix},
 &&(691/2,-916/3,1217/12,-15,5/6).
\end{aligned}
$$
The left products are $(1,0,0,0,0)$. In either case subtract $\hbar^9 S^p/4$ from the indicated relation combination. Start with the coefficient of $R_9$ times $h(R_9)$. Subtract its full variation and at each next grade take the symmetric-average sorting primitive of the remainder there. This primitive averages over all internal permutations in each trace, taking each adjacent transposition in a sorting word to its native divided second jet, with the graded permutation signs. For an equal odd pair use the native divided square. Each ordered remainder is zero by the full-column identity and the freeness in [the stable calculation](RELATIONS.md). This specifies all corrections by finite sums, including the first action of each previous primitive. At finite colour the five relations vanish. Divide by the leading coefficient to obtain the stated values,
$$
 -\frac14\left(\frac{31}{10512639684771840000}\right)^{-1},
 \qquad -\frac14\left(\frac1{63075838108631040000}\right)^{-1}.
$$

## Complete spaces entering before order nine

Here is the exclusion of earlier primitives. Use the sixfold shift of [RELATIONS.md](RELATIONS.md) before lifting the finite equations. At each grade the space to test is the full first-jet identity space modulo $Q_0$ of one-second-jet identities. Discarding such a derivative moves its $Q_1$ image down one grade to another allowed identity. The operation is performed with all lower grades present.

The Pfaffian size is $D=p+2r+3-e$. Thus $0\le e\le 2r-10$, excluding all grades below five in the whole terminal weight. The table gives upper dimensions in increasing $e$, followed by the independently proved ordered lower dimensions at even grades.

| $N$ | $r$ | Upper dimensions | Ordered lower dimensions |
|---:|---:|---|---|
| 25 and 26 | 5 | 1 | 0 |
| 25 and 26 | 6 | 1, 1, 3 | 1, 1, 3 |
| 25 | 7 | 1, 1, 3, 8, 15 | 0 |
| 26 | 7 | 1, 1, 3, 8, 19 | 0 |
| 25 | 8 | 1, 1, 3, 5, 16, 20, 81 | 1, 1, 3, 5, 16, 20, 81 |
| 26 | 8 | 1, 1, 3, 8, 16, 45, 77 | 1, 1, 3, 8, 16, 44, 77 |

These are [regularity and skew-character bounds](RELATIONS.md), with the individual contractions, pole ranks and ordered multiplicities in [the packet](ninth.json). Ordering is injective at grade eight for $SO(25)$. At $SO(26)$ there is at most one extra direction. We exhibit and test it below. Grade five has the single elementary pencil. Both odd grades have zero ordered leading value by skew reversal.

In the following earlier-image calculations divide an order-$r$ determinant derivative by its pairing $D_r$. Keep the coefficient of the unmarked $t$ power as it stands. For comparison through grade eight attach $\hbar^{8-r}$ to each input of grade $r$. Both operations refer to rows of the linear system. The chain above uses the unaltered native coefficients.

## Twenty-six independent requirements at grade six

For the next count use the orthonormal auxiliary Pauli coordinates of [the trace identity](RESOLVENT.md). Write $U$ for the vector of scalar linear combinations with both shift triples already inserted. In homogeneous polynomials put $q=U\cdot U$. A higher invariant of the normalized pencil has $n$ scalar slots and $g$ gauginos. It has weight $n+g/2-2$ in $e$. A product uses $2b$ gauginos. As in the normalized chart of [the relation proof](RELATIONS.md), the components to be tested are those of $W$ of length at least four.

For one higher component, homogeneous scalar polynomials of degree $n$ are spanned by
$$
 (u\cdot U)^n\quad(u\cdot u=0),\qquad qf(U)\quad(\deg f=n-2).
$$
Indeed dual tensors annihilating the null powers have polynomials divisible by $q$. The null powers are traceless. Orthogonal projection onto the kernel of the trace gives the decomposition, using the positive real form before complexification. Append the prescribed gaugino word to these polynomials. Each path used in a skew pencil is taken with its self-adjoint reversal projection. After internal graded sorting the displayed path has exactly its displayed coefficient.

* For the first kind apply $U\mapsto U+\rho u(u\cdot U)^{n-1}$ times the gaugino word on the added term. The first norm variation is twice the indicated polynomial.
* For the second kind take the closed spectator $\tau(f)$ with the indicated gauginos inserted. The scalar congruence differentiates the norm by a nonzero multiple of $q f$ at its first higher degree. In particular the trace part of the quadratic with $K=LM$ can be taken as the spectator $S$.

Use successive substitutions for products of the first kind, and multiply by the closed spectators. Use one coefficient of the appropriate parity for each occurrence. When two variations enter a single norm component their contribution has fewer higher components. This is triangular at fixed $e$. In the closed-spectator congruence, the constant part of a variation on the identity shifts to a larger Pfaffian size, hence smaller $e$. In this way one can prescribe the top component of each row by linear combinations. On the chart with scalar-linear coefficient equal to the identity and linear gaugino coefficients removed, the $t$ power is $m-b$. The factor on each choice is nonzero.

### Root calculation for these substitutions

For a grade-seven row of the above form the coefficient of $\hbar$ in the terminal ordered normal form is the corresponding grade-six ordered row with multiplier
$$
 \left(4-e+\frac{m-b}{2}\right)(m-b+1),\qquad m=p-10 .
$$
The sign is the negative of the first action on the odd-trace primitive. Here is a derivation that also applies when a scalar occurs inside a longer path.

In the [root Hessian](FIRST.md) one can equate both gauginos at the two signed weights after taking out their two differences. At the two diagonal values the off-diagonal derivative of a single substitution has matrix
$$
 1+\rho\,u u^{\mathsf T}
 \sum_{\substack{j=0,\ldots,n-2\\\mathrm{divided\ difference}}}
 (u\cdot U_{\rm left})^j (u\cdot U_{\rm right})^{n-2-j}
$$
with the same gaugino word on the second term. This follows by cutting the scalar power at the differentiated position. The matrix transports the difference of the two diagonal values into the new difference. It is the same in the two root directions and has determinant one. The second derivative of the substitution is symmetric in the two scalar directions because both derivatives use the same linear combination. In a composition, the first derivatives in the two root directions are still equal. The chain rule therefore keeps the extra second-derivative terms symmetric. The antisymmetric Hessian is multiplied only by the determinant of the transported three directions, which is one. Taking reversal projections does not change this computation. The single factors may be kept as signed powers of one skew combination with the commuting gaugino markers on the two ends averaged by reversal. Modulo the two root differences these placements coincide, including in the differentiated paths.

The surviving two-denominator expression is therefore the one in [FIRST.md](FIRST.md) with the deformed diagonal values. Closed spectators multiply it since the joins vanish. In the coefficient of $t^{m-b}$ the derivative $P_{vt}-P_t-tP_{tt}/2$ at $v=1$ gives the factor
$$
 (m-b+1)\left[N-(D-2)-1-\frac{m-b}{2}\right].
$$
The size is $D-2$ after one scalar triple is removed and one mixed path added. The determinant pairing removes the remaining Cayley factor. This proves the claimed multiplier and accounts for the full ordered symbol, including terms below the top component.

### Independence

Use the separate-plane variables $Y$ of [RELATIONS.md](RELATIONS.md). Set $Y(K)=1$, $Y(x_iD')=0$ for $D'=L,M$, and $Y(x_i x_j)=\delta_{ij}$. This last identity is the choice of scalar test form. The orbit of this slice is dense for the shift-invariant scalar semi-invariants after allowing the nonzero gaugino scale. Translation by the two gauginos eliminates the two arrays of single moments and a scalar basis change reduces the remaining nondegenerate form. Homogeneity fixes the scale.

In the distinct-plane basis a spectator with monomial $f$ multiplies the plane factor on its occupied plane. The highest-weight term in $e$ is therefore a nonzero multiple of $Y(qf)$, with lower contributions from the constant and mixed terms. Multiple spectators on one plane give fewer components, at most the same $e$. Every scalar changed to a gaugino in a higher component reduces $e$. The term with most components at the stated $e$ consequently has all six shifts on the basic quadratic, with coefficient a nonzero constant. It contains the higher tensors polarized against the same scalar matrix $X$, times $\exp(-\operatorname{tr}(X^{\mathsf T}X))$. This also bounds the entire ordered symbols by $e\le4$ on this slice.

For precision, take the partitions of these scalar tensors with even row lengths. The determinant pairing of order six retains precisely the partitions whose first row has length at most six. One can see the cutoff by pairing two invariant tensors, one in the auxiliary slots and one in the scalar slots. The matrix coefficient of $X$ between them is integrated by the determinant derivative against the Gaussian just displayed. The corresponding operator commutes with permutations of the slots and both orthogonal actions. In each even-row partition the orthogonal fixed line is unique by the symmetric-matrix argument of [RELATIONS.md](RELATIONS.md). The operator is thus scalar on the permutation multiplicity space in that partition. A row longer than six vanishes because a single direction occurs more than six times in the highest coefficient.

There is a short direct check of all remaining scalars without assuming a formula for them. Put complete pairings on both sides of the slots. Superposing the two pairings gives disjoint even cycles. A cycle of length $2i$ gives $\operatorname{tr}((X^{\mathsf T}X)^i)$. For total half-length $k$ multiply by the degree $9-k$ term of the Gaussian in $X^{\mathsf T}X$. Evaluate by [the angular operator](LOWER.md). Symmetrize inside each vertex and among equal vertices. The pair of single-gaugino vertices is symmetric because the dotted alternating tensor cancels the odd swap. The [direct ranks](ninth_checks.py) saturate the character upper bounds on every type. This proves nonvanishing on the required components and hence independence.

| $e$ | Types written as $(n,g)$ | Ranks in this order |
|---:|---|---|
| 0 | empty | 1 |
| 1 | $(2,2)$ | 1 |
| 2 | $(2,2)^2$, $(4,0)$ | 2, 1 |
| 3 | $(4,2)$, $(2,2)^3$, $(3,1)^2$, $(4,0)(2,2)$ | 1, 3, 2, 2 |
| 4 | $(2,2)(4,2)$, $(3,1)^2(2,2)$, $(6,0)$, $(4,0)(2,2)^2$, $(4,0)^2$ | 2, 4, 1, 4, 2 |

The first five directions are already supplied by grade six. At grade seven take the corresponding five rows and the eight and thirteen further independent leading directions. All their multipliers are nonzero. These last twenty-one directions and the five at grade six can be used to eliminate twenty-six coefficients by descending $e$ and then descending component count.

### Remaining rows at grade seven

For $p=14$ there are four additional $b=4$ directions at $e=4$. Use the trace and traceless quadratic with $K$, represented by $S$ and the matrix $J$ of [the marked-path calculation](LOWER.md). The four contractions are $S^4$, $S^2\operatorname{tr}J^2$, $S\operatorname{tr}J^3$ and $(\operatorname{tr}J^2)^2$. They span by diagonalizing a symmetric three-by-three matrix and separating its trace. Their **whole** residues vanish. The remaining mixed count and the power of $v$ in the residue are both zero. The factors are even in the paired variable $u$, and $v'P(v)$ is even for $N=26$. There is no inverse first power.

The other three scalar tensors beyond width six are the fully symmetric eight-slot terms of $(4,0)^2$, $(4,0)(2,2)^2$ and $(3,1)^2(2,2)$. Use the last two with all slots in the $H$ direction. Together with the preceding rows these suffice. Indeed a dual functional annihilating the preceding choices and those two rows would have only the fully symmetric square of the scalar quartic left. On the corank-one slice of [RELATIONS.md](RELATIONS.md) take $d_2=x_1^2+tLM$ and turn off the cubic. The scalar quartic along the axis is $-x_1^4/h^4$. The shifted mixed coefficient of $d_2$ contains $-2\alpha\beta/h^2$. With the determinant power $h^9$ and mixed power $m=3,4$, the remaining functional has a nonzero coefficient of $\alpha\beta t^{m-1}/h$. Polynomiality forces it to vanish. The two $H$ terms themselves have nonzero projections on their fully symmetric tensors, by evaluating a power of a single real direction. Contributions with fewer components are included first in this spanning argument.

The calculation below subtracts the entire grade-six values of these last two rows by specified earlier rows. In the spanning argument their corrections at $e=4$ use only a two-component term already included. Replacing the original two rows by these corrected rows therefore leaves the span unchanged.

## The one possible grade-eight kernel

All remaining calculations use the original $H,E,F$ basis. In the $H$ component alone put $X_H=U_H+\eta_H L+\xi_H M$ and make the substitution
$$
 X_H\longmapsto X_H+w X_H K+s X_H^3
               + d X_H^3 K+\alpha X_H^2 L+\beta X_H^2 M .
$$
The odd parameters $\alpha,\beta$ precede the shifted expression in their own terms. In the code their names are `a,b`. For a coefficient such as $w^2\alpha\beta$ write its grade as a subscript on parentheses. Repeated markers are ordinary power coefficients, with no extra factorial. Take the mixed count $p-r-3$ less the inserted pairs, and keep the six original shifts throughout. The letters within these paths are ordered as displayed with the self-adjoint projection. In the terminal quotient any reordering past a gaugino is exact without a quantum correction.

For $p=14$ put
$$
 B=\frac{13}{4}(w^2d)_8-\frac94(w^3s)_8+(w^2\alpha\beta)_8 .
$$
Its leading ordered symbol vanishes by [the separate-plane calculation](AXIAL.md). It represents the entire possible kernel. In fact the upper and ordered lower dimensions agree at every other deficiency. At $e=5$ require a functional also to vanish on $B$. In the normalized norm the single-axis changes are $2w,2s,2\alpha,2\beta$ in the quadratic with $K$, scalar quartic and two single-gaugino cubics. The change in the quartic with $K$ is $2(d+sw-\alpha\beta)$. The lower-component coefficient in $B$ is zero since $13/4-9/4-1=0$. The new test on the functional therefore has entries $16$ on the product of the two cubics and two quadratics, and $-36$ on the scalar quartic times the cube of the quadratic, all indices along $H$. [Appending this equation](ninth_checks.py) raises the pole rank on the 47 contractions from two to three. The dimension bound on the quotient by $B$ becomes $44$, attained by the ordered symbols. This argument also covers the possibility that $B$ was already a derivative of a finite identity.

Use the grade-six subtraction
$$
 B-\frac{117}{16}(w^2)_6+\frac{13}{16}(wd)_7
 -\frac{21}{2}(w^3)_7-\frac9{16}(w^2s)_7+\frac14(w\alpha\beta)_7 .
$$
The powers of $\hbar$ on the lower inputs are understood as above. Its grade-six value is zero in every test through $e=4$ by [the trace calculation](AXIAL.md). This is sufficient. All twenty-six eliminated directions have independent symbols there. If there is any higher-weight part left, it can only impose further conditions on this combination.

## Final quotient

[The detailed computation](AXIAL.md) retains eight columns for $SO(25)$ and nine for $SO(26)$. On both, six positive-grade tests have rank six. The pure test vanishes on their common kernel. This excludes every earlier primitive for $S^p$. The displayed ninth-order equations then prove nonzero induced maps. Any outgoing obstruction before page nine on the proposed leading source would contradict the constructed continuation. A trivial source on that page would make the pure result an earlier image, excluded by the dual. This also proves nontriviality and survival of each source without fixing any homogeneous correction.
