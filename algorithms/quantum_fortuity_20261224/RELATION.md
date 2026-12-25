# Exactly which product is lost at two loops?

[The surviving generator](LEIGH.md) · [Higher colour dimensions](COLOURS.md) · [Level 18](BIRTH.md) · [Every deformation through the enhanced point](ARCS.md) · [Triangle](triangle.py) · [Polynomial certificates](couplings.json.gz) · [Replay](couplings.py) · [Checks](receipt.txt)

## The two products in three colours

Use the $\mathcal N=1$ [Leigh–Strassler interaction and charges](LEIGH.md). The first three-colour two-loop pair at level 14 was found in [Li, Liu and Chang, (2.28)](https://arxiv.org/abs/2611.24160). [Supplement §S6.5](../../supplement/Supplement_algorithm_for_the_lifting_tests.pdf#page=28) gives its Hesse discriminant and the vanishing curves found by projected minors along lines over a finite field. Here we identify the actual product, prove the rank for **every complex** $(q,h)$ in the displayed potential, and compute its annihilator before and after restriction of the coupling space. The calculations use the ordered holomorphic complex. The parameters need not all describe distinct unitary conformal theories.

For dotted signs write $\partial_\pm=\partial_{+\dot\pm}$ and $L_\pm=\partial_\pm c$ for the ghost jets. Set
$$
 S=\operatorname{Tr}(L_-L_+),\qquad G_\pm=\operatorname{Tr}(X L_\pm).
$$
In these formulas $X$ is the first scalar. The $Y,Z$ scalar versions follow by cycling. The two right-spin singlets in the target $(1,0;2,2)_4$ have the basis
$$
 \begin{aligned}
 A&=S(\partial_+G_- -\partial_-G_+),\\
 B&=(\partial_+ S)G_--(\partial_- S)G_+,\\
 P&=3A-B,\qquad T=A+B=\partial_+(SG_-)-\partial_-(SG_+).
 \end{aligned}
$$
The labels $A,B$ here refer to the two products. Their factors are closed as written. Even the combined products have only one scalar slot, so positive marked corrections are absent. The classical incoming rank in trace words is 12 after one trace identity, and adjoining $P,T$ adds two. Subtracting magnetic multiplicities gives $4-2=2$, independently of the couplings.

The ratio $3:-1$ has a direct check. On a divided jet of scalar-slot count $\Theta$ and dotted degrees $p,m$ the free plus lowering removes one plus with coefficient $\Theta+p+m-1$ when $p>0$. On the two products it gives
$$
 A\longmapsto SG_-,\qquad B\longmapsto3SG_-,
 \qquad P\longmapsto0,\qquad T\longmapsto4SG_- .
$$
Thus $P$ is primary with respect to this lowering and $T$ is a total derivative. The rank proof below does not assume that the free lowering commutes with the interacting cochain differential.

Write $D=(1-q)^3+h^3$. At $hD(1+q)\ne0$ the outcome is
$$
 [P]\ne0\text{ on }E_2,\qquad
 \operatorname{im}d_2=\langle[P]\rangle,\qquad
 E_\infty=\langle[T]\rangle
$$
in this singlet target. Here $E_2$ means the cohomology after the first induced differential. On the generic fibre the relation reads
$$
 [A]=\tfrac14[T],\qquad [B]=\tfrac34[T].
$$
One line of products disappears. This differs from the [order-two gain at nine colours](ONE_STEP.md#the-double-zero), which increases the product image among surviving states.

## Annihilator over the coupling plane

Use polynomial coefficients in $q,h$ and a formal loop variable $\hbar$. In regular cohomology the ideal of scalar coefficients sending $[P]$ to zero is **exactly**
$$
 \operatorname{Ann}_{\mathbb C[q,h][[\hbar]]}[P]
   =\big(\hbar^2(1+q)^2h^2D^2\big).
$$
Here $h$ multiplies the cubic potential and $\hbar$ counts loops. In particular the order of vanishing in $h$ at a general point of the beta line is two. The reduced factor $hD$ is the same one that controls the [four-colour generator](CUBIC.md#why-the-polynomial-factor-is-necessary). The additional factor $1+q$ multiplies the commutator in the potential. This calculation retains its zero, which is outside the chart $\rho=(1-q)/(1+q)$.

Restrict **first** to the line $q=1$ and repeat the calculation. Then
$$
 \operatorname{Ann}_{\mathbb C[h][[\hbar]]}[P]\big|_{\text{complex at }q=1}
   =\big(\hbar^2 h^3\big).
$$
Simply substituting in the two-parameter generator would give $4\hbar^2h^8$. New primitives of the boundary equation exist on the line. Thus the least power depends on the allowed family of couplings, even at a specified weak limit. [The curve calculation](ARCS.md) determines this power for every formal deformation through the enhanced point.

### The upper bounds

The three input rows are
$$
 (7,0;0,0)_5,\qquad (4,0;1,1)_4,\qquad (1,0;2,2)_3 .
$$
The three output rows have the same labels with the letter count increased by one. There is no other input to the indicated charge. Every triple of letters in the first row has at most five scalar slots because the two unused letters have at least one each. Hence $Q_2$ on the whole first row vanishes. The other rows have no action beyond orders one and zero. Splitting a word in each row gives the block matrix
$$
 \begin{pmatrix}
 Q_0&0&0\\
 Q_1&Q_0&0\\
 0&Q_1&Q_0
 \end{pmatrix}
$$
where the loop powers have been stripped according to row. This is the complete preimage test for the coefficient of $\hbar^2 P$. It works separately for each coefficient at powers $k\ge2$ by giving the inputs powers $k-2,k-1,k$. At power one the first column is absent and at zero only the last column is available. Polynomial coefficients need not be chosen homogeneous in $q,h$.

For the plane the certificate contains 8,490 nonzero coefficients in the three input rows. For $q=1$ there are 925. Writing $f=(1+q)^2h^2D^2$ or respectively $h^3$, the equations for these input polynomials $O_0,O_1,O_2$ in the rational matrices are
$$
 Q_0O_0=0,\quad Q_1O_0+Q_0O_1=0,\quad
 Q_1O_1+Q_0O_2=fP .
$$
Only nonzero common graph factors are suppressed in the matrix rank tests. With native coefficients the successive columns are multiplied by the inverses of the corresponding common factors as specified below. These give the two claimed boundaries with exactly the indicated loop powers.

### The lower bounds

The certificate supplies linear tests on the **three output rows together**. Every test kills their finite-colour identities. A full test kills all columns of the block matrix. A first-order test kills the last two block columns, including all first-correction freedom. The restrictions in the first column of the table are applied to both the matrix and the test. An equality modulo a square or cube checks all Taylor coefficients below that order.

| Calculation | Columns tested | Value on $P$ | Value on $T$ |
|---|---|---:|---:|
| Entire plane | last two | $1+q$ | $0$ |
| Entire plane | all | $0$ | $1-q^3+h^3$ |
| Entire plane | all | $0$ | $qh$ |
| Modulo $h^2$ | all | $(1+q+q^2)^2$ | $0$ |
| $h=0$ | all | $0$ | $1+q+q^2$ |
| Modulo $(1+q)^2$ | all | $h^3-1+3(1+q)/2$ | $0$ |
| $q=-1$ | all | $0$ | $1$ |
| $h=q-1$ | all | $q$ | $0$ |
| $h=q-1$ | all | $0$ | $q$ |
| $q=1$ modulo $h^3$ | all | $1$ | $0$ |

The first row forbids any nonzero constant or linear loop coefficient of an annihilator. For the higher coefficients the fourth test forces divisibility by $h^2$, since the value at $h=0$ is a nonzero polynomial of $q$. Likewise the sixth test forces $(1+q)^2$. The last test proves the $h^3$ lower bound on the line.

For the other three factors use the flavour transformations of [§S6.5](../../supplement/Supplement_algorithm_for_the_lifting_tests.pdf#page=28). In detail, before normalizing the first coefficient, write the potential as
$$
 \operatorname{Tr}(uXYZ-vXZY)+\tfrac w3\operatorname{Tr}(X^3+Y^3+Z^3).
$$
In the original chart $(u,v,w)=(1,q,h)$. Let $\omega$ be a primitive cube root of unity. Replace $(X,Y,Z)$ by the three rows of the discrete Fourier matrix with rows $(1,1,1),(1,\omega,\omega^2),(1,\omega^2,\omega)$ acting on the new scalars. Transform the matter fermions dually. Writing $a=u-v$ and $b=u+v$, direct expansion gives
$$
 a'=3(2w-a),\qquad b'=3(\omega^2-\omega)b,\qquad w'=3(a+w).
$$
This maps $h=q-1$ to $w'=0$. At the generic point of this line $u'\ne0$, so this is an invertible change of parameters locally, up to a nonzero overall scalar in the potential removed by a common field scaling. A diagonal phase of determinant one rotates $h$ by $\omega$, giving the other two lines. The target triples $P$ and $T$ each transform by an invertible matrix of scalar flavours. The individual tests at $h=0$ hold for all three discrete charges and combine by linearity. Hence the same square divisibility holds along each of the three lines. The distinct linear factors are relatively prime in the polynomial ring, proving the plane lower bound.

## Every exceptional fibre

All entries concern a single right-spin singlet sector at a single discrete charge. A dash means the class survives. The left column exhausts the complex affine plane. The last row excludes the cases above it.

| Couplings | First hit on $P$ | First hit on $T$ | Rank of $d_2$ into the singlets |
|---|---|---|---:|
| $hD(1+q)\ne0$ | $d_2$ | — | 1 |
| $h=0,\ q^2+q+1=0$ or $q=0,\ h^3=-1$ | $d_2$ modulo $T$ | $d_1$ | 1 |
| $q=-1,\ h^3=1$ | $d_1$ | — | 0 |
| All remaining points | — | — | 0 |

On the open set the two tests for $T$ cannot vanish together. The chain kills $P$ and the first-order test excludes an earlier hit. On the singular lines, the corresponding two independent full tests prove survival except at the specified points. There are no higher incoming orders since the target has only two of each dot. It has no outgoing obstruction since it has one scalar slot.

Two rational computations suffice for the exceptional orbits. The Fourier transformation at $(0,-1)$ gives $3(\omega^2-1)\operatorname{Tr}(XYZ-\omega XZY)$ in the new fields. Reversing the last two flavours gives $\omega^2$ in place of $\omega$, up to an overall scalar. This accounts for the five exceptional points on the singular cubic in the affine $(q,h)$ chart. Exchanging the first two trace orderings in the chart with the second coefficient nonzero supplies the three other points of the eight-point orbit in §S6.5. Likewise the three $q=-1,h^3=1$ cases are phase images of $(-1,1)$.

The following ranks include identity columns. The three diagonal ranks are $r_0,r_1,r_2$. Write $l$ and $r$ for the upper and lower two-row block ranks and $m$ for the full rank. The last two entries give the increments on adjoining $P,T$ separately to the lower block. All magnetic weights with $n_+=n_-$ are included here. The first row of the source has no dots, so every second image is a singlet.

| $(q,h)$ | $r_0,r_1,r_2$ | $l,r,m$ | $m-l-r+r_1$ | Increments |
|---|---|---|---:|---|
| [Original rational point](LEIGH.md#counting-the-full-spin-sector) | $512,498,13$ | $1013,511,1027$ | 1 | $1,1$ |
| $(0,-1)$ | $508,488,13$ | $999,503,1015$ | 1 | $1,0$ |
| $(-1,1)$ | $508,495,13$ | $1005,509,1019$ | 0 | $0,1$ |

Eliminating the three classical pivots gives first ranks $l-r_0-r_1$ and $r-r_1-r_2$. Subtracting both and the three pivots from $m$ gives the indicated second rank. In particular at $(0,-1)$ only $P$ remains in the singlet target on the second page and it is hit there. At $(-1,1)$ the surviving line is detected by the full test on $T$.

## How to check the matrices

[leigh.py](leigh.py) supplies the trace quotient and classical split. [triangle.py](triangle.py) uses the ordered triangle of [Li, Liu and Chang, (8.3)–(8.4)](https://arxiv.org/abs/2611.24160) with the matter vertex of [Supplement §S6.1](../../supplement/Supplement_algorithm_for_the_lifting_tests.pdf#page=25). At the two spokes split the two input letters by the tree vertex, including the constant ghost before differentiation. Take a right derivative on the first split and a left derivative on the second. Join the differentiated slots by the inverse odd pairing. In rational trace coordinates the sign is positive for matter-fermion to scalar and gauge-antifield to ghost, negative for the reverse assignments. Apply the traceless completeness relation to the joined slots. For a common trace this gives two traces minus $1/N$ times the joined trace, with the reverse surgery on different traces. The input-pair permutation and every output reordering carry the exterior signs.

For barycentric variables $0<s<t<1$ differentiate the first output at $(1-s)z_1+s z_2$ and the second at $(1-t)z_1+t z_2$ with the antisymmetric derivative in the two dotted coordinates. Relative to the undifferentiated triangle integral the monomial weight used in the code is
$$
 2\int_0^1 dt\int_0^t ds\,(1-s)^w s^x(1-t)^y t^z .
$$
The exponents count distributions of the two jets. The code performs this integral exactly and restores divided factorials. A triangle cannot have two potential vertices because there is no scalar-scalar propagator. Consequently both blocks are affine in $q,h$. In the [diagonal trace coordinates](CUBIC.md#the-operator), each classical entry has the same nonzero graph prefactor $c_0$ and each triangle entry the same $c_1$. Indeed both inverse pairings acquire the same factor from those coordinates. If the matrix identity has right side $fP$, use input rows multiplied by $c_0/c_1^2,\ 1/c_1,\ 1/c_0$, respectively, before reinserting the two relative loop powers. This restores the original equation without changing the loop variable.

[The certificate](couplings.json.gz) contains a denominator and lists of four integers. The entries are the zero-based word index, two polynomial powers and the signed numerator. Use the lexicographic trace ordering of [leigh.py](leigh.py) in consecutive rows. For the plane and ray the list is a preimage in the three source rows, with powers of $q,h$ or just $h$ on the ray. The other lists are functionals in the three output rows. At $q=-1$ the first variable is $1+q$, on the triangle line only $q$ varies, and at the origin test $q=1$ only $h$ varies. The replay checks the polynomial identities coefficient by coefficient, with trace-relation ranks $327,201,1$ before and after appending the residuals. It also checks both target combinations, cyclic signs, the anticommutator on all 864 input words at the rational point, and the displayed rational block ranks. No parameter sampling is used to infer an exceptional set.
