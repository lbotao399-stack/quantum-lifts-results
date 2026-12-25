# An operator that becomes fortuitous at two loops

[Definition](README.md) · [Three-endpoint construction](massey/SECOND.md) · [Six colours at level 22](SIX.md) · [All pairings](MATCHING.md) · [Index bounds](INDEX.md) · [Which state pairs with the partner?](#why-the-first-correction-has-to-change) · [Which bilinears work?](DRESSING.md) · [Comparison of reductions](CHANGE.md) · [The level-14 pair](FERMAT.md) · [Lower products](MULTIPLETS.md) · [Exact verifier](birth.py) · [Rational columns and duals](birth.json.gz) · [Receipt](receipt.txt)

In $\mathcal N=1$ Leigh–Strassler theory with $\bar W=\operatorname{Tr}(X^3+Y^3+Z^3)/3$, take $SU(4)$ and the ordered holomorphic complex. At $(E,J_L,J_R)=(8,1,0)$, level $j=2(E+J_L)=18$, **at least nine independent primitive fortuitous directions start as ordinary products that extend in colour through one loop**. At second order their leading classes still survive at four colours. No universal ancestor with any of these leading classes survives that order. The result includes every change of representative and every first correction in the charge sector.

For the trace dual $A$ of the fermion paired with $X$ use [the original geometric phases](CUBIC.md#the-operator). The two starting operators are
$$
 O_0 J,\qquad O_0=-\operatorname{Tr}(X^2 A X A),\qquad
 J=\operatorname{Tr}(Y^2)\quad\text{or}\quad\operatorname{Tr}(YZ).
$$
A matter-fermion slot carries $i$ in a rational trace column, giving the minus sign on $O_0$. Permutations of $X,Y,Z$ and their duals give six operators of the first form and three of the second. The statement concerns the entire space they span. The [full count at these charges](CENSUS.md) and [two further single-trace examples](MATCHING.md) are given separately.

## What happens to the two factors

Take the differentiated ghost $L_\pm=\partial_{+\dot\pm}c$ and write $\partial_\pm=\partial_{+\dot\pm}$. The physical gaugino is represented by $-L_\pm/2$. As in [the product calculation](RELATION.md#the-two-products-in-three-colours), put
$$
 \begin{aligned}
 S&=\operatorname{Tr}(L_-L_+),\qquad G_\pm=\operatorname{Tr}(X L_\pm),\\
 P&=3S(\partial_+G_--\partial_-G_+)-(\partial_+S)G_-+(\partial_-S)G_+ .
 \end{aligned}
$$
The classical cohomology is the first page. The second page takes cohomology of the first induced differential $d_1$. In the original common tree and triangle factors $c_0,c_1$ of [the kernel calculation](RELATION.md#how-to-check-the-matrices), the following identities hold in four colours.
$$
 d_1[O_0]=0,\qquad
 d_2[O_0]=\frac{c_1^2}{c_0}\frac{16}{3}[P]\ne0,\qquad
 [J]\ne0\ \text{at every order}.
$$
The first factor disappears. But $[P J]$ is **already a first image** at four colours. Hence in this theory
$$
 d_2[O_0 J]=\frac{c_1^2}{c_0}\frac{16}{3}[P J]=0.
$$
At the same colour parameter in the universal words before finite identities $[P J]$ survives the first differential. The two-loop obstruction there is nonzero. The distinction is measured on all possible ancestors below.

Here is a check that $P J$ was nonzero before the first map. Use $D=\operatorname{diag}(1,1,-1,-1)$ and $H=\operatorname{diag}(1,-1,0,0)$ for this test only. In holomorphic coordinates $z^+,z^-$ set
$$
 X=(1+z^+)D,\qquad Y=Z=D,\qquad
 c=z^+\xi H+z^-(\eta H+\zeta D)
$$
for independent odd coefficients $\xi,\eta,\zeta$. Set both types of antifield to zero. Every tree variation vanishes since the scalar squares are scalar matrices, all even matrices commute and $c^2=0$. At the origin $S=2\eta\xi$, $\partial_+G_-=4\zeta$, $J=4$ and the remaining derivatives of $S$ and $\partial_-G_+$ vanish. Thus $P J=96\eta\xi\zeta$. The first differential removes a nonzero class. This evaluation is only a tree-level test.

## The four-colour identity

The three source rows in [the slot convention](LEIGH.md#counting-the-full-spin-sector) are
$$
 (9,c;0,0)_7,\quad(6,c;1,1)_6,\quad(3,c;2,2)_5 .
$$
Here $c$ in a sector label is the cyclic flavour charge. The independent cube-root phase characters are $(1,2,0)$ and $(1,1,1)$ respectively for the two choices of $J$. A possible further row with zero scalar slots is neutral, so it is absent. On the undotted row each triple carries at most $9-4=5$ scalar slots. In the middle row at most two of the other three letters can have zero scalar slots, so an active triple carries at most $6-1=5$. Thus the direct $Q_2$ vanishes on both source rows. The [direct two-loop kernel](FAN.md) can matter elsewhere in this theory.

Write $C(M;B)$ for the traceless four-colour Cayley–Hamilton polynomial tested against a traceless matrix $B$,
$$
 C(M;B)=\operatorname{Tr}\!\left[B\left(M^4-\tfrac12\operatorname{Tr}(M^2)M^2
                                      -\tfrac13\operatorname{Tr}(M^3)M\right)\right].
$$
For a linear coefficient in $t$ write $[t]$. In the next formula use $X_\pm=\partial_\pm X$ and $D_X=\operatorname{Tr}(X_-L_+-X_+L_-)$. Write $D_0,D_1$ for the rational tree and triangle matrices with their common factors $c_0,c_1$ removed. These are the actual arrays used by the verifier, with no change of coupling.

For $J=\operatorname{Tr}(YZ)$ a 46-term column $U$ in the middle source row has the following tree variation in universal words at colour parameter four.
$$
 \begin{aligned}
 D_0U=\frac34\Big\{&
 D_X\big(C(Y;Z)+C(Z;Y)-[t]C(X+tY;Z)\big)\\
 &-J[t]\big(C(X+tX_-;L_+)-C(X+tX_+;L_-)\big)\Big\}.
 \end{aligned}
$$
For $J=\operatorname{Tr}(Y^2)$ identify $Z$ with $Y$ and the dual of $Z$ with the dual of $Y$ in this column and its variation. This gives 26 terms after collecting. The verifier checks both equalities before evaluation. Every term on the right vanishes at four colours. There is a final-row column $V$ such that
$$
 D_1 U+D_0 V=P J,\qquad D_1 V=0 .
$$
The first equation here is exact even before imposing finite identities. The final columns differ for the two choices of $J$ because identifying species can create extra triangle contractions. These formulas give the required first hit on $P J$.

## Completed singlets

Use the [ten-term correction $O_1$](FERMAT.md#a-two-loop-cancellation-in-a-surviving-state) at colour parameter four. For the divided ghost jets $L_{pm}=\partial_+^p\partial_-^m c/(p!m!)$, the next column at general $N$ is
$$
\begin{aligned}
 O_2={}&\operatorname{Tr}\!\left[
 X\left(\left(N^2-\tfrac{44}{9}\right)(L_{02}L_{20}+L_{20}L_{02})
                        -\tfrac{14}{9}L_{11}L_{11}\right)\right]\\
 &+(N^2-8)\operatorname{Tr}\!\left[
 X_+(L_+L_{02}+L_{02}L_+)+X_-(L_{20}L_-+L_-L_{20})\right].
\end{aligned}
$$
The triangle between $J$ and $O_0$ or $O_1$ vanishes. No complementary species can be contracted and the pure cubes have no mixed matter vertex. The universal split and triangle therefore give
$$
 D_0(O_0J)=0,\qquad
 D_1(O_0J)+D_0(O_1J)=0,\qquad
 D_1(O_1J)+D_0(O_2J)=\frac{4N}{3}P J .
$$
The first correction works at every colour, so no extension obstruction occurs at first order for the leading class.

For dotted spin at magnetic weight zero let $\Pi_0$ be the projector to spin zero. In the last two rows it is $(1-J_-J_+/2)(1-J_-J_+/6)$ for the dotted rotation operators $J_\pm$. The eigenvalues being removed are $2,6$. At four colours a complete regular representative is
$$
 O_0J+
 \hbar\frac{c_1}{c_0}\Pi_0\!\left(O_1J-\frac{16}{3}U\right)
 +\hbar^2\frac{c_1^2}{c_0^2}\Pi_0\!\left(O_2J-\frac{16}{3}V\right).
$$
[The replay](birth.py) verifies the singlet equations directly. The row sizes are $1,24,75$ for $Y^2$ and $1,44,43$ for $YZ$. The first correction here differs from the universal one by a finite tree cycle. [The second-order equation forces this change](#why-the-first-correction-has-to-change) up to the freedom in the first-order solution.

## Why another ancestor cannot work

Let $u_0,u_1,u_2$ be arbitrary input columns of the three rows above. Define the unprojected universal matrix at colour parameter four by
$$
 D\begin{pmatrix}u_0\\u_1\\u_2\end{pmatrix}
 =
 \begin{pmatrix}
 D_0u_0\\D_1u_0+D_0u_1\\D_1u_1+D_0u_2
 \end{pmatrix}.
$$
Each certificate supplies a functional $\ell$ on the undotted input and a triple of functionals $\lambda$ on the output satisfying
$$
 \lambda D=(\ell,0,0),\qquad
 \ell(O_0J)=1,\qquad
 \lambda(0,0,PJ)=3/16 .
$$
The tests include every column at the indicated magnetic weight. In particular the last value rules out any first-order universal preimage of $P J$. The undotted test $\ell$ kills all finite trace identities and all tree boundaries there. No incoming positive shift can reach this row. Thus any higher-colour family regular at four must evaluate to zero under $\ell$ on its undotted projection, including after any Laurent combination or division by a power of $\hbar$. Conversely the value one on our representative rules out a finite boundary and proves non-extension together.

| $J$ | Universal inputs by row | Undotted identity columns | Incoming words | Value on the three cyclic images |
|---|---|---:|---:|---|
| $\operatorname{Tr}(Y^2)$ | $2314,5369,845$ | 1330 | 914 | $1,0,0$ |
| $\operatorname{Tr}(YZ)$ | $2517,6469,1329$ | 1353 | 924 | $1,0,0$ |

The second test separates the three cyclic images even though all have character $(1,1,1)$. The six repeated-spectator choices have the six distinct permutations of $(1,2,0)$. Linear independence therefore holds for all nine.

## Why the first correction has to change

The partner $P J$ gives a short way to see the mechanism. Keep power series in the relative loop parameter $\hbar$. Specialize the colour parameter to four and first work **before** the trace identities. The full ordered supercharge $\mathbf Q$ satisfies
$$
 \begin{aligned}
 \mathbf Q\left(O_0 J+\hbar\frac{c_1}{c_0}O_1 J
                   +\hbar^2\frac{c_1^2}{c_0^2}O_2 J\right)
     &=\hbar^2\frac{c_1^2}{c_0}\frac{16}{3}P J ,\\
 \mathbf Q\left(U+\hbar\frac{c_1}{c_0}V\right)
     &=c_0D_0U+\hbar c_1 P J .
 \end{aligned}
$$
Both $D_0U$ and $PJ$ are closed. The [tree evaluation](#what-happens-to-the-two-factors) and the value $\lambda(0,0,PJ)=3/16$ give the exact least powers that make this same partner a boundary.

| Regular cohomology | Least $k$ with $\hbar^k [PJ]=0$ | First differential hitting the partner |
|---|---:|---|
| Universal words at colour parameter four | 2 | $d_2$ |
| Four-colour operators | 1 | $d_1$ |

Thus in universal words the partner is available at the second step. At finite rank a different state $U$ has already paired with it at the first step. The completed singlet subtracts $\hbar(c_1/c_0)(16/3)$ times the second input from the first and projects the spin. This is a change in **which states pair**, even though $PJ$ disappears in both theories.

Here is a stronger test of that statement. Write $\lambda_0,\lambda_1,\lambda_2$ for the three output rows of $\lambda$. Let $I$ be the kernel of four-colour evaluation in the words with colour parameter already set to four. It is preserved by each ordered kernel. The [certificate](birth.py) imposes
$$
 \lambda_2\big|_I=0,\qquad
 \lambda_1(D_0 U)=-3/16.
$$
The first test uses all 69 last-row identity columns of rank 49 for $Y^2$ and all 102 of rank 76 for $YZ$. The second also follows by applying $\lambda D$ to $(0,U,V)$.

Suppose the first two equations are solved universally while the last one is required only at finite rank. Then
$$
 D_0u_0=0,\qquad D_1u_0+D_0u_1=0,\qquad D_1u_1+D_0u_2\in I
 \quad\Longrightarrow\quad \ell(u_0)=0 .
$$
This contradicts $\ell(O_0 J)=1$ even after changing the leading representative. Agreement of the first two input rows up to a finite boundary suffices for the same contradiction, since that boundary can be lifted by applying the universal differential to any lift of its primitive. **The leading class extends through first order. No first-order extension of it can be continued through second order even if one now allows the finite identities.** The two-loop equation forces a finite-rank choice one order earlier.

For a direct link to the [connecting map](TRACE.md), let $x$ be the completed finite singlet above. With $\delta$ computed for $I$ at fixed colour parameter,
$$
 \delta[x]=-\hbar c_1\frac{16}{3}[D_0U]\quad\text{in }H(I).
$$
This expression has exactly one factor of $\hbar$ even in $H(I)$ modulo torsion. Indeed the row
$$
 \lambda_1+\hbar\frac{c_1}{c_0}\lambda_0
$$
on the middle and first outputs kills $\mathbf Q I$. The coefficient on the middle input vanishes because $\lambda_1D_0=-\lambda_2D_1$ and $\lambda_2$ kills the identities. The coefficient on the first input vanishes because $\lambda_0D_0+\lambda_1D_1=\ell$ and $\ell$ kills the identities. It therefore kills torsion, evaluates to $-3/16$ on $D_0U$ and to $\hbar c_1$ on $\delta[x]$. In particular **no power** of $\hbar$ makes the finite singlet extend. Inverting the loop parameter removes the partner in both complexes while leaving a nonzero obstruction for the singlet.

## Why the product becomes primitive

The leading class is a genuine product on the first two pages. In the final cohomology the factor $O_0$ is gone. To exclude a different product split the undotted length seven into $2+5$ or $3+4$. Each letter there has at least one scalar slot. For the factor of smaller length $y$ the possible slot counts are $y,y+1,y+2$, since the total is nine. These cases also cover iterated products by grouping factors.

When the length-five factor has seven scalar slots, its full surviving undotted projection is needed. The [level-14 count](MULTIPLETS.md#excluding-all-products-and-translations) gives respectively $9,4,2$ columns per phase orbit representative, with three cyclic images. For every other factor the test even allows all finite classical cycles. [birth.py](birth.py) checks that $\ell$ kills every pair in this spanning test, including the 24 lower primitive states multiplied by scalar bilinears. A translation or positive correction cannot contribute to an undotted row. This proves primitivity after division by the loop parameter, without assuming there are no lower fortuitous generators.

The [compressed certificate](birth.json.gz) supplies the two finite corrections and four functionals for each case as lists of word index, numerator and positive denominator. Indices start at zero in the lexicographic word basis with the specified character. The proof needs only the identities of these columns and rows and the lower-sector ranks. Neither a numerical eigenvalue nor a choice of complement in cohomology enters.

These are perturbative statements in the ordered complex. In particular the independent phase characters used to split this calculation are symmetries of its graph rules. Extending that selection rule to sectors of nonzero instanton number, or identifying the physical product at finite coupling, requires additional arguments.

## What a physical test would measure

At a fixed coupling suppose the ordered classes and their comparison with higher rank have a positive radial realization. Let $x_i$ be the nine surviving states and let $L$ take the nine dual evaluations of their undotted components, one row per state. Then $Lx_i$ is the $i$th unit column and $L$ annihilates the subspace of higher-rank images, proper products and translations. For a column of amplitudes $\alpha$, write $x$ for the corresponding combination of the nine states. For every state $y$ in the comparison subspace,
$$
 \|x-y\|^2\ \ge\ \alpha^\dagger(LL^\dagger)^{-1}\alpha .
$$
Here the adjoint uses the radial metric on states and the component metric on the nine test values. Indeed $L^\dagger(LL^\dagger)^{-1}L$ is the orthogonal projector onto the complement of the kernel of $L$. The bound is strictly positive for nonzero $\alpha$. Equivalently the [Gram test](PHYSICAL.md#a-test-using-two-point-functions-alone) with these nine columns must gain nine ranks. This is conditional on transporting the tests to the physical theory. The formal calculation has no need for a metric.

There is a specific limitation on interpreting the three independent phases as physical symmetries. Let $\omega$ be a primitive cube root of unity and act on the three scalars with phases $\omega^{r_X},\omega^{r_Y},\omega^{r_Z}$. The dual Weyl fermions have the inverse phases. In a unit instanton background the adjoint Weyl index is $2N=8$ with the fundamental index one. The ratio follows by taking the trace of the product of two commutator actions on the space of endomorphisms. Left and right multiplication each give $N$ times the defining trace, and the two cross terms vanish for traceless generators. The adjoint has the same trace as the endomorphisms since the omitted singlet is trivial.

The chiral measure is invariant under these rotations at fixed vacuum angle only if
$$
 8(r_X+r_Y+r_Z)=0\pmod 3 ,
 \qquad\text{equivalently}\qquad r_X+r_Y+r_Z=0\pmod3 .
$$
The sign of the index reverses in the opposite topological sector, leaving the same condition. On this subgroup characters differing by $(1,1,1)$ agree. The six permutations of $(1,2,0)$ become two groups of three. The three $(1,1,1)$ operators are neutral. Thus the perturbative nine-dimensional test survives forgetting labels as a linear independence statement, but separate conservation of all three labels cannot be used to exclude instanton mixing. This gives an allowed charge change, with no inference that its matrix element is nonzero.
