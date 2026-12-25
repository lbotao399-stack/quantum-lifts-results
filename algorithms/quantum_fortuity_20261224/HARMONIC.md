# Why the threshold products need at most five direct orders

[Result and lower bounds](CLOSURE.md) · [Ordered fan](../pure_jet_orders_20261205/FANS.md) · [Matrix checks](closure/fans.py) · [Harmonic calculation](closure/harmonic.py)

We show that at each graviton degree $m$ the classical class $[w^m O_0]$ in two colours has a representative on which $Q_r$ vanishes simultaneously for all $r\ge6$. Here and below only the leading representative is changed. The proof uses the adjoint colour space of $SU(2)$.

## The two endpoints

In the [threshold coordinates](CLOSURE.md#a-four-term-measurement-at-level-24) use three auxiliary anticommuting coordinates $\theta_i$ and the even vector of constant differential operators
$$
 D=\partial_b+
 \sum_{\substack{(i,j,k)\\\mathrm{cyclic\ flavours}}}
 \big(\theta_i\partial_{\psi_i}-\theta_j\theta_k\partial_{\phi_i}\big).
$$
The components commute. Write $J(D)$ for the antisymmetric Cartesian matrix with entries $J(D)_{ij}=\epsilon_{kij}D^k$. For an undotted polynomial $U$,
$$
 Q_r U=0\quad\Longleftrightarrow\quad J(D)^{r+1}U=0
 \qquad (r\ge1) .
$$
On the right every exterior coefficient and both matrix indices are retained. In particular vanishing propagates to higher direct orders on this same polynomial.

To verify this rule, consider an ordered path with $r+1$ active letters. In each flavour the $r$ differences must occupy distinct vertices, so at most one vertex can lack that flavour. For an omitted vertex, the edges to its left take their left endpoint and the rest take their right endpoint. A flavour present in all vertices goes to one of the two output fields. Every distribution of the surplus is allowed.

For each active vertex the complementary indices are precisely the monomials $1,\theta_i,-\theta_j\theta_k$ of $D$ for $b,\psi_i,\phi_i$. This follows by moving the omitted slots through the three ordered coordinates, including $\psi_2=-x_{13}$ and $b=-x_{123}$. In a product of these operators moving the odd derivatives past the auxiliary coordinates gives the same sign as reversing their order on the input exterior slots. The two signs cancel. For fixed output sets $I,J$ in endpoint order the remaining sign relative to the coefficient of the ordered missing set $M$ is
$$
 \operatorname{sgn}(I,J,M)\,
 (-1)^{|M|(|I|+|J|)+(1+|I|)|J|}.
$$
Here $I,J,M$ partition the three flavours, with increasing order inside each set. The sign is the permutation to increasing order. This is the [complementary derivative rule](../su3_collision_20261224/bridge.py). Exchanging active vertices changes the ordering of their missing slots with exactly the exterior sign of the input. Thus the sum over all labelled paths symmetrizes the colour matrices.

The first structure constant has its paired index before the first output. Every interior one has the preceding paired index before the next. The last has the last paired index before the last output. In matrix order the first factor is transposed, giving $-J(D)^{r+1}$. The [ordered integral](../pure_jet_orders_20261205/FANS.md) per labelled path with the reversal weight is $(-1)^{r+1}2^{r-1}/((r!)^3(r+1))$. Keep a pure plus ghost of order $r$ and a pure minus output of order $r$ with all surplus flavours. The divided jets give $(r!)^2$. Reversing the differentiated endpoints gives the same coefficient, by colour transposition, the dotted sign and the exterior interchange. In particular for two ghosts the coefficient is
$$
 \frac{(-1)^r2^r}{(r+1)!}
 [\theta_1\theta_2\theta_3]J(D)^{r+1}U .
$$
Brackets here extract one coefficient. With other surplus sets the same nonzero prefactor occurs with the exterior sign above. The ghost-first outputs detect every coefficient. All other dotted distributions and flavour placements use the same matrices. This proves the equivalence. At $r\ge2$ split the plus ghost into two plus ghosts of orders $1,r-1$. The spectator letters are undotted. No other split contributes, and brackets span the colour algebra. This proves $Q_0Q_rU=0$ if and only if $Q_rU=0$.

The kernel is stable under the odd translations $L_i$. Acting on the letters gives $[L_i,D]=\partial_{\theta_i}D$, where the translations pass the auxiliary odd coordinates with the exterior sign. Apply the ordinary derivation rule to the matrix power. The same kernel is stable under the trace contraction $\Delta_1$, since all its derivatives have constant coefficients.

## A convenient representative

The condition of being harmonic means that the Cartesian Laplacian $F=\partial_b\cdot\partial_b$ vanishes on a polynomial. It has no reference to a physical inner product. The operators $F$ and $B_i=\partial_b\cdot\partial_{\psi_i}$ commute with the tree split in the graded sense. The possible term in $\{Q_0,B_i\}$ contracts a structure constant against two identical commuting derivatives in $b$, giving zero. The odd $B_i$ anticommute with one another and square to zero.

A harmonic representative always exists for the stated classes. For $m<2$ the ordinary polynomial already has this property. For $m\ge2$, applying $F$ drops length by two and total flavour degree by six. At length $7+2(m-1)$ the result has total degree $12+4m-6$, below the [minimum $12+4(m-1)$](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/80e37571ef9e3e5f15d2292c3cfa5f3610c4165a/subject/physics/bps/tower/spectrum.md#independence-in-odd-length). Hence $F(w^m O_0)=Q_0 K$. The polynomial Laplacian in three variables is onto. On a homogeneous polynomial $P$ of $b$-degree $k$,
$$
 F\big((b\cdot b)^j P\big)=2j(2k+2j+1)(b\cdot b)^{j-1}P+(b\cdot b)^j F P\qquad(j\ge1).
$$
Iterating on the lower degrees gives a right inverse on each homogeneous slot. Choose $F H=K$ and subtract $Q_0 H$. One can project to colour invariants and the highest flavour component throughout. Under $SL(3)$ the variable $b$ is a singlet.

The three-dimensional identity $J(D)^3=-(D\cdot D)J(D)$ gives
$$
 J(D)^7=-(D\cdot D)^3 J(D),\qquad
 D\cdot D=F+2\sum_{\substack{i=1,2,3\\\mathrm{flavours}}}\theta_i B_i+\text{terms of degree at least two in }\theta .
$$
On a harmonic polynomial every term containing $F$ vanishes. In the cube the only remaining coefficient is $-48\theta_1\theta_2\theta_3 B_1 B_2 B_3$. It suffices to choose the harmonic representative $U$ with $B_1B_2B_3 U=0$.

## An eight-dimensional calculation

Start with $U$ harmonic, invariant, closed and of highest flavour $(2m+4,m+4,m+4)$, at length $7+2m$. The triple contraction has length $1+2m$ and flavour $(2m-1,m-1,m-1)$. It is highest weight, because the three contractions transform by the determinant together. It is harmonic, killed by each $B_i$ and closed under $Q_0$.

Consider this joint kernel in the target. It contains all
$$
 B_1B_2B_3 Q_0 H
$$
from invariant highest-weight harmonic primitives $H$ of length $6+2m$ at the original flavour. We need equality for sufficiently large integers $m$.

For the target write $m+t-3$ for the number of field strengths. Write $p_i$ for the count of $\psi_i$. Before the triple contraction the number of fermions is $5-2t$ and each flavour must appear at least once. There are at most nine distinct fermions, so only $-2\le t\le1$ can contribute. We restrict the joint kernel to these input degrees, retaining all output degrees in the equations. For the primitives use $m+t$ field strengths. The lists used to construct the two spaces are
$$
\begin{array}{c|c|c|c}
 &t&p_1+p_2+p_3&(\#\phi_1,\#\phi_2,\#\phi_3)\\ \hline
 \text{target}&-2,\ldots,1&2-2t&(m+t+p_1,t+p_2,t+p_3)\\
 \text{primitive}&-1,\ldots,3&6-2t&(m+t-2+p_1,t-2+p_2,t-2+p_3).
\end{array}
$$
Keep nonnegative counts with $p_i\le3$. A term outside the target list in the tree split of a primitive vanishes after the three contractions.


Use complex colour coordinates $+, -,3$ in which the Cartesian form reads $2b^+b^-+(b^3)^2$. Restriction to the null cone determines a harmonic polynomial. Indeed the kernel would be divisible by $b\cdot b$, and the Laplacian formula forces another such factor until the degree is exhausted. The harmonic component of degree $k$ has dimension $2k+1$ and is the spin-$k$ representation of the rotation algebra. This follows by subtracting the degree-$k-2$ dimension from the degree-$k$ dimension and acting by lowering on a highest vector $(b^+)^k$.

For a colour invariant of $b$-degree $k$, retain $b=(1,0,0)$. The coefficient polynomial in the other vectors has colour weight $-k$ and is annihilated by the rotation with variation $(-x^3,0,x^-)$ on each such vector $x$. Conversely this lowest vector pairs uniquely with the spin-$k$ representation to give an invariant. These assertions also follow by decomposing the other variables into irreducible rotation modules. Impose the two flavour raising operations replacing $\phi_2$ by $\phi_1$, $\phi_3$ by $\phi_2$, with the negative contragredient actions on the fermions.

The remaining derivatives are determined without any trace decomposition. Let $R$ be the infinitesimal rotation $(0,-x^3,x^+)$ on the other variables. This same rotation takes the null vector through $(1,-z^2/2,z)$ at parameter $z$. If $P$ denotes the retained coefficient, the three derivatives of its harmonic extension at the null vector are
$$
 \partial_{b^+}P=kP,\qquad
 \partial_{b^3}P=-RP,\qquad
 \partial_{b^-}P=-\frac{R^2P}{2k-1}.
$$
The second variation along the curve is $\partial_{b^3}^2P-\partial_{b^-}P=R^2P$. Harmonicity and homogeneity give the third formula. Use zero derivatives at degree zero. All colour contractions in this basis use the inverse of the displayed form. The common nonzero determinant factor in the cross product is immaterial to ranks.

Here is the [rational calculation](closure/harmonic.py) at $m=14$.

| Slot | Monomials of required weight | After stabilizer and flavour equations | Rank |
|---|---:|---:|---:|
| Target | 1,496 | 84 | 66 for the three contractions, 76 including $Q_0$ |
| Primitive | 208 | 29 | 8 after $Q_0$ and the triple contraction |

The inclusion is also checked directly on every primitive column. Since $84-76=8$, it is an equality.

## Why one specialization gives the result for every degree

For the target the total number of non-$b$ letters exceeds $k$ by $7-2t$. In a weight $-k$ monomial, each third colour component uses one unit of this excess and each plus component uses two. Thus there are at least $m+3t+p_1-7$ copies of $\phi_1^-$. For the primitive the excess is $6-2t$ and the analogous bound is $m+3t+p_1-8$. With the listed ranges, every monomial at $m\ge14$ comes uniquely from a monomial at 14 by multiplying by $(\phi_1^-)^{m-14}$ in the retained coefficient and increasing $k$ by $m-14$. The stabilizer and both raising operations kill that factor. Thus their kernels are identified in these coordinates.

With this identification all remaining matrix entries are rational functions of $m$. Indeed the displayed derivatives and the product rule give polynomials in the exponent divided only by factors from $2k-1$. When comparing output monomials, factor out the common varying power of $\phi_1^-$, allowing fixed shifts for the finitely many derivatives. Missing terms at 14 have their falling factorial equal to zero. This comparison may be carried out in Laurent monomials just for the coefficient matrices.

The rank-76 and rank-eight minors at 14 are therefore nonzero rational functions. Away from finitely many values the joint kernel has dimension at most eight and the included image dimension at least eight. This uses only rank **lower** bounds, with the reverse inequality supplied by the inclusion. Subtracting $Q_0H$ kills the triple contraction while preserving harmonicity at every such $m$.

Finally, for any desired degree choose a larger integer outside that finite set. The [trace contraction](CLOSURE.md#four-finite-tests-suffice-for-all-the-lower-bounds) commutes with all constant derivatives on the undotted variables and with the tree split. On the primary it gives
$$
 \Delta_1[w^m O_0]=m(m+3)[w^{m-1}O_0].
$$
The coefficient is never zero in a positive degree. Descend to the desired power and divide by these constants. This removes every possible exceptional value and proves simultaneous vanishing of $Q_r$ on the chosen leading representative for all $r\ge6$. The result places no upper bound on induced differentials in other sectors.
