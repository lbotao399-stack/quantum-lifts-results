# The two-stage earlier-image calculation

Use the rows, shift order and determinant pairing of [the ninth-order proof](NINTH.md). The entire calculation is on stable trace polynomials. Assigning a number to $S$ while evaluating a homogeneous component extracts its coefficient with the required power of $S$. The scalar weights, number of gauginos and powers of $\hbar$ are fixed at each grade.

## Separating the two directions with eight scalar slots

For the $H$ variable alone denote its shifted value on one signed plane by $x$ and that on another plane by $y$. Let $f$ be the polynomial used in the $H$ substitution. Use the distinct-plane coordinates $Y$ with the centered choice in [the proof](NINTH.md). The elementary plane factor at $v=1$ is
$$
 1+4tK-f(x)^2-\widehat U_E\widehat U_F .
$$
Thus the exponential of the distinct-plane slots contains the deformation
$$
 \exp\big(-Y(f(x)^2-x^2)\big).
$$
The elementary quadratic without shifts gives the Gaussian. The two $H$ shifts on the elementary quadratic give $1+2\eta_H\xi_H$. The two transverse directions have only their elementary shifts. After their common factor is removed divide the $H$ shift extraction by two. An input with $m'$ mixed paths has coefficient $4^{m'}/m'!$ from the mixed exponential unless one of them is taken by the root.

For an odd leading row use the negative antisymmetric Hessian of [FIRST.md](FIRST.md) to obtain the first ordered remaining term. The diagonal values of the $H$ entry are changed by $f$, and the Jacobian of the divided-difference transformation is now $(f(x)-f(y))/(x-y)$ with the gauginos equated modulo their differences. The two denominators cancel exactly the two distinguished plane factors. In addition to the preceding exponential keep two separate planes with value
$$
 -4(l_1-l_2)(b_1-b_2)(1+2t l_1 b_1)
 \frac{f(x)-f(y)}{x-y}.
$$
Here $l_i,b_i$ are the two odd entries on plane $i$. The four signs of the two signed weights account for the four after projection onto even length on each plane. The quotient of powers is expanded as a polynomial. A distinguished empty plane contributes $N/2$ minus the number of nonempty planes already used. At odd $N$ this formula is the polynomial identity obtained by interpolation in sufficiently large even dimensions, including the prescribed empty trace.

After the six shifts, set the quadratic plane slot on scalars to the identity. All nonbasic scalar indices occurring in the new factors are along the same auxiliary direction $H$. For remaining grade $j$ even and $2k$ such indices, including any extra elementary quadratic insertions, the determinant pairing divided by the common Gaussian pairing gives the angular mean multiplied by
$$
 (-1)^k\frac{(j/2)!}{(j/2-k)!}
$$
for $k\le j/2$, and zero otherwise. Indeed orthogonal invariance gives the mean on the sphere. For its radial coefficient vary the coefficient of the first squared column in the Gaussian by $u$. The normalized answer is $(1+u)^{j/2}$. Differentiate $k$ times at zero. The transverse form in $H,E,F$ coordinates changes the common Gaussian pairing by a nonzero constant at fixed remaining grade.

[The separate-plane replay](axial_planes.py) collects the coefficients before taking that common angular mean. It verifies the zero ordered value of $B$ at grade eight. At grade six, using the four rows $1,w,s,w^2$ from grade six and the eleven rows
$$
 1,w,s,d,w^2,ws,wd,\alpha\beta,w^3,w^2s,w\alpha\beta
$$
from grade seven gives a $9$ by $15$ array of rank nine. All six dependencies in this array give actual cancellations. Five use successively the leading grade-seven entries $1,w,w^2,w^2s,w\alpha\beta$. The sixth uses $s$ and is replaced by a scalar spectator below. This replacement works because its leading scalar quartic at $e=2$ has nonzero double trace, and that invariant is one dimensional. The remaining two grade-seven representatives use the closed factors
$$
 G=\tau(X_H^2),\qquad S^2 .
$$
Here $X_H$ includes the shifts. Subtract their grade-six representatives with the [proved multipliers](NINTH.md) at $e=2$ and respectively $b=0,2$. The grade-seven leading entries at $e\le2$ therefore cover the five directions needed there. In the two-quadratic part, $w^2$ tests the fully aligned contraction and $S^2$ tests the trace product, which are independent. The explicit $w^2s,w\alpha\beta$ dependencies are the two exceptional rows of [the width argument](NINTH.md).

The final order of columns in [the packet](ninth.json) is the elementary grade-five row, the five stated dependencies, the two spectator dependencies, and for $SO(26)$ only the corrected $B$ row. A blank marker string denotes the elementary pencil. The two spectator names in the file are G and ZZ.

## A sufficient test for the grade-six subtraction

Use symmetric ordinary trace moments before changing to separate planes. Put $S=1$, $\tau(x_i x_j)=\delta_{ij}$ and $\tau_D(x_i)=0$ for $D=L,M$ on the three elementary scalars. This fixes the centered form for ordinary traces. The remaining symmetric moments have $n$ scalar and $g$ gaugino arguments. Give them weight $n+g/2-2$, and give $S$ weight zero. In weight through four, the only possible nonbasic single factors in a dotted singlet are
$$
 \tau_K(x^2),\quad \tau_K(x^4),\quad
 \tau(x^4),\quad \tau(x^6),\quad
 \tau_L(x^3),\quad \tau_M(x^3).
$$
Here a power stands for the entire symmetric multilinear tensor, and the last two must occur together. The invariant pairing tests are all complete matchings of their scalar indices by the unit form. There is no orientation tensor left since the total number of indices is even. The trace variables with one odd label anticommute. Every resulting coefficient polynomial is orthogonally invariant because the determinant power is six. Thus vanishing against these tensors proves the corresponding polynomial is zero.

We justify the change of coordinates used with this finite list. A sixfold shift is invariant under further such translations. The trace equations and the symmetric-average section commute with them. This last fact follows by moving gauginos past the remaining first jets exactly. A shifted symmetric scalar average is the symmetric average of the remaining scalar positions with the moved gauginos, including their Koszul signs. Consequently each ordered coefficient separately is translation invariant. Undoing the centering of a trace moment replaces a scalar by a gaugino and inserts a factor $\tau_D(x_i)/S$ per replacement. The weight loss per such factor is at most one, including its own weight $-1/2$. One may first undo the scalar basis change on the centered form since the determinant character separates each moment type.

Expanding ordinary products in the separate-plane basis groups trace factors occupying the same plane. A group of $\ell$ positive factors other than $S$ raises the weight by $2(\ell-1)$ when their product is allowed. A pure $S$ merging with a scalar trace adds weight one. Every new $\tau_D(x_i)$ must merge to survive on the centered $Y$ slice, where its single-plane label is zero. It cannot merge with $S$. For $\ell\ge2$ the gain $2(\ell-1)$ is at least $\ell$. This restores at least the weight lost in uncentering. In this argument denominators in $S$ are collected back into the homogeneous polynomial before assigning planes. At fixed other factors the exponent of $S$ is fixed by the charges. Thus terms of weight greater than four in centered ordinary coordinates cannot affect the $Y$ tests of weight at most four. This proves sufficiency.

## Computing the ordered coefficients

Use the exact [commutator table](RESOLVENT.md), now in $H,E,F$ order with factor $-2\hbar\det X$ per cut. For the calculation below let $U$ denote the scalar linear combinations **without** shifts. For a temporary trace assignment $T_K$ on their words, first compute the splitting equation alone with arbitrary symmetric moments. At order $j$ it is homogeneous of degree $j+1$ in these moments. Record the empty word as one. To obtain the physical insertions, vary one symmetric moment in the direction of the desired trace assignment. The two splitting terms in the derivative give the required one-gaugino equation, and the linear part of the unmarked equation. In particular a coefficient with $d$ nonempty assigned moments contributes $N(j+1-d)$ times that coefficient to the unmarked trace from variation of the empty word.

For the two single-gaugino directions, vary twice and take the **negative** mixed derivative with the plus factor first. In a product of two traces the cross term is
$$
 -\tau_L(A)\tau_M(B)+\tau_M(A)\tau_L(B).
$$
The sign is from moving the plus-labelled odd factor to the left. A repeated identical derivative slot is counted twice. These are all the split terms. For the remaining unmarked part use zero symmetric averages at positive order and add the orthogonal source $-4(-1)^{|A|}\tau_K(A^{\rm rev} B)$ at each cut. Only the actual even $K$ moments enter this source. The auxiliary cubic variations used for the two single-gaugino derivatives occur solely in the splitting equation.

[The integer program](axial_moments.cpp) labels coefficients by order and by the multiset of nonempty symmetric moments. A moment is a triple of counts in the order $H,E,F$. A word has the combined counts plus $j$ of each scalar. The two sides of a cut use all splittings of the moment multiset, with a single split for identical multiplicities. Sort by an adjacent inversion, recurse on the cut, then subtract the exact symmetric mean within each content. On pure words at order seven the program instead uses the elementary shear in [the third-order proof](THIRD.md), since their only lower data have order at most six. The second pass uses the last inversion in place of the first and a different shear at order seven.

Here are details of the auxiliary trace extraction. Use the unshifted matrix inside the logarithm with $H$ entry $U_H+sU_H^3$ at spectral parameter one. Write $F$ for its half trace-log with the ordinary colour trace and $L_K$ for the same quantity using $\tau_K$. In the following calculation only coefficients through first degree in $s$ are required. Let $g$ be the $K$ trace of the corresponding inverse with auxiliary half trace. Write $J$ for the first variation of $L_K$ by adding $wU_H$ in the $H$ component, and $D$ for its $s$ derivative at zero. Thus $J$ here includes its trace part. In a coefficient of $L_K$ with $n$ scalar positions, $q$ of them along $H$, and $i$ cubic insertions,
$$
 [s^i]J=(q-3i)[s^i]L_K,\qquad
 [s^i](g-1)=-(n-2i)[s^i]L_K
$$
on nonconstant words. A mixed insertion contributes $2tg$. The $d$ insertion contributes $dD$. Two $K$ insertions in one trace vanish.

For the six single shifts, take the three constant derivatives in the scalar combinations. For $\alpha,\beta$ use a fourth parameter adding $U_H^2$ to the $H$ entry before the constant translations. The entry of the three-by-three or four-by-four marker matrix in positions $i,j$ is
$$
 C_{ij}=-\partial_i\partial_j L_K
          -(\partial_i L_L)(\partial_j L_M),
$$
where $L_L,L_M$ denote the same logarithm with their corresponding colour insertions. This follows by moving the first odd marker through the second one in the exponential. Only one product of the two single-gaugino derivatives can occur at the requested weights. Its square would have weight at least six. The six-marker extraction gives $\det C$ on the first three directions after removing the common minus sign. For $\alpha\beta$ take the four-direction determinant with the same sign removed. Moving the fourth plus marker through three minus markers accounts for the change in the determinant sign. For $G$ multiply the three-direction determinant by $\tau(U_H^2)$ and subtract twice its first diagonal cofactor. Indeed the two shifts of $U_H^2$ give $-2\eta_H\xi_H S$.

Consequently for $a$ copies of $w$ and $m'$ mixed paths, the common coefficient before the other extractions is
$$
 \exp(F)\det(C)\frac{J^a}{a!}\frac{(2g)^{m'}}{m'!}.
$$
Take the $s$ derivative of the **whole** expression for one $s$ insertion. Use the four-direction determinant for $\alpha\beta$, or the factor $D$ for $d$. These prescriptions are disjoint on the required rows.

In a cyclic scalar word of length $n$ the basic trace-log multiplier is $(-1)^{n+1}/n$. An $s$ insertion counts all consecutive triples of $H$ letters, since $H^3=H$. The fourth direction contracts two consecutive $H$ letters to one. Its repeated derivative counts ordered disjoint pairs of such blocks. For a constant derivative insert the differentiated letter at a position on the cycle. Fix that position as the origin to remove the cyclic denominator. For two constant derivatives sum the second position over every gap of the remaining word. These rules give the coefficients in the integer program. The audit contracts the literal auxiliary matrices after each allowed collapse through length twelve. The two passes share the split and twist convention.

### Degree bounds for the replay

* At remaining grade six the $r=6,7$ rows need at most one cut. The possible unmarked moment and at most one other moment through weight four have lengths among $2,3,4,6$ with two-factor lists $(2,2),(2,3),(2,4),(3,3)$. A pair of sizes $2,6$ would have weight at least five since one is a $K$ moment. Basic empty slots are always implicit.
* The grade-eight combination needs two cuts at grade six. Each summand has two $w$ factors, each costing at least one in the sum of cut order and moment weight. The minimum holds because its $K$ logarithmic insertion has neither a constant nor a pure uncut term. In differentiating $J^3$ one still has two undifferentiated copies. Thus any trace outside these two copies has at most four in that sum. At order two a three-factor contribution outside the copies has weight at most two. The only needed triple of positive lengths is $(2,2,2)$. Inside a $w$ insertion all three factors are $K$ moments, again leaving only $(2,2,2)$. The program also retains the $(2,2,3)$ control. A moment of size five with one gaugino cannot occur because the complementary single moment has size at least three.
* For the lower tests use only ordinary bilinears at grades zero and two. At grade four allow in addition one ordinary quartic, or one or two $K$ bilinears. A single unmarked logarithm is linear in the ordinary symmetric moments. Thus at most three nonempty moments enter one split calculation. At order four on the grade-eight combination two $w$ factors are still required. To spend all four cuts elsewhere, both must take a $K$ bilinear. The remaining unmarked log can then use only its ordinary bilinear or empty value. At order five in the grade-two test only one ordinary bilinear is possible per log. In a grade-eight term of total order six at least two cuts have to lie in the two $w$ factors. At total order eight in the pure test the same observation leaves at most seven cuts in any factor. The only grade-seven data needed at seven cuts are the basic unmarked or $K$ logs and their constant-marker form, a $w$ insertion, a $d$ insertion or the fourth-direction pair. The pure three-direction form has $C_{EF}=C_{HH}/2$ by the auxiliary symmetry. There is no standalone $s$ variation at grade seven.
* The elementary unmarked quadratic exponential is taken out before forming the finite products. At the end its needed power is fixed by the remaining scalar degree. Each other unmarked logarithm has positive order or positive weight. This justifies the finite exponential truncations.

## Exact projection and duals

Every contraction of a higher moment in [the projection](axial_tests.py) gives a monomial in entries of the symmetric Gram matrix $B=X^{\mathsf T}X$. Average the slots of each symmetric tensor and equal tensor factors. In the six-grade test use all matching graphs, including loops. The remaining elementary factor is $\exp(-(B_{HH}+B_{EF})/2)$. At grade $j$ even the normalized determinant functional on Gram monomials of degree $3j/2$ is obtained by pairing with $(\det B)^{j/2}$. For off-diagonal entries use half the symmetric derivative. Indeed this pairing is equivariant under column changes and the determinant character occurs once in the symmetric-matrix algebra. Both functionals take value one on $(\det B)^{j/2}$ after division by their value there. [The independent replay](ninth_checks.py) expands the original $X$ determinant instead and checks every monomial orbit with nonzero column-compatible degree at grades two, four and six.

The [packet](ninth.json) gives every selected row before and after subtraction. The grade-six tests vanish on all the corrected columns, including the grade-eight combination for $SO(26)$. At grades zero, two and four take the following seven tests in order.

| Grade | Ordinary and $K$ moments beyond the elementary quadratic and $S$ |
|---:|---|
| 0 | none |
| 2 | none |
| 4 | none |
| 4 | one $K$ bilinear with its trace |
| 4 | two $K$ bilinears with separate traces |
| 4 | two $K$ bilinears with the crossed pairing |
| 4 | one ordinary quartic with two internal pairings |

The two row vectors annihilating the corresponding seven-by-eight and seven-by-nine arrays are
$$
\begin{aligned}
 &\left(1,-\frac{1632}{155},-\frac{2443776}{31},-\frac{37632}{31},
              -\frac{384}{31},-\frac{256}{31},\frac{3840}{31}\right),\\
 &\left(1,-\frac{864}{25},-\frac{6489600}{7},-13056,
              -\frac{4224}{35},-\frac{2816}{35},\frac{8448}{7}\right).
\end{aligned}
$$
The last six rows in each array are independent. The first row tests the pure value with the common marker sign removed. Its coefficient in each dual is one. This is the required exclusion after *all* earlier corrections.

Run `python3 -B verify_ninth.py` in this directory with Python 3.13, SymPy 1.14 and a C++17 compiler supporting signed 128-bit integers and the signed-overflow sanitizer. The two word reductions and their auxiliary checks are run separately. The replay checks the polynomial dimensions, the angular ranks, the determinant orbits, both annihilators and the native full-column combinations. It uses [the earlier checks of the native equations](verification.json) and the exact [resolvent proof](RESOLVENT.md) as common inputs. The return status is zero on equality with the recorded packet.
