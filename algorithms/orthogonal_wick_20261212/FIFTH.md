# SO(19), power ten. Exclusion through fifth order

The native variables and hypotheses are those of [WICK.md](WICK.md).
We construct one functional on the **whole stable ordered space** in
each even grade $0,2,4$. For a source at order at most five the sum
of the functionals on its Wick coefficients annihilates every finite
relation with every allowed earlier correction. The grade-zero
functional on $S^{10}$ is $-340\cdot 2^{10}$. In particular no choice
of fifth-order source hits that pure power by order five.

## Reduction of the source list

Use the orthogonal marked-relation normal form. We include the
order-of-elimination detail because the shears used here are harmonic
in a single fixed frame. In a grade $s$ first-jet relation, the
maximum number of Pfaffian slots is $10+2s+3$. At defining dimension
19 the minimum is 20. Thus only $s=4,5$ occur, with slot shortfalls
from the maximum at most $1,3$, respectively. This includes the
full dotted and scalar weight before any singlet contraction.

The $Q_0$ images of within-relation path interchanges can be dropped
inductively for this pairing. Indeed the Wick image of $Q_0$ on a
relation is minus $\hbar$ times the Wick image of its $Q_1$, again
a relation and now one grade lower. Grades below four have zero
relation ideal by slot capacity. We first prove the annihilation
in grade four and then in grade five.

For clarity, the normal form used here follows from the positive
congruences of the marked Pfaffian. Choose a nonzero pairing with
maximal Pfaffian degree, and at this degree with a maximal number
of closed spectators. After the path interchanges the pairing is
invariant under all positive auxiliary congruences. The derivative
of the reference skew block goes into the next higher Pfaffian
degree. The ordinary trace term on the other side of the congruence
identity adds a spectator. Both vanish by the choices of maxima.
Use an invertible scalar marker frame. For any given linear slots
one may first perform all nonlinear shears on the linear plus
mixed-path series, and then apply the positive congruences. Indeed
build this product of transformations by increasing path length.
At length $m$ insert a new shear of length $m$ before the already
chosen congruences, and a new congruence of positive parameter
degree $m-1$ after them. Earlier terms stay fixed. The change in
degree $m$ is exactly their combined linear action on the linear
slots, since every previously chosen transformation has identity
linear part. The mixed-path coefficient is free at degree two.

To recall surjectivity, at even length the skew coefficient is
spanned by the ideal of the three entries of the linear vector.
Modulo this ideal only two exterior generators remain, giving the
one mixed exception. At odd length, first turn off the six odd
single markers. The rotation corrections span the kernel of
$W(x)\mapsto x\cdot W(x)$ by the polynomial Koszul relations.
Radial corrections span its trace part, multiples of $x\cdot x$.
The harmonic complement is spanned over the complex numbers by
$(v\cdot x)^{m+1-g}$ with $v\cdot v=0$, where $g$ is the dotted
degree. This follows by division on the irreducible null quadric.
Use the shear
$$
 x\longmapsto x+\epsilon v(v\cdot x)^{m-g}
            \theta_{i_1}\cdots\theta_{i_g}
$$
with $\epsilon$ of parity $g$. The complementary surjection lifts
through the six odd single markers by correcting successively in
their nilpotent ideal. This proves the factorization within the
fixed frame, with spectators kept separate. The dense-frame
calculation suffices because localization of the polynomial
coefficient ring at the scalar determinant is injective, including
the exterior variables. A vanishing test on the resulting simple
generators contradicts a maximal nonzero pairing.

Here $x$ consists of three scalar coordinates, and
$\theta_+,\theta_-$ are the two odd letters. A missing single ghost
slot costs $1/2$ shortfall. A shear of degree $m$ with $g$ ghosts
costs $m-1-g/2$. A closed trace of length $m$ with $g$ ghosts
costs $m-g/2$. These follow directly by counting the $m-1$
additional letters in a path, the $m$ in a closed trace, and
the decrease of the required number of mixed paths by $g/2$.
Only the following extra terms can therefore enter.

| Type | Cost |
|---|---:|
| Closed $S$ or cubic shear with two ghosts | 1 |
| Closed scalar-ghost or cubic shear with one ghost | $3/2$ |
| Closed two-scalar or cubic shear with zero ghosts | 2 |
| Closed quartic with two ghosts or quintic shear with two ghosts | 3 |

At cost three the six single markers are all required. A pure
quadratic spectator tensor times $\theta_+\theta_-$ in the closed
quartic can be taken proportional to $x\cdot x$ at that point.
The top exterior power of the six single markers is a scalar
under the frame rotations.

## Defining the dual on ordinary ordered traces

Use a generic even series $K$ in the five letters, of positive
even lengths. Its coefficients have the parity that makes each
term even. A functional is specified by its value on
$$
 \exp\left(\tfrac12\operatorname{Tr}_N\log(1+K)\right).
$$
This gives independent coordinates on the dual space. Indeed the
change of variables from $K$ to $\log(1+K)$ is triangular and
invertible in each weight. In the new variables the exponential
is the generating series of all ordered trace products with their
ordinary repeated-factor factorials. Thus assigning a polynomial
of the required weight in these coordinates defines a genuine
functional.

Write the quadratic coefficient and relevant quartic coefficients as
$$
\begin{aligned}
 K_2 &= x^t Cx + (D_+\cdot x)\theta_+
                +(D_-\cdot x)\theta_-+R\theta_+\theta_-,\\
 K_4 &= U(x,x,x,x)+L_+(x,x,x)\theta_+
       +L_-(x,x,x)\theta_-+(x^t T x)\theta_+\theta_-.
\end{aligned}
$$
Here $C,T$ are symmetric, $D_\pm,L_\pm$ have odd components,
and $U,L_\pm$ are fully symmetric in scalar indices. These letters
denote tensors of coefficients in this section only. Write
$V(x,x,x,x)$ for the coefficient of $\theta_+\theta_-$ in $K_6$.
In the following contractions put $B=C^{-1}$. A single or double
trace of a tensor contracts one or two pairs of scalar indices
with $B$. The pairing of two cubics contracts all their indices
with three copies of $B$, with plus before minus. Use
$$
\begin{aligned}
 W&=D_+^t B D_-,& a&=\operatorname{tr}(BT),&
 b&=\operatorname{tr}(BTBT),\\
 e&=D_+^t BTB D_-,& f&=D_+^t BTBTB D_-,&
 P_\pm&=3\operatorname{tr}_B L_\pm,\\
 L&=P_+^t BD_-+D_+^t BP_-,\\
 M&=aL-P_+^t BTBD_- -D_+^t BTBP_-,\\
 J&=9\left(\operatorname{tr}_B^2 V+
     \langle L_+,L_-\rangle_B
       -(\operatorname{tr}_B L_+)^t B(\operatorname{tr}_B L_-)\right).
\end{aligned}
$$

For each row $(t,c,d,F)$ of the table add
$$
 4^t\det(C)^{t/2}\,c\,F\,\frac{R^{10-t-d}}{(10-t-d)!}
$$
to the functional at grade $t$. In the rows marked with a star
replace $R$ in this display by $R+W/2$. Every row has scalar
degree $3t$ and dotted degrees $(10-t,10-t)$.
The terms transform with determinant character $t$ in the
three scalars and are dotted singlets.

| $t$ | $c$ | $d$ | $F$ | shift |
|---:|---:|---:|---|---|
|0|$-340$|0|$1$||
|2|$34$|0|$1$|*|
|2|$-170/7$|1|$W$|*|
|2|$15/2$|2|$W^2$|*|
|2|$-5/3$|3|$W^3$|*|
|2|$-32/3$|1|$a$||
|2|$-2$|3|$aW^2-2We$||
|4|$170/21$|1|$W$|*|
|4|$-5/2$|2|$W^2$|*|
|4|$5/6$|3|$W^3$|*|
|4|$-16/9$|2|$aW$|*|
|4|$1/4$|3|$aW^2$|*|
|4|$-5/18$|4|$aW^3$|*|
|4|$1$|3|$aW^2-2We$|*|
|4|$-8/9$|1|$J$||
|4|$4/3$|2|$M$||
|4|$28/9$|2|$a^2-b$||
|4|$-14/9$|3|$bW-f$||
|4|$-7/18$|4|$bW^2-2Wf$||
|4|$4/3$|3|$a(aW-e)$||
|4|$10/3$|0|$6\operatorname{tr}_B^2 U$||
|4|$-5/24$|3|$W^2 L$|*|

These expressions are polynomials. For a direct check work at a
generic rank-two $C$, with $B=\lambda^{-1}e_1e_1^t+B_0$ after a
regular basis change. A power of $W$ has at most a simple pole
because the exterior product $D_{+,1}D_{-,1}$ squares to zero.
The same simple bound applies to $(BD_\pm)W^i$ by the repeated
odd factor. Also $\det C\,(aW^j-jW^{j-1}e)$ is the derivative in
direction $T$ of the polynomial $\det C\,W^j$. The possible
third-order pole of $bW^j-jW^{j-1}f$ has equal coefficients
$j T_{11}^2 D_{+,1}D_{-,1}(D_+^t B_0D_-)^{j-1}$ with opposite signs.
In $J$ the two cubic contractions have identical third-order
term $L_{+,111}L_{-,111}$. In $M$ the two trace pairings have the
same leading term as their respective subtractions, with all
three inverse indices equal to one. This proves the required
pole bounds row by row, including the starred powers. The only
candidate denominator is the irreducible symmetric determinant.
At $t=0$, $K=R\theta_+\theta_-$ gives the exponential of $RS/2$,
hence the stated value on $S^{10}$.

## Pairing with every reduced input

For the simple linear and mixed-path generator of [TRANSFER.md](TRANSFER.md),
the ordered expression has exactly the form above with $K=K_2$.
Indeed the plane determinant gives
$$
 K_2=4z\theta_+\theta_- -
 \tfrac12\operatorname{tr}\left(\sum_i A_i x_i
                         +B_{\rm odd}\theta_++C_{\rm odd}\theta_-\right)^2 .
$$
Thus $C$ is the negative Gram matrix of the scalar markers for
$\operatorname{tr}(A_i A_j)/2$. If the three rows of markers in
$H,E,F$ have determinant $\Delta$, then $\det C=\Delta^2/4$.
The odd linear coordinates are independent at invertible scalar
frame. Completing the square with the odd coefficients on the
left gives $R=w-W/2$, $w=4z$. The two shifted odd terms in the
square contribute $-W\theta_+\theta_-/2$ because moving a dotted
letter past its next odd coefficient contributes a minus sign.

We may set the initial $C=I$ by scalar covariance. The arbitrary
spectator tensors transform with the frame and remain arbitrary.
The shears are harmonic in this frame by the factorization above.
Wick evaluation commutes with each such shear and is multiplicative
on the closed ordered spectators by [WICK.md](WICK.md). In particular
the shears act by substitution into $K$. Multiplying by a closed
trace spectator is implemented by
$$
 1+K\longmapsto (1+K)\exp(H)
$$
and extraction in the spectator markers, since the trace log
adds $\operatorname{Tr}_N H/2$ on commuting letters. Nonzero
factorials and factors of two in these external directions are
irrelevant to a zero test.

Here is the complete expansion used in [fifth.py](fifth.py).
For this expansion only, denote the initial odd linear coordinates
by $D_\pm$, the external odd linear coordinates by $d_\pm$, and
the closed generating series by
$$
 H=x^tGx+(d_+\cdot x)\theta_+ +(d_-\cdot x)\theta_-
          +s_0\theta_+\theta_- +j_0(x^t x)\theta_+\theta_- .
$$
Use $Z_\pm=D_\pm+d_\pm$, $\eta=D_+^tD_-$. After adding the
spectators, the quadratic coordinates are
$$
 C=I+G,\qquad D_{\pm,\rm new}=Z_\pm,\qquad R=w-\eta/2+s_0.
$$
In all expressions truncate by cost three. The closed $G$ costs
two, so $B=I-G$ and $\det C=1+\operatorname{tr}G$ suffice. A
traceless symmetric $A$ parametrizes the two-ghost cubic shears.
They insert $x^t A x\,\theta_+\theta_-$ into $K_4$.
The tensor $T$ is specified by
$$
\begin{aligned}
 x^t T x={}&(s_0+j_0)x^t x+(w-\eta/2+s_0)x^t G x+x^t A x\\
 &+(D_+\cdot x)(D_-\cdot x)-(Z_+\cdot x)(Z_-\cdot x).
\end{aligned}
$$
The term $s_0G$ comes from $H^2/2$, as does the product of the
two external odd directions with its negative sign. The trace
of a symmetric cubic $(x^t Gx)(D\cdot x)$ is
$((\operatorname{tr}G)D+2GD)/3$. Hence
$$
 P_\pm=5d_\pm+(\operatorname{tr}G)D_\pm+2GD_\pm,
 \qquad 6\operatorname{tr}_B^2 U=10\operatorname{tr}G .
$$
Corrections with $Gd_\pm$ or $G^2$ exceed cost three.
The contributions to $V$ from the displayed ingredients are
$$
 j_0(x^tx)^2+s_0(x^tx)(x^t Gx)+(x^t A x)(x^t Gx)
          -(x^tx)(d_+\cdot x)(d_-\cdot x).
$$
Their double traces use
$(\operatorname{tr}A\,\operatorname{tr}G+2\operatorname{tr}(AG))/3$
for the product of two quadratics. The two cubic contractions in
$J/9$ from $(x^tx)(d_\pm\cdot x)$ give
$(5/3-25/9)d_+^t d_-$. Consequently
$$
 J=45j_0+15s_0\operatorname{tr}G+6\operatorname{tr}(AG)-25d_+^td_-.
$$

### Shears not explicit in this expansion

For a one-ghost cubic shear with null $v$, the quadratic scalar
part supplies the harmonic cubic $2(v\cdot x)^3$ with its dotted
marker, and the odd linear part supplies a multiple of
$(v\cdot D_\mp)(v\cdot x)^2\theta_+\theta_-$ with the shear marker.
The latter is already included in $A$. More explicitly, stripping
one $D_\mp$ reduces the required number of single markers by one
and replacing this shear by the two-ghost cubic shear decreases
its cost by $1/2$. The total shortfall, the mixed-path power and
the numbers of additional letters all stay fixed. This works
separately for both insertions when there are two shears.

The harmonic cubic has zero single trace. It cannot occur together
with $G$ by cost. Its contraction with the external cubic
$(x^tx)(d\cdot x)$ vanishes, as does the double trace of its
product with a linear spectator. The remaining possibility is a
pair of one-ghost cubic shears. For null vectors $v,u$ and odd
parameters $\alpha,\beta$ take their directions with $\theta_+$
and $\theta_-$ respectively. In the composition, the term
$\alpha v(v\cdot x)^2\theta_+$ gains the correction
$$
 -2\alpha\beta v(v\cdot x)(v\cdot u)(u\cdot x)^2\theta_+\theta_-.
$$
The quadratic scalar term gives twice its product with $x$,
plus the cross product of the two single corrections. Together
these are
$-6\alpha\beta(v\cdot u)(v\cdot x)^2(u\cdot x)^2\theta_+\theta_-$.
The double trace is $-4\alpha\beta(v\cdot u)^3$.
The contraction of the two cubics gives
$+4\alpha\beta(v\cdot u)^3$ and cancels it in $J$.

A zero-ghost cubic shear contributes a harmonic quartic, and its
odd correction is a harmonic cubic. Neither traced tensor survives.
Its only possible companion of cost one is a two-ghost cubic shear
or a closed $S$. The quartic correction to $V$ then contains
$(v\cdot x)^4$ or $(v\cdot x)^3(u\cdot x)$, both of double trace
zero. A quintic shear with two ghosts gives just such a harmonic
quartic. This exhausts the cost table. Spectators transformed by
the shears can be kept separate throughout, or expanded as ordinary
closed terms of the same total weight.

## The finite coefficient identity checked by the script

Fix input grade $s$, output $t$, and the monomial in the external
markers. Write $n$ for ten minus $t$ minus the power of $w$ in
the output polynomial. The initial mixed-path power is $10-s-n$.
Let $2\alpha$ be the total number of extra letters supplied by
the shears and spectators. Each quadratic spectator or cubic shear
adds two and the quartic spectator adds four. The simple underlying
input before these operations has length $20+s-2\alpha$.

Apply the generating differential in [TRANSFER.md](TRANSFER.md)
before the external operations. At $k=s-t$ contractions, the
remaining simple classical coefficient uses
$(20+t-2\alpha)/2$ planes, including the double paths. Thus the
power of the constant slot there is
$(19-20-t+2\alpha)/2$. This is the polynomial continuation from
large even dimensions. As we extract $w=4z$ directly and do
not yet apply the determinant differential, the multiplier is
$$
 (-2\Delta)^{s-t}
 \frac{(10-t-n)!}{(10-s-n)!}
 [y^{s-t}](1+2y)^{19-20-t+2\alpha}(1+y)^{10-s-n}.
$$
For a general initial scalar frame the dual contributes the factor
$4^t(\Delta^2/4)^{t/2}$. Its product with $(-2\Delta)^{s-t}$
equals $(-2\Delta)^s$ since $t$ is even. This justifies using
the initial frame $C=I$ and omitting the common factor and input
factorial in the check.

The script expands the 22 terms in ordinary symmetric markers and
the twelve exterior markers. For each monomial it multiplies the
coefficient by $(10-t-n)!$ and the displayed binomial coefficient
and sums over $t$. More explicitly the binomial sum is
$$
 \sum_{i=0}^{s-t}2^i
 \binom{-1-t+2\alpha}{i}\binom{10-s-n}{s-t-i}.
$$
The coefficient of $w$ is extracted exactly by expanding the
divided powers in the table. The only truncation is cost greater
than three or the smaller grade-four bound. All five collected
rows at grade four and all 153 collected rows at grade five
vanish. Of these, four and sixty respectively require cancellation
of nonzero summands. Other monomials are absent from the entire
expansion. No completeness hypothesis on a sampled row space
enters this check.

Combining the two grades with the lower vanishing ideals proves
the fifth-order exclusion by the chain criterion in [WICK.md](WICK.md).
This argument alone makes no exclusion at sixth order.

