# Two unbroken photons detect a compulsory correction

[Pairings](README.md) · [Multiplets](MULTIPLETS.md) · [Exact vacuum calculation](vacuum.py) · [Full ambiguity test](quotient.py) · [Alternating column](alternating.txt) · [Symmetric column](symmetric.txt)

Use the [rational trace coordinates](../CUBIC.md#the-operator) of the sum-of-cubes complex. In a word $F$ denotes the trace dual of the gauge antifield $b$, the field-strength slot. The two differentiated ghosts are $L_\pm=\partial_{+\dot\pm}c$ with physical gaugino represented by $-L_\pm/2$. To return to the geometric operator insert one $i$ for every $F$ or matter dual $A,B,C$. All first corrections carry $\hbar c_1/c_0$. We compute a coefficient in these coordinates. A scalar vacuum and external gauge letters are separate inputs to the test.

## A one-parameter family of vacua

For $a>0$ choose the two by two blocks and the three traceless colour matrices
$$
 D=\begin{pmatrix}1&0\\0&-1\end{pmatrix},\qquad
 X=\begin{pmatrix}0&a\\ a^{-1}&0\end{pmatrix}\oplus D,\qquad
 Y=X^\dagger,\qquad
 Z_{\rm a}=D\oplus D,\quad Z_{\rm s}=1_2\oplus(-1_2).
$$
Use one choice of $Z$ at a time. For either choice
$$
 X^2=Y^2=Z^2=1_4,\qquad
 [X,X^\dagger]+[Y,Y^\dagger]+[Z,Z^\dagger]=0.
$$
The traceless derivatives of $\bar W$ and the real moment map therefore vanish. At $a\ne1$ the two upper matrices generate all two by two matrices, since their product has distinct eigenvalues $a^2,a^{-2}$ and $X$ exchanges the lines. The two lower one-dimensional representations are distinct. The compact centralizer in $SU(4)$ has Lie algebra $\mathfrak u(1)\oplus\mathfrak u(1)$ with Hermitian directions
$$
 H=\operatorname{diag}(1,1,-1,-1),\qquad K=\operatorname{diag}(0,0,1,-1).
$$
Use the field-strength slot along $H$ and the two gaugino slots along $K$. More precisely take the coefficient of $\eta\xi$ with the order shown, for independent odd variables $\eta,\xi$,
$$
 F=H,\qquad L_-=\eta K,\qquad L_+=\xi K .
$$
All other jets and the matter duals vanish. One may take $c=z^-\eta K+z^+\xi K$ in holomorphic coordinates. Then $c^2=0$, all commutators with $c$ vanish, and the matter commutators in the variation of $F$ vanish. Every tree boundary evaluates to zero. This test uses the classical scalar solution with three insertions. It does not turn on a background electromagnetic field in the vacuum.

Project the input to its alternating or symmetric flavour part before evaluation, with the usual factor $1/6$ in the projector. The sources $T_{\rm a},T_{\rm s},M$ themselves use the unaveraged [permutation sums](../MATCHING.md#every-second-pair-at-the-specified-charges). In phase $111$ the only surviving words have exactly one each of $X,Y,Z,F,L_-,L_+$. Indeed the field strength uses three of the six scalar slots, and the two ghost jets use both dots. In the upper plane a nonzero trace includes both off-diagonal letters or neither. It can therefore contain only powers $a^2,1,a^{-2}$. Interchanging $X,Y$ sends $a$ to $a^{-1}$. The alternating reading is a constant times $a^2-a^{-2}$ and the symmetric reading is affine in $a^2+a^{-2}$.

## A test of every preimage

Write $u_1^U,u_1^F$ for the corrections of the same literal leading column, as in the [two equations](README.md#the-two-orders). Keep every universal solution through first order and every finite solution through second order. The readings are

| Source and background | Universal first correction | Finite first correction | Difference |
|---|---:|---:|---:|
| $T_{\rm a}$ on $Z_{\rm a}$, any $a>0$ | $-16(a^2-a^{-2})$ | $-24(a^2-a^{-2})$ | $8(a^2-a^{-2})$ |
| $T_{\rm s}$ on $Z_{\rm s}$, $a=1+\sqrt2$ | $-96$ | $-192$ | $96$ |
| $M$ on $Z_{\rm s}$, $a=1+\sqrt2$ | $-352$ | $-384$ | $32$ |

There is a reason for the special value. On the symmetric family the homogeneous finite changes span precisely the line of functions with factor $a^2+a^{-2}-6$. The [kernel calculation](vacuum.py) verifies both the zero at six and a nonzero slope. Thus one needs $a^2+a^{-2}=6$ in this family. The two positive solutions $1+\sqrt2,\sqrt2-1$ exchange $X,Y$. At the first of them $a^2-a^{-2}=4\sqrt2$ and the alternating shift is $32\sqrt2$.

Here is a direct check of the differences for the two $T$ columns. The only term using the gauge antifield in the supplied [alternating](alternating.txt) and [symmetric](symmetric.txt) first preimages is, before the indicated projections,
$$
 -4\operatorname{Tr}(XYZ)\operatorname{Tr}(F L_- L_+),\qquad
 -12\operatorname{Tr}(XYZ)\operatorname{Tr}(F L_- L_+)
$$
respectively. The spin projection keeps the coefficient of $\eta\xi$. Charge conjugation reverses the scalar order and gives a minus on the gauge trace including the odd exchange. The projected scalar traces and the gauge insertion are
$$
 \operatorname{Tr}(XYZ_{\rm a})=a^2-a^{-2},\qquad
 \operatorname{Tr}(XYZ_{\rm s})=a^2+a^{-2}-2,\qquad
 \operatorname{Tr}(HK^2)=-2.
$$
Multiplying gives $8(a^2-a^{-2})$ and $24(a^2+a^{-2}-2)$ on these specific preimages. For the symmetric preimage the latter equals 96 at the required point.

For the alternating source the test is sensitive to the noncommuting scalar block. On any commuting diagonal assignment with identical colour direction for the two differentiated ghosts the alternating reading vanishes. Two scalars in one trace are symmetric. If all three are in separate traces, each must have a second letter and the two traces with the gauginos are symmetric in their scalar arguments after the odd variables are extracted. Both possibilities vanish under antisymmetrization.

## Independence from the word lift

The separate readings in the table refer to the displayed leading words. Their **difference** gives the invariant of the [aligned corrections](README.md#removing-every-choice-of-correction). To test it on the whole space let $\ell$ be the vacuum coefficient and let $v$ run through all tree-closed middle inputs at four colours. Reduce the last row by finite identities and boundaries, by all first images from universal cycles and proper products, and by every translation. Compare the ranks of
$$
 v\longmapsto[D_1v],\qquad v\longmapsto([D_1v],\ell(v)).
$$
For the alternating test take the coefficient of $a^2$ and for the symmetric test take $a^2+a^{-2}=6$. In each sign both ranks are one. In particular a kernel vector with nonzero reading is impossible. The partner columns with their claimed readings lie in the second image. These are exact graph tests on the full spaces, independent of the two short preimage formulas.

Consequently the compulsory change has a gauge term for each sign. If all terms with one differentiated ghost are forbidden, one rank in each sign remains unsolved even with the same quotient freedoms. Such terms have one matter dual and four scalars. The preimage needs both types of fields. The coefficient is a linear diagnostic of operator mixing in this complex. Converting it to a physical matrix element in a normalized radial basis would also require a metric and an operator comparison.
