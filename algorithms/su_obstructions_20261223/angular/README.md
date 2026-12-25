# The two ordered terms at level 44

[Level-44 test](../LEVEL44.md) · [Classical triplet](../quadratic/README.md) · [Rational check](verify.py) · [Run record](receipt.txt)

In the negative charge-conjugation channel of $SU(3)$ at thirteen letters the [four source copies](../quadratic/README.md) have transposed Taylor rows $(8,7,7)$. The two induced shifts pass through $(7,6,6,2)$ and $(6,5,5,2,2)$. Here are the local coefficients of both terms in $Q_2O_0+Q_1O_1$ at the latter projection. A nonzero coefficient alone gives no induced rank. The [first-page calculation](../transfer/README.md) leaves two translates here, both with zero induced second differential.

## Direct ordered path

Use the [divided jets, exterior block averages and colour path](../../g2_d2_20261219/KERNEL.md). In transposed slots $C$ evaluates an alternating triple on the flavours in order $0,1,2$, and $Z$ inserts the dotted determinant. On three active letters take one labelled path of block sizes $i,j,k$ in path order. Each size is in $\{1,2,3\}$. Bring the letters to that order with the graded signs of their block parities, one less than the block sizes.

If $i+j+k<6$ the result is zero. Otherwise let $n=i+j+k-6$ count the remaining slots and let $m$ count the blocks of size two. Average within the three blocks with their alternating signs. Keep the first $n$ slots, evaluate the next three by $C$ and the last three by $C$. Interleave two copies of $Z$, sending their first slots to the first output and their second slots to the second output. Put the first $\ell$ remaining slots after the two dots of the first output and the other $n-\ell$ after the two dots of the second output. For $0\le\ell\le n$ the coefficient per labelled path in this prescription is
$$
\frac{(-1)^{\binom m2+n\ell}}{12}
\binom{i}{n}\binom{j}{3-k}\binom{n}{\ell}.
$$
This includes the native integral and reversal factor. The colour operation is still the ordered path tensor. Sum over all six paths on each unordered choice of three letters, including when some sizes coincide. A scalar coefficient here multiplies the specified extraction on the permuted blocks.

For the check, expand both ordered triples of flavour differences. In each assignment the six selected slots must be distinct and the unused variables must come from the two surviving endpoint fields. Multiply the native sign by $-1/12$ and differentiate both determinants with the divided-letter factorials. In the independent strip calculation, an allowed extraction chooses $n$ slots in the first block and $3-k$ in the second for the end triple. The two binomials undo these two averages. The output split accounts for the third binomial. [The rational comparison](verify.py) verifies the sign and the coefficients directly on every ordered input. The two dictionaries agree including zeros. There are $7^3=343$ inputs, of which $127$ have at least six slots, $61$ are active and $366$ output components are nonzero. All 32 coefficients occur. This finite test suffices by multilinearity since an undotted letter is a nonempty exterior monomial on three flavours.

## The triangle on the first correction

For $Q_1$ on the correction both flavour and dotted inputs occur. Take input sizes $1\le i\le j\le4$. Size four is the maximum on $(7,6,6,2)$ by the vertical-strip rule. Retain the [ordered colour interaction](../../su3_d1_20261221/COMPONENTS.md#colour-and-order) with outputs in their labelled order. Move the letters with their graded signs. As before average within each input block.

Let $\ell_1,r_1$ count slots from input one retained on the left and right, in that order, and $\ell_2,r_2$ the corresponding counts from input two. The unused slots of the first block followed by those of the second form the triple for $C$. Thus $p=i-\ell_1-r_1$ and $q=j-\ell_2-r_2$ are nonnegative and $p+q=3$. Place one slot of $Z$ first on each output, then its retained slots from input one followed by those from input two. For $n=i+j-3$, the sign exponent is
$$
(\ell_1+r_1)(i-1)+n+\ell_1r_1+\ell_1\ell_2+r_1\ell_2+r_1r_2+\ell_2r_2 .
$$
The absolute coefficient for this assignment is
$$
\frac{i!j!}{p!q!\ell_1!r_1!\ell_2!r_2!}
\,2\int_{0\le x\le y\le1}
(1-x)^{\ell_1}(1-y)^{r_1} x^{\ell_2}y^{r_2}\,dx\,dy.
$$
For $(i,j)=(2,2)$ and both slots of the first input used by $C$, putting the last slot of input two on the right gives $-2\cdot 2/3=-4/3$. Putting it on the left gives $-2\cdot 1/3=-2/3$. This agrees with the [earlier one-triple calculation](../../su_higher_20261223/CLOSURE.md#projection-of-the-two-triangles).

To check the general formula in this channel, expand the [ordered integral](../../n4_d2_20261219/WARD.md#the-ordered-integral) directly. Assign each differentiated dotted input independently to an output. Integrate by expanding the two powers of $1-x$ and $1-y$. For the strip coefficients use instead the simplex coordinates $x,y-x,1-y$ and integrate monomials by factorials. For every choice of input sizes and output lengths, solve the rational system on the components after the alternating block averages. All systems have full column rank. For $i+j\ge3$ the comparison covers $2764$ input pairs, $654$ active inputs, $10\,712$ nontrivial component equations and $136$ coefficients. The two-single input is zero since it cannot supply $C$.

## Relative coefficient in the level-44 projection

For a single step remove a vertical triple and insert a horizontal pair. To reach $(6,5,5,2,2)$ in two steps each of the first three rows must lose two boxes. Thus both removals use precisely these three rows and neither insertion can use them. The first insertion below row three has to be the fourth row of length two. This identifies the only intermediate diagram contributing to this projection. The full first equation still requires every intermediate diagram.

To move the second removed triple past the first inserted pair use [the dual seminormal exchange](../../g2_d2_20261219/KERNEL.md#relative-coefficient-in-the-multiplicity-spaces). The contents, column minus row, are $6,4,3$ for the triple and $-3,-2$ for the pair. The coefficient relating direct to successive strip extractions is
$$
\prod_{\substack{u\in\{6,4,3\}\\\mathrm{triple\ contents}}}
\prod_{\substack{v\in\{-3,-2\}\\\mathrm{pair\ contents}}}
\left(1-\frac{1}{v-u}\right)
=\frac{10}{8}\frac86\frac75=\frac73 .
$$
In the [same colour units](../../su3_d1_20261221/COMPONENTS.md#colour-and-order), the adjoint Casimir is $9\lambda$. The bracket transpose has coefficient $\mu$ in the chosen inclusion. Thus the ordered three-colour path carries $9\lambda^2/(2\mu)$ on the pair Casimir difference followed by the bracket projection, while two triangles with one classical section carry $\lambda^2/(4\mu)$. After extracting the common factor of the iterated term, the direct coefficient per path above must therefore be multiplied by
$$
\frac73\frac{9\lambda^2/(2\mu)}{\lambda^2/(4\mu)}=42 .
$$
On three pairs, permutation of the three input blocks alternates the two-triple evaluation, cancelling the graded permutation sign. The equal-block projection then gives $42\cdot6(-1/6)=-42$ on the reduced colour operation. The same check on the [exceptional-group control](../../g2_d2_20261219/README.md) gives $2\cdot24\cdot(14/5)\cdot6(-1/6)=-672/5$.

## Reproduction

From the repository root with Python and python-flint run

~~~sh
python3 -B algorithms/su_obstructions_20261223/angular/verify.py
~~~
