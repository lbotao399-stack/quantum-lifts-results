# A lower bound measured by two-point functions

[Connected theory](README.md) · [Four columns](../ward/OPERATORS.md) · [Every product](PRODUCTS.md) · [Wick contractions](matter.py) · [Independent recursion](fierz.py) · [Exact matrices](receipt.txt)

Work at four colours in the undotted phase $111$ block at level eighteen with the specified permutation singlet, negative transpose and zero right spin. In the free radial form keep only terms with five scalars and two trace-dual fermions. This is an orthogonal projection. Discarding gauge letters can only decrease the squared distance after minimization over the projected subspace. The same positive free matter propagators occur in every retained term. The displayed fractions use no choice of their absolute scale.

## Traceless contractions

There are 241 signed word coordinates and 204 containing matter only. On the latter form the Gram matrix by matching like letters, giving the permutation of the two odd letters its sign. If $\alpha,\beta$ are the trace-successor permutations in the bra and relabelled ket, respectively, delete a subset $S$ of the seven matched positions from both permutations, reconnecting each shortened cycle. Let $x,y$ count the fully deleted cycles on the two sides, and $c$ the cycles of the inverse shortened bra composed with the shortened ket on the retained positions. The colour sum multiplied by $4^7$ for integer elimination is
$$
 \sum_{\substack{S\subseteq\{1,\ldots,7\}\\\mathrm{traceless\ subtractions}}}
 (-1)^{|S|}\,4^{7+x+y+c-|S|}.
$$
Each subtraction uses the $-1/4$ trace term, each complete closed colour loop gives four. Acting on one input with the unnormalized permutation sum and $1-\mathsf C$ gives twelve times the orthogonal symmetry projector.

As an independent evaluation reverse the traces in the bra. Contract the next marked pair, denoted by $A$ in this paragraph. With $U,V$ the remaining words, the two integer steps are
$$
\begin{aligned}
 \operatorname{Tr}(A U A V)&\longmapsto
 4\operatorname{Tr}U\operatorname{Tr}V-\operatorname{Tr}(UV),\\
 \operatorname{Tr}(A U)\operatorname{Tr}(A V)&\longmapsto
 4\operatorname{Tr}(UV)-\operatorname{Tr}U\operatorname{Tr}V .
\end{aligned}
$$
Empty traces give four and one-letter traces vanish. [The recursive contraction](fierz.py) agrees on all 14,694 colour pairs. The resulting matrix has rank 167. The independent relation space, including removal of the other 37 coordinates, leaves $241-74=167$ dimensions. Every relation annihilates the Gram matrix.

## Minimization including boundaries

Write $G$ for the resulting matter Gram, $X$ for the row or rows of the states being tested and $P$ for independent rows spanning the allowed subtractions. Include all projected incoming split images and reduce by the matter relations. A translation contributes no undotted term. The raw and residual matrices are
$$
 H=XGX^{\mathsf t},\qquad
 R=H-XGP^{\mathsf t}(PGP^{\mathsf t})^{-1}PGX^{\mathsf t}.
$$
All columns use real rational trace coordinates with the fixed common phase for two duals. [matter.py](matter.py) checks the normal equations, the orthogonality of the residual rows and their Gram directly. The ranks of $PGP^{\mathsf t}$ are 89 and 86 for the two extension tests on $x$, and 92 for the test on the three nested states. The change of rank at the second equation includes all possible homogeneous changes to the first correction.

For the [exceptional product](../ward/OPERATORS.md#the-product) the first necessary equations give $R=0$. Through the second equation one obtains
$$
 \frac{R}{H}
 =\frac{1947745952828914049598140089181523477687459753600}
 {19248111192314722226893614372200460682486254396461}
 \quad\text{with}\quad \frac1{10}<\frac{R}{H}<\frac1{9}.
$$
This fraction is exact for the projected minimization. Allowing arbitrary higher-colour ancestors which meet the second equation gives a lower bound on the actual weak-limit distance. A zero at the first test is only a statement about that projection.

For $(a,b,c)$ subtract all possible products of the [joint test](PRODUCTS.md#all-cancellations-at-once), the common seventeenth column and all projected boundaries. The exact matrices give
$$
 \frac{\det R}{\det H}
 =\frac{48968240509794122868206362884380983980000000000}
 {147381380489209391239204653528442381452589754461331}.
$$
Each of the three leading principal minors of $91R-H$ is positive. Also $\det(90R-H)<0$. Thus for any nonzero coefficient vector $v$, including complex linear combinations,
$$
 v^\dagger Rv>\frac{v^\dagger Hv}{91}.
$$
The projected test alone cannot improve the denominator to 90.

The comparison uses limiting normalized primary frames. The joint rank prevents unbounded cancellation between independent limiting image and product columns. Every subsequential limit of a minimizing combination is therefore covered by these spans, after harmless changes of basis and addition of boundaries. Under the [regular weak hypotheses](README.md#scope) the projected distances give lower bounds for the lower limits of the physical squared distances in units of the respective free polynomial norms squared. They measure failure of extension or decomposition on the protected space.
