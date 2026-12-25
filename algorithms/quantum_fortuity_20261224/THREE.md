# A three-colour multiplet needs the direct two-loop term

[Quantum fortuity](README.md) · [The specific brane polynomial](BRANE.md) · [Two colours](CLOSURE.md) · [A lifted pair](PAIR.md) · [Reproduction](brane/receipt.txt)

## Result

In the ordered relative complex of $\mathcal N=4$ $SU(3)$ Yang–Mills let $V$ be the [level-30 brane operator R-007](BRANE.md). Take its ten flavour components and all eight translates by the three odd translations $L_i$. Dress them by every degree-$m$ monomial in the three components of the length-two graviton, for any integer $m\ge0$. For a subset of $k$ translations, counting all such subsets, the result is
$$
 \begin{aligned}
 j&=30+2k+8m,\qquad Y=10+2m,\\
 \dim&=10\binom 3k\binom{m+2}2,\qquad 0\le k\le 3.
 \end{aligned}
$$
Here $Y$ counts letters. These are independent projected quantum fortuitous directions, including products. They admit all-order closed lifts. For **every** representative $U$ of a nonzero classical class in this space,
$$
 Q_0Q_2U=-Q_1^2U\ne0,\qquad
 d_2[U]=[Q_2U+Q_1X]=0,\qquad Q_0X=-Q_1U .
$$
The last cohomology class is taken on the second page. The direct action is necessary even when all first corrections are allowed. At $m=0$ two is the sharp last order needed on a leading representative. At $m>0$ the argument gives a lower bound of two and an upper bound of $m+2$.

These statements concern a fixed ordered supercharge. The necessity test varies the classical representative by an arbitrary tree boundary. It does not allow conjugating all kernels by a change of renormalization prescription. The proof concerns the leading undotted class, with no truncation of the allowed corrections to the completed state.

## A test at the last descendant

Use the [Cartesian flavour conventions](CLOSURE.md#four-finite-tests-suffice-for-all-the-lower-bounds) with $\phi_i=x_i$, $\psi_1=x_{23}$, $\psi_2=-x_{13}$, $\psi_3=x_{12}$ and $b=-x_{123}$. Colour matrices are traceless with the fundamental trace. Put $T=L_3 L_2 L_1$. The polynomial $TV$ has charges $(8,5,5;0,0)_{10}$, flavour highest weight $[3,0]$ and charge conjugation $C=-1$ under minus transpose. [Both raising operators and the sign](brane/formal.py) are checked on the original 6,139 terms. The three translations together carry the flavour determinant and commute with $C$.

In this highest component the [67 coefficients](brane/terms.txt) define a functional $\Lambda$. For every invariant primitive $K$ of the same weight and sign, at length nine, the result is
$$
 \boxed{\quad\Lambda Q_2 Q_0 K=0,\qquad
          \Lambda Q_2 T V=-44\,789\,760.\quad}
$$
An arbitrary primitive can be projected to this component if it cancels the direct action. Indeed the relevant kernel is flavour and colour invariant, and commutes with charge conjugation. Take compact projections on the polynomial input, keeping the indicated highest component of its flavour type. In the formula, $K$ is already projected.

Each line has the integer coefficient, the flavour set on the minus endpoint, the two colour tests in endpoint order and the remaining colour choices in the order below. The plus endpoint is an empty-flavour ghost of pure plus order two. The second endpoint has pure minus order two. Matrix labels $ij$ denote $E_{ij}$, while `H` and `K` in the file are $\operatorname{diag}(1,0,-1)$ and $\operatorname{diag}(0,1,-1)$. In the table a subscript on a parenthesis selects a colour coordinate. Powers denote ordinary monomial coefficients without factorials.

| Set | Second field | Fixed spectators | Remaining spectators | Lines |
|---|---|---|---|---:|
| 2 | $\phi_2$ | $(\phi_1)_H^4(\phi_3)_K$ | $b,b$ | 11 |
| 23 | $\psi_1$ | $(\phi_1)_H^5$ | $b,\psi_1$ | 23 |
| 123 | $b$ | $(\phi_1)_H^4$ | $\phi_2,\phi_3,b$ | 33 |

For a direct calculation use the [complementary derivative rule](HARMONIC.md#the-two-endpoints). With $R_X A=[A,X]$ the exposed colour tensor on three active inputs is the polarization of $R_X^3$, paired with the two tests by the trace. The three $X$'s are trace duals to the corresponding coordinate directions. Central parts disappear in brackets. For the three rows respectively the possible active multisets are
$$
 (\phi_2,b,b)\ \text{or}\ (b,\psi_1,\psi_3),\qquad
 (b,b,\psi_1),\qquad (b,b,b).
$$
All have positive exterior coefficient in this basis and order. In particular $-\theta_3\theta_1=\theta_1\theta_3$ for the first scalar derivative. Count the permutations of the labelled active inputs, the ordinary binomial multiplicities and the exterior sign of moving the active fermions to the front. The common coefficient from the ordered volume, divided jets and opposite orientation is $(-1/12)(2!)^2\,2=-2/3$.

[The independent path check](brane/paths.py) expands both endpoint orientations using the two edge differences and contracts both internal matrix-unit indices. It tests all 7,680 choices of an unordered colour triple with repetition and an ordered pair of endpoints. Thus no two-colour restriction of a quantum kernel is needed.

## Why the boundary check is complete

The [transpose calculation](brane/dual.py) has 646 nonzero coefficients on the input. For the tree differential use $Q_0\psi_i=[\phi_j,\phi_k]$ in cyclic order and $Q_0 b=\sum_{\substack{i=1,2,3\\\mathrm{flavours}}}[\phi_i,\psi_i]$. The count of $b$ in the input to the fan is three or four. The only way for a primitive with three copies to contribute is a split of a fermion. At three copies the scalar colours are either all $H$, or $H$ and $K$. Their commutators vanish. Thus the transpose through the tree has just 441 nonzero monomials, all with **four** copies of $b$.

At that degree a length-nine primitive has one fermion and four scalars. Its highest-weight tensors are spanned by inserting
$$
 b,b,b,b,\quad \phi_1,\phi_1,\phi_1,\quad
 \sum_{\substack{i=1,2,3\\\mathrm{flavours}}}\phi_i\otimes\psi_i
$$
in all labelled slots. In fact a term with $\psi_1$ has four first scalars. A term with $\psi_2$ or $\psi_3$ has just one scalar of the corresponding flavour. Raising $3$ to $2$ equates their coefficients at each marked scalar position. Raising $2$ to $1$ makes the coefficient for $\psi_1$ the sum over those positions. The compact projection onto highest vectors commutes with taking the image in trace polynomials.

Every conjugation invariant of the matrices is spanned by products of traces. In a multilinear invariant each upper fundamental index pairs with a lower one, and any paired volume tensors give the same permutations. Singleton traces vanish. After cyclicity and ordering the traces there are 1,130 patterns. At length nine the negative $C$ projection adds the simultaneous reversal of each trace, since there is just one fermion. The transpose pairs nontrivially with 872 patterns before reversal and with **zero** after this projection. [The calculation](brane/pairing.py) enumerates the whole spanning set without a choice of independent columns.

For $TV$, every translation has to send a fermion to $-b$ since $V$ has no field strength. Only the first two rows in the table can contribute. The pullback to $V$ has 643 coefficients. Of the original trace terms, 49 with five first scalars and 433 with four first scalars and one third scalar give
$$
 \Lambda Q_2TV=-\tfrac23(66\,158\,208+1\,026\,432)=-44\,789\,760 .
$$

## All graviton polynomials

Let $D_i=-\operatorname{Tr}(\phi_i b+\psi_j\psi_k)$ in cyclic order, so $D_1=D$ of [the undressed calculation](BRANE.md#survival-and-the-obstruction-to-stable-rank). Write $\Delta_i$ for the corresponding constant trace contraction
$$
 \Delta_i=-\big(\partial_{\phi_i}\cdot\partial_b+
                       \partial_{\psi_j}\cdot\partial_{\psi_k}\big).
$$
The dot uses the inverse fundamental trace form **on traceless matrices**, including the $-1/3$ subtraction on diagonal directions. Odd derivatives act from the left, rightmost first. Write $E_{ji}$ for the flavour operation changing slot $i$ to $j$ on exterior flavours. Its diagonal counts occurrences. Direct differentiation gives
$$
 [\Delta_i,Q_0]=0,\qquad [\Delta_i,D_j]=E_{ji},\qquad
 E_{ji}D_k=\delta_{ik}D_j+\delta_{ij}D_k .
$$
Here the last action is on a polynomial. [The checks](brane/lowering.py) use all monomials through pairs for the first commutator and through one letter for the second, sufficient by differential order. The $D_i$ are closed and killed by all three translations.

The $\Delta_i$ take the ten components of $TV$ to zero in cohomology. Their target has length eight, total flavour degree fourteen and negative charge conjugation. The [signed calculation](../su3_window_20261221/level36/RANKS.md) gives zero negative copies in all 24 undotted diagrams of this degree. The direct kernel is preserved by each $\Delta_i$ since the extreme endpoint test acts by constant derivatives on the undotted polynomial.

For the independence argument use ordinary auxiliary polynomial variables $z_i$ for the three gravitons and $y_i$ for the symmetric cube of the flavour fundamental. The ten-dimensional space of $TV$ has highest weight $(8,5,5)$, so $E_{ji}$ acts there by $5\delta_{ij}+y_j\partial_{y_i}$. On formal products of degrees $m$ in $z$ and three in $y$, commuting $\Delta_i$ through the gravitons gives the following operator before evaluation:
$$
 \begin{aligned}
 \Delta_i&\longleftrightarrow
 (m+4)\partial_{z_i}
 +\sum_{\substack{j=1,2,3\\\mathrm{flavours}}}y_j\partial_{z_j}\partial_{y_i},\\
 \sum_{\substack{i=1,2,3\\\mathrm{flavours}}}D_i\Delta_i
 &\longleftrightarrow
 m(m+3)+(z\cdot\partial_y)(y\cdot\partial_z).
 \end{aligned}
$$
The last dots denote the flavour substitutions. For example $\Delta_1[D_1^mTV]=m(m+7)[D_1^{m-1}TV]$. In the positive polynomial inner product in which distinct monomials are orthogonal with squared norm the product of their exponent factorials, the second term is an operator times its adjoint. Hence for $m>0$ no nonzero polynomial is killed by all three contractions. This auxiliary calculation uses no physical two-point metric.

The polynomials whose evaluated class admits a representative killed by $Q_2$ form a linear subspace. At degree zero it is flavour invariant, so the highest-weight test and irreducibility make it zero. It includes every relation. If it first becomes nonzero at degree $m>0$, all contractions must vanish on that polynomial by the statement at degree $m-1$. The positive bound excludes this. This proves both independence and the direct obstruction for every mixture of the ten components and the graviton monomials.

## Returning to the brane operator

The [extreme endpoint proof](HARMONIC.md#the-two-endpoints) works with the adjoint matrices $R_X$ in place of the three-dimensional cross product matrices. No cubic matrix identity is used for the kernel test. Thus the kernel of $Q_2$ on undotted polynomials is invariant under the translations, and $Q_0Q_2 U=0$ there implies $Q_2 U=0$ by splitting the plus ghost. The commutator of $Q_0$ with each odd translation is a gauge rotation in the graded sense. Translating by the complementary subset takes one chosen coefficient at degree $k$ to the last descendant and kills all other subsets of the same size. This gives the claimed obstruction and count for all eight components.

The [known completion](../../nonperturbative-lift/contributions/dot-r007-all-order/ALL_ORDER_PROOF.md), its translations and the marked products give closed lifts. Every member has negative charge conjugation at even length. Every stable polarized trace product at zero dotted order has sign $(-1)^Y$, and every positive correction adds dots. Neither a higher differential into zero dots nor division of a stable combination by a power of the loop parameter can remove these directions. This proves the statement about the projected quantum quotient. Finally the ordinary product $D_1^mV$ and its flavour variants have at most $m$ field strengths. At most three other letters can participate in a direct action. The translation invariance of each direct kernel gives the upper bound.

## Reproduction

From this directory run [`python3 -B brane/verify.py`](brane/verify.py) with Python 3.13. It checks [the fixed inputs](brane/inputs.sha256), the archive and signed table digests, and reproduces [the exact receipt](brane/receipt.txt). The archive supplies the classical polynomial, and the signed table supplies the lower cohomology vanishing. The calculation does not use a matrix of fitted corrections.
