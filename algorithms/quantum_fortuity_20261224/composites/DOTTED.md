# Two different roles for the same trace identity

[Product reductions](README.md) · [Undotted operators](UNDOTTED.md) · [Dotted calculation](dotted.py) · [Correction words](corrections.txt) · [Extension test](../filtration/MATCH.md)

Use $L_\pm=\partial_\pm c$ with $\partial_\pm=\partial_{+\dot\pm}$, $t_X=\operatorname{Tr}X^2$, $S=\operatorname{Tr}(L_-L_+)$ and $G_\pm^X=\operatorname{Tr}(X L_\pm)$. Keep the [trace phases, split $D_0$, triangle $D_1$ and preimages $W_X,M_{XX;Y},H_{XY}$](../massey/ANOMALY.md) and the [doublet $V_+^X$](../massey/SPIN.md#two-ways-to-get-a-doublet). Write $\Pi$ for projection to negative charge conjugation and right spin zero. A sign on a letter of a word is its divided dotted derivative.

## Six mixed directions

Take $E_+^X$ to be the **positive** charge-conjugation projection of the following row.

| Words in order | Coefficients |
|---|---|
| `XAAL+`, `XXX+A`, `XX X+A`, `XX+ XA`, `XAL+A` | $12,-12,3,4,-12$ |

For $C$ the tested Cayley–Hamilton polynomial, the first equation is an identity of words. The last is modulo the split.
$$
\begin{aligned}
 D_0E_+^X&=-12C(X;\partial_+X),&
 D_0(E_+^X+\tfrac15\partial_+ W_X)&=0,\\
 [D_1E_+^X]&=8[(\partial_+t_X)S]
 -48[G_+^X(\partial_+G_-^X-\partial_-G_+^X)] .
\end{aligned}
$$
Indeed $\partial_+ C(X;X)=5 C(X;\partial_+X)$ by cyclicity. The two products in the last line are independent modulo the split.

For $X,Y$ not required to be distinct, form
$$
 \boxed{\Pi\left((\partial_-G_+^Y)H_{XY}
        +G_-^X E_+^Y-\tfrac12(\partial_-t_Y)V_+^X\right).}
$$
Each summand is a finite tree cycle. Their three triangle images have rank two modulo the split before identities. None vanishes there and the sum does. The full finite equations on the two following rows have a solution. For $X\ne Y$ the six ordered choices give one primitive direction in each permutation of phase $120$. The [completed two-loop operation](../massey/SECOND.md#when-the-scalar-trace-contains-the-active-flavour) with active flavour $Y$ and scalar bilinear $\operatorname{Tr}(XY)$ gives the other one. It remains independent even modulo every classical product and translation. Together they exhaust these six two-dimensional blocks on this row.

## Two neutral directions

In this section use $A_X,B_X,C_{XY}$ for three composite columns. The second label on the last one selects the spectator of $M_{XX;Y}$. Choose $Y$ cyclically after $X$. The corresponding three target columns are $P_X,Q_X,R_X$.
$$
\begin{array}{ll}
 A_X=\Pi(\tfrac12(\partial_-t_X)V_+^X),
  &P_X=\Pi(\tfrac12(\partial_-t_X)S G_+^X),\\
 B_X=\Pi((\partial_-G_+^X) W_X),
  &Q_X=\Pi(t_X S\partial_-G_+^X),\\
 C_{XY}=\Pi((\partial_-G_+^X)M_{XX;Y}),
  &R_X=\Pi(G_-^X G_+^X\partial_-G_+^X).
\end{array}
$$
Modulo the split, already in words at colour parameter four,
$$
 [D_1 A_X]=16[P_X],\qquad
 [D_1 B_X]=16[Q_X]+48[R_X],\qquad
 [D_1 C_{XY}]=-8[Q_X]+24[R_X].
$$
Here and below a cyclic sum runs through the three cyclic placements of the flavours. The nine targets have rank eight before identities with the sole relation
$$
 \sum_{\mathrm{cyclic}}[P_X-Q_X]=0.
$$
At four colours their rank is five, with the three additional relations
$$
 [P_X-Q_X+3R_X]=0 .
$$
The six images of $A_X,B_X$ alone have ranks six and five respectively. Thus
$$
 \sum_{\mathrm{cyclic}}[R_X]=0,\qquad
 \sum_{\mathrm{cyclic}}[D_1(A_X-B_X)]=0,\qquad
 [D_1(A_X+2C_{XY})]=0
$$
at four colours. The second equality needs the relation among all three flavours.

The two finite cycles starting with
$$
 \sum_{\mathrm{cyclic}}(A_X-B_X),\qquad
 \sum_{\mathrm{cyclic}}(A_X+2C_{XY})
$$
have independent primitive projections. The [coefficient file](corrections.txt) gives an explicit check. Read each line as block number, rational coefficient and trace words. Sum each block over the three cyclic placements and apply $\Pi$. Block zero has split equal to minus the sum of $P_X-Q_X$ in words. Blocks one and two give the corrections to the displayed columns in order. Multiply each correction by $\hbar c_1/c_0$ with the [native coefficients](../RELATION.md#how-to-check-the-matrices). The split cancels the preceding triangle and the triangle on each correction vanishes modulo the finite identities. No further term is needed.

Each of the three $X=Y$ cases of the boxed formula projects to **one third** of the second cyclic sum. For the completed two-loop operation with active flavour $X$ and bilinear $t_X$, remove the product and boundary specified in the [overlap identity](../massey/SECOND.md#when-the-scalar-trace-contains-the-active-flavour). Its first dotted coefficient, after stripping $\hbar c_1/c_0$, projects to **minus four ninths** of that same sum. This is the tenth shared direction between the classical product reductions and the completed operations.

## An ancestor starting in an identity

Let $E$ be the cyclic sum of the three undotted [square identities](../massey/SECOND.md#when-the-scalar-trace-contains-the-active-flavour), including the subtracted boundary. It is zero on evaluation at four colours and satisfies $D_0 E=0$ in words. The [exact solve](dotted.py) finds a row-one input $u$ satisfying
$$
 D_0u=-D_1E,\qquad
 u=4\sum_{\mathrm{cyclic}}(A_X-B_X)
 \pmod{\text{identities and projections of universal cycles starting on row one}} .
$$
The solve imposes the first equality in words and permits finite identities on rows two and three. The right side of the first equality has rank one modulo the splits of all row-one identities. Thus no change of word lift makes the finite leading term of $u$ tree closed before imposing identities. Nevertheless
$$
 \mathbf Q\left(E+\hbar\frac{c_1}{c_0}u\right)
   =\hbar^2\frac{c_1^2}{c_0}D_1u .
$$
The left input evaluates to $\hbar(c_1/c_0)u$ at four colours. The right side cannot be removed by universal later rows with the fixed $E$ and first equation. This realizes the [unique shift from row one to row two](../filtration/CHECKS.md#exact-results) in the free connecting map. A factor of $\hbar$ buys one more matching equation here. It never gives an all-order ancestor.
