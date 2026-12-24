# Which product relations persist as the colour dimension changes?

[Three colours](RELATION.md) · [Two operators with the same image](FERMAT.md) · [Complete counts](MULTIPLETS.md) · [Dual tests](ranks.py) · [Certificate](ranks.json.gz) · [Receipt](receipt.txt)

## The entire affine coupling plane

Take the [two singlet products](RELATION.md#the-two-products-in-three-colours) $P=3A-B$, $T=A+B$ at level 14 of the ordered Leigh–Strassler complex. Here $A=S(\partial_+G_--\partial_-G_+)$, $B=(\partial_+ S)G_--(\partial_- S)G_+$, $S=\operatorname{Tr}(L_-L_+)$, $G_\pm=\operatorname{Tr}(X L_\pm)$ and $L_\pm=\partial_{+\dot\pm}c$. The couplings are those in $\operatorname{Tr}(XYZ-qXZY)+h\operatorname{Tr}(X^3+Y^3+Z^3)/3$. Put $D=(1-q)^3+h^3$.

Each cell gives the first hit on $(P,T)$ at one cyclic charge. The entry $0$ denotes survival. At a first hit on $T$ followed by a second on $P$ the second statement is in the quotient by the first. The last row excludes all preceding rows.

| Couplings | $SU(3)$ | $SU(4)$ | $SU(N)$ for $N\ge5$ |
|---|---|---|---|
| $hD(1+q)\ne0$ | $(2,0)$ | $(0,0)$ | $(0,0)$ |
| $h=0,\ q^2+q+1=0$ or $q=0,\ h^3=-1$ | $(2,1)$ | $(0,0)$ | $(0,0)$ |
| $q=-1,\ h^3=1$ | $(1,0)$ | $(2,1)$ | $(2,0)$ |
| All remaining points | $(0,0)$ | $(0,0)$ | $(0,0)$ |

In particular, in this chart the second differential on the two products is generically present **only at three colours**. On the sum-of-cubes orbit it is present at **every higher colour** and absent at three. Since $T$ is the antisymmetric derivative of $SG_\pm$, survival of $T$ implies survival of $SG_\pm$. Conversely on the two orbits where $T$ is hit the parent is hit as well. For three colours at $(0,-1)$ the classical rank, corrected rank and rank with $SG_+$ adjoined are $54,55,55$. The transformations of [the exceptional fibres](RELATION.md#every-exceptional-fibre) transport the result to the rest of that orbit. At four colours use the [explicit primitive of $\hbar SG_+$](FERMAT.md#why-the-rank-four-product-vanishes).

## Excluding every other hit

The [three-colour analysis](RELATION.md) already proves the first column. For the other two, use the full matrix on the three rows of [the preimage problem](RELATION.md#the-upper-bounds), including all jet distributions, with 864 input and 1,339 output words. Neither product has a positive outgoing term. The middle row has at most one positive shift and the undotted row has no direct $Q_2$ by its active triple bound. The product with two of each dot admits no incoming order above two.

Each row of the next table is a functional that vanishes on the entire matrix and all output identities. The last two columns are its values on the product columns.

| Colour dimension and parameter domain | $P$ | $T$ |
|---|---:|---:|
| $N\ge4$, plane | $(q+1)^2(q-1)$ | $0$ |
| $N=4$, plane | $0$ | $(q+1)^2(q-1)$ |
| $N\ge5$, plane | $0$ | $q-1$ |
| $N\ge4$, $q=-1$ | $h^3-1$ | $0$ |
| $N=4$, $q=-1$ | $0$ | $h^3-1$ |

For $q=1,\ h\ne0$ use the [Fourier change of variables](RELATION.md#the-lower-bounds). The difference of the two transformed coefficients is $6h$ and their sum is $6(\omega^2-\omega)$ for a primitive cube root $\omega$. Both are nonzero. Interchange the two orderings if necessary to keep the first coefficient nonzero. After dividing by that coefficient the new $q$ differs from $1$ and $-1$. The two flavour triples of products transform separately by invertible matrices, so all six directions survive.

For $q=1,h=0$ use the [corrected restriction to the Cartan](../centralizer_20261222/RANK.md). The one scalar slot rules out positive corrections on these products, and the abelian target has zero differential. In two orthogonal diagonal colour directions one can use the first for both first jets in $S$ and the second for the differentiated $X$ and the remaining first jet. This gives $A\ne0,B=0$ when $X$ and all second jets vanish. With $X$ constant and a nonzero second ghost jet in the first direction one can instead obtain $B\ne0,A=0$. In this second test the mixed derivatives in $A$ cancel. Use independent odd variables for the three jets in each test. This proves independence.

The ten exact functionals in [ranks.json.gz](ranks.json.gz) are checked coefficient by coefficient by [ranks.py](ranks.py). They cover $N=4$, $N=5$ and a variable colour dimension before finite identities. The largest output contains six letters, hence there are no identities from $N=6$ on. Each entry lists output word index, powers of $q,h,1/N^2$ and signed numerator. Each list has one denominator. In the variable case multiply the row coordinates by $N^{k-r}$ for a word with $k$ traces in row $r=0,1,2$, and undo this on the inputs. Both tested products have $k=r=2$. The entries have degree at most one in $1/N^2$ by the colour counting below. The verification specializes only the explicitly restricted functionals to $q=-1$.

## The sum of cubes

Work in the character of $X$ after [the change of fields](FERMAT.md). There is no overlap with the other two characters at cyclic charge zero. Denote by $r_0,r_1,r_2$ the three classical block ranks including identity columns, by $l,r$ the ranks of the first and last two rows with the triangle, and by $m$ the whole rank. The last column gives separate rank increments on adding $P,T$ to the last two rows.

| $N$ | $r_0,r_1,r_2$ | $l,r,m$ | $m-l-r+r_1$ | Increments |
|---|---|---|---:|---|
| 3 | $186,218,13$ | $405,232,419$ | 0 | $0,1$ |
| 4 | $130,174,12$ | $306,188,321$ | 1 | $1,0$ |
| 5 | $116,164,12$ | $281,176,294$ | 1 | $1,1$ |
| at least 6 | $107,164,12$ | $272,176,285$ | 1 | $1,1$ |

Eliminating classical pivots gives first ranks $l-r_0-r_1$ and $r-r_1-r_2$. The remaining rank is the displayed second rank. [fermat.py](fermat.py) verifies the table through eight colours and checks both products jointly before and after including the first input row. The [single-trace preimage](FERMAT.md#a-two-loop-cancellation-in-a-surviving-state) gives a nonzero multiple of $P$ at all $N\ge4$.

## Why the ranks stabilize

Use universal words, temporarily writing every $k$-trace basis word divided by $N^k$. This invertible basis calculation makes the tree independent of $N$. Each projected matter vertex adds one trace with coefficient $-1/N$. Each joined pair in a triangle either splits or joins traces, or uses the $-1/N$ subtraction of traceless completeness. Each empty trace counts $N$. Thus in these bases the triangle is
$$
 N R+N^{-1}S'
$$
with constant matrices $R,S'$. The extra row weight $N^{-r}$ above gives $R+N^{-2}S'$. All basis changes are regular and invertible at every positive dimension.

Before finite identities, adjoining $R$ or $S'$ separately to the two tree blocks gives
$$
 \begin{array}{c|rrr}
  \text{rows}&\text{tree only}&R&S'\\ \hline
  0,1&271&272&271\\
  1,2&176&176&176
 \end{array}
$$
by [the colour split](fermat.py). Thus only $R$ in the first pair contributes on tree cohomology. The second page has constant kernel and image spaces for all nonzero colour parameters. Choose a constant right inverse to the tree on its image to solve for the first correction. The second induced matrix has only the powers $N^2,1,N^{-2}$, since it uses two triangles. Its projection modulo the fixed $P$ line vanishes at $6,7,8$, hence identically. The coefficient on the explicit one-flavour source is $4N/3$ in the unweighted rational columns. To check that identity as a function of colour, the source has one trace, every corrective single trace carries $N$ and every corrective double trace carries a constant. In the weighted bases, after dividing the source by $N$, all the correcting coefficients have power one. The remaining split and triangle tests therefore have powers inside the same interpolation bound.

It follows that the universal outgoing rank is 285 at every nonzero colour parameter. On the magnetic-weight-one part only rows 1 and 2 occur. Its induced first differential is zero by the second line, and the tree rank is 103. These constant ranks imply regular extension of every specialized kernel vector. Choose a maximal minor nonzero at the desired dimension and solve for its pivot entries over rational functions regular there. The remaining rows follow by constant rank. This justifies the specialization used in [the finite image test](MULTIPLETS.md#measuring-extension). The fully universal second differential here also shows why the presence of a two-loop obstruction alone cannot diagnose finite-rank fortuity.
