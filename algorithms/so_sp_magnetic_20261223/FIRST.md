# Three orthogonal first images in a new diagram

[Counts](README.md) · [Current at the first identity](../orthogonal_current_20261220/PAIR.md) · [Two scalar tests](current.py) · [Identity spaces](RANKS.md)

Use the [Taylor Ward identities](../n4_d2_20261219/WARD.md) on the first page. Work first on ordinary polarized Taylor slots. The third row of a transposed source diagram must have at least three boxes. The first map decreases the first three rows by one and inserts a fourth row of two, keeping all lower rows and letter number. On a nonzero pair its multiplicity map acts with the same rank at each matching weight. This follows by the determinant shift and the two-sided Taylor action as in the [rank-four calculation](../so9_sp4_window_20261221/FIRST.md). The induced map kills the stable image, is a derivation and commutes in the graded sense with translation.

For $r\ge5$ start with the odd scalar partition $(2r-3,3,3)$ at length $2r+2$. Write $f$ for the highest vector of its first image at the terminal diagram $(2r-4,2,2,2)$. The current multiplier is
$$
(2r+1-(2r+3)+1)\,3\cdot4(2r-1)=-12(2r-1).
$$
It is nonzero modulo all [finite relations](../orthogonal_current_20261220/PAIR.md#descent-to-finite-colour). Let $X,Y,Z$ denote the first three ordinary scalar labels in this calculation and use $W$ for the fourth after stripping the two exterior polarizations of the dotted singlet. Here $Y$ is a scalar label. Write the letter number out explicitly. The product
$$
A=f\operatorname{Tr}(X^2)
$$
is nonzero in type $(2r-2,2,2,2)$ by the [quadratic multiple calculation](../sp_product_family_20261221/CURRENT.md#the-terminal-quotient). We need the other scalar type $(2r-3,3,2,2)$ as well.

## The new scalar product

Take $f\operatorname{Tr}(XY)$ and project to $(2r-3,3,2,2)$. The calculation below proves nonvanishing **before** any overall nonzero current factor. Use the [same Pfaffian pencil](../orthogonal_current_20261220/IDENTITIES.md#the-connecting-map) $P$ with three traceless two-by-two marker rows $U_i$ in the original $H,E,F$ basis. Add identity-matrix path markers $t W^2$ and $s\,XY$ to its auxiliary pencil, symmetrizing the mixed path. Subscripts $t,s$ denote derivatives at zero. On commuting words the two external odd polarizations on $LM-ML$ give twice $W^2$ times the ordered exterior coefficient. Thus one uses $2P_t$ for the current. The ordinary-label inverse and its nonzero factor are the [polarization of the pair](../transfer_20261212/SP.md#1-exact-test-on-the-identity-complex). When evaluating in the indicated type it suffices to retain this raw marked expression. Indeed the raw expression contains just two fourth labels. On restricting to the first three labels each possible summand is obtained by adding a horizontal two-strip to the three-label diagram. Replacing the identical fourth labels by the alternating dotted pair embeds each such multiplicity with the same inverse polarization. No fourth row can exceed two. The first-map intertwining then forces all summands except the indicated current type to be zero in finite cohomology. Multiplying a finite zero by a closed quadratic still gives zero.

First work at rank five. The split on identity spaces of type $(7,3,2,2)$ has dimensions $8,16,9$ and ranks $8,8,0$ at lengths $12,13,14$. Hence all terminal relations have dimension $9-8=1$. These data are from the [eleven-colour table](../so11_window_20261220/data/so11.json.gz). With ten singletons and both mixed paths $P_{ts}$ is an identity because the Pfaffian degree is $12>11$.

Write $G_{ij}=\operatorname{Tr}_2(U_iU_j)$ and $G^\vee$ for the differential polynomial in the inverse trace pairing, as in [the marker conversion](../sp_product_family_20261221/CURRENT.md#evaluating-the-same-differential). Set
$$
D=2\partial_{H_1}^2+2\partial_{E_1}\partial_{F_1},\qquad
D(\det U)^2=-4\big(G^\vee_{22}G^\vee_{33}-(G^\vee_{23})^2\big).
$$
The two coefficient polynomials used as constant-coefficient derivatives at zero markers are
$$
(G^\vee_{11})^2(\det U)^2,\qquad (G^\vee_{11})^3 D(\det U)^2 .
$$
Both have row degrees $(6,2,2)$. Act by the first on $P_{ts}$, then by each in order on $P_t\operatorname{Tr}(XY)$.

Use the ordered trace lengths $(4,2,2,2,2,2)$ and one four-component polarization vector $v_i$ for trace $i$. Let $[ij]$ be the determinant on components one and two and $[ijkl]$ the determinant on all four, in the displayed vector order. Use the following two tests on coefficient polynomials.
$$
[1234]^2[15]\,v_1^1 v_5^1 (v_6^1)^2,\qquad
[2345]^2[16]\,(v_1^1)^3 v_6^1 .
$$
Here $v_i^1$ denotes the first component. Both tests are highest duals at $(7,3,2,2)$ since the two determinants of size four supply two of every label and the two-by-two determinant supplies one each of the first and second. Symmetrize equal-length traces. On an unordered trace monomial divide each trace by its component multinomial and multiply by the order of the stabilizer divided by $5!$, exactly as in [the terminal tests](../sp4_product_20261221/CURRENT.md#multiplication-before-translation).

In [current.py](current.py), the ordered single-letter pencil entry $B$ satisfies $B^2=\operatorname{Tr}_2(B^2)1_2/2$. A trace of even length $k$ contributes the $-1/k$ term of the trace logarithm in powers of $\operatorname{Tr}_2(B^2)/2$. One marked insertion contributes the geometric series from the inverse pencil. For the two marked insertions, use the product of the two first derivatives of the logarithm and its mixed derivative. In the latter a trace containing $2j$ other letters has multiplier $-(2j+1)$ from the inverse square. This gives the following columns in the order stated above, before the common factor of two on each current column:
$$
\begin{pmatrix}
-21/32&-21/2&-63/4\\
0&-63/4&-189/8
\end{pmatrix}.
$$
The first column is a nonzero identity and exhausts the relation space. The minors with the two other columns are $1323/128$ and $3969/256$. In particular the second functional kills every identity and detects both current columns with the same sign. Each functional kills split boundaries because it orders all letters in every trace.

## Arbitrary rank

Apply $r-5$ deletions of $\operatorname{Tr}(X^2)$ followed by the rank-five highest projection. Deletion can never remove the spectator $\operatorname{Tr}(XY)$ or the mixed path. Each deletion multiplies the remaining generating polynomial by $-G_{11}/4$. Moving $G_{11}$ onto the marker derivative applies $D$. Pairing the original and inverse trace forms gives the strictly positive [factor at power $m=r-3$](../sp_product_family_20261221/CURRENT.md#evaluating-the-same-differential). Starting with coefficients $(1,0)$ at $m=r-3$, each step from $m$ to $m-1$ in the two polynomials $(G^\vee_{11})^m(\det U)^2$ and $(G^\vee_{11})^{m+1}D(\det U)^2$ acts by
$$
\begin{pmatrix}
2m(2m+5)&0\\
1&2(m+1)(2m+3)
\end{pmatrix}.
$$
Stop at $m=2$. The first coefficient is positive and the second nonnegative. Both minors have the same sign, and the remaining factor $(-1/4)^{r-5}$ is nonzero. The rank-six coefficients are $(66,1)$. [Direct marker differentiation](current.py) also checks the recursion through rank twelve. The [Pieri argument](../sp_product_family_20261221/DELETION.md#descent-and-highest-weight) shows that only the desired original highest projection can contribute. Thus the scalar product at $(2r-3,3,2,2)$ survives for every $r\ge5$. At rank four the scalar type $(5,3,2,2)$ has stable multiplicity one and one relation, so this projection vanishes.

## Three independent tests after translation

Write $a=2r-4$. Let $L$ replace $X$ by $Y$ on all slots, and let $R$ replace $Y$ by $X$. Let $T_i$ append label $i$ by Taylor translation. In particular $T_X\operatorname{Tr}(X^2)=0$. The highest vector
$$
C=f\operatorname{Tr}(XY)-\frac{(Lf)\operatorname{Tr}(X^2)}{a-2}
$$
has type $(a+1,3,2,2)$. Indeed $RLf=(a-2)f$. Of the two terms, the combination with coefficients $2,1$ is $LA$ and has zero projection on this new type. The first term has nonzero projection by the preceding calculation, hence $C\ne0$.

Three highest vectors at $(a+2,3,2,2)$ are
$$
T_Y A-\frac1a T_X LA,\qquad
f\, T_Y\operatorname{Tr}(X^2),\qquad T_X C .
$$
For the first vector use $RLA=aA$. For the second, raising the translated label produces $T_X\operatorname{Tr}(X^2)$. All three are first images by derivation and the graded translation identity.

Let $\rho_{ij}^{k}$ replace an exterior pair $i\wedge j$ by $k$, extended as an odd derivation. It descends through split and trace identities by the [slot operation](../so11_window_20261220/OPERATIONS.md). Choose the pair order to read the old slot first, so $\rho_{ij}^{i}T_j$ on a scalar counts its $i$ slots, up to a common translation orientation sign. The following triangular test displays the diagonal up to these signs.
$$
\begin{array}{c|ccc}
& T_Y A-a^{-1} T_X LA & f\,T_Y\operatorname{Tr}(X^2)&T_X C\\ \hline
\rho_{ZY}^{Z}&2 A & 0&0\\
\rho_{XY}^{X}& * & 2 A&0\\
\rho_{YX}^{Y}& * & * &3 C
\end{array}
$$
In the second row the last entry vanishes by $RC=0$. This proves independence. The [separate rational test](review.py) obtains rank three in both seminormal conventions by pulling all scalar dual rows back through the pair operation.

## Incident ranks

At length $2r+2$ the first target of $f$ is a nonrow scalar at minimum degree. The [translation and lowering identity](../so11_window_20261220/RANKS.md#saturation-by-actual-cycles) is injective on each admissible vertical extension. One translation gives the three source diagrams at $s=2$ in the [kernel table](RANKS.md#from-finite-identities-to-the-physical-spaces). Two give the two incoming diagrams at $s=1$. At length $2r+4$ the first-row translation of $A$ gives the source $(2r,3,3)$. The three new tests give $(2r-1,4,3)$.

The odd identity at length $2r+5$ on source $(2r-2,4,3)$ is independently forced by $C$. The type $(2r-1,3,3)$ is forced by $A$. The remaining $(2r-2,3,3,1)$ has constant identity dimensions from the orthogonal base and uses its known kernel. Thus all changing odd upper bounds in the rank argument are attained. Every product tested lies in the stable target. Consequently the five incoming images remove five leading marked directions and the ten outgoing images exhaust all orthogonal middle sources outside the stable span. Every remaining orthogonal class is represented by a closed universal lift, modulo the incoming hits. The symplectic division is treated in [ORDERS.md](ORDERS.md).
