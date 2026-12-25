# Scalar relations and the fifth row

[Main argument](PROOF.md) · [Projection checks](primitive.py) · [Higher scalar ranks](scalars.py) · [Translation and multiplication](PLANES.md)

Use the [ordered relative complex](../../n4_d2_20261219/WARD.md) at $SO(2r+1)$ or $Sp(r)=USp(2r)$. In the transposed Taylor diagrams first polarize on ordinary labels, restoring the three even and two odd labels by graded specialization. The fourth row then has length at most two. Write $Y$ for the letter number and $e$ for the excess of Taylor degree over $Y$. A scalar here means $e=0$ before specialization, so **every** letter is a singleton, including possible dotted singletons.

Consider the universal algebra on symmetric even traces. At length $Y$ take its kernel on $r$ diagonal planes. We prove that the whole scalar kernel vanishes in the symplectic classical cohomology, and in the orthogonal classical cohomology **after taking the quotient by the first images**. We need diagrams with at most eight boxes below the first row and the degree bounds in [the charge enumeration](PROOF.md#all-allowed-diagrams).

## Distinct planes

On one plane let $w$ be an even scalar word. Each trace is twice the sum of its one-plane values. Use these sums as coordinates, putting back two per trace in any evaluation. For labelled words $w_1,\ldots,w_n$ write $E(w_1,\ldots,w_n)$ for the sum assigning them to distinct planes. Inclusion-exclusion expresses it in the power sums. Its term with the greatest number of traces is the ordinary product, with coefficient one in these coordinates. Products with at most $r$ factors have independent highest occupied-plane coefficients. Consequently the kernel is freely spanned as a vector space by the $E$ with $n>r$, one per sorted list. Equivalently the coefficients of monomials with more than $r$ traces are independent coordinates on the kernel.

On the symplectic side the [self-adjoint path Pfaffian](../../transfer_20261212/SP.md#5-complete-primitive-exclusions) on the even words has one-plane polynomial $1+H$, where $H$ is the sum of marked paths. The coefficient of the product of $n$ distinct path markers gives $E$ on commuting symbols. It vanishes in $2r$ colours for $n>r$. To see why this identifies the universal cohomology class, the split $Q_0$ at the scalar end imposes commutators in each trace. Graded ordering kills boundaries and is injective there on universal classes by the [single-circle computation](../../transfer_20261212/SP.md#2-stable-calculation-by-cyclic-configurations). Equality of the ordered expressions can be checked on arbitrarily many planes. This proves the symplectic assertion.

## First length on the orthogonal side

At $Y=2r+2$ the high coordinates are products of $r+1$ quadratic traces. Their ordinary representation contains each even-row diagram once by the symmetric Gram decomposition. Only five rows can occur under the transverse bound. With at most three rows the [ordinary Pfaffian pencil](../../orthogonal_current_20261220/IDENTITIES.md#the-connecting-map) supplies each relation. Its maximal-trace term is the exponential of the pairing of the trace variables with the auxiliary Gram matrix. Gram matrices of three vectors are dense among symmetric three-by-three matrices.

With four rows the last has length two. Add one to the first three rows and erase the last to get the three odd lengths $a,b,c$. They sum to $2r+3$. The [first-current functional](../../orthogonal_current_20261220/PAIR.md#descent-to-finite-colour) gives the multiplier
$$
 (2r+1-(2r+3)+1)c(b+1)(a+2)=-c(b+1)(a+2)\ne0 .
$$
Its ordered image vanishes on the diagonal. The functional detects it on the maximal-trace part. Thus the required line is a first hit.

The unique possible five-row shape and its source are
$$
 (2r-5,3,3,2)_{2r+2}\longrightarrow (2r-6,2,2,2,2)_{2r+2}.
$$
Subscripts count letters. Use the [mixed path](../../so9_sp4_window_20261221/FIRST.md#two-degree-eleven-sources-of-length-ten) with the same two odd singletons $L,M$. In the Pfaffian $P$ use the constant $v$, a marker $t$ on the path $LM-ML$, and the three traceless auxiliary rows $U_i$ in the $H,E,F$ basis. Put $G_{ij}=\operatorname{Tr}_2(U_iU_j)$. The marker differential is
$$
 F(\partial_U)\partial_t,\qquad F(U)=G_{11}^{r-4}(\det U)^3 .
$$
Evaluate at zero marks and $v=1$. Its scalar degree is $2r+1$. One mixed path gives Pfaffian degree $2r+2>2r+1$, and letter degree $2r+3$. This is a finite identity with the [odd-trace primitive](../../orthogonal_first_relation_20261212/PROOF.md#from-a-finite-identity-to-a-detector-on-the-whole-source) in universal traces.

The [root sum](../../orthogonal_descent_20261219/FIRST.md#root-sum-and-the-mixed-path-coefficient) with no single gaugino markers gives
$$
 \det U\,(P_{vt}-P_t-tP_{tt}/2).
$$
Move the determinant through the marker pairing. The [three-row differential](../../orthogonal_current_20261220/PAIR.md#current-residue) gives
$$
 \det(\partial_U)F=12(2r-3)G_{11}^{r-4}(\det U)^2 .
$$
After the extra mixed derivative there are $2r-2$ singletons and two mixed paths, so the $v$ degree is $2r+1-(2r-2)-2=1$. The multiplier of the twice marked coefficient is therefore
$$
 12(2r-3)(1-1-1/2)=-6(2r-3).
$$

For a direct projection use the symmetric quadratic trace variables $T_{ij}$ on five ordinary labels. Polarize $L,M$ on the last two with odd coefficients $l_4,l_5,m_4,m_5$. In this order the coefficient of $\operatorname{Tr}(LM)^2$ is $-2\det T_{4:5,4:5}$. The two marked derivatives supply a further factor four. Thus the term with $r+1$ traces, before marker differentiation and the preceding multiplier, is
$$
 -8\det T_{4:5,4:5}\,
 \exp\!\left[-\tfrac14\operatorname{tr}(G T_{1:3,1:3})\right].
$$
Use the [same determinant functional](../../orthogonal_current_20261220/PAIR.md#descent-to-finite-colour) with five rows. In $T_{11}^{r-4}\det T$ substitute $-4\partial_{T_{ii}}$ for a diagonal entry and $-2\partial_{T_{ij}}$ for an off-diagonal one. Only the block-preserving determinant terms contribute. The lower determinant gives $16+8=24$, and the upper one gives $\det G=-2(\det U)^2$. Put $F_0=G_{11}^{r-4}(\det U)^2$. The complete projection, before the current multiplier, is
$$
 (-8)\,24\,(-2)\left.F_0(\partial_U)F_0(U)\right|_{U=0}
 =384\sum_{\substack{\alpha\in\operatorname{supp} F_0\\\mathrm{marker\ monomials}}}
 \alpha!\,([U^\alpha]F_0)^2>0 .
$$
Here $\alpha$ is the list of marker powers. The determinant has the desired row lengths. All first finite relations on quadratic traces have Gram rank at most three, and a boundary from $2r+1$ letters has at most $r$ traces. This rules out either source of a false positive. By the first-map shift the displayed source is the only possible one for this projection. The check at $r=4$ recovers the multiplier $-30$.

## Two and four extra letters

At $Y=2r+4$ the allowed high profiles are all quadratics or one quartic with quadratics. At $Y=2r+6$ add one sextic or two quartics with quadratics. In the orthogonal pencil introduce symmetrized even paths of lengths two and four with independent markers. Write $H$ for their marked sum on one plane and $A$ for the singleton quadratic form $-\operatorname{Tr}_2(B^2)/2$, with $B$ the singleton part of the pencil there. The determinant on the plane is
$$
 (1+H)^2+A=1+A+2H+H^2 .
$$
Indeed the two opposite weights reverse $B$ and keep $H$ fixed. The zero defining weight contributes one. Extract the singleton and marked coefficients using the same trace-log order as in the first identity. A path of length $k$ costs $k-1$ relative to singleton Pfaffian degree. Use total cost at most $Y-2r-2$. Every such coefficient is an actual identity. For each fixed list of markers the number of $A$ terms is fixed, so multiplying the auxiliary Gram form by a common nonzero scalar changes no span.

[scalars.py](scalars.py) works in the $E$ coordinates. Each single marked path gives a factor two, and two different marked paths on one plane also give two. Repeated singleton pairs from $A$ give their coefficient divided by the factorial of the multiplicity. The other columns multiply a lower scalar relation by a trace. In these coordinates extend the list by a fresh plane with coefficient one and also merge the new word into each existing word once. Products of first hits are hits by the first-page derivation rule.

For a diagram of row lengths $t$ take the weight $t$ and quotient by the images of the simple lowering operators from the weights immediately above. This computes its multiplicity. The independent dimension check uses the even-row rule on pairs, horizontal strips of four and six, and for two quartics
$$
 \operatorname{Sym}^2(\operatorname{Sym}^4)=[8]+[6,2]+[4,4].
$$
The program expands the last two shapes by the two-row determinant formula. All 123 initial or increasing multiplicities at these two lengths are attained by products and actual Pfaffian coefficients. The two calculations use primes $1000003,1000033$, different integral specializations of the rank-three Gram markers and opposite pivot orders. The dimension check includes the entire lowering space, so the minors give rational lower bounds.

## Induction on rank with spectators

Let $D$ delete a whole $\operatorname{Tr}(X^2)$, with multiplicity, where $X$ is the first scalar. Go from rank $r$ to $r-1$, decreasing the letter number by two. In the plane-sum coordinates there is the common factor $1/2$ on deletion. On scalar kernels $D$ is onto. In the distinct-plane basis adjoin one $XX$ to the list and divide by the resulting nonzero deletion coefficient. No merged word of two positive even words can be $XX$.

We need surjectivity on the **constructed span** as well. Write it recursively using the Pfaffian coefficients at each length, the first-length scalar relations just proved, and their products with positive spectator traces. At the two higher lengths the construction needs at most two spectators. Use the following order.

1. For bare Pfaffian coefficients use the [path filtration](../../sp_product_family_20261221/DELETION.md#surjectivity-on-identities). With a fixed set of even path markers, the top transpose in singleton coefficients multiplies by $-G_{11}/4$, an injection. A derivative hitting a marked $XX$ path instead leaves one more path at the lower rank and is already included. No new marked length is needed. This proves surjectivity on the bare Pfaffian span.
2. At their own first length the complete scalar kernels are available at both ranks, by the four- and five-row currents. Use the distinct-plane preimage there. Importantly, **every first-length column at rank $r$ becomes a bare Pfaffian coefficient at rank $r-1$**. For the lines with up to three rows the Pfaffian degree was $2r+2$. The four-row current is a coefficient with one even path and degree $2r+1$. The five-row current has two even paths and degree $2r$. All meet the smaller threshold $2r$. These descriptions hold on the entire ordered scalar expressions, since the root sum computes all trace lengths. Graded polarization of a mixed pair gives the ordinary symmetric two-letter path. Taking the required Taylor projection preserves the Pfaffian span.
3. To lift a product first lift its bare column and keep its spectators. If deletion hits a spectator, the term has one fewer spectator. The remaining bare column is a Pfaffian at the smaller rank by the preceding two steps, also when it was a first hit at the larger rank. Subtract a preimage already constructed with fewer spectators. This proves surjectivity by induction. It would be insufficient to commute deletion with spectator multiplication.

Project to the [shortened highest weight](../../sp_product_family_20261221/DELETION.md#descent-and-highest-weight). By Pieri an input of the required weight contributing after projection must place both extra boxes in row one. The constructed multiplicity cannot decrease as rank increases. Thus the finite tests are enough whenever the full scalar multiplicity stays fixed. At $r\ge10$ compare with the adjacent smaller rank. The initial first row has length at least $2r+4-8$ or $2r+6-8$, respectively. The Pieri counts above remove at most four or eight boxes, respectively. Even at the smaller rank the remaining first row has at least eight boxes, covering every other row. Removing two initial boxes therefore preserves every count. This proves the scalar assertion for all the stated ranks.
