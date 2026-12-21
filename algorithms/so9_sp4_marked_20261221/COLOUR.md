# Acting on the ideal of finite identities

[Remainders](REMAINDERS.md) · [Local matrices](ideal/matrices.cpp) · [Independent matching test](checks/matching.cpp) · [Signed controls](ideal/receipt.txt)

## The two permutations

A letter carries two defining endpoints. Tensor the permutation action on **endpoints** by its sign. Exchanging entire letters has even sign. This operation is separate from transposing the Taylor diagram. The ordinary matching decomposition and the defining-dimension cutoff then give the following table. Paired rows means that rows $1,2$ agree, rows $3,4$ agree, and so on.

| Colour | Matching shapes after sign | Discarded shapes | Strip for one adjoint |
|---|---|---|---|
| $SO(9)$ | Paired rows | First row at least 10 | Horizontal two |
| $Sp(4)$ | Even rows | First row at least 10 | Vertical two |

Indeed the orthogonal pair is symmetric and the adjoint antisymmetric before the twist. The symplectic pair is alternating and the adjoint symmetric. Transposition changes the defining cutoff on the number of rows to the first-row bound. For $Sp(4)$ the first excluded row would have length nine, so evenness gives ten. For $SO(9)$ a single volume form cannot occur with an even number of defining endpoints. Pairs of volume forms reduce to determinants.

For a cycle of $j$ adjoint slots, project each letter to its strip. An even number of endpoint interchanges gives two cycles of length $j$, an odd number gives a cycle of length $2j$. With $p_j$ the power sum the two character insertions are
$$
\frac{p_j^2+p_{2j}}2,\qquad \frac{p_j^2-p_{2j}}2.
$$
[identities.py](ideal/identities.py) uses successive rim-hook removals for these traces and the symmetric-group character inner product for every prefix multiplicity. The first-row length for a vertical-letter endpoint is bounded above by the number of letters. [basis.cpp](ideal/basis.cpp) keeps at excess two both a single triple and two pairs. For the latter it projects by half the identity minus half the simultaneous exchange of the Taylor and colour blocks. The code checks idempotence. Branching over one selected singleton in a symmetric prefix of type $t$ with predecessor $s$ carries the factor $\dim(s)/\dim(t)$ by averaging its projector over the slots. The number of selectable singletons is included separately. The final dimensions agree with the complete trace ideals obtained by [orthogonal](../so9_window_20261221/README.md) and [symplectic](../sp4_33_20261221/README.md) reduction.

## Inserting and retaining a matching edge

Use the standard matching $(1,2),(3,4),\ldots,(2n-1,2n)$. In the seminormal action the content is column minus row. For consecutive boxes with content difference $d$ (later minus earlier), the diagonal and exchanged coefficients are $1/d$ and $1-1/d$, omitting a forbidden exchange. A compatible squared norm on a tableau multiplies $1-1/d$ over all ordered earlier-later box pairs with $|d|>1$. Indeed a permitted exchange changes only that pair and gives the required ratio $(1+1/d)/(1-1/d)$.

Write $m_n^t$ for the component of the standard matching in shape $t$ and $b_{st}$ for the coefficient of $m_{n-1}^s$ with the last edge appended. The edge adds one box in each of two paired rows for $SO(9)$, or two in a single row for $Sp(4)$. The matching appears once in each admitted shape. The projection is nonzero since its orbit spans the matching representation. [canonical](ideal/colour.cpp) fixes the coordinate of the first parent to one. For two possible parents, remove both edges and exchange the last two pairs. Invariance fixes the other coefficient from the first. The off-diagonal path moves the two disjoint additions past one another with nonzero exchanged coefficients. The code verifies every resulting two-parent equation.

Let $w$ be the product of the extra tableau norm factors from this edge. Orthogonality gives
$$
\lVert m_n^t\rVert^2
=\sum_{\substack{s\to t\\\text{last edge}}}
 b_{st}^2 w\,\lVert m_{n-1}^s\rVert^2 .
$$
Give formal labelled matchings the orthonormal form. Summing the outer products of the orbit over all $(2n-1)!!$ matchings gives the identity in this form. On the tableau copy the same sum using its coordinate norm is the identity times $(2n-1)!!\,\lVert m_n^t\rVert^2/\dim(t)$ by invariance and trace. Taking the adjoint of appending the last edge consequently gives the retention coefficient
$$
r_{ts}=\frac{\dim(t)}{(2n-1)\dim(s)}
\frac{b_{st}\,w\,\lVert m_{n-1}^s\rVert^2}
{\lVert m_n^t\rVert^2}.
$$
With $c$ the penultimate box content, the implementation checks both
$$
\sum_{\substack{s\to t\\\text{edge extensions}}} b_{st}r_{ts}=1,\qquad
\sum_{\substack{s\to t\\\text{edge extensions}}} c\,b_{st}r_{ts}=0 .
$$

## The two colour operations

The split inserts a new matching edge between the two endpoints of the active letter, in order old first, new first, new second, old second. Projection of both outputs onto adjoints gives the bracket tensor up to a common nonzero scalar. In defining matrices this operation inserts the product of the two tests into the original trace. Its adjoint projection keeps their commutator divided by two.

For the interaction, move the last endpoints of the two active letters to the end. The defining two-site Casimir acts by exchange minus contraction up to a common nonzero factor, from projecting a matrix to half the difference with its form transpose. All four endpoint choices agree after projection onto adjoints. To see the contraction sign, use unsigned orthogonal matchings. For symplectic matchings multiply the ordered alternating pairings by the sign of the list of paired endpoints. In this basis the sign-twisted exchange acts by minus the permutation for $SO(9)$ and plus the permutation for $Sp(4)$. In the same common factor the contractions are

| Last endpoints | $SO(9)$ | $Sp(4)$ |
|---|---:|---:|
| Paired | $-9$ | $-8$ |
| Unpaired, join their partners | $-1$ | $+1$ |

For the second line, amongst the transpositions of the penultimate endpoint with earlier ones exactly one creates the last edge, by exchanging with the partner of the last endpoint. On an already paired matching none does. The sum of these transpositions is the Jucys–Murphy element with eigenvalue $c$. Retain the last edge after this sum, subtract the defining dimension times immediate retention, then reinsert. The matrix entry through $s$ from $t$ to $u$ is
$$
(c-9)b_{su}r_{ts}\quad\text{or}\quad (c-8)b_{su}r_{ts}.
$$
[interact](ideal/colour.cpp) subtracts this from the exchange and undoes the permutation. Every component in an allowed finite shape is checked to vanish on identity inputs. The [direct check](checks/receipt.txt) independently permutes and reconnects all $1,3,15,105,945$ labelled matchings on two through ten endpoints in both groups and both fields.

## Taylor factors

Use the [ordered slot and auxiliary signs](../g2_d2_20261219/KERNEL.md#one-interaction-on-the-reduced-witness). A string here lists the sizes of the active letters. For $Q_0$ the three coefficients follow by summing the split shuffles, halving equal splits and including the multiplicity of a pair,
$$
2\to11:\ 1,\qquad 3\to12:\ -3,\qquad 22\to112:\ 2 .
$$
For $Q_1$ contract a vertical flavour triple and append the horizontal dotted pair. If a slot remains, put it in the output pair. The entries below multiply the colour interaction and its output exchange, respectively, before counting input choices.

| Input and slot kept | Direct | Exchanged |
|---|---:|---:|
| $12\to11$ | $1$ | $0$ |
| $22\to12$, first slot | $-4/3$ | $-8/3$ |
| $13\to12$, single | $1/3$ | $2/3$ |
| $13\to12$, first slot of the triple after exchange with the single | $2$ | $1$ |

For the last two rows use flavours $0,1,2$. The exterior coefficient for $(0),(12)$ and for an empty flavour set followed by $(012)$ is $-1$. For $(0),(012)$ the two placements of the repeated flavour give $-1,+1$. With a surplus dot in the triple the auxiliary dot crosses a preceding physical single of even parity, whereas in the two-pair input the preceding double has odd parity. This reverses the sign. The two endpoint moments are
$$
2\int_0^1 ds\int_0^s r\,dr=\frac13,\qquad
2\int_0^1 ds\int_0^s s\,dr=\frac23 .
$$
Keeping the single uses these moments directly. For the surplus from the triple the block order is reversed and the alternating inclusion selects one slot with factor $1/3$. Thus the coefficients are $3(2/3,1/3)=(2,1)$. For a repeated flavour, with the determinant sign included, the two placements give $1/3+2/3=2/3+1/3=1$ on the two colour tensors. Permutation of flavours and multilinearity exhaust the active inputs.

[block.cpp](ideal/block.cpp) tests $Q_0 Q_1+Q_1 Q_0$ on whole matrices. At $EEEA\to DDDBA$ the first composition has rank 783. The sum has rank zero. Reversing just the triple sign gives rank 694, with all 59 triple blocks affected and none of the 1,574 two-pair blocks affected. Both residue fields give these values.
