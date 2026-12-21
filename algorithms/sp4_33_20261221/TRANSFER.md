# The second exterior pair

[Identity complex](RANKS.md) · [Selection](select.cpp) · [Two-pair calculation](transfer.cpp) · [Independent bounds](verify_extra.py) · [Ranks](receipt.txt)

The restriction of stable duals must reach the **pure** two-pair part as well as its projection onto the one-pair complex. Write $\mu$ for the join, $\delta$ for the cut within each presentation and $T$ for the [map between them](RANKS.md#endpoint-bound). In the sum of the two presentations the differential is
$$
D=\mu+\delta+T,\qquad T=\pi B A^5/5!.
$$

## A cycle before the second substitution

Start with a scalar restriction of degree and length fourteen. Substitute an exterior pair for a slot by the odd derivation $\rho$ of [the slot calculation](../so11_window_20261220/OPERATIONS.md#one-exterior-pair). It anticommutes with the joins and the odd endpoint operations, since marking leaves the slot labels unchanged. The restriction therefore remains a restriction of a stable cycle. Use the full-rank one-hook projection to take combinations with zero hook coefficient.

In degree fifteen at length fourteen the remaining representative $X$ has one odd end in $F_5^1$. There is no $G^{-1}$ term. There is no incoming scalar $F_5^0$ word of odd degree, since its circles and its open paths are even. Thus on the symmetric open words with scalar circles there is no choice modulo an incoming cut. In particular
$$
\mu X=0,\qquad \delta X=0,\qquad TX=0 .
$$
The last equation is checked before projecting to two-pair cohomology. These assertions use the representative with its one-hook part removed. At this excess the coefficient of a hook has no incoming cut either.

## Subtracting a full boundary

For the even homotopy $H$ on an open path of $k$ singles, insert the two alternating labels among the other $k-1$ labels in all ordered positions. Use zero on circles and the even product rule. Merging a marked and an ordinary slot cancels against interchanging the two. Merging the two marked slots gives $\mu H=\rho$ on an open path. Use the representative
$$
(\rho-DH+HD)X=(\rho-\mu H-\delta H)X-THX .
$$
In the one-pair component, cutting away from the marks cancels with the homotopy on the cut word. A separating cut into sizes $i,j$ gives the two directional derivatives with factor $ij$ and the endpoint sign in the linked calculation. This is the open part of `changeSlot`. On a closed circle one must also account for the hook.

At output diagram $u$ of size sixteen use the following sufficient conditions, stronger than cancelling after projection to hooks. Remove the vertical pair to get $w$. The original diagram $t$ of size fifteen is obtained from $w$ by adding one box. To substitute on a circle of size $k$, delete that circle in the input and branch the remaining $k-1$ ordinary slots off $w$ as a horizontal strip, leaving $r$. Impose zero separately at each $(w,r)$, with the circle multiplicity. Only $k=2,4$ occur, since the six paths with one odd end use at least eleven slots. The deletion erases precisely the uncut circles in both orders with $\delta$ or $T$. Thus each row block of `takeOne` is bounded by the one-pair dimension at $r$ after crossing. No term on a substituted circle survives, including its open correction. For $u=FEDA$ use only $w\ne EDDA$ so the row bound is attained by the chosen subsystem.

On this kernel project the remaining open component to ordinary cut cohomology in $F_5^2$. It comes from a total cycle, so its rank is at most the one-pair dimension after crossing at $(u,2)$. Both rank tests attain their bounds separately at each diagram.
$$
\begin{array}{c|r}
\text{trial columns}&5540\\
\text{rank of circle coefficients}&1303\\
\text{open rank on their kernel}&647\\
\text{remaining columns}&5540-1303-647=3590
\end{array}
$$
A unit maximal minor of each map allows the same elimination over the local ring. Equality to the rational upper bound makes the remaining rows dependent there. Consequently the modular kernel vectors lift in both steps.

On the last kernel solve for the one-pair preimage $P$ of the remaining exact open part with the ordinary cut section. The code checks the equation in full word coordinates. Subtract $DP=\delta P+TP$. The resulting pure two-pair column, up to the common minus sign, is
$$
THX+TP,\qquad \delta(THX)+\delta(TP)=0 .
$$
In the symmetric-word calculation there is no incoming $G^{-1}$ and no incoming cohomology in $F_5^1$ of length fifteen by the [even support](RANKS.md#the-odd-direction). Hence a nonzero column here gives a nonzero class. The same argument applies to any linear combination.

## Evaluating the homotopy term

For an operated path divide $k+1$ slots into ordered nonempty pieces, using at most five openings. Each interior piece has two $y$ ends and hence even size. The two marked labels on one symmetric piece cancel. On pieces of sizes $i,j$ in that order there are $ij$ placements. `hterms` moves the last two alternating labels by adjacent exchanges and projects each piece onto its horizontal strip. `calculate` acts on the unmarked factors. Couple the resulting auxiliary spin through the ordered pieces to the invariant part. The resulting symmetric projections suffice because the unprojected sum is join closed on open singles. Change from lexicographic word order to the stored section by `B.L` before adding $TP$.

As a separate test apply the ordered decomposition to an unmarked path and compare with the direct five-edge map. For two pieces compare the exchanges with the one-cut branching rule. These give 13,425 comparisons in each field. Omitting the basis conversion fails the cocycle test on fourteen of the seventeen diagrams. With it, the two differential terms are separately nonzero on fourteen diagrams and cancel on every column.

| Two-pair rank at length fourteen | Diagrams |
|---:|---|
| 2 | FFCA, GECA, HDCA, HFAA |
| 1 | FEDA, FEE, GDDA, GFBA, GFC, HEBA, HEC, ICCA, IDBA, IDC, IEAA, JCC, JDAA |

The rank $4\cdot2+13=21$ exhausts the two-pair upper bound at degree sixteen. At length twelve the two compact minors at [HCC and HDAA](../sp4_window_20261221/RANKS.md#remaining-ranks) are checked again. The even two-pair part there starts with these lowest types and is preserved by the slot operations. The [nonrow lowering calculation](../so11_window_20261220/RANKS.md#saturation-by-actual-cycles) gives eight admitted vertical strips from each, including the two starting types, through degree sixteen. These exhaust the remaining even two-pair dimensions. The single odd class at $GCCAA$ cannot come from a stable dual.
