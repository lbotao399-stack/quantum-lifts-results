# Signed split ranks at level 33

Use the [native Taylor convention](../frontier_20261220/REGISTRATION.md). With $n_+,n_-$ dotted degrees, $\theta_i$ flavour degrees, $Y$ letters and $d=n_++n_-+\theta_1+\theta_2+\theta_3$, the level is $j=2d+n_++n_-$. Work first on a transposed Taylor diagram $t$. Its fourth row has length at most two. Filling the first three rows by flavours gives minimum level
$$
2d+|t_{>3}|.
$$
The [hook Schur expansion](../frontier_20261220/native_counts.py) includes every ordered weight at or below the cutoff. There are $542+58=600$ diagrams, including the empty one. A diagram first needed below 33 can have further weights at 33. The old [signed ranks](../frontier_20261220/data/su3-32.json.gz) enter before expanding the weights. In the machine files A through Z denote row lengths 1 through 26.

## Two finite fields and the rational upper bounds

Use [finite traceless colour frames](../su_windows_20261220/PROOF.md#complete-character-and-finite-relations) at **each** length. Both signs of charge conjugation $C$ act separately. The [input construction](../frontier_20261220/tables.py) uses opposite orders of the colour nodes at 251 and 239. In [flow.cpp](flow.cpp) the matrices of $Q_0$ use the [full split, including graded movements and equal-letter multiplicity](../frontier_20261220/differential.cpp). A packet is indexed by the ordered list of sizes of letters with more than one Taylor slot. The number of singletons is then fixed. At the top, if the trivial multiplicity in the Cartan scalar character is zero, the last split surjects by the [commuting quotient calculation](../su_windows_20261220/PROOF.md#terminal-scalar-quotient). Here $3d\le48$.

The following elimination uses only lower bounds on differential ranks.

1. Keep the previously selected pivot **rows** in each source packet. The image of the preceding split projects onto these coordinates. Its selected independent columns and the remaining coordinate vectors span the source. Since $Q_0^2=0$, use the latter vectors as columns for the current split. It also suffices for a lower bound simply to restrict to them.
2. Visit destination packets in decreasing reverse lexicographic order. Introduce source coordinates at their first incident packet. Keep the restrictions of a basis of solutions of all previous row equations to the source packets still incident later. The order puts the new $2\to1+1$ columns in a separate group. Other fresh coordinates and the previous solution parameters are shared.
3. In the $2\to1+1$ group join row and available column coordinates across the nonzero tail entries, allowing all prefix multiplicities on both ends. Unchanged spectators separate connected components. Extra joins do no harm. Every nonzero entry lies inside one component. In a tall component a subset of rows may be used. All row labels, including the pivot ones, refer to the original coordinates.
4. In one component write $M$ for the new block and $B$ for its shared columns. Use pivot rows $I$ and columns $J$ of $M$, with $M_{IJ}$ invertible. For shared parameters $x$, a particular solution on the pivot columns and the residual equations are
$$
v_J=-M_{IJ}^{-1}B_I x,\qquad
\big(B_{\bar I}-M_{\bar I J}M_{IJ}^{-1}B_I\big)x=0 .
$$
   [solve.cpp](solve.cpp) applies both triangular factors. Put every component's residual together with all rows having no new entry. For a basis of this joint kernel substitute the particular solutions. Append the independent kernels of the individual $M$ with shared coordinates zero. Thus the rank increment is the sum of the component ranks and the rank of the joint residual. Pivot rows of the residual are independent modulo the component pivots. Dropping restrictions after the last incidence preserves all later equations.
5. Retain the original pivot row labels for the next length. In `CHECK=1` all rows and restrictions are kept and each propagated kernel is reapplied to every packet already visited. The DDD, GDD and FDCA controls also recover the previously determined signed ranks.

The [integer accumulation bounds](../frontier_20261220/G2.md#exactness-over-the-rationals) apply to [field.cpp](../frontier_20261220/field.cpp) throughout. A nonzero modular minor gives a rational lower bound in the lifted unit frames. Dropped rows cannot raise a rank. For each sign subtract the two incident lower bounds from the cochain dimension. Agreement of the bounds at two primes is a check. The following lower bounds on **cohomology** are what establish equality over the rationals.

## Saturation and products

The ordinary sign is $(-1)^Y$. The [Cartan calculation](../frontier_20261220/SU3.md#rational-ranks) gives stable columns of ordinary sign by evaluating the quadratic, cubic, their translations and products. Commuting restriction kills every boundary. [window.py](window.py) checks the character dimensions even at locations absent from the [nonzero Cartan cochain list](data/su3-33-cartan.jsonl.gz). Each selected column comes from a prior selected column and the indicated operation or from one of the basic scalar lines.

Two stable lines already present below this level supply extra lower bounds. At $t=(4,4,4),Y=9$ and $t=(5,5,5),Y=10$ the classical and stable dimensions are both one. At these lengths the Cartan cochain dimensions are both zero. The only one-box predecessors are $(4,4,3)$ and $(5,5,4)$ respectively, with zero cohomology at the indicated lengths. The lines are killed by all Taylor lowerings. Restriction commutes with translation, so the [injective exterior translations](../su_windows_20261220/PROOF.md#taylor-lowering) stay in its kernel. In the quotient by stable classes use the same calculation on the [seven-letter seed](../frontier_20261220/SU3.md#stable-image-and-proper-products) at $(2,2,2,2,2)$.

These are all new positions where the ordinary-sign upper bound exceeds the Cartan lower bound.

| $t$ | $Y$ | Cartan rank | stable kernel | outside stable | ordinary dimension |
|---|---:|---:|---:|---:|---:|
| $(4,4,4,1,1,1)$ | 9 | 53 | 1 | 0 | 54 |
| $(5,5,5,1)$ | 9 | 4 | 1 | 0 | 5 |
| $(5,5,5,1)$ | 10 | 5 | 1 | 0 | 6 |
| $(2,2,2,2,2,1,1,1)$ | 7 | 0 | 0 | 1 | 1 |
| $(3,3,3,2,2,1)$ | 7 | 27 | 0 | 1 | 28 |

At $t=(7,4,4,1)$ the two opposite-sign upper bounds are
$$
\begin{aligned}
Y=10,\ C=-1&:\quad26789-9120-17668=1,\\
Y=11,\ C=+1&:\quad36492-17363-19128=1 .
\end{aligned}
$$
All other new opposite-sign bounds vanish. At this diagram the signed Euler sums with ordinary positions positive are $60$ for $C=-1$ and $64$ for $C=+1$. The ordinary dimensions give
$$
26+35-60=1,\qquad 3+57+5-64=1 .
$$
Thus both bounds are attained. Every incident rank is fixed by starting at the first length and subtracting the preceding rank and exact cohomology from the cochain dimension.

The [connected hook calculation](../su_windows_20261220/PROOF.md#rational-ranks-and-stable-columns) and Cayley–Hamilton leave precisely one stable generator modulo products at $t=(Y,1^{d-Y})$, $Y=2,3$, and the unit. No positive length-one invariant exists. In the new length-seven cases both factors of a proper product have length at most five and are stable. At lengths ten and eleven both factors have length at most nine, with ordinary sign. Hence no new opposite-sign class is a product. The [old additional product](../frontier_20261220/SU3.md#the-additional-product-at-43322) remains included at all its weights.

The native expansion uses the [dotted translation intersections](../su_windows_20261220/PROOF.md#dotted-derivatives-and-their-intersections) on cohomology, stable and proper-product spaces. The separate audit reconstructs the weights by power sums, recomputes finite cochain counts with the ordinary and twisted Weyl denominators and checks each adjacent rank, quotient, level and zero row.

## Formal differentials

Assume the [ordered relative kernels and Taylor identities](../n4_d2_20261219/WARD.md), closed graviton completions, the marked product and the [Cartan image theorem](../pro_discovery_20261211/CARTAN_IMAGE_THEOREM.md). Use the [earlier calculation](../frontier_20261220/SU3.md#perturbative-cutoff) for the 542 earlier diagrams. The first nonzero order $r$ on an extra source requires $1\le r\le t_3-2$. Subtract $r$ from each of the first three rows, add $r$ twos to the tail and take length $Y+1-r$ with unchanged sign. The new possibilities are

| $t$ | $Y,C$ | $r$ | destination | length | dimension at $C$ | Cartan rank at $C$ |
|---|---|---:|---|---:|---:|---:|
| $(3,3,3,2,2,1)$ | $7,-$ | 1 | $(2,2,2,2,2,2,1)$ | 7 | 0 | 0 |
| $(7,4,4,1)$ | $10,-$ | 1 | $(6,3,3,2,1)$ | 10 | 0 | 0 |
| $(7,4,4,1)$ | $11,+$ | 1 | $(6,3,3,2,1)$ | 11 | 0 | 0 |
| $(7,4,4,1)$ | $10,-$ | 2 | $(5,2,2,2,2,1)$ | 9 | 65 | 65 |
| $(7,4,4,1)$ | $11,+$ | 2 | $(5,2,2,2,2,1)$ | 10 | 12 | 12 |

The other new diagram at length seven has third row two. The entire first differential vanishes. At order two the image of $Q_2 O_0+Q_1 O_1$, with $Q_0 O_1=-Q_1 O_0$, restricts to zero. Both target restrictions are injective. Changing $O_1$ by any cycle adds only a first differential. Higher orders are excluded by the same weight bound. Conservation of $j$ includes every incoming possibility.
