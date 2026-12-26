# Transposing the orthogonal first action

[Line proof](README.md) · [Endpoint operations](endpoints.py) · [Word transfer](action.py) · [Local checks](local.py)

Use the [nine-colour matching matrices](../../../so9_sp4_marked_20261221/COLOUR.md#the-two-colour-operations) in the sign twist on endpoints. Letters have symmetric ends. A directed ordinary edge $e_{uv}$ is skew in its endpoints. A marked edge supplies the alternating determinant $[z_u,z_v]$ of two even auxiliary spinors. The cut and substitution are
$$
 \delta e_{uv}=[z_u,\xi_v]+[\xi_u,z_v]=M_{uv},\qquad Uz_u=\xi_u
$$
with odd spinors $\xi$. Both are odd derivations, zero on the remaining generators. We work modulo $U$ in the traceless-shift kernel of the [resolution](../../../so11_window_20261220/RESOLUTION.md#exact-resolution-by-opening-edges).

## The colour lift

Choose one endpoint on each selected letter. On the two chosen ends $u,v$ take the transposition $(u,v)$. If $e_{uv}$ is retained, add
$$
 9-\sum_{\substack{k\ne u,v\\\text{endpoints}}}(u,k)
   -\sum_{\substack{k\\\text{open ends}}}(v,k).
$$
Sum over the four choices. This is implemented by `Edge(False).moves` in [words.py](../symplectic/words.py). The formula intertwines the ten-edge restriction with the transpose on actual identity functionals. On a retained edge the first two added terms are the transpose of the ordinary contraction. When the selected edge itself is marked, each of the nine other marked pairs contributes one copy of the original tensor by
$$
 [z_k,z_v][z_u,z_l]+[z_l,z_v][z_k,z_u]=[z_u,z_v][z_k,z_l].
$$
They cancel 9. The remaining exchanges of $u$ with a spectator edge give the two extra exchanges of $v$ with that pair when the spectator is marked instead. For example exchanging $u,k$ in $[z_u,z_v]e_{kl}$ and exchanging $v,l$ in $e_{uv}[z_k,z_l]$ both give $[z_k,z_v]e_{ul}$. This also covers exchanges that break a circle.

The lift commutes with the endpoint substitutions. To commute its even colour part through $\delta$ on ten marked pairs, cancel the two newly opened ends of each spectator against cutting the two exchanged edges. On a retained $e_{uv}$ with remaining tensor $f$, the old ends in the two exchange sums give
$$
 10M_{uv} f+[z_u,z_v]Uf .
$$
In fact for one open variable $z_k$ the replacement is $M_{kv}z_u+M_{uk}z_v$. Terms with $\xi_k$ give $[z_u,z_v]\xi_k$. The terms with $\xi_u,\xi_v$ act on the old polynomial by the infinitesimal matrix sending a spinor $z$ to $[z,\xi_v]z_u+[\xi_u,z]z_v$. Its trace is $M_{uv}$. The polynomial has determinant weight ten. The commutator is therefore
$$
 (9-10)M_{uv}f-[z_u,z_v]Uf=-U([z_u,z_v]f).
$$
Including the odd Taylor action gives $\delta qP=-q\delta P$ modulo $U$ on the scalar input $P$ used below.

## Joining at a selected letter

At $EDBBB=(5,4,2,2,2)$ select the two occurrences of the fifth label and replace them by the determinant on the first three labels. This is the component through $EDBB$ into $FECB=(6,5,3,2)$. Removal from the bottom row and insertion in the top three have nonzero highest coefficients. Use the [same Taylor table](../symplectic/ACTION.md#taylor-slots-and-the-overlap) for the transpose $q$ in both groups. It is independent of the colour symmetry. A packet of $k$ slots has parity $k-1$. The join $\mu$ of adjacent packets wedges them with sign $(-1)^{k-1}$ for the first packet, after passing earlier odd factors.

For $P$ on fifteen singles with ten paths,
$$
 \mu qP+q\mu P=K\delta P .
$$
Here is $K$ on a single odd end. In both orders of the selected letters take their ends as $a,b,c,d$ in all four endpoint choices. Remove $b,c$ and replace the two letters by the determinant triple with ends $a,d$. Contract an ordered pair of open ends by the alternating two-component tensor with sign plus for odd then even and minus for even then odd. Include the sign of passing the earlier odd ends. Use two terms.

1. Contract $b,c$.
2. If $b,c$ are joined and $d$ is open, remove the joining edge. For every other open end $k$ contract $k,d$ and insert the directed edge $e_{dk}$. Multiply by minus the orientation of the removed edge relative to $e_{bc}$.

The two contributions from applying $U$ on a contracted pair cancel. In `kk` the composite $K\delta$ uses distinct symbols at all old ends. Contracting one new end with an old one moves the old symbol to the other end of the cut edge with the edge orientation. Contracting the two new ends gives zero by cancellation of the two odd placements. The code may discard the following operator at any remaining open end $j$:
$$
 8-\sum_{\substack{k\ne j\\\text{other open ends}}}(j,k).
$$
The invariant multilinear tensors on twenty spinors have diagram $(10,10)$. Take $j$ last. The only removable box has content $10-2=8$, so the transposition sum acts by eight. The two remaining ends of a joined selected edge use opposite signs of this zero operator in `cas`.

Here are the checks in [endpoints.py](endpoints.py). A disjoint join cancels between the two orders. Exchanging an endpoint of the edge to be joined can neither leave it present nor create that same spectator edge. The other terms have opposite odd signs. Enumerate every partition into ten nonempty paths and circles of lengths at least two for the circles. There are 16 profiles at fifteen singles, giving $16\binom{15}{2}=1680$ choices of the two selected sites.

Label the spectators distinctly. After subtracting the contraction and the zero operators, separate terms containing a spectator in a nonsingle packet. There is at most one such spectator. Substitute the first determinant label for this spectator. Every remaining packet of positive excess is the full determinant, so the repeated singleton can be named back. The sum of the renamed groups cancels the terms without a spectator in a nonsingle packet, coefficient by coefficient. Alternation gives the other two determinant labels. The difference of each group from this substitution is symmetric in the three possible placements of the spectator among the two selected sites. The code compares all three groups in $16\binom{15}{3}=7280$ tests. For a spectator with the fourth label the sum of the three input coefficients vanishes by replacing a fourth label by a fifth on the highest vector. The final two rows of its weight are equal. This proves the asserted overlap on the required representation.

## Inverting the join on the triple

Take $\delta P=X$ as in the [line proof](README.md#an-identity-of-dual-cochains). Then $\mu P$ is ordinary, and $\mu KX=0$ follows by anticommutation of the ordinary split and first action on $\mu P$. Terms of $KX$ have one triple and otherwise singles. There are no circles in $KX$ or $qX$. The replay checks all 332 possible local component types in these profiles before specializing. If the two sites are on one factor, include exchanges with each spectator by subtracting the operation on the selected factor alone from the operation on the pair. The colour rule involves at most one such spectator at a time.

A join away from the triple produces a separate double. Its vanishing forces symmetry within each spectator path and separately to the left and right of the triple. Encode these two symmetric blocks of lengths $l,r$ by polynomials in $x_L,x_R$ with factors $1/(l!r!)$. With the exterior packet between them the adjacent join is exterior multiplication by the derivative $\partial_L-\partial_R$. Set $x=(x_L+x_R)/2$, $y=(x_L-x_R)/2$. The homotopy contracts the exterior packet by $y$ and divides by the polynomial degree in $y$ plus the exterior degree. Indeed its numerator anticommutes with the differential to the sum of these two degrees. On the triple this inverse is evaluated by integrating the polynomial at $ty$ against $t^2\,dt$ on $[0,1]$ before contraction. The resulting preimage $H_0$ satisfies $\mu H_0=KX$.

For $m=l+r$ old slots of which $s$ switch sides the weight before restoring factorials is
$$
 \frac1{2^{m+1}}\int_0^1 t^2(1-t)^s(1+t)^{m-s}\,dt .
$$
The extracted singleton goes left with positive or right with negative sign. The construction respects path reversal, since reversal reverses $y$ and reducing the exterior degree adds an edge. Thus
$$
 q\mu P=KX-\mu qP=-Y+D(H_0-qP),\qquad Y=qX+\delta H_0 .
$$
Both $\mu Y$ and $\delta Y$ vanish modulo $U$ by the two identities on $P$.

## Inverting the join on the double

Let $S$ symmetrize an interval of $n$ singles, $S'$ symmetrize positions two through $n$, and $\tau_i$ exchange adjacent slots $i,i+1$. Use
$$
 1-S=(1-S')+
 S'\left(1-\frac1n\sum_{\substack{1\le j\le n\\\text{insertions}}}
          \tau_1\cdots\tau_{j-1}\right).
$$
Iterate on the tail and telescope the products from the left. Replace each difference of adjacent orders by the corresponding exterior pair, using the half-difference to unpack the pair. Average also with the reversed construction including its edge sign. The resulting contraction $H$ satisfies $H\mu=1-S$ on singles and has mean zero. On products use the tensor contraction with symmetric projection on preceding factors, averaging the factor orders. The [open bar lemma](../../../so11_window_20261220/RESOLUTION.md#joining-letters) gives $\mu HY=Y$ on closed terms with one double, also modulo $U$ since these operations are equivariant on the endpoint factors. Thus $\delta HY$ is join closed, so we may take the symmetric projection of every path.

In $JY=\operatorname{Sym}\delta HY$ only cuts separating the two expanded slots survive. A spectator cut would symmetrize the entire mean-zero expansion. In the projected cut the preceding endpoint sign of the inverse cancels that of the cut. [contraction.py](contraction.py) implements the telescoping weights and checks the identity on every split of distinct words through seven singles. This exceeds the required six old sites by the one extra slot.

In $J\delta H_0$ the first cut must separate the extracted singleton from the double. Otherwise the three alternating entries would occupy only two symmetric intervals. For each distribution with $a$ old slots on the left and $m-a$ on the right, an extracted singleton on the left gives the factorial multiplier
$$
 \frac{(a+1)!(m-a)!}{l!r!\binom{a+1}{i+1}}
$$
when it is left of the first cut with $i$ specified old slots. For extraction on the right interchange the two sides. The sign of the first cut through the double cancels the sign of the right extraction. Sum over all assignments and the six permutations of the determinant with their signs. [local.py](local.py) independently expands both sides in the original ordered words. It checks the homotopy anticommutator and all coefficients after the two cuts for each $m=0,\ldots,4$ and each initial triple position. Finally
$$
 q\mu P=JY+D(H_0-qP-HY).
$$
