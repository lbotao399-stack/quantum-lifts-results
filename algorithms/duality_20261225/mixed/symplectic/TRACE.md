# From the marked trace test to five binary quadratics

[Line proof](README.md) · [Two coordinates](../line/README.md#two-tests-on-universal-traces) · [First action](ACTION.md)

## The stable functional

Rebuild the two rows of [chart.py](../line/chart.py) in their rational frame. Take the combination with coefficients 609 and 940. On the 322 universal recipes only the profile of three quadratics and two quartics occurs. Use commuting trace symbols and keep the terms with two exterior pairs. In this calculation the two exterior pairs are odd packets. A single packet is even. Products use that grading both inside a trace and between traces.

[symbols.py](symbols.py) writes the 139 recipes in this profile as ordinary highest polynomials on four Taylor labels. Appending an even scalar trace adds a horizontal strip. A translation appends one slot, then replaces one single by its exterior product with the new slot, with the graded derivative sign. A second translation on the same packet makes a triple and is invisible to these tests.

Here is the normalization of the horizontal inclusion. At current row lengths $t_j$ add a box in row $i$ to the highest vector $v$. For $j<i$ set $g_j=t_j-t_i+i-j-1$. With $E_{kj}$ replacing $j$ by $k$, the coefficients of the new slot in descending order are
$$
v_i=v,\qquad
v_j=-\frac1{g_j}\sum_{\substack{j<k\le i\\\text{rows}}} E_{kj} v_k .
$$
Multiply the result by $\prod_{j<i}g_j$. The raising equations follow by commuting the simple raisings through the displayed sum. For two consecutive distinct rows with both orders allowed, the diagonal exchange coefficient is the reciprocal of the later minus earlier content $d$. This follows also by taking the difference of the two adjacent Jucys–Murphy operators. For the order with the upper box added first, exchanging the last slots has coefficient one on the reversed leading tensor before the $g$ factors. The ratio of the two products of $g$ factors is $(d-1)/d$. Thus the exchanged coefficient is $1-1/d$, as in the [trace chart](../../../so9_sp4_marked_20261221/COLOUR.md#inserting-and-retaining-a-matching-edge). The opposite order follows by squaring the exchange. After symmetrizing an allowed horizontal strip any of its paths gives the same polynomial. A starting power has coefficient one.

A graded-symmetric average of a cyclic word is join closed. In an adjacent join the two orders cancel by exterior multiplication and the packet signs. Such a dual therefore tests the commuting symbol directly. The diagonal weight in the pairing on monomials is
$$
\prod_{\text{distinct traces }w} m_w!\;
\prod_{\text{trace factors }f}
\frac{\prod_{\text{single labels }i} n_{fi}!}{k_f!}.
$$
Here $m_w$ is the multiplicity of the trace, $n_{fi}$ counts equal singles and $k_f$ is the length. Each exterior pair occurs at most once within one factor. The formula counts the permutations matching the two symbols. The conversion from cyclic words and ordered letters gives a common nonzero multiplier for this fixed profile. The common product of $k_f!$ in the denominator is suppressed too.

The 139 polynomials use 44,918 monomials. Form their Gram matrix with the stated weights. The code bounds the absolute sum in each integer dot product before multiplication and solves the rational system by exact substitution. The resulting integral dual has 44,762 terms. Its scale in this pairing is $1227584189056942080000/29$. Check the functional also on every alternate horizontal or translation recipe in the profile, a total of 518 comparisons including the basis. All other pivot profiles give zero. This identifies a stable class, so its restriction can be computed with these symmetric representatives.

## The open contraction

A word of singles on an interval has adjacent join equal to the oriented differences of permutations. With one double, expand it by the following contraction. For each ordering of the given multiset, sort it into decreasing order by exchanging the first adjacent increase. Record each swap by joining that adjacent pair, with its exterior sign. This telescopes from the ordering to the sorted word. For a fixed joined word collect the original orderings recording it and subtract their constant average on the full orbit. Average also with the reversed construction, with the reversal sign. Thus on singles the contraction $H$ satisfies
$$
H\mu=1-\operatorname{Sym}.
$$
On a closed one-double chain $\mu H=1$ because the positive open join homology vanishes by the [open bar calculation](../../../so11_window_20261220/OPERATIONS.md#symmetric-open-paths). Equivalently apply the first equation to any preimage. On products, average the tensor contraction over factor orders, projecting each earlier factor to its symmetric part. Pass preceding odd factors with sign. This construction acts only on the words, so it respects the endpoint quotient and graded-commutes with $U$.

## Transporting a product

Introduce a marking variable $t$. On a circle substitute $e+t xx^{\mathsf T}$ for its ordinary edges. The coefficient with $j>0$ openings in a circle of length $k$ has cyclic multiplier $k/j$ on ordered nonempty pieces. Designating the first opening proves this formula. Symmetry and reversal leave even pieces for $xx$ paths. The marked series is closed for
$$
D'=\mu+\delta',\qquad \delta'=\delta-t^{-1}U .
$$
Indeed applying $U$ to a marked edge gives $t$ times its cut. At $t^5$ a $D'$ boundary gives a one-pair boundary modulo $U$. Keep the crossing of its primitive as well.

For each positive circle let $R$ be its marked series and $R_0$ its unmarked term. [marks.py](marks.py) finds $H_0$ with $\mu H_0=R-R_0$ by splitting a nonsingle packet and checking the full join. For a circle with one double use $R'=R-D'H_0$. For a circle with two doubles also solve
$$
\mu K=(-\delta'H_0)_{t>0},\qquad R''=R-D'(H_0+K).
$$
Only positive powers are used in this equation. The positive part of each final representative is join closed and consists of singles, hence is symmetric on every path. The term at zero is the original circle with purely open corrections.

For two one-double factors in order, with the second indicated by a tilde, the product primitive is
$$
H_0\widetilde R-R'\widetilde H_0 .
$$
The part with one odd end available for crossing is $(\delta'H_0)\widetilde H_0$, including the coefficient at zero of $\delta'H_0$. For a single two-double factor it is $K$. Multiply by the complete marked scalar series before taking $t^5$. In the sum the coefficients of every two unmarked units of excess vanish separately, and then so do those of every remaining unmarked positive circle. These are checks on the formal coefficients of the corrected circles, so they remove the open corrections at zero along with the circles.

Let $v$ be the remaining symmetric one-pair term and $B$ the primitive just used. Both here and in [the first action](ACTION.md) the last cut solve has only even path lengths. In the symmetric algebra the linear part of the cut takes a scalar circle of length $k$ to $2k$ times the $x\beta$ path. The reverse replacement divided by $2k$ and by the number of circles and $x\beta$ paths contracts this linear part. Each pair of steps consisting of the reverse replacement and a nonlinear cut adds a circle, so iteration terminates. To invert $U$ exchange $x\beta$ for $xx$ and divide by twice the number of open paths. [cycles.py](cycles.py) interleaves the two contractions using $U\delta=-\delta U$ and verifies $U(v+\delta z)=0$ on all words. Subtracting the full boundary of $B$ and adding that of $z$ leaves $-TB+Tz$. The code records its negative.

## The two-pair coefficients

The [endpoint map](../../../sp3_window_20261221/RESOLUTION.md#the-map-between-them) at rank four replaces one $\beta$ by $y$ and opens five more edges with $yy$. Project to auxiliary $SL_2$ invariants. On the pure term in $G^0$ there are eleven open paths in sixteen slots. With symmetric paths of singles there are at least six singletons. All are alternating in the endpoints and hence of the same scalar kind. A highest component at $FECB$ has first row six, so exactly six such paths occur and all are label 1 in that coefficient. After removing the horizontal six-strip the only allowed remaining shape of size ten is $(5,3,2)$. The coefficient on six copies of label 1 determines that projection. In the column antisymmetrization the singleton slots must occupy distinct columns, hence all six columns. Putting each in the top row gives the nonzero leading term with the remaining labels in the lower rows. The other five paths must be pairs, of labels in $2,3,4$. No circle fits.

Write $P_{ij}^{(m)}$ for a two-slot path on labels $i,j$ with $m=0,1,2$ of its even ends equal to $y$, the rest $x$. In [crossing.py](crossing.py) open the original words before symmetrizing, retaining these pieces. For a circle keep both possible pairings of adjacent slots. The six singletons contribute invariant determinants. In the five remaining $x$ and five $y$ places substitute $x\mapsto x+s y$, $y\mapsto y+t x$. Sum the coefficients of $s^i t^i$ with weights $(-1)^i/(6\binom5i)$. This is the invariant projection, by pairing the two fifth powers and requiring the identity on five determinants.

There is no ambiguity from an incoming pure class here. On the first presentation in excess one and even degree, a single positive closed hook would have odd degree with only even scalar circles and $xx$ paths remaining. Hence there is just one $x\beta$ path, of even length. The even cut contraction above makes every such closed coefficient exact modulo $U$. Explicitly if $U\delta w=0$, then $Uw$ is cut closed. Repeatedly solve for a cut preimage and apply $U$ again. Taking a cut preimage reduces the number of open paths by one, and applying $U$ preserves it. Thus the recursion terminates. Back substitution gives $Uw=\delta Uu$, so $w$ is a cut boundary modulo $U$. Its crossing vanishes in $G^0$ by anticommutation. There is no $G^{-1}$. Thus the pure projection of a highest class is highest, even if some intermediate contractions use a choice of label order.

The two [reported coefficients](README.md#the-nonzero-comparison) are those of
$$
P_{44}^{(0)}(P_{23}^{(1)})^3 P_{22}^{(2)},\qquad
P_{34}^{(0)}P_{22}^{(1)}P_{24}^{(1)}P_{33}^{(1)}P_{22}^{(2)}.
$$
The equality test uses the full polynomial on the transverse labels.
