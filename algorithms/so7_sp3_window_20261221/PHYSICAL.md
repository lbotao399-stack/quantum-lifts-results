# The two physical weak ends through level 27

[Magnetic spaces](data/physical-magnetic.csv.gz) · [Compact spaces](data/physical-compact.csv.gz) · [Symplectic partners](data/partners.csv) · [Checks](physical.txt)

Under the [physical current and separated Ward hypotheses](../orthogonal_current_20261220/PHYSICAL.md#operator-comparison) the only loss in physical perturbation theory is the 1,686 orthogonal pairs. There is no further loss in either group in the weak-cusp sector expansion under the [separated insertion hypotheses](../instanton_current_20261220/DRESSINGS.md#the-coefficient-test). A statement about the actual weak rays requires the additional spectral limits below. We do not assume an operator identification at inverse couplings.

## The first current on all sources

Use $Q=Q^4_-$ with radial adjoint $S^-_4$, the canonical Taylor coefficients of $(4\pi/g_{\rm YM})\Psi(2z,\theta)$ and
$$
2\{Q,Q^\dagger\}=E-2J_L-R_1-R_2-R_3 .
$$
For letter degree $k$ and dotted counts $p,q$ the free form is $(k-1)!/(p!q!)$ times the defining colour form. Remove all finite nulls, project to the harmonic representatives of $Q_0$ and continue the **whole** harmonic space by the [invariant graph and positive form](../su3_primary_20261220/WARD.md#the-finite-mixing-equations). The linear term of $Q$ is $g_{\rm YM}Q_0/(4\pi)$. Hence the graph action starts at order at least two in $g_{\rm YM}$. A first change of graph gives a split boundary on a closed vector.

The stable columns are tested by separated insertions of components of the short scalar multiplets of degrees two, four and six. Their limits span the ordinary products, since free separated contractions vanish between these letters and the free energy fixes the Taylor power. The [two Ward tests](../su3_primary_20261220/WARD.md#two-separated-ward-tests) kill this span in the first matrix. The independent minor bounds the charge rank at each source by its dimension outside that span. This uses exactly closed individual short insertions with their stated free limits, including the case of mixing with products.

In the [orthogonal current convention](../orthogonal_current_20261220/PHYSICAL.md#operator-comparison) the extra $CCC$ source is the one-fermion class $h(R)$ and $R_{54}$ is its marked two-gaugino target. At $N=7$ and degree nine the physical matrix coefficient is
$$
[g_{\rm YM}^2]\,Q[h(R)]
=-\frac{i}{64\pi^2}(7-9+1)\,3\cdot4\cdot5\,[R_{54}]
=\frac{15i}{16\pi^2}[R_{54}] .
$$
Here $i^2=-1$. This is the coefficient between the specified classes. Both classes are nonzero by the [seven-colour control](../so7_recombination_20261204/README.md).

The order-two matrix intertwines the [classical centralizer actions](../su3_primary_20261220/CHANNEL.md), including translations and both substitutions. The lower coefficients on the graph vanish. For a separated closed quadratic insertion the same intertwining gives free multiplication on the two leading spaces, with the graded sign when passing the charge. In detail, project the insertion between the two full spectral spaces. The projections commute with $Q$ since the spaces are selected by its positive anticommutator. In order two all terms with a positive correction of the insertion multiply lower, zero graph coefficients. The free projected insertion is ordinary multiplication followed by harmonic projection. This is the [separated calculation](../sp_product_family_20261221/PHYSICAL.md#orthogonal-lower-bound) for each component of the short multiplet.

Every extra orthogonal class of length eight is a translate of the single bottom diagram. Every extra class of length ten is a product of these with a quadratic hook, modulo stable columns, by the [proper-product test](../so7_window_20261221/README.md#from-identities-to-finite-classes). Thus the current on these generators completely determines the order-two matrix. The [finite target minors](FIRST.md) prove its ranks, including the zero multiple. At $DCCB$ the extra column is killed since multiplication gives a first target in the zero space $CBBBB$ at length ten. This calculation requires no comparison of higher physical currents with the ordered kernels.

## Removing the pairs

On the orthogonal graph split off the positive eigenspace of the anticommutator of the order-two matrix with its radial adjoint. Equivalently use the limiting nonzero eigenvalues of $2\{Q,Q^\dagger\}/g_{\rm YM}^4$ on this graph. There is a gap from zero at fixed level. Its dimension is twice the rank, $3,372$. The complementary graph has limiting fibre the harmonic quotient of the first matrix. Short separated columns there have the limits of the corresponding projected stable classes. The limiting centralizer acts on that quotient because it intertwines the first map. It is sufficient that the spectral projectors commute with the exact centralizer and $Q$ on the physical graph.

At the conserved highest values $R_i+J_L=(5,4,4)$ and $J_R=0$ the [compact table](data/physical-compact.csv.gz) gives
$$
\begin{array}{c|rrr}
2J_L&3&2&1\\ \hline
SO(7)\ \text{before}&229&120&20\\
\text{incoming rank}&1&4&3\\
\text{outgoing rank}&4&3&0\\
SO(7)\ \text{after}&224&113&17\\
Sp(3)\ \text{before and after}&224&113&17
\end{array}
$$
In particular the middle calculation is $120-4-3=113$. The remaining orthogonal column outside the leading stable span has a possible physical target even though its positive formal shift has none.

## Why the remaining image must vanish on the diagonal

Let $X=\gamma^1$. At fixed transverse cost $\theta_2+\theta_3+n_++n_-$ the complexes are finite modules over the polynomial ring of the three traces of $X^2,X^4,X^6$. All other letters cost a positive unit or more. Reduce strings of $X$ by its characteristic polynomial. There is no independent reflection-odd sector for seven colours. The symplectic invariants also have the [paired trace presentation](../sp3_window_20261221/RESOLUTION.md).

Use the signed eigenvalues $\pm x_i$ on the three planes. On inverting
$$
\prod_{\substack{1\le i\le3\\\mathrm{planes}}}x_i^2
\prod_{\substack{1\le i<k\le3\\\mathrm{plane\ pairs}}}(x_i^2-x_k^2)^2
$$
all roots are units, including the single roots $x_i$ or $2x_i$. The [orthogonal](../orthogonal_current_20261220/PHYSICAL.md#physical-zero-at-nd-1) and [symplectic](../sp_product_family_20261221/PHYSICAL.md#symplectic-upper-bound) contractions pair every off-diagonal jet with its partner containing the first flavour, with coefficient the root. The remaining terms strictly refine the transverse cost among positive-cost factors. The diagonal odd powers $X,X^3,X^5$ recover all three plane letters by the Vandermonde determinant. Thus a fixed homogeneous power of the inverted invariant kills the classical quotient by stable products at this transverse cost.

At half-degree counted by $z$, for annihilator half-degree $v$, each generator contributes at most a fixed shift of
$$
\frac{1-z^v}{(1-z)(1-z^2)(1-z^3)}
=\frac{1+z+\cdots+z^{v-1}}{(1-z^2)(1-z^3)} .
$$
The coefficient at $n\ge0$ is at most $v(n+1)$. This bounds the rank at the shifted source by a finite sum of linear bounds, using the first separated test on the **original** graph there.

Suppose a leading image on the remaining graph is nonzero on diagonal jets. At added degree $12m$ insert on nested spheres all
$$
\operatorname{Tr}(X^2)^{6i}\operatorname{Tr}(X^4)^{3l}
\operatorname{Tr}(X^6)^{2k},\qquad i+l+k=m,\qquad i,l,k\ge0 .
$$
Their products with the image are independent on its nonzero exterior coefficient since the three scalar invariants are algebraically independent. The second separated test for each insertion $M$ and graph states $v_0,w$ is
$$
\langle w|M Q|v_0\rangle=\langle Q^\dagger w|M|v_0\rangle .
$$
Use every row of the original shifted target graph. The leading left matrix has $(m+1)(m+2)/2$ independent columns. The right matrix factors through the rank bounded linearly above. Fix $m$ large enough to contradict that bound. Only finitely many additional charges are required. No survival hypothesis at higher levels enters.

## The remaining partners

Take the least level with residual action and its first nonzero coefficient. The leading map kills projected stable columns, kills all forward substitutions from lower levels and has image in the common reverse kernel. Use the [compact highest-weight argument](../su3_window_20261221/PHYSICAL.md#all-physical-partner-shifts). A candidate shift $r$ adds $r$ of both dots and subtracts $r$ of each flavour. If the letter count is $Y$, the target length is $Y+1-r$. This permits negative and zero shifts.

For $SO(7)$ only $DCCB$ at length ten remains outside the projected stable span. For $Sp(3)$ take all five diagrams at length nine. Every nonempty destination is detected by the [diagonal minors](data/cartan.txt).

| Source | Shifts in increasing order | Target multiplicities in that order |
|---|---|---|
| Orthogonal DCCB | $-1,0,1$ | $1,0,0$ |
| Symplectic CBBBB | $-2,-1,0$ | $1,0,0$ |
| Symplectic EBBB | $-1,0$ | $0,0$ |
| Symplectic FBBB | $-1,0$ | $0,8$ |
| Symplectic ECBB | $-1,0$ | $0,15$ |
| Symplectic EBBBA | $-1,0$ | $0,7$ |

In the first two rows the sole destination is $EDD$ at length twelve. Neither group has a first hit there. The [shift enumeration](saturation.py) and [independent charge match](physical.py) include the zero spaces. Thus no nonzero leading image is possible.

## Nonperturbative scope

The proof applies successively to the formal weak-cusp expansion with powers of the instanton and anti-instanton factors, Laurent coefficients bounded below and finite log polynomials at each power. Take the first nonzero total sector degree, then instanton exponent, then lowest coupling power and highest logarithm. The left matrix divided by the leading monomial has its free limit. The bound on the right persists because every larger minor is identically zero. The contradiction uses the whole current with its state mixing and separated insertions. It gives zero induced maps at every positive sector degree, conditional on these physical Ward identities and the sector expansion.

For actual small positive coupling impose in addition the [spectral continuity conditions](../su3_primary_20261220/WARD.md#induction-through-level-30), including the stated leading current on the orthogonal graph and the separated free limits at the finitely many shifted charges. If a residual action occurred arbitrarily near a weak end, choose the least such level. Along that sequence divide the entire residual matrix at that level by its norm and extract a convergent subsequence. The limit has norm one and obeys both tests, since ranks bounded by vanishing minors remain bounded in the limit. This is impossible. The argument concerns a neighbourhood of **each weak end**. It gives no uniform interval in level and no strong-coupling continuation.

The [magnetic and compact tables](physical.txt) give respectively 11,102 and 1,446 nonempty residual spaces, with 6,255 and 851 adjacent pairs. Their residual charge matrices are all zero under the stated assumptions. The kernel is the full source and the cokernel the full target for each pair. Run `python3 -B -S physical.py` to test the two Weyl denominators, inverse branching, both neighbours and the first-map subtraction.
