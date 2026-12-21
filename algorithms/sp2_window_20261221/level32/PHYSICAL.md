# The first 25 pairs and the remaining physical shifts

[Compact spaces](data/physical-compact.csv.gz) · [Magnetic spaces](data/physical-magnetic.csv.gz) · [All shifts](data/partners.csv) · [Checks](checks.txt)

Assume the [physical current comparison](../PHYSICAL.md), the [finite spectral graphs](../../su3_primary_20261220/WARD.md#the-finite-mixing-equations), the [centralizer identities](../../su3_primary_20261220/CHANNEL.md) and both [separated insertion tests](../../so7_sp3_window_20261221/PHYSICAL.md). For energy $E$, left spin $J_L$ and internal charges $R_i$, the level is $j=2(E+J_L)$ and the current $Q=Q^4_-$ obeys
$$
2\{Q,Q^\dagger\}=E-2J_L-R_1-R_2-R_3 .
$$
At second power in the Yang–Mills coupling $g_{\rm YM}$ the harmonic action is $-i d_1/(32\pi^2)$, where $i^2=-1$ and $d_1$ includes the [native factors](../RANKS.md#the-first-differential). Thus for a free harmonic source $O_0$ on a nonzero singular line perpendicular to the first kernel, the coefficient of $g_{\rm YM}^4$ in the anticommutator above is
$$
\frac{2}{32^2\pi^4}\frac{\|d_1 O_0\|^2}{\|O_0\|^2}
=\frac{\|d_1 O_0\|^2}{512\pi^4\|O_0\|^2}>0
$$
in the free radial metric. The modular entries determine ranks. The Wick norm ratios remain unevaluated.

The compact labels below are the three conserved $2R_i+2J_L$, twice the right spin $2J_R$, and twice the source left spin. The target has $2J_L$ lower by one. The [translated line](RANKS.md#the-translated-first-image) gives the last three rows.

| Level | Compact labels | Source | Target | Rank | Kernel | Cokernel | Magnetic rank |
|---:|---|---:|---:|---:|---:|---:|---:|
| 30 | $(10,10,10,0,5)$ | 254 | 181 | 1 | 253 | 180 | 1 |
| 31 | $(11,11,9,1,5)$ | 1,250 | 617 | 1 | 1,249 | 616 | 6 |
| 32 | $(12,10,10,0,6)$ | 797 | 995 | 1 | 796 | 994 | 3 |
| 32 | $(12,10,10,2,5)$ | 1,859 | 798 | 1 | 1,858 | 797 | 9 |
| 32 | $(12,12,8,0,5)$ | 1,060 | 676 | 1 | 1,059 | 675 | 6 |

The last column multiplies the compact rank by the flavour dimension and $2J_R+1$. The spectral splitting removes $2(1+6+3+9+6)=50$ states.

## The new bottom

Take the least level with a nonzero residual action and its leading coefficient. The protected insertions, translations and [previous bottoms](../PHYSICAL.md#residual-action) have zero action. At $ECBBB_{10}$ the [ordinary product calculation](RANKS.md#the-last-proper-product) leaves one new source. At $(14,10,8,0,4)$ the full adjacent compact dimensions are 1,524 and 292. The common reverse kernel and the quotient by forward substitutions give the [highest-weight shift test](../../su3_window_20261221/PHYSICAL.md#all-physical-partner-shifts).

The third row has size two and there are two tail rows of size two. For shift $r$ subtract $r$ from the three upper rows, add $r$ two-box tail rows and change the letter number from ten to $11-r$. For negative $r$ remove the corresponding rows. The [independent charge enumeration](data/partners.csv) gives

| $r$ | Target | Multiplicity | Diagonal rank |
|---:|---|---:|---:|
| $-2$ | $GED_{13}$ | 0 | 0 |
| $-1$ | $FDCB_{12}$ | 3 | 3 |
| $0$ | $ECBBB_{11}$ | 0 | 0 |

The middle row requires a physical argument even though no positive formal shift exists.

## Excluding a nonzero diagonal image

Fix the two remaining flavour counts and both dotted counts transverse to the first scalar $X$. The classical complex at this cost is finite over the polynomial ring on $p_2=\operatorname{Tr}(X^2)$ and $p_4=\operatorname{Tr}(X^4)$. Every other letter costs at least one and the characteristic polynomial reduces strings of $X$. In the plane eigenvalues $\pm x,\pm y$, invert $x^2y^2(x^2-y^2)^2$. All roots become units. The [classical contraction](../../so_sp_product_map_20261221/LOCALIZATION.md#classical-restriction-on-all-states) leaves only diagonal jets. The determinant for recovering each plane pair using $X,X^3$ is
$$
xy^3-yx^3=xy(y^2-x^2).
$$
The polarized traces and their Taylor coefficients thus generate after localization. Indeed the two contractions recover each jet over the ordered eigenvalues, and descent takes invariant coefficients. The fixed-cost quotient by the stable image is killed by a common power $K$ of the inverted polynomial.

At half-degree counted by $z$, each generator therefore contributes at most a shift of
$$
\frac{1-z^{4K}}{(1-z)(1-z^2)}
=\frac{1+z+\cdots+z^{4K-1}}{1-z^2}.
$$
Each coefficient is at most $2K$. The first separated test bounds the shifted rank on the **original** graph by the sum of these fixed bounds. A nonzero diagonal image would instead give $m+1$ independent columns after nested separated insertions of
$$
p_2^{2i}p_4^{m-i},\qquad i=0,\ldots,m .
$$
All have added scalar degree $4m$ and are independent on a nonzero exterior coefficient. For insertion $M$, original shifted target row $w$ and corrected source $v$ the second test gives
$$
\langle w|M Q|v\rangle=\langle Q^\dagger w|M|v\rangle .
$$
Its right matrix factors through the bounded rank. Taking $m$ larger than this bound contradicts the independent columns. This uses the full shifted graphs, including all mixing corrections. Consequently the image in the three-dimensional target vanishes.

Under the stated hypotheses every remaining perturbative matrix vanishes on the 14,414 adjacent magnetic and 1,678 adjacent compact pairs. The inverse weight check gives 23,284 and 2,716 nonempty spaces, respectively. Under the additional [sector expansion and separated weak limits](../../so7_sp3_window_20261221/PHYSICAL.md#nonperturbative-scope) the first nonzero instanton or mixed coefficient would obey the same bound. Exclusion along a sequence of actual weak couplings further requires spectral continuity and the normalized limiting identities there. These results do not continue the current to the inverse coupling.
