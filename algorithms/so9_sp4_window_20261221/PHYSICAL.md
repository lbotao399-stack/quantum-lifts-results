# The physical partner test through level 31

[Magnetic spaces](data/physical-magnetic.csv.gz) · [Compact multiplicities](data/physical-compact.csv.gz) · [Symplectic targets](data/partners.csv) · [Verification](physical.txt)

Use the [unitary weak-cusp hypotheses](../n4_current_20261221/README.md), including the renormalized current, short scalar insertions and gauge Ward identities, and the [two separated tests](../so7_sp3_window_20261221/PHYSICAL.md). For sector expansions also impose the [instanton Ward hypotheses](../instanton_current_20261220/DRESSINGS.md#the-coefficient-test). The two limits are taken separately.

## The first matrix

Use $Q=Q^4_-$ and the positive radial form with finite nulls removed. The term linear in the Yang–Mills coupling $g_{\rm YM}$ is $Q_0/(4\pi)$. On the [full harmonic graph](../su3_primary_20261220/WARD.md#the-finite-mixing-equations) a first frame change gives a split boundary on closed states. At order two the shift $s$, the increase of each dotted count, is at most one by the [leg count](../n4_current_20261221/README.md#counting-legs). At $s=1$ the coefficient is the ordered first kernel with the [orthogonal colour conversion](../orthogonal_current_20261220/PHYSICAL.md#operator-comparison). In the trace-pair convention of [the calculation](FIRST.md), the two coefficients on the indicated marked projections are
$$
-\frac{i}{64\pi^2}(-84)=\frac{21i}{16\pi^2},
\qquad
-\frac{i}{64\pi^2}(-30)=\frac{15i}{32\pi^2},
\qquad i^2=-1 .
$$
The second calculation includes the pre-existing dotted letters. Here one uses the arbitrary-jet maximal-shift identity and the same half-projector in the defining skew matrices.

For $s\le-1$ the number of created letters exceeds the number consumed by $1-s\ge2$. At most four legs are available, and a nonzero current consumes an input. Only one input and three outputs can fit, at $s=-1$. A single free letter with $l$ dots has right spin $l/2$ but the outputs have total spin at most $(l-2)/2$. Disconnected spectator corrections multiply the vanishing free action. The shift is impossible. At $s=0$ the orthogonal source outside the stable image would need an odd-length target. There is none. On the symplectic side every nonempty target of a remaining source at this shift injects on diagonal jets, excluded below.

Thus the orthogonal rank is 22,147 and the symplectic rank zero. Positivity removes $2\cdot22,147$ states from the first harmonic graph. The complement has the full kernel modulo the full image. At highest charges $(R_1+J_L,R_2+J_L,R_3+J_L;J_R)=(7,4,4;0)$ the adjacent compact multiplicities are
$$
\begin{array}{c|rrr}
2J_L&3&2&1\\ \hline
SO(9)\ \text{classical}&1523&883&253\\
\text{incoming}&1&9&16\\
\text{outgoing}&9&16&1\\
SO(9)\ \text{remaining}&1513&858&236\\
Sp(4)\ \text{classical and remaining}&1513&858&236
\end{array}
$$
The [independent expansion](physical.py) inverts the compact multiplicities at every magnetic weight. The residual spaces give 12,998 adjacent magnetic pairs and 1,701 compact pairs.

## Diagonal obstruction

The first separated test kills the span of products of the short scalar multiplets of degrees two, four, six and eight and their translates. For the second use $X=\gamma^1$ at fixed transverse cost $\theta_2+\theta_3+n_++n_-$. The spaces are finite modules over the polynomial algebra of the four traces of $X^2,X^4,X^6,X^8$ by the characteristic polynomial. For the four plane eigenvalues $x_i$ invert
$$
\prod_{\substack{1\le i\le4\\\mathrm{planes}}}x_i^2
\prod_{\substack{1\le i<k\le4\\\mathrm{plane\ pairs}}}(x_i^2-x_k^2)^2 .
$$
All roots are units. The [jet contraction](../sp_product_family_20261221/PHYSICAL.md#symplectic-upper-bound) removes the off-diagonal letters. The determinant of the four columns of odd powers of $X$ is the product of the four $x_i$ times the Vandermonde in their squares. Hence the diagonal generators lift after localization. A homogeneous polynomial of half-degree $v$ annihilates the quotient by the stable span. At half-degree counted by $z$ the bound from each generator, up to its fixed degree shift, is
$$
\frac{1-z^v}{(1-z)(1-z^2)(1-z^3)(1-z^4)}
=\frac{1+z+\cdots+z^{v-1}}{(1-z^2)(1-z^3)(1-z^4)} .
$$
The coefficient at $n$ is at most $v(n+1)^2$ by choosing the exponents for two denominator factors.

Suppose the first remaining image were nonzero on diagonal jets. Add degree $24m$ using the separated insertions
$$
\operatorname{Tr}(X^2)^{12i}
\operatorname{Tr}(X^4)^{6j}
\operatorname{Tr}(X^6)^{4k}
\operatorname{Tr}(X^8)^{3l},
\qquad i+j+k+l=m,\quad i,j,k,l\ge0 .
$$
Their products with a nonzero diagonal coefficient have rank $\binom{m+3}{3}$ by algebraic independence. By the [second separated Ward identity](../so7_sp3_window_20261221/PHYSICAL.md#why-the-remaining-image-must-vanish-on-the-diagonal) the matrix factors through the original shifted adjoint rank. The preceding bound on that rank is a fixed sum of quadratics in $m$. A sufficiently large fixed $m$ contradicts it. The argument uses only a finite set of shifted charges.

## Every remaining destination

At the lowest level of a residual action, impose the limiting centralizer relations. The [compact test](../su3_window_20261221/PHYSICAL.md#all-physical-partner-shifts) allows **all** shifts $s$ at length $Y+1-s$, including zero and negative values. For an orthogonal source subtract earlier first hits at the destination.

| Source | Shifts | Target dimensions in that order |
|---|---|---|
| $SO(9)$ FCCB | $-1,0,1$ | $18,0,0$ |
| $Sp(4)$ EBBBB | $-2,-1,0$ | $18,0,0$ |
| $Sp(4)$ GBBB | $-1,0$ | $0,8$ |
| $Sp(4)$ GBBBA | $-1,0$ | $0,44$ |
| $Sp(4)$ GCBB | $-1,0$ | $0,89$ |
| $Sp(4)$ HBBB | $-1,0$ | $0,36$ |

In the first two rows the only nonempty target is $GDD$ at length fourteen. All nonempty targets attain their full dimensions on the [four planes](data/cartan.txt). Thus the remaining maps are zero under the hypotheses above.

The same proof applies to the first nonzero instanton or anti-instanton term with the [ordered sector expansion](../so7_sp3_window_20261221/PHYSICAL.md#nonperturbative-scope). For a conclusion on actual weak rays one also needs spectral continuity, the prescribed leading coefficient and the separated limits on the finitely many shifted spaces. Under those hypotheses a sequence of nonzero residual matrices divided by their norms would have a norm-one limit satisfying the same two tests. This is excluded. No conclusion at finite inverse couplings follows.
