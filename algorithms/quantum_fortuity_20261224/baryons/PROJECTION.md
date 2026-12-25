# Why the order of the two operations matters

[Charge comparison](README.md) · [Determinant primaries](PRIMARY.md) · [Projection to the primary](GRAM.md) · [Integer checks](projection.py)

## All neutral extremal charges

Fix the two old flavour blocks, baryon number zero and the [extremal flavour charge](JETS.md) equal to $2R$. Let $\Pi_R$ be projection to the indicated four-dimensional $SU(2)_R$ weight **in the theory in which the operator is evaluated**. Use $J_s$ for the baryon current modes. At $N$ colours the orthogonal complement of the extending mesons is the span of
$$
 \boxed{\Pi_R J_{-s_1}\cdots J_{-s_m}\mathcal O,\qquad
 m\ge1,\quad s_1,\ldots,s_m>0,}
$$
where $\mathcal O$ runs over meson expressions with the same $R$ and flavour and the appropriate lower weight. At every larger colour dimension each such projection is zero.

Use the invariant chiral form between opposite flavour spaces, with the insertion at infinity defined by conformal inversion. Different physical $R$ weights are orthogonal. Inversion uses holomorphic translations and special conformal transformations, which preserve $R$. The form is nondegenerate on these spaces and on the meson subspace paired with its dual. Indeed four-dimensional radial conjugation followed by the $SU(2)_R$ rotation takes the mesons and their derivatives to the dual meson space. Radial positivity excludes a radical there. These statements use the [unitary Schur inputs](CURRENTS.md#physical-inputs).

Move a negative current mode to the opposite insertion. It becomes the opposite positive mode with a minus sign since the current is a primary of weight one. The mode kills every dual meson expression, proving orthogonality. Conversely a neutral extremal vector outside the mesons admits a strictly positive mode with nonzero image by the [pole criterion](README.md#a-physical-criterion-for-the-whole-sector). The image still has the same $R$ and flavour, by the jet action. Continue while possible. Each step lowers holomorphic weight and the last nonzero vector is mesonic. Pair it with a dual meson and return the modes to that side. The initial vector has been detected by one of the displayed projections on the dual space. This proves the spanning claim. At larger colour dimension the mesons exhaust the sector, proving the vanishing there.

In particular, allowing a current word to change rank before testing its physical charges would fill the **entire neutral quotient** in this sector. Such a word need not supply even one state of the required charges at larger rank.

## An explicit basis at determinant flavour

Put $P=\det M=b\widetilde b$, $R=N$ and let $k\ge1$ be the total derivative order. Consider the $k$ words
$$
 J_{-1}^{m-1}J_{-(k-m+1)}P,\qquad m=1,\ldots,k.
$$
They give a basis of the complement after projection. To see this, put $b_i=\partial^i b/i!$ and likewise for $\widetilde b_i$. The coefficient of $P$ after acting by the corresponding positive modes on $b_i\widetilde b_{k-i}$ is
$$
 N^m[t^i]\, (t-1)^{m-1}(t^{k-m+1}-1).
$$
Here square brackets extract a coefficient. Each mode lowers the derivative order on either baryon with opposite signs. The sum of the $k+1$ entries in a row is zero. Retain columns $i=1,\ldots,k$. Changing to coefficients of positive powers of $x$ at $t=1+x$ is unit triangular. The first nonzero coefficient has degree $m$ and value $N^m(k-m+1)$. Thus the minor is
$$
 k!\,N^{k(k+1)/2}.
$$
The nonzero pairing to $P^\vee$ and the [dimension $k$](PRIMARY.md#counting-the-comparison-image) finish the proof.

## A finite-separation determinant

For an independent test, place the word at 1. Put the dual antibaryon of the first block at $u$ and the dual baryon of the second block at $v$. Write $a=(1-u)^{-1}$ and $a'=(1-v)^{-1}$. Divide by the pairing of $P$ and $P^\vee$ at unit separation. The finite-separation correlator equals
$$
 (-1)^k N^m a^N(a')^N
 (a-a')^{m-1}\big(a^{k-m+1}-(a')^{k-m+1}\big).
$$
Indeed a mode $J_{-s}$ extracts the coefficient of $(z-1)^{s-1}$ in the Ward factor $-N/(z-u)+N/(z-v)$. The current has regular product with $P$. Contractions between two currents only give poles in the successive normal products, so they do not contribute.

Extract $[u^i v^{k-i}]$. A monomial $a^j(a')^{k-j}$ in the last two factors contributes the coefficient
$$
 \binom{N+j+i-1}i\binom{N+2k-j-i-1}{k-i}.
$$
The binomial series gives the following moment of order $t$ in the placement $i$.
$$
 \sum_{\substack{0\le i\le k\\\text{derivative placements}}}
 \binom it\binom{N+j+i-1}i\binom{N+2k-j-i-1}{k-i}
 =\binom{N+j+t-1}t\binom{2N+2k-1}{k-t}.
$$
Take $t=1,\ldots,k$. The change of columns from the minor $i=1,\ldots,k$ has determinant one. The first binomial on the right has leading coefficient $1/t!$ as a polynomial in $j$, just like $\binom jt$. Its lower moments vanish for $t\le m$ in row $m$ by the zero of order $m$ above. This gives the signed finite-separation minor
$$
 \boxed{(-1)^k k!\,N^{k(k+1)/2}
 \prod_{t=0}^{k-1}\binom{2N+2k-1}t .}
$$
At three colours the first four values are $-3,486,-2646270,410986708704$.

## One negative mode

For every positive $k$ the primary and translation components together obey
$$
 \boxed{\Pi_{R=N}J_{-k}P
 =\frac{N}{\binom{N+k-1}k}
       (b_k\widetilde b-b\widetilde b_k).}
$$
The right side pairs to zero with all dual mesons. To see this, use that each off-diagonal meson is a simple-factor flavour current. The two undifferentiated baryons are the same highest component of the middle exterior representation, with opposite abelian charges. Moving simple-factor currents to the two baryons gives the same matrix element with their signs exchanged. The underlying two-body normalization is unchanged since the volume form and the pole reversal each contribute $(-1)^N$. Thus the correlator is symmetric in the two baryon positions, and their derivative difference gives zero.

Against the split dual pair at $u,v$ the two terms on the right give
$$
 (-1)^k N a^N(a')^N\big(a^k-(a')^k\big)
$$
by ordinary differentiation of the [two propagators](PRIMARY.md#two-point-calculation). This is the current answer for $m=1$. The split pairs and mesons together span the dual space. Equivalently, the invariant pairing of each divided derivative of order $i$ with its dual has relative coefficient $\binom{N+i-1}i$. Moving $J_{-k}$ across that pairing gives exactly the two endpoint placements with opposite signs. No assumption of orthogonality between arbitrary split pairs and mesons enters the identity.
