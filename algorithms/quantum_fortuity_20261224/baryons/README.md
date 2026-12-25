# A neutral state detected by a current

[Quantum fortuity](../README.md) · [Why no pairs cancel](CURRENTS.md) · [All derivatives](JETS.md) · [Physical primaries](PRIMARY.md) · [Projection](PROJECTION.md) · [Two-point subtraction](GRAM.md) · [Finite gauging](GAUGING.md) · [Full Schur space](AFFINE.md) · [Checks](CHECKS.md)

Use interacting four-dimensional $\mathcal N=2$ superconformal $SU(N)$ QCD with $2N$ full fundamental hypermultiplets, $N\ge3$. Work in the local Schur sector under the [current and index inputs](CURRENTS.md#physical-inputs). The flavour charge of an elementary quark under the baryon current $J$ is $+1$. The antiquark has charge $-1$. Write $J_s$ for the coefficient of $z^{-s-1}$ in that current.

Choose two disjoint blocks of $N$ flavours. Use the quark matrix $Q$ on the first and the antiquark matrix $\widetilde Q$ on the second. In this order let $M=Q\widetilde Q$ be the off-diagonal meson matrix. The baryons $b=\det Q$ and $\widetilde b=\det\widetilde Q$ have regular products in this choice of flavours. With $\partial$ the holomorphic translation, consider
$$
 P=b\widetilde b=\det M,\qquad
 X=(\partial b)\widetilde b-b\,\partial\widetilde b .
$$
Both are neutral. The sum of the two derivative placements is $\partial\det M$. Their difference obeys
$$
 J_0 X=0,\qquad J_1 X=2N\det M\ne0,\qquad J_{s\ge 2}X=0 .
$$

**The determinant and its derivative extend to every larger colour dimension. The relative derivative $X$ is quantum fortuitous.** It is a conformal primary, a product combination, and a descendant in its four-dimensional supersymmetry multiplet. It is independent of all translations. The result holds for every comparison in this family preserving the indicated charges and old flavour and commuting with translations. At any higher rank the only candidate in this sector is the total derivative.

| At fixed old determinant flavours | $SU(N)$ | $SU(M_c)$ for any $M_c>N$ |
|---|---:|---:|
| $P$ at energy $2N$, spins $(0,0)$ | 1 | 1 |
| Energy $2N+1$, spins $(1/2,1/2)$ | 2 | 1 |
| Same charges modulo translations | 1 | 0 |

Here the $SU(2)_R$ weight is $R=N$ and the abelian $R$ charge is zero. To compare colours keep both old flavour blocks and add two new flavours per new colour. The rank statement is made on a closed sector of Schur operators. An adjacent multiplicative map on the entire Higgs ring would encounter the [moment-map obstruction](../GAUGING.md#four-dimensional-mathcal-n2).

## A physical criterion for the whole sector

Let the flavour generator act with eigenvalues $+1,-1,0$ on the two old quark blocks and the extra quarks, and oppositely on antiquarks. Keep the states for which its charge is $2R$. At every larger rank these states consist exactly of the entries of $M$ and all their derivatives and products. Identify those expressions at the old rank. They are freely generated in both theories. This is a charge-preserving comparison on actual states. At $N$ colours one also has the two baryons and their derivatives, with just the determinant identity and its derivatives as relations. See the [full calculation](JETS.md).

For this comparison an operator $\mathcal O$ in the sector extends if and only if
$$
 \boxed{J_s\mathcal O=0\quad\text{for every integer }s\ge0.}
$$
Equivalently, the operator product with the baryon current has no poles. For necessity, the current has regular product with every off-diagonal meson and hence with the whole comparison image. For sufficiency, write $b(z)$ for the Taylor series with coefficients $\partial^j b/j!$ and likewise for the other fields. Localize the [integral domain of jets](JETS.md#no-hidden-relations) at $b(0)$. There $\widetilde b(z)=\det M(z)/b(z)$, with the meson jets and the jets of $b$ independent. On these variables the mode of number $s$ acts by
$$
 J_s b(z)=N z^s b(z),\qquad J_s M(z)=0\qquad(s\ge0).
$$
For the largest positive derivative order $s$ of $b$ present, $J_s$ is $Nb(0)$ times the partial derivative in that coefficient. Descending in $s$ removes all those variables. $J_0$ then removes every nonzero power of $b(0)$. The remaining expression is polynomial in the meson jets. Injectivity of localization proves the result in the original local operators.

There is a gauge interpretation. Restrict to configurations with the old quarks in the first $N$ colours of the larger theory. Multiplying those quarks by $\exp f(z)$ and the antiquarks by its inverse can be implemented by a complexified colour transformation with infinitesimal matrix
$$
 f(z)\operatorname{diag}\left(1_N,-\frac{N}{M_c-N}1_{M_c-N}\right).
$$
In the old block this acts by $b(z)\mapsto e^{Nf(z)}b(z)$ and $\widetilde b(z)\mapsto e^{-Nf(z)}\widetilde b(z)$. At the insertion,
$$
 P\longmapsto P,\qquad X\longmapsto X+2N(\partial f)P .
$$
The extra colours cancel the trace. In the smaller theory there are no spare colours. The constant part measures baryon number. A linear $f$ changes the relative derivative even when the total baryon number vanishes. The current and index arguments establish the statement on quantum operators without postulating that deletion of colours is a chain map.

## Every positive mode is necessary

For any integer $s\ge1$ let $[z^s]$ mean coefficient extraction. Form
$$
 P^s[z^s]\left(\log\frac{b(z)}{b(0)}
                  -\log\frac{\widetilde b(z)}{\widetilde b(0)}\right).
$$
This is a polynomial. The logarithm series through degree $s$ has denominator powers at most $s$, all cancelled by $P^s$. The current acts as a derivation on these mutually regular fields. The mode $J_s$ gives $2N P^s$ and every other nonnegative mode gives zero. This proves the necessity of arbitrarily high **current modes** as the charges vary. These are unrelated to perturbative loop orders. The [integer and rational tests](modes.py) include $s=1$ through $18$.

## Every positive derivative order contributes a primary

At the determinant flavour of $P$ with $k$ derivatives the quotient by the higher-colour image has dimension $k$. For each $k\ge1$ it has one conformal primary modulo translations. Its energy is $2N+k$ and both spins are $k/2$. The [relative derivative formula](PRIMARY.md) fixes its nonzero two-point coefficient. The [subtraction of the extending component](GRAM.md) is zero for odd $k$ and nonzero for even $k$.

[Projection to fixed four-dimensional charges](PROJECTION.md) does not commute with changing the number of colours. The projection of $J_{-1}P$ to $R=N$ equals $X$ at $N$ colours and is zero at every larger colour dimension. The same mechanism gives the entire neutral complement.

[Gauging a finite baryon symmetry](GAUGING.md) preserves $X$ while removing its two constituents. It then becomes a generator even in the full chiral algebra. With products required to add the physical charges, the extremal sector of the gauged theory has a neutral generator at every positive derivative order.

The [affine decomposition](AFFINE.md) concerns the full local Schur space, including other flavours. The pole criterion above uses the specified maximal flavour charge. It does not apply to arbitrary currents, general neutral operators or the full superconformal index.
