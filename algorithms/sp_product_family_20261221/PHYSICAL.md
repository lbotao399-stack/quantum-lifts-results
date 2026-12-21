# Physical weak branches

[Formal result](README.md) · [Rank-four calculation](../sp4_product_20261221/PHYSICAL.md) · [Orthogonal physical current](../orthogonal_current_20261220/PHYSICAL.md) · [Separated insertions](../instanton_current_20261220/DRESSINGS.md)

Keep the same physical assumptions as in the rank-four calculation. Use the isolated unitary weak-coupling spectral spaces, the renormalized Ward and separated-insertion identities with their free limits, the short scalar generators and the leading physical orthogonal current. The claim about effects smaller than every perturbative power requires the spectral spaces and the separated identities for the actual theories along the positive weak rays at fixed theta angle. A formal expansion alone does not supply those hypotheses.

Use the compact real form, the full positive Wick pairing modulo its nulls and the full invariant graphs for the charge divided by $g_{\rm YM}/(4\pi)$, where $g_{\rm YM}$ is the Yang–Mills coupling. The limiting fibres are the harmonic cohomologies of $Q_0$. With the radial adjoint of $Q=Q^4_-$ the relevant bound is

$$
2\{Q,Q^\dagger\}=E-2J_L-R_1-R_2-R_3.
$$

Here $E$ is the energy, $J_L$ the left spin weight and $R_i$ the three internal charges. Take both arrows $2J_L=3\to2\to1$ on the [full compact spaces](RANKS.md), mixing every dotted count. Independent classical stable products give an independent minor of tests by closed separated insertions on the limiting fibres. The minor stays nonzero on the branch. The incoming rank is zero on both sides. The outgoing ranks are at most two on the orthogonal side and at most one on the symplectic side.

## Orthogonal lower bound

For the first source in [the current calculation](CURRENT.md), the coefficient of $g_{\rm YM}^2$ in the physical charge on its marked target is

$$
-\frac{\mathrm i}{64\pi^2}\,[-12(2r-1)]
=\frac{3(2r-1)\mathrm i}{16\pi^2},
\qquad \mathrm i^2=-1.
$$

Insert the quadratic short trace at a separate radius. The projected charge intertwines the insertion between the two spectral graphs. Its constant and linear coefficients on these graphs vanish, so the coefficient at order two uses only free multiplication and harmonic projection. The same argument for the centralizer generators gives their classical actions on this coefficient, with the common conversion factors on the source and target. The two nonzero translated columns have independent leading projections at lengths $2r+2$ and $2r+4$. Thus a two-row minor has a nonzero leading coefficient. The exact weak-branch rank is two.

## Symplectic upper bound

All limiting target vectors are detected on diagonal jets by [the four restriction ranks](RANKS.md#five-diagonal-planes-and-higher-ranks). Suppose there are nonzero images at a sequence of positive couplings tending to zero. Normalize them in the graph metric and extract a convergent subsequence. The limiting unit vector has a nonzero polynomial coefficient on some exterior monomial.

At fixed transverse cost six each letter other than the first scalar $X$ uses a transverse slot. The finite-colour cochains are finite modules over $\mathbb C[\operatorname{Tr}X^2,\ldots,\operatorname{Tr}X^{2r}]$ with just the even powers, by Cayley–Hamilton between marked letters. This also holds for the quotient of classical cohomology by stable classes. Include all compact types at the shifted magnetic charges.

On the signed cover write $\pm x_i$, $1\le i\le r$, for the eigenvalues. Invert the product of the $x_i^2$ and the squares of the differences $x_i^2-x_j^2$ for $i<j$. The roots $\pm2x_i$ and $\pm x_i\pm x_j$ are units there. The [root-pair contraction](../orthogonal_current_20261220/PHYSICAL.md#physical-zero-at-nd-1) eliminates the off-diagonal pairs. In fact the leading split extracts $X$ from a jet containing the first flavour, pairing it with the jet without this flavour with coefficient the root. Filter the remaining splits by refinement of the positive transverse costs. Every other split strictly refines a cost, so elimination terminates. On diagonal jets the rows from $X,X^3,\ldots,X^{2r-1}$ have determinant up to sign

$$
2^r\prod_{\substack{1\le i\le r\\\mathrm{planes}}} x_i
\prod_{\substack{1\le i<j\le r\\\mathrm{planes}}}(x_j^2-x_i^2).
$$

Polarized short generators and their translations therefore recover every diagonal letter, subtracting products of lower translated letters first. Descent by signed permutations gives the entire localized space. A homogeneous power of the inverted invariant annihilates the finitely generated quotient.

Take its half-degree $v>0$. At half-degree counted by $z$, each module generator contributes at most a fixed shift of the coefficients of

$$
\frac{1-z^v}{\prod_{\substack{1\le i\le r\\\mathrm{generator\ degrees}}}(1-z^i)}
=\frac{1+z+\cdots+z^{v-1}}
{\prod_{\substack{2\le i\le r\\\mathrm{generator\ degrees}}}(1-z^i)} .
$$

For coefficient number $n\ge0$ this is at most $v(n+1)^{r-2}$ by choosing all exponents except the last. In contrast take added half-degree $m\,\mathrm{lcm}(1,\ldots,r)$ with $m$ a positive integer. For each ordered composition of $m$ into $r$ nonnegative parts, multiply part $i$ by $\mathrm{lcm}(1,\ldots,r)/i$ to obtain the exponent of $\operatorname{Tr}X^{2i}$. The number of such insertions is

$$
\binom{m+r-1}{r-1}.
$$

They are independent on the limiting image by algebraic independence of the power sums in the squared eigenvalues and the selected nonzero polynomial coefficient. Fix a finite $m$ for which this number exceeds the finite sum of the shifted bounds. The [separated Ward identity](../instanton_current_20261220/DRESSINGS.md#the-coefficient-test) factors the insertion matrix through the shifted charge. Its rank is bounded by that sum, by the stable tests at the shifted source. Dividing all columns by the same nonzero image norm preserves the bound. Every larger minor remains zero in the limit, contradicting independence. The symplectic outgoing rank is zero on a sufficiently small positive ray at each fixed rank.

These are local exclusions of further losses at the two weak ends. They impose no equality of the two weak metrics and give no continuation of an individual operator to the dual strong coupling.
