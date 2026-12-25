# A divided boundary that needs the three-input term

[Prediction](../SECOND-TEST.md) · [Two lowerings](README.md) · [Component check](coefficients.py) · [Three-input action](triple.hpp) · [Receipt](receipt.txt)

Consider the [rank-one first map](../RANKS.md#the-first-differential) from $EEE_{10}$ to $DDDB_{10}$ in the formal rank-two complex. Write $Q_r$ for the coefficient of $\hbar^r$ in the supercharge $\mathbf Q$. The [even and odd presentations](../PARITY-TEST.md) of the first image both have zero second remainder. For the cycle selected below, omitting $Q_2$ gives a nonclosed cochain for either presentation.

## The two presentations over the rationals

By the [trace change](../PRODUCTS.md#the-two-regular-lattices) the quadratic is multiplied by 2 and the harmonic quartic by $-4$. At length ten the common factor is $2^5$. What remains is the involution by the parity of the number of harmonic quartics. Any change of the common metric scale amounts to rescaling the formal loop parameter and preserves constant relations. Restrict first to recipes in quadratics and harmonic quartics. The subtraction of the quadratic square in the harmonic quartic holds for the marked scalar by the absence of a positive shift on a single row. Translation then gives the same subtraction on its hook. The [common constant kernel](README.md#kernel-comparison) restricted to these recipes is invariant under the involution. Their image on constant inputs therefore splits into its two signs, of total dimension at most $42-36=6$.

[second.cpp](second.cpp) takes the kernel of contraction of two quartic slots. It builds ordered recipes from the quadratic alone, then from one harmonic quartic with quadratic factors. Translations are allowed at every step. In the full classical cohomology the following ranks are obtained by projecting against all 7,453 incoming columns of a basis, at both primes.

| Columns | First image | Even | Odd | Even and odd | Even and first | Odd and first |
|---|---:|---:|---:|---:|---:|---:|
| Rank | 1 | 5 | 3 | 5 | 5 | 3 |

The nonzero minors give rational lower bounds of five and three. Removing the first line costs at most one per sign. Therefore the two parity images on constant inputs have dimensions at least four and two. Their sum is at least six. The bound is attained, and reduction on each sign separately is injective. In particular the odd classical rank is at most $2+1=3$. Both signs contain the first line before reduction. This proves the first [parity prediction](../PARITY-TEST.md) without inferring a rational zero from two modular zeros.

## Subtracting the full boundary

Let $O_0$ be a classical cycle whose first image spans that line. For either sign take any constant recipe $P$ representing this image at order zero, with coefficients $P_0,P_1,\ldots$ from the marked multiplication. Choose a primitive $K$ with
$$
P_0=Q_1 O_0+Q_0 K.
$$
Reduction on the chosen sign is injective, so $P$ vanishes in cohomology after inverting $\hbar$. In the Laurent complex,
$$
P-\mathbf Q(\hbar^{-1}O_0+K)
=\hbar(P_1-Q_1K-Q_2O_0)+O(\hbar^2).
$$
The leading remainder is closed by nilpotence. The entire [state calculation](../RANKS.md#later-differentials) leaves both $CCCBB_9$ directions on the final page. In particular there is no incoming first image there from $DDDB_9$, and the one nonstable $EEE_{10}$ source has already failed the first test. A leading class of a Laurent boundary must vanish on the final page. Thus in the **full classical quotient**
$$
\dim H^9(CCCBB)=7839-4716-3121=2,\qquad
[P_1-Q_1K-Q_2O_0]=0 .
$$

Changing $K$ by a cycle adds a first image from $DDDB_9$, hence zero. If $O_0$ changes by a first-kernel cycle $S_0$, take any first correction $S_1$ satisfying $Q_0S_1=-Q_1S_0$ and change $K$ by $S_1$. The remainder changes by $-Q_1S_1-Q_2S_0$, a boundary since the entire first kernel survives. An exact change of representative is included. This proves independence of all these choices on cohomology.

## Why the direct term is needed

On cochains,
$$
Q_0(P_1-Q_1K)=-Q_1(P_0-Q_0K)=-Q_1^2 O_0=Q_0 Q_2 O_0 .
$$
Test this identity before projecting. Use the [ordered colour factors](../../g2_d2_20261219/KERNEL.md#colour-factors) with $C_A=12\lambda$ from the [rank-two adjoint](../RANKS.md#the-first-differential). Here $\mu$ converts the path inclusion to the transpose of the bracket. The colour coefficient of the three-input path is $6\lambda^2/\mu$ because the bracket on the adjoint summand contributes $-12\lambda/\mu$ and the pair contributes $\lambda/2$, with the path reversal sign. The two successive pair coefficients after the classical split give $\lambda^2/(4\mu)$. Moving the vertical triple past the horizontal pair gives the [strip factor](../../g2_d2_20261219/KERNEL.md#relative-coefficient-in-the-multiplicity-spaces)
$$
\prod_{\substack{u\in\{3,2,1\}\\\mathrm{triple\ contents}}}
\prod_{\substack{v\in\{-3,-2\}\\\mathrm{pair\ contents}}}
\left(1-\frac1{v-u}\right)
=\frac75\frac64\frac53=\frac72 .
$$
The relative multiplier is $6\cdot4\cdot7/2=84$ **with the signs in the next table**.

The cycle is zero-based column two of the four cycle representatives in [second.cpp](second.cpp). The first image is nonzero. The modular representative uses five pairs or three pairs and one triple, with the remaining packets single. Six flavour slots must be removed. The signed packet weights before counting choices are obtained by expanding the two sets of odd differences, integrating the [ordered fan](../../n4_d2_20261219/WARD.md#the-ordered-integral) and reversing the colour path if a surplus slot occurs on the first output. In [coefficients.py](coefficients.py) the ordered weight per path before exterior signs is $-4(1/2)(1/2)(1/6)/2=-1/12$. Compare against two vertical determinant contractions and interleaved dotted pairs with the average over the six colour orders.

| Active sizes | Signed strip weight | Labelled inputs | Active | Equal nonzero entries |
|---|---:|---:|---:|---:|
| $2,2,2$ | $-1$ | 27 | 6 | 108 |
| $1,2,3$ | $1/2$ | 9 | 3 | 54 |
| $2,2,3$ | $-2$ | 9 | 6 | 108 |

For the iterated action [pair.hpp](pair.hpp) retains both colour orders. If $a,c$ surplus slots from the first input and $b,d$ from the second go to the two respective endpoints, the triangle weight is
$$
2\int_0^1 ds\int_0^s dr\,(1-r)^a r^b(1-s)^c s^d
=2\sum_{\substack{0\le i\le a,\ 0\le j\le c\\\mathrm{binomial\ expansion}}}
\frac{(-1)^{i+j}\binom ai\binom cj}{(1+i+b)(2+i+j+b+d)}.
$$
Both calculations carry the chosen strips through every spectator. Each removes the same two flavour columns and adds the same two dotted pairs.

| Prime | Nonzero entries in the three direct columns before $Q_0$ | Nonzero entries in $Q_1^2 O_0$ | Rank of the three defects | Kernel after appending $Q_1^2 O_0$ |
|---:|---|---:|---:|---|
| 251 | 899, 489, 264 | 3,572 | 3 | $(84,84,84,1)$ |
| 239 | 906, 490, 267 | 3,562 | 3 | $(84,84,84,1)$ |

The classical split has exact rank 1,729 at the source. Lift the selected cycle on a unit minor at 251. Any additional signatures zero in reduction stay zero there after the full action, since the factorials, path bases and strip denominators are units as in the [finite frames](../../g2_d2_20261219/FRAMES.md). The first image and the defect are both nonzero for this rational lift. The second prime supplies a separate witness. The defect proves necessity for these representatives and every $K$. Its value on cochains can depend on $O_0$.

Here $d_1[O_0]\ne0$. The [positive $d_2$ for $G_2$](../../g2_d2_20261219/README.md) instead starts with a class in the first kernel.
